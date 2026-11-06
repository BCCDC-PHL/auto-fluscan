"""
VCF groups: merge fluscan's per-segment consensus VCFs by subtype, then epiweek or a line-list column.

Line-list CSVs (``FastQID``, ``subtype`` and ``collection_date`` or the chosen column)
put each sample in a ``<subtype>/<year>-epiweek<NN>`` or ``<subtype>/<value>`` group.
Each group folder holds symlinks to the group's VCFs and a ``sha256.txt`` of them;
a group whose hashes changed, or whose outputs are missing, is merged again with
bcftools into a multi-sample VCF, a pooled single-column VCF, and one pooled VCF
per segment. A group left with no VCFs has its folder and outputs deleted.
"""

import argparse
import glob
import hashlib
import json
import logging
import os
import re
import shutil
import subprocess
import tempfile
import traceback
from itertools import groupby
from pathlib import Path

import epiweeks
import pandas as pd

SEGMENTS = ("PB2", "PB1", "PA", "HA", "NP", "NA", "M", "NS")
SUBTYPES = ("h1n1", "h3n2", "h5n1")
SUMMED = ("DP", "AD", "RO", "AO")
HASH_FILENAME = "sha256.txt"


def clean_sample_id(name):
    """Return the ID that fluscan-nf's ``clean_sample_id`` gives ``name``; VCF names start with it."""
    name = re.sub(r"_consensus$", "", name, flags=re.IGNORECASE).replace("_", "-")
    return re.sub(r"^\d{2}-\d+(?:-IP\d+)?-+", "", name)


def read_line_lists(line_list_dir, group_by="epiweek"):
    """
    Return ``{(subtype, label): sorted sample IDs}`` from every ``*.csv`` in ``line_list_dir``.

    ``group_by`` is ``epiweek`` (the CDC epiweek of ``collection_date``) or a column
    whose cleaned value is the label. Files are read in name order and the last row
    per cleaned ``FastQID`` wins. Rows with a blank or ``NA`` ID or no group, and
    subtypes other than H1N1, H3N2 and H5N1, are dropped and logged.
    """
    paths = sorted(Path(line_list_dir).glob("*.csv"))
    if not paths:
        logging.warning(json.dumps({"event_type": "line_lists_not_found", "line_list_dir": str(line_list_dir)}))
        return {}
    column = "collection_date" if group_by == "epiweek" else group_by
    columns = ["FastQID", "subtype", column]
    df = pd.concat([pd.read_csv(p, dtype=str, keep_default_na=False, usecols=columns) for p in paths],
                   ignore_index=True)
    df = df.apply(lambda c: c.str.strip())
    df["FastQID"] = df["FastQID"].map(clean_sample_id)
    df["subtype"] = df["subtype"].str.lower()
    if group_by == "epiweek":
        dates = pd.to_datetime(df[column], format="%Y-%m-%d", errors="coerce")
        df["key"] = dates.dt.date.map(epiweeks.Week.fromdate, na_action="ignore")
        label = lambda week: f"{week.year}-epiweek{week.week:02d}"
    else:
        # The value becomes a folder and file name.
        safe = df[column].str.replace(r"[^A-Za-z0-9._-]", "_", regex=True).str.lstrip(".")
        df["key"] = safe.where(~df[column].isin(["", "NA"]) & safe.ne(""))
        label = str

    invalid = df["FastQID"].isin(["", "NA"]) | df["key"].isna()
    df = df[~invalid]
    conflicts = df.groupby("FastQID")[[column, "subtype"]].nunique().gt(1).any(axis=1)
    df = df.drop_duplicates("FastQID", keep="last")
    excluded = df.loc[~df["subtype"].isin(SUBTYPES), "subtype"].value_counts()
    df = df[df["subtype"].isin(SUBTYPES)]
    logging.info(json.dumps({
        "event_type": "line_lists_read",
        "line_lists": [p.name for p in paths],
        "invalid_rows": int(invalid.sum()),
        "conflicting_ids": sorted(conflicts[conflicts].index),
        "excluded_subtypes": excluded.to_dict(),
        "sample_count": len(df),
    }))

    return {(subtype, label(key)): sorted(group["FastQID"])
            for (subtype, key), group in df.groupby(["subtype", "key"])}


def index_vcfs(vcf_glob):
    """
    Return ``{sample: {segment: path}}`` for the ``<sample>__<ref>__<subtype>__<SEGMENT>_*.vcf``
    files matching ``vcf_glob``. Of several files for one sample and segment, the newest
    by mtime is kept and the others are logged.

    :raises ValueError: for a name with no canonical segment.
    """
    index = {}
    passed_over = []
    for match in sorted(set(glob.glob(vcf_glob, recursive=True))):
        path = Path(os.path.abspath(match))
        sample = path.name.split("__")[0]
        segment = path.name.split("__")[-1].split("_")[0]
        if segment not in SEGMENTS:
            raise ValueError(f"No segment in VCF name: {path}")
        segments = index.setdefault(sample, {})
        if segment in segments:
            older, path = sorted((segments[segment], path), key=lambda p: p.stat().st_mtime)
            passed_over.append(str(older))
        segments[segment] = path
    if passed_over:
        logging.warning(json.dumps({"event_type": "vcf_duplicates_passed_over", "paths": sorted(passed_over)}))
    return index


def sync_group(group_dir, sample_vcfs):
    """
    Point the symlinks in ``group_dir`` at ``sample_vcfs`` and return the ``sha256.txt``
    text the folder should hold, in ``sha256sum`` format.
    """
    wanted = {path.name: path for segments in sample_vcfs.values() for path in segments.values()}
    group_dir.mkdir(parents=True, exist_ok=True)
    for link in group_dir.iterdir():
        if link.is_symlink() and Path(os.readlink(link)) != wanted.get(link.name):
            link.unlink()
    for name, target in wanted.items():
        if not (group_dir / name).is_symlink():
            (group_dir / name).symlink_to(target)
    return "".join(f"{hashlib.sha256(wanted[name].read_bytes()).hexdigest()}  {name}\n" for name in sorted(wanted))


def _bcftools(*args):
    """Run bcftools and return its stdout."""
    result = subprocess.run(["bcftools", *map(str, args)], capture_output=True, text=True)
    if result.returncode:
        raise RuntimeError(f"bcftools {args[0]} failed: {result.stderr.strip()}")
    return result.stdout


def _contig_lines(path):
    """Return the ``##contig`` header lines of an uncompressed VCF."""
    lines = []
    with open(path) as f:
        for line in f:
            if line.startswith("#CHROM"):
                return lines
            if line.startswith("##contig"):
                lines.append(line.rstrip("\n"))
    return lines


def _contig_id(line):
    return re.search(r"ID=([^,>]+)", line).group(1)


def merge_group(label, sample_vcfs, out_dir):
    """
    Write ``<label>.vcf.gz``, ``<label>.pooled.vcf.gz`` and ``by_segment/<label>.pooled_<SEGMENT>.vcf.gz``
    (each with a ``.csi`` index) under ``out_dir`` from ``{sample: {segment: path}}``.
    """
    contigs = {segment: {} for segment in SEGMENTS}
    present = {}
    for sample, segments in sample_vcfs.items():
        for segment, path in segments.items():
            for line in _contig_lines(path):
                contigs[segment][_contig_id(line)] = line
                present.setdefault(sample, set()).add(_contig_id(line))
    # Canonical segment order; bcftools merge would otherwise take the first sample's order.
    contig_lines = [contigs[s][c] for s in SEGMENTS for c in sorted(contigs[s])]

    (out_dir / "by_segment").mkdir(parents=True, exist_ok=True)
    # Hidden, so globs over the output folder skip the partial files.
    with tempfile.TemporaryDirectory(dir=out_dir, prefix=".merge-") as tmp:
        tmp = Path(tmp)
        concatenated = []
        for sample in sorted(sample_vcfs):
            out = tmp / f"{sample}.vcf.gz"
            _bcftools("concat", "-Oz", "-o", out, *[sample_vcfs[sample][s] for s in SEGMENTS if s in sample_vcfs[sample]])
            _bcftools("index", "-f", out)
            concatenated.append(out)

        # bcftools merge needs two or more files; -m none keeps different ALTs at one position on separate rows.
        unsorted = concatenated[0]
        if len(concatenated) > 1:
            unsorted = tmp / "unsorted.vcf.gz"
            _bcftools("merge", "-m", "none", "-Oz", "-o", unsorted, *concatenated)
        header = [line for line in _bcftools("view", "-h", unsorted).splitlines() if not line.startswith("##contig")]
        (tmp / "header.txt").write_text("\n".join(header[:-1] + contig_lines + header[-1:]) + "\n")
        _bcftools("reheader", "-h", tmp / "header.txt", "-o", tmp / "reheadered.vcf.gz", unsorted)
        outputs = {f"{label}.vcf.gz": tmp / "merged.vcf.gz", f"{label}.pooled.vcf.gz": tmp / "pooled.vcf.gz"}
        _bcftools("sort", "-Oz", "-o", tmp / "merged.vcf.gz", tmp / "reheadered.vcf.gz")

        pooled = pool_lines(_bcftools("view", tmp / "merged.vcf.gz").splitlines(), present, label)
        (tmp / "pooled.vcf").write_text("\n".join(pooled) + "\n")
        _bcftools("view", "-Oz", "-o", tmp / "pooled.vcf.gz", tmp / "pooled.vcf")
        _bcftools("index", "-f", tmp / "pooled.vcf.gz")

        for segment in SEGMENTS:
            if contigs[segment]:
                out = tmp / f"pooled_{segment}.vcf.gz"
                _bcftools("view", "-r", ",".join(sorted(contigs[segment])), "-Oz", "-o", out, tmp / "pooled.vcf.gz")
                outputs[f"by_segment/{label}.pooled_{segment}.vcf.gz"] = out

        # Index everything first, so a bcftools failure leaves the old outputs whole.
        for path in outputs.values():
            _bcftools("index", "-f", path)
        for name, path in outputs.items():
            os.replace(f"{path}.csi", out_dir / f"{name}.csi")
            os.replace(path, out_dir / name)

    # A segment the group no longer has would otherwise keep its old file.
    for segment in SEGMENTS:
        if not contigs[segment]:
            for suffix in ("", ".csi"):
                (out_dir / "by_segment" / f"{label}.pooled_{segment}.vcf.gz{suffix}").unlink(missing_ok=True)


def pool_cell(row, samples, present, carriers_here):
    """Return one FORMAT cell: GT 1, DP/AD/RO/AO summed, other fields copied from the first carrier."""
    fmt = row[8].split(":")
    n_alt = len(row[4].split(","))
    total = {}
    first = None
    for sample, cell in zip(samples, row[9:]):
        values = dict(zip(fmt, cell.split(":")))
        if values["GT"] != ".":
            first = first or values
            obs = {k: [int(x) for x in values[k].split(",")] for k in SUMMED}
        elif row[0] in present[sample] and sample not in carriers_here:
            # A sample carrying a deletion over this position still counts as reference here.
            obs = {"DP": [1], "AD": [1] + [0] * n_alt, "RO": [1], "AO": [0] * n_alt}
        else:
            continue
        for k, v in obs.items():
            total[k] = [a + b for a, b in zip(total.get(k, [0] * len(v)), v)]
    out = {**first, "GT": "1", **{k: ",".join(map(str, v)) for k, v in total.items()}}
    return ":".join(out[k] for k in fmt)


def pool_lines(lines, present, name):
    """
    Yield VCF lines with the sample columns replaced by one pooled column called ``name``.
    ``present`` maps each sample to the contigs it has a VCF for.
    """
    rows = (line.rstrip("\n").split("\t") for line in lines)
    for row in rows:
        if row[0] == "#CHROM":
            samples = row[9:]
            yield "\t".join(row[:9] + [name])
            break
        yield "\t".join(row)
    # Rows sharing CHROM+POS hold different ALTs; a carrier of any of them is not reference.
    for _, group in groupby(rows, key=lambda r: r[:2]):
        group = list(group)
        carriers_here = {s for r in group for s, c in zip(samples, r[9:]) if c.split(":")[0] != "."}
        for r in group:
            yield "\t".join(r[:9] + [pool_cell(r, samples, present, carriers_here)])


def _output_paths(out_dir, label, segments=SEGMENTS):
    """Return a group's output VCFs and their indexes, with per-segment VCFs for ``segments``."""
    vcfs = [out_dir / f"{label}.vcf.gz", out_dir / f"{label}.pooled.vcf.gz"]
    vcfs += [out_dir / "by_segment" / f"{label}.pooled_{segment}.vcf.gz" for segment in segments]
    return vcfs + [Path(f"{vcf}.csi") for vcf in vcfs]


def merge_vcf_groups(params):
    """
    Bring every line-list group's folder and merged VCFs up to date, and delete the
    folder and outputs of any group left with no VCFs. One group's failure is logged
    and does not stop the others. Nothing is deleted on a pass where no group has
    VCFs, which points to a missing line list or VCF path rather than emptied groups.

    :return: ``<subtype>/<label>`` for each group merged this pass.
    """
    groups = read_line_lists(params["line_list_dir"], params.get("group_by", "epiweek"))
    index = index_vcfs(params["vcf_glob"])
    groups_dir = Path(params["groups_dir"])
    output_dir = Path(params["output_dir"])

    merged = []
    active = set()
    missing_count = 0
    for (subtype, label), ids in groups.items():
        found = {i: index[i] for i in ids if i in index}
        missing = [i for i in ids if i not in index]
        missing_count += len(missing)
        if missing:
            logging.debug(json.dumps({"event_type": "vcf_group_samples_missing", "group": f"{subtype}/{label}", "sample_ids": missing}))
        if not found:
            continue
        active.add((subtype, label))

        group_dir = groups_dir / subtype / label
        hash_path = group_dir / HASH_FILENAME
        segments = {segment for sample in found.values() for segment in sample}
        try:
            hashes = sync_group(group_dir, found)
            if (hash_path.exists() and hash_path.read_text() == hashes
                    and all(p.exists() for p in _output_paths(output_dir / subtype, label, segments))):
                continue
            merge_group(label, found, output_dir / subtype)
            # Written last, so a failed merge is retried next pass.
            hash_path.write_text(hashes)
            merged.append(f"{subtype}/{label}")
            logging.info(json.dumps({"event_type": "vcf_group_merged", "group": f"{subtype}/{label}", "sample_count": len(found)}))
        except Exception:
            logging.error(json.dumps({"event_type": "vcf_group_merge_failed", "group": f"{subtype}/{label}", "error": traceback.format_exc()}))

    emptied = [d for d in sorted(groups_dir.glob("*/*")) if d.is_dir() and (d.parent.name, d.name) not in active]
    if active and emptied:
        for group_dir in emptied:
            for path in _output_paths(output_dir / group_dir.parent.name, group_dir.name):
                path.unlink(missing_ok=True)
            shutil.rmtree(group_dir)
        logging.warning(json.dumps({"event_type": "vcf_group_removed", "groups": [str(d.relative_to(groups_dir)) for d in emptied]}))
    logging.info(json.dumps({"event_type": "vcf_groups_complete", "group_count": len(groups),
                             "merged": merged, "samples_without_vcfs": missing_count}))
    return merged


def main():
    parser = argparse.ArgumentParser(description="Merge fluscan consensus VCFs into subtype and epiweek (or column) groups.")
    parser.add_argument("--line-list-dir", required=True, help="Directory of line-list CSVs (FastQID, subtype, collection_date or the --group-by column)")
    parser.add_argument("--group-by", default="epiweek", help="epiweek, or a line-list column whose value names the group")
    parser.add_argument("--vcf-glob", required=True, help="Glob for fluscan consensus VCFs; ** is recursive")
    parser.add_argument("--groups-dir", required=True, help="Group folders of VCF symlinks and sha256.txt")
    parser.add_argument("--output-dir", required=True, help="Merged VCFs, one subfolder per subtype")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    merge_vcf_groups(vars(args))


if __name__ == "__main__":
    main()
