"""
VCF groups: merge fluscan's consensus VCFs by program, subtype and grouping, one pair of
outputs per segment and reference.

Each program folder under the root holds ``line_lists/``, ``groups/`` and ``outputs/``.
The newest line list in ``line_lists/`` puts each sample of a configured subtype in a
``<subtype>/<group_by>/<label>`` group for each of that subtype's groupings (``epiweek``
or a line-list column, optionally narrowed to values matching configured regexes). Each group's staging folder in ``groups/`` holds symlinks to the
group's VCFs and a ``sha256.txt`` of them; a group whose hashes changed, or whose outputs
are missing, is merged again with bcftools into a multi-sample and a pooled VCF in each
``outputs/<subtype>/<group_by>/<SEGMENT>/<ref>`` folder its samples have. A group left
with no VCFs has its staging folder and outputs deleted.
"""

import argparse
import hashlib
import json
import logging
import os
import re
import shutil
import subprocess
import tempfile
import traceback
from glob import glob
from itertools import groupby
from pathlib import Path

import epiweeks
import pandas as pd

SEGMENTS = ("PB2", "PB1", "PA", "HA", "NP", "NA", "M", "NS")
NO_VALUE = ("", "NA", "unassigned")
SUMMED = ("DP", "AD", "RO", "AO")
HASH_FILENAME = "sha256.txt"


def clean_sample_id(name):
    """Return the ID that fluscan-nf's ``clean_sample_id`` gives ``name``; VCF names start with it."""
    name = re.sub(r"_consensus$", "", name, flags=re.IGNORECASE).replace("_", "-")
    return re.sub(r"^\d{2}-\d+(?:-IP\d+)?-+", "", name)


def clean_name(value):
    """Return ``value`` usable as a folder or file name: other than letters, digits, ``.``, ``_`` and ``-`` become ``_``, and leading dots are dropped."""
    return re.sub(r"[^A-Za-z0-9._-]", "_", value).lstrip(".")


def latest_line_list(line_list_dir):
    """Return the last-named ``*.csv`` in ``line_list_dir``, ignoring case, or None. The ISO date stamp in the name makes it the newest."""
    paths = [p for p in Path(line_list_dir).glob("*") if p.name.lower().endswith(".csv")]
    return max(paths, key=lambda p: p.name.lower(), default=None)


def read_line_list(path, subtypes):
    """
    Return the line list at ``path`` with ``FastQID`` cleaned and ``subtype`` spelled as in
    ``subtypes`` (matched ignoring case). Rows with a blank or ``NA`` ID or another subtype
    are dropped, and of repeated IDs the last row is kept; counts are logged.
    """
    df = pd.read_csv(path, dtype=str, keep_default_na=False).apply(lambda c: c.str.strip())
    df["FastQID"] = df["FastQID"].map(clean_sample_id)
    subtype = df["subtype"].str.lower().map({s.lower(): s for s in subtypes})
    no_id = df["FastQID"].isin(["", "NA"])
    excluded = df.loc[subtype.isna() & ~no_id, "subtype"].str.upper().value_counts()
    df = df.assign(subtype=subtype)[subtype.notna() & ~no_id]
    duplicated = df["FastQID"].duplicated(keep="last")
    df = df[~duplicated]
    logging.info(json.dumps({
        "event_type": "line_list_read",
        "line_list": path.name,
        "rows_without_id": int(no_id.sum()),
        "excluded_subtypes": excluded.to_dict(),
        "duplicate_ids": int(duplicated.sum()),
        "sample_count": len(df),
    }))
    return df


def group_samples(df, group_by, match=None, include_other=False):
    """
    Return ``{(subtype, label): sorted sample IDs}`` for ``group_by``: ``epiweek`` (the CDC
    epiweek of ``collection_date``, labelled ``<year>-epiweek<NN>``) or a column whose
    cleaned value is the label. With ``match`` (``{label: regex}``), a column row joins each
    label whose regex it contains, ignoring case, and with ``include_other`` a row matching
    none goes to ``other``; unmatched values are logged. Rows with no group are dropped.
    Returns None when the line list has no such column.
    """
    column = "collection_date" if group_by == "epiweek" else group_by
    if column not in df:
        return None
    if match:
        rows = df[~df[column].isin(NO_VALUE)]
        hits = {label: rows[column].map(re.compile(pattern, re.IGNORECASE).search).notna()
                for label, pattern in match.items()}
        matched = pd.DataFrame(hits, index=rows.index).any(axis=1)
        if include_other:
            hits["other"] = ~matched
        unmatched = rows.loc[~matched, column].value_counts()
        if len(unmatched):
            logging.info(json.dumps({"event_type": "group_values_unmatched", "group_by": group_by,
                                     "subtypes": sorted(rows["subtype"].unique()), "values": unmatched.to_dict()}))
        return {(subtype, label): sorted(group["FastQID"])
                for label, hit in hits.items() for subtype, group in rows[hit].groupby("subtype")}
    if group_by == "epiweek":
        dates = pd.to_datetime(df[column], format="%Y-%m-%d", errors="coerce")
        weeks = dates.dt.date.map(epiweeks.Week.fromdate, na_action="ignore")
        labels = weeks.map(lambda week: f"{week.year}-epiweek{week.week:02d}", na_action="ignore")
    else:
        labels = df[column].map(clean_name).where(~df[column].isin(NO_VALUE))
        labels = labels.where(labels != "")
    df = df.assign(label=labels).dropna(subset=["label"])
    return {(subtype, label): sorted(group["FastQID"])
            for (subtype, label), group in df.groupby(["subtype", "label"])}


def index_vcfs(vcf_globs):
    """
    Return ``{sample: {(segment, ref): path}}`` for the ``<sample>__<ref>__<subtype>__<SEGMENT>_*.vcf``
    files matching any of ``vcf_globs``. Of several files for one sample, segment and
    reference, the newest by mtime is kept; the others are counted in one warning and
    listed one per line at debug level.

    Superseded runs, in an ``archive`` folder directly under a glob's fixed part, are left out.

    :raises ValueError: for a name with no canonical segment.
    """
    archives = tuple(os.path.join(pattern.split("*")[0], "archive", "") for pattern in vcf_globs)
    index = {}
    passed_over = 0
    for match in sorted({match for pattern in vcf_globs for match in glob(pattern, recursive=True)}):
        if match.startswith(archives):
            continue
        path = Path(os.path.abspath(match))
        fields = path.name.split("__")
        segment = fields[-1].split("_")[0]
        if len(fields) < 4 or segment not in SEGMENTS:
            raise ValueError(f"No reference or segment in VCF name: {path}")
        leaves = index.setdefault(fields[0], {})
        key = (segment, fields[1])
        if key in leaves:
            older, path = sorted((leaves[key], path), key=lambda p: p.stat().st_mtime)
            passed_over += 1
            logging.debug(json.dumps({"event_type": "vcf_duplicate_passed_over", "path": str(older), "kept": str(path)}))
        leaves[key] = path
    if passed_over:
        logging.warning(json.dumps({"event_type": "vcf_duplicates_passed_over", "vcf_count": passed_over}))
    return index


def sync_group(group_dir, sample_vcfs):
    """
    Point the symlinks in ``group_dir`` at ``sample_vcfs`` and return the ``sha256.txt``
    text the folder should hold, in ``sha256sum`` format.
    """
    wanted = {path.name: path for leaves in sample_vcfs.values() for path in leaves.values()}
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


def _leaf_outputs(leaf_dir, label):
    """Return ``label``'s two VCFs in ``leaf_dir`` and their indexes."""
    vcfs = [leaf_dir / f"{label}.vcf.gz", leaf_dir / f"{label}.pooled.vcf.gz"]
    return vcfs + [Path(f"{vcf}.csi") for vcf in vcfs]


def _remove_label(base, label, keep=()):
    """Delete ``label``'s outputs from every ``<SEGMENT>/<ref>`` folder under ``base`` except ``keep``, and the folders left empty."""
    for leaf_dir in sorted(base.glob("*/*")):
        if leaf_dir in keep or not leaf_dir.is_dir():
            continue
        # Exact names, so removing D1 leaves D1.1 alone.
        for path in _leaf_outputs(leaf_dir, label):
            path.unlink(missing_ok=True)
        for folder in (leaf_dir, leaf_dir.parent):
            if not any(folder.iterdir()):
                folder.rmdir()


def merge_group(label, sample_vcfs, base):
    """
    Write ``<SEGMENT>/<ref>/<label>.vcf.gz`` and ``<label>.pooled.vcf.gz`` (each with a
    ``.csi`` index) under ``base`` for every segment and reference in
    ``{sample: {(segment, ref): path}}``, then delete the label's outputs from any other
    ``<SEGMENT>/<ref>`` folder.
    """
    leaves = {}
    for sample in sorted(sample_vcfs):
        for key, path in sample_vcfs[sample].items():
            leaves.setdefault(key, []).append(path)

    base.mkdir(parents=True, exist_ok=True)
    outputs = {}
    # Hidden, so globs over the output folder skip the partial files.
    with tempfile.TemporaryDirectory(dir=base, prefix=".merge-") as tmp:
        for i, ((segment, ref), vcfs) in enumerate(sorted(leaves.items())):
            merged = Path(tmp) / f"{i}.vcf.gz"
            if len(vcfs) > 1:
                # One contig per leaf, so the inputs need no index; -m none keeps different ALTs at one position on separate rows.
                _bcftools("merge", "--no-index", "-m", "none", "-Oz", "-o", merged, *vcfs)
            else:
                _bcftools("view", "-Oz", "-o", merged, vcfs[0])
            pooled = pool_lines(_bcftools("view", merged).splitlines(), label)
            (Path(tmp) / f"{i}.pooled.vcf").write_text("\n".join(pooled) + "\n")
            _bcftools("view", "-Oz", "-o", Path(tmp) / f"{i}.pooled.vcf.gz", Path(tmp) / f"{i}.pooled.vcf")
            outputs[base / segment / ref / f"{label}.vcf.gz"] = merged
            outputs[base / segment / ref / f"{label}.pooled.vcf.gz"] = Path(tmp) / f"{i}.pooled.vcf.gz"

        # Index everything first, so a bcftools failure leaves the old outputs whole.
        for path in outputs.values():
            _bcftools("index", "-f", path)
        for final, path in outputs.items():
            final.parent.mkdir(parents=True, exist_ok=True)
            os.replace(f"{path}.csi", f"{final}.csi")
            os.replace(path, final)

    _remove_label(base, label, keep={base / segment / ref for segment, ref in leaves})


def pool_cell(row, samples, carriers_here):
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
        elif sample not in carriers_here:
            # A sample carrying a deletion over this position still counts as reference here.
            obs = {"DP": [1], "AD": [1] + [0] * n_alt, "RO": [1], "AO": [0] * n_alt}
        else:
            continue
        for k, v in obs.items():
            total[k] = [a + b for a, b in zip(total.get(k, [0] * len(v)), v)]
    out = {**first, "GT": "1", **{k: ",".join(map(str, v)) for k, v in total.items()}}
    return ":".join(out[k] for k in fmt)


def pool_lines(lines, name):
    """Yield VCF lines with the sample columns replaced by one pooled column called ``name``."""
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
            yield "\t".join(r[:9] + [pool_cell(r, samples, carriers_here)])


def _update_group(label, sample_vcfs, staging, base):
    """Relink ``staging`` and merge the group again if its hashes changed or an output is missing; return whether it merged."""
    hashes = sync_group(staging, sample_vcfs)
    hash_path = staging / HASH_FILENAME
    leaves = {key for vcfs in sample_vcfs.values() for key in vcfs}
    if (hash_path.exists() and hash_path.read_text() == hashes
            and all(p.exists() for segment, ref in leaves for p in _leaf_outputs(base / segment / ref, label))):
        return False
    merge_group(label, sample_vcfs, base)
    # Written last, so a failed merge is retried next pass.
    hash_path.write_text(hashes)
    return True


def merge_vcf_groups(root, programs, vcf_globs):
    """
    Bring every group's staging folder and merged VCFs up to date under
    ``<root>/<program>/``, for each program's subtypes and their groupings in
    ``{program: {subtype: [group_by, ...]}}`` or ``{program: {subtype: {group_by: options}}}``,
    where options are ``group_samples``'s ``match`` and ``include_other``, and delete the staging folder and outputs of
    any group left with no VCFs. One group's failure is logged and does not stop the
    others. Nothing is done when ``root`` is missing, and nothing is deleted for a program
    with no line list or no group with VCFs, nor for a grouping whose column is missing.

    :return: ``<program>/<subtype>/<group_by>/<label>`` for each group merged this pass.
    """
    root = Path(root)
    if not root.is_dir():
        # An unmounted disk; creating the tree would hide that.
        logging.error(json.dumps({"event_type": "vcf_group_root_not_found", "root": str(root)}))
        return []
    index = index_vcfs(vcf_globs)
    merged = []
    for program, subtypes in programs.items():
        subtypes = {subtype: names if isinstance(names, dict) else dict.fromkeys(names, {})
                    for subtype, names in subtypes.items()}
        line_list_dir, groups_dir, output_dir = (root / program / name for name in ("line_lists", "groups", "outputs"))
        line_list_dir.mkdir(parents=True, exist_ok=True)
        line_list = latest_line_list(line_list_dir)
        if line_list is None:
            logging.warning(json.dumps({"event_type": "line_list_not_found", "program": program, "line_list_dir": str(line_list_dir)}))
            continue
        df = read_line_list(line_list, subtypes)
        active, processed, group_counts, without_vcfs = set(), [], {}, set()
        for name in dict.fromkeys(name for names in subtypes.values() for name in names):
            listed = [subtype for subtype, names in subtypes.items() if name in names]
            # Options can differ per subtype, so each subtype is grouped on its own rows.
            per_subtype = {subtype: group_samples(df[df["subtype"] == subtype], name, **subtypes[subtype][name])
                           for subtype in listed}
            if None in per_subtype.values():
                logging.warning(json.dumps({"event_type": "group_by_column_missing", "program": program, "group_by": name,
                                            "subtypes": listed, "line_list": line_list.name}))
                continue
            grouping = clean_name(name)
            for subtype in listed:
                processed.append(Path(subtype, grouping))
                group_counts[f"{subtype}/{grouping}"] = 0
            for (subtype, label), ids in (item for groups in per_subtype.values() for item in groups.items()):
                found = {i: index[i] for i in ids if i in index}
                without_vcfs.update(i for i in ids if i not in index)
                if not found:
                    continue
                group = Path(subtype, grouping, label)
                active.add(group)
                group_counts[f"{subtype}/{grouping}"] += 1
                try:
                    if _update_group(label, found, groups_dir / group, output_dir / group.parent):
                        merged.append(f"{program}/{group}")
                        logging.info(json.dumps({"event_type": "vcf_group_merged", "group": f"{program}/{group}", "sample_count": len(found)}))
                except Exception:
                    logging.error(json.dumps({"event_type": "vcf_group_merge_failed", "group": f"{program}/{group}", "error": traceback.format_exc()}))

        if not active:
            # A missing VCF path or an empty line list, not emptied groups.
            logging.warning(json.dumps({"event_type": "vcf_groups_empty", "program": program, "line_list": line_list.name}))
        else:
            # Only configured subtype and grouping pairs, so one taken out of config keeps its outputs.
            removed = [d.relative_to(groups_dir) for pair in processed for d in sorted((groups_dir / pair).glob("*"))
                       if d.is_dir() and d.relative_to(groups_dir) not in active]
            for group in removed:
                _remove_label(output_dir / group.parent, group.name)
                shutil.rmtree(groups_dir / group)
            if removed:
                logging.warning(json.dumps({"event_type": "vcf_group_removed", "groups": [f"{program}/{g}" for g in removed]}))
        logging.info(json.dumps({"event_type": "vcf_groups_complete", "program": program, "line_list": line_list.name,
                                 "group_counts": group_counts, "samples_without_vcfs": len(without_vcfs)}))
    return merged


def main():
    from auto_fluscan import config, post_analysis

    parser = argparse.ArgumentParser(description="Run the VCF group merge once, as an auto-fluscan scan would.")
    parser.add_argument("-c", "--config", required=True, help="auto-fluscan config JSON with submodule_params.vcf_group_merge")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    post_analysis.merge_vcf_groups(config.load_config(args.config))


if __name__ == "__main__":
    main()
