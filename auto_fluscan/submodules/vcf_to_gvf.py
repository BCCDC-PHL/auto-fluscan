"""
VCF to GVF: convert the VCF group merge's pooled VCFs to GVF for VIRUS-MVP with vcftogvf.

Each program and grouping in ``vcf_group_merge.programs`` is one Nextflow launch, not one per
sequencing run. It is named ``<program>_<grouping>`` and covers every pooled VCF the merge has
on disk for it. A launch whose inputs have not changed is skipped, and the GVFs of groups the
merge removed are deleted.
"""

import argparse
import gzip
import hashlib
import json
import logging
import os
import traceback
from pathlib import Path

from auto_fluscan import analysis, core, parsers
from auto_fluscan.submodules.vcf_group_merge import clean_name

POOLED_SUFFIX = ".pooled.vcf.gz"
SAMPLE_PREFIXES = {"outbreak_details": "outbreak_"}
# vcftogvf's per-sample files, as (folder, suffix) under its outdir.
GVF_FILES = ("vcf2gvf", ".gvf")
SAMPLE_FILES = (GVF_FILES, ("annotatematpeptides", ".annotated.vcf"))


def _has_variants(vcf):
    with gzip.open(vcf, "rt") as f:
        return any(not line.startswith("#") for line in f)


def samplesheet_rows(outputs_dir, grouping):
    """
    Return vcftogvf sample sheet rows for the pooled VCFs of ``grouping`` in the merge's
    ``outputs_dir``. A row's ``sample``, which names its GVF, is ``<label>_<subtype>_<segment>``.
    VCFs with no variants are left out and logged, since vcftogvf fails on them.

    :raises ValueError: if two references give one sample name.
    """
    rows = {}
    without_variants = []
    for vcf in sorted(outputs_dir.glob(f"*/{grouping}/*/*/*{POOLED_SUFFIX}")):
        subtype, _, segment, ref, name = vcf.relative_to(outputs_dir).parts
        sample = f"{SAMPLE_PREFIXES.get(grouping, '')}{name.removesuffix(POOLED_SUFFIX)}_{subtype}_{segment}"
        if sample in rows:
            raise ValueError(f"Two references for {sample}: {rows[sample]['vcf']} and {vcf}")
        if not _has_variants(vcf):
            without_variants.append(sample)
            continue
        rows[sample] = {"sample": sample, "vcf": str(vcf.absolute()), "virus": "influenza",
                        "subtype": subtype, "segment": segment, "ref_id": ref}
    if without_variants:
        logging.info(json.dumps({"event_type": "gvf_groups_without_variants", "grouping": grouping, "samples": without_variants}))
    return list(rows.values())


def _remove_stale(output_dir, samples):
    """Delete vcftogvf's per-sample files under ``output_dir`` for any sample not in ``samples``."""
    removed = []
    for folder, suffix in SAMPLE_FILES:
        for path in sorted((output_dir / folder).glob(f"*{suffix}")):
            if path.name.removesuffix(suffix) not in samples:
                path.unlink()
                removed.append(path.name)
    if removed:
        logging.warning(json.dumps({"event_type": "gvf_removed", "output_dir": str(output_dir), "files": removed}))


def _fingerprint(params, rows):
    """Hash the settings, the sample sheet rows, and the size and mtime of every VCF and genome config."""
    digest = hashlib.sha256(json.dumps([params, rows], sort_keys=True).encode())
    genome_configs = sorted(Path(params["virus_mvp_config_dir"], "viruses").rglob("genome_config.json"))
    for path in [*(row["vcf"] for row in rows), *genome_configs]:
        stat = os.stat(path)
        digest.update(f"{path}\0{stat.st_size}\0{stat.st_mtime_ns}\n".encode())
    return digest.hexdigest()


def _convert_grouping(config, program_grouping, rows, dry_run):
    """Bring the GVFs of ``program_grouping`` (``<program>_<grouping>``) in line with ``rows``."""
    params = config["submodule_params"]["vcf_to_gvf"]
    # The runner puts a pipeline's output in <analysis_output_dir>/<run_id>/.
    config = {**config, "analysis_output_dir": params["output_dir"]}
    grouping_dir = os.path.abspath(os.path.join(params["output_dir"], program_grouping))
    output_dir = Path(analysis.pipeline_output_dir(config, program_grouping, params))
    marker = output_dir / core.COMPLETION_MARKER_FILENAME
    samples = {row["sample"] for row in rows}

    if not dry_run:
        _remove_stale(output_dir, samples)
    if not rows:
        if not dry_run:
            marker.unlink(missing_ok=True)
        logging.info(json.dumps({"event_type": "vcf_to_gvf_skipped", "run_id": program_grouping, "reason": "no_groups"}))
        return

    def missing_gvfs():
        folder, suffix = GVF_FILES
        return sorted(sample for sample in samples if not (output_dir / folder / f"{sample}{suffix}").exists())

    fingerprint = _fingerprint(params, rows)
    if marker.exists() and json.loads(marker.read_text())["input_fingerprint"] == fingerprint and not missing_gvfs():
        logging.info(json.dumps({"event_type": "vcf_to_gvf_skipped", "run_id": program_grouping, "reason": "inputs_unchanged"}))
        return

    # Without it Nextflow would run every task on this host.
    cluster_config = os.path.join(config["nextflow_config_path"], f"{analysis.short_name(params)}_nextflow.config")
    if not os.path.isfile(cluster_config):
        raise FileNotFoundError(f"Nextflow config not found: {cluster_config}")

    # run_pipeline's `run` argument. Here run_id is a program and grouping, not a sequencing run.
    launch = {
        "run_id": program_grouping,
        "run_dir": grouping_dir,
        "samplesheet_path": os.path.join(grouping_dir, "samplesheets", f"{program_grouping}.csv"),
        # The same folder every time, so -resume converts only the groups that changed.
        "work_dir": os.path.abspath(os.path.join(config["analysis_work_dir"], f"work-{program_grouping}_vcftogvf")),
    }
    if not dry_run:
        os.makedirs(os.path.dirname(launch["samplesheet_path"]), exist_ok=True)
        parsers.write_csv(rows, launch["samplesheet_path"])
    # The runner logs a failure; with no marker, the next pass tries again.
    if not analysis.run_pipeline(config, params, launch, dry_run=dry_run) or dry_run:
        return
    if missing := missing_gvfs():
        logging.error(json.dumps({"event_type": "gvf_missing", "run_id": program_grouping, "samples": missing}))
        return
    marker.write_text(json.dumps({"input_fingerprint": fingerprint, "gvf_count": len(rows)}, indent=2) + "\n")


def convert_groups(config, dry_run=False):
    """
    Convert every grouping of every program in ``vcf_group_merge.programs``. One grouping's
    failure is logged and does not stop the others. A program with no pooled VCFs at all is
    left alone, since that points to a missing disk or a merge that has not run.
    """
    merge = config["submodule_params"]["vcf_group_merge"]
    for program, subtypes in merge["programs"].items():
        outputs_dir = Path(merge["root"], program, "outputs")
        if not any(outputs_dir.glob(f"*/*/*/*/*{POOLED_SUFFIX}")):
            logging.warning(json.dumps({"event_type": "vcf_to_gvf_inputs_not_found", "program": program, "outputs_dir": str(outputs_dir)}))
            continue
        for grouping in dict.fromkeys(clean_name(name) for names in subtypes.values() for name in names):
            program_grouping = f"{program}_{grouping}"
            try:
                _convert_grouping(config, program_grouping, samplesheet_rows(outputs_dir, grouping), dry_run)
            except Exception:
                logging.error(json.dumps({"event_type": "vcf_to_gvf_failed", "run_id": program_grouping, "error": traceback.format_exc()}))


def main():
    from auto_fluscan.config import load_config

    parser = argparse.ArgumentParser(description="Run the VCF-to-GVF conversion once, as an auto-fluscan scan would.")
    parser.add_argument("-c", "--config", required=True, help="auto-fluscan config JSON")
    parser.add_argument("--dry-run", action="store_true", help="Log the planned Nextflow commands without writing, deleting or running anything")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    convert_groups(load_config(args.config), dry_run=args.dry_run)


if __name__ == "__main__":
    main()
