"""
Post-processing phase: collect fluscan-nf outputs into the summary directory, merge
VCF groups, run the required VCF-to-GVF workflow, and collect files.

Missing files are logged, not fatal, so a partial fluscan run still yields a
status row for every consensus FASTA in the run folder.
"""

import csv
import glob
import hashlib
import json
import logging
import os
import shutil
import subprocess
import sys
import traceback

from auto_fluscan import parsers
from auto_fluscan.config import summary_dest
from auto_fluscan.submodules import collect_files as collect_files_module

# fluscan's Nextclade VCFs at any depth in a run's summary folder, under each workflow's summary_output_dir.
SUMMARY_VCF_GLOB = os.path.join("*", "**", "*_nc_final.vcf")
# Status CSV column order for the per-segment Nextclade QC columns.
SEGMENTS = ("PB2", "PB1", "PA", "HA", "NP", "NA", "M", "NS")


def status_csv_path(config, run_id):
    return os.path.abspath(os.path.join(config['summary_output_dir'], run_id, f'{run_id}_fluscan_status.csv'))


def collect_results(config, run, isolates, dry_run=False, only_missing=False):
    """
    Copy a finished run's outputs matching ``summary_globs`` into ``summary_output_dir/<run_id>/``,
    at their relative path or the entry's ``dest``, and write ``<run_id>_fluscan_status.csv``, one row per consensus FASTA.
    With ``only_missing``, outputs already in the summary dir are left alone.
    Deletes the Nextflow work dir, when ``delete_work_dir`` is set, once the
    status CSV exists.
    """
    run_id = run['run_id']
    output_dir = run['output_dir']

    if dry_run:
        logging.info(json.dumps({"event_type": "post_analysis_planned", "run_id": run_id, "output_dir": output_dir}))
        return

    summary_dir = os.path.abspath(os.path.join(config['summary_output_dir'], run_id))
    os.makedirs(summary_dir, exist_ok=True)
    status_csv = status_csv_path(config, run_id)

    sources = {}  # summary path: source path, both relative
    if any(i['status'] == 'queued' for i in isolates):
        for entry in config['summary_globs']:
            pattern, dest = (entry, "{path}") if isinstance(entry, str) else (entry['glob'], entry['dest'])
            matches = sorted(glob.glob(os.path.join(output_dir, pattern)))
            if not matches:
                logging.warning(json.dumps({"event_type": "collect_glob_no_match", "run_id": run_id, "pattern": pattern}))
            for path in matches:
                rel_path = os.path.relpath(path, output_dir)
                dest_rel = summary_dest(dest, rel_path)
                if sources.setdefault(dest_rel, rel_path) != rel_path:
                    logging.error(json.dumps({"event_type": "collect_dest_collision", "run_id": run_id, "dest_path": dest_rel,
                                              "kept": sources[dest_rel], "skipped": rel_path}))

    # Each output stands alone, so one failure must not cost the others.
    for dest_rel, rel_path in sorted(sources.items()):
        dest_path = os.path.join(summary_dir, dest_rel)
        if only_missing and os.path.exists(dest_path):
            continue
        try:
            os.makedirs(os.path.dirname(dest_path), exist_ok=True)
            shutil.copy2(os.path.join(output_dir, rel_path), dest_path)
        except OSError as e:
            logging.error(json.dumps({"event_type": "collect_file_failed", "run_id": run_id, "source_path": rel_path, "error": str(e)}))

    if not (only_missing and os.path.exists(status_csv)):
        try:
            _write_status_csv(run, isolates, status_csv)
        except Exception as e:
            logging.error(json.dumps({"event_type": "write_status_csv_failed", "run_id": run_id, "error": str(e)}))

    if config.get('delete_work_dir') and os.path.exists(status_csv) and os.path.isdir(run['work_dir']):
        shutil.rmtree(run['work_dir'], ignore_errors=True)
        logging.debug(json.dumps({"event_type": "work_dir_deleted", "work_dir": run['work_dir']}))


def merge_vcf_groups(config, dry_run=False):
    """
    Run the VCF group merge when ``submodule_params.vcf_group_merge`` is set, over every
    workflow's summary VCFs.
    """
    params = config.get('submodule_params', {}).get('vcf_group_merge')
    if not params:
        return False
    vcf_globs = sorted({os.path.join(workflow['summary_output_dir'], SUMMARY_VCF_GLOB) for workflow in config['workflows']})
    if dry_run:
        logging.info(json.dumps({"event_type": "vcf_group_merge_planned", **params, "vcf_globs": vcf_globs}))
        return True
    if not os.path.isdir(params['root']):
        logging.error(json.dumps({"event_type": "vcf_group_root_not_found", "root": params['root']}))
        return False
    # Imported here so pandas and epiweeks are needed only when the submodule is enabled.
    from auto_fluscan.submodules import vcf_group_merge
    vcf_group_merge.merge_vcf_groups(**params, vcf_globs=vcf_globs)
    return True


def _vcf_to_gvf_fingerprint(samplesheet_path, pipeline_dir, workflow_version, nextflow_version, profile):
    """Hash the samplesheet, its pooled VCF inputs, and the workflow execution settings."""
    digest = hashlib.sha256()
    with open(samplesheet_path, 'rb') as samplesheet:
        digest.update(samplesheet.read())
    with open(samplesheet_path, newline='') as samplesheet:
        for row in csv.DictReader(samplesheet):
            vcf_path = os.path.abspath(row['vcf'])
            stat = os.stat(vcf_path)
            digest.update(f"{vcf_path}\0{stat.st_size}\0{stat.st_mtime_ns}\n".encode())
    digest.update(f"{pipeline_dir}\0{workflow_version}\0{nextflow_version}\0{profile}".encode())
    return digest.hexdigest()


def run_vcf_to_gvf(config, dry_run=False):
    """Build samplesheets from pooled VCFs and run vcftogvf once for each configured group."""
    params = config.get('submodule_params', {}).get('vcf_to_gvf')
    if not params:
        raise ValueError("submodule_params.vcf_to_gvf is required")

    root = config['submodule_params']['vcf_group_merge']['root']
    pipeline_dir = os.path.abspath(params['pipeline_dir'])
    script = os.path.join(pipeline_dir, 'bin', 'merge_vcfs_to_samplesheet.py')
    samplesheet_dir = os.path.abspath(params['samplesheet_dir'])
    virus = params['virus']
    profile = params.get('profile', 'conda')
    workflow_version = params.get('workflow_version', 'local')
    nextflow_version = params.get('nextflow_version') or next(
        pipeline['nextflow_version'] for pipeline in config['pipelines']
        if pipeline['name'].split('/')[1] == 'fluscan-nf'
    )
    singularity_cache_dir = os.path.join(config['singularity_cache_base_dir'], 'BCCDC-PHL', 'vcftogvf')

    for program, grouping_factors in params['programs'].items():
        for grouping_factor in grouping_factors:
            name = f"{virus}_{program}_{grouping_factor}"
            samplesheet = os.path.join(samplesheet_dir, virus, f"{program}_{grouping_factor}_samplesheet.csv")
            output_dir = os.path.abspath(os.path.join(params['output_dir'], virus, program, grouping_factor))
            work_dir = os.path.abspath(os.path.join(params['work_dir'], virus, program, grouping_factor))
            samplesheet_command = [
                sys.executable,
                script,
                program,
                samplesheet,
                '--root', root,
                '--grouping-factor', grouping_factor,
            ]
            samplesheet_command += ['--virus', virus]
            workflow_command = [
                str(config['nextflow_path']),
                '-log', os.path.join(work_dir, f"{name}_{workflow_version}.nextflow.log"),
                'run', pipeline_dir,
                '-profile', profile,
                '-work-dir', work_dir,
                '-resume',
                '--input', samplesheet,
                '--outdir', output_dir,
            ]

            if dry_run:
                logging.info(json.dumps({
                    "event_type": "vcf_to_gvf_planned",
                    "program": program,
                    "grouping_factor": grouping_factor,
                    "samplesheet_command": samplesheet_command,
                    "workflow_command": workflow_command,
                }))
                continue

            try:
                result = subprocess.run(samplesheet_command, capture_output=True, text=True, check=True)
                if not os.path.isfile(samplesheet):
                    raise FileNotFoundError(f"Samplesheet was not created: {samplesheet}")
                logging.info(json.dumps({
                    "event_type": "vcf_to_gvf_samplesheet_created",
                    "program": program,
                    "grouping_factor": grouping_factor,
                    "samplesheet": samplesheet,
                    "message": result.stdout.strip(),
                }))
            except subprocess.CalledProcessError as e:
                logging.error(json.dumps({
                    "event_type": "vcf_to_gvf_samplesheet_failed",
                    "program": program,
                    "grouping_factor": grouping_factor,
                    "samplesheet": samplesheet,
                    "returncode": e.returncode,
                    "stderr_tail": (e.stderr or '')[-4000:] if isinstance(e.stderr, str)
                    else (e.stderr or b'').decode('utf-8', errors='replace')[-4000:],
                }))
                continue
            except Exception:
                logging.error(json.dumps({
                    "event_type": "vcf_to_gvf_samplesheet_failed",
                    "program": program,
                    "grouping_factor": grouping_factor,
                    "samplesheet": samplesheet,
                    "error": traceback.format_exc(),
                }))
                continue

            try:
                fingerprint = _vcf_to_gvf_fingerprint(
                    samplesheet, pipeline_dir, workflow_version, nextflow_version, profile)
                marker_path = os.path.join(output_dir, '.auto_fluscan_complete.json')
                if os.path.isfile(marker_path):
                    with open(marker_path) as marker_file:
                        if json.load(marker_file).get('input_fingerprint') == fingerprint:
                            logging.info(json.dumps({
                                "event_type": "vcf_to_gvf_workflow_skipped",
                                "program": program,
                                "grouping_factor": grouping_factor,
                                "reason": "inputs_unchanged",
                                "output_dir": output_dir,
                            }))
                            continue

                environment = os.environ.copy()
                environment['NXF_VER'] = str(nextflow_version)
                environment['NXF_CONDA_CACHEDIR'] = str(config['conda_cache_dir'])
                environment['NXF_SINGULARITY_CACHEDIR'] = singularity_cache_dir
                os.makedirs(work_dir, exist_ok=True)
                os.makedirs(singularity_cache_dir, exist_ok=True)
                os.makedirs(output_dir, exist_ok=True)
                logging.info(json.dumps({
                    "event_type": "vcf_to_gvf_workflow_started",
                    "program": program,
                    "grouping_factor": grouping_factor,
                    "workflow_command": workflow_command,
                }))
                subprocess.run(workflow_command, capture_output=True, text=True, check=True, env=environment)
                marker_tmp = f"{marker_path}.tmp"
                with open(marker_tmp, 'w') as marker_file:
                    json.dump({
                        "input_fingerprint": fingerprint,
                        "workflow_version": workflow_version,
                        "nextflow_version": nextflow_version,
                    }, marker_file)
                    marker_file.write('\n')
                os.replace(marker_tmp, marker_path)
                logging.info(json.dumps({
                    "event_type": "vcf_to_gvf_workflow_complete",
                    "program": program,
                    "grouping_factor": grouping_factor,
                    "output_dir": output_dir,
                }))
            except subprocess.CalledProcessError as e:
                stderr = e.stderr or ''
                if not isinstance(stderr, str):
                    stderr = stderr.decode('utf-8', errors='replace')
                logging.error(json.dumps({
                    "event_type": "vcf_to_gvf_workflow_failed",
                    "program": program,
                    "grouping_factor": grouping_factor,
                    "returncode": e.returncode,
                    "workflow_command": workflow_command,
                    "stderr_tail": stderr[-4000:],
                }))
            except Exception:
                logging.error(json.dumps({
                    "event_type": "vcf_to_gvf_workflow_failed",
                    "program": program,
                    "grouping_factor": grouping_factor,
                    "workflow_command": workflow_command,
                    "error": traceback.format_exc(),
                }))


def collect_files(config, dry_run=False):
    """Run each collection in ``submodule_params.collect_files``; one failure does not stop the others."""
    for collection in config.get('submodule_params', {}).get('collect_files', []):
        if dry_run:
            logging.info(json.dumps({"event_type": "collect_files_planned", **collection}))
            continue
        try:
            collect_files_module.collect_files(**collection)
        except Exception:
            logging.error(json.dumps({"event_type": "collect_files_failed", "output": collection['output'], "error": traceback.format_exc()}))


def _write_status_csv(run, isolates, status_csv_path):
    run_id = run['run_id']
    output_dir = run['output_dir']

    # fluscan cleans each ID into its own sample_id and records it, with the bundle it chose
    # (blank when not analysed), in sample_ids.csv; db_selection.tsv gives the detected subtype and why a
    # bundle was or was not chosen.
    aggregate_dir = os.path.join(output_dir, 'aggregate')
    sample_ids_path = os.path.join(aggregate_dir, 'sample_ids.csv')
    sample_ids = {}
    if os.path.exists(sample_ids_path):
        sample_ids = {row['input_id']: row for row in parsers.read_csv(sample_ids_path)}
    selection_path = os.path.join(aggregate_dir, 'db_selection.tsv')
    selections = {}
    if os.path.exists(selection_path):
        selections = {row['sample_id']: row for row in parsers.read_csv(selection_path, delimiter='\t')}
    # One row per sample and segment Nextclade saw; a segment absent from the consensus has none.
    nextclade_qc_path = os.path.join(aggregate_dir, 'nextclade_qc_summary.tsv')
    nextclade_qc = {}
    if os.path.exists(nextclade_qc_path):
        for row in parsers.read_csv(nextclade_qc_path, delimiter='\t'):
            nextclade_qc.setdefault(row['sample_id'], {})[row['segment']] = row

    status_rows = []
    for isolate in isolates:
        fluscan_row = sample_ids.get(isolate['FastQID'], {})
        sample_id = fluscan_row.get('sample_id', '')
        db = fluscan_row.get('db', '')
        selection = selections.get(sample_id, {})
        paftools_vcfs = len(glob.glob(os.path.join(output_dir, sample_id, 'paftools', '*_final.vcf'))) if sample_id else 0
        nextclade_vcfs = len(glob.glob(os.path.join(output_dir, sample_id, 'nextclade', '*_final.vcf'))) if sample_id else 0
        status = isolate['status']
        if status == 'queued' and sample_id and not db:
            status = 'unassigned'
        elif status == 'queued':
            status = 'analysed' if paftools_vcfs and nextclade_vcfs else 'no_output'
        status_row = {
            "run_id": run_id,
            "FastQID": isolate['FastQID'],
            "sample_id": sample_id,
            "subtype": selection.get('subtype', ''),
            "db": db,
            "selection_status": selection.get('status', ''),
            "status": status,
            "paftools_vcfs": paftools_vcfs,
            "nextclade_vcfs": nextclade_vcfs,
        }
        segments_qc = nextclade_qc.get(sample_id, {})
        for segment in SEGMENTS:
            if segment in segments_qc:
                qc = segments_qc[segment]
                values = (qc['status'], qc['reasons'], qc['coverage_pct'])
            elif segments_qc:
                values = ('MISSING', 'not_in_consensus', '')
            else:
                values = ('', '', '')
            status_row.update(zip((f"{segment}_status", f"{segment}_reasons", f"{segment}_coverage_pct"), values))
        status_rows.append(status_row)

    parsers.write_csv(status_rows, status_csv_path)
    logging.info(json.dumps({
        "event_type": "post_analysis_complete",
        "run_id": run_id,
        "status_csv_path": status_csv_path,
        "analysed_count": sum(1 for r in status_rows if r['status'] == 'analysed'),
        "no_output_count": sum(1 for r in status_rows if r['status'] == 'no_output'),
        "unassigned_count": sum(1 for r in status_rows if r['status'] == 'unassigned'),
    }))
