"""
Post-processing phase: collect fluscan-nf outputs into the summary directory.

Missing files are logged, not fatal, so a partial fluscan run still yields a
status row for every isolate in the run summary.
"""

import glob
import json
import logging
import os
import shutil

from auto_fluscan import parsers

AGGREGATE_FILES = ('consensus_qc_summary.tsv', 'paftools_qc_summary.tsv', 'sample_ids.csv')


def _copy_if_exists(source_path, dest_dir):
    if not os.path.exists(source_path):
        logging.warning(json.dumps({"event_type": "collect_file_missing", "source_path": source_path}))
        return
    shutil.copy2(source_path, os.path.join(dest_dir, os.path.basename(source_path)))


def collect_results(config, run, isolates, dry_run=False, only_missing=False):
    """
    Copy a finished run's aggregate outputs into ``summary_output_dir/<run_id>/``
    and write ``<run_id>_fluscan_status.csv``, one row per run-summary isolate.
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
    status_csv_path = os.path.join(summary_dir, f'{run_id}_fluscan_status.csv')

    sources = []
    if any(i['status'] == 'queued' for i in isolates):
        sources = [os.path.join(output_dir, 'aggregate', name) for name in AGGREGATE_FILES]
        sources.append(os.path.join(output_dir, f'{run_id}_fluscan-nf_nextflow_report.html'))

    # Each output stands alone, so one failure must not cost the others.
    for source_path in sources:
        if only_missing and os.path.exists(os.path.join(summary_dir, os.path.basename(source_path))):
            continue
        try:
            _copy_if_exists(source_path, summary_dir)
        except OSError as e:
            logging.error(json.dumps({"event_type": "collect_file_failed", "run_id": run_id, "source_path": source_path, "error": str(e)}))

    if not (only_missing and os.path.exists(status_csv_path)):
        try:
            _write_status_csv(run, isolates, status_csv_path)
        except Exception as e:
            logging.error(json.dumps({"event_type": "write_status_csv_failed", "run_id": run_id, "error": str(e)}))

    if config.get('delete_work_dir') and os.path.exists(status_csv_path) and os.path.isdir(run['work_dir']):
        shutil.rmtree(run['work_dir'], ignore_errors=True)
        logging.debug(json.dumps({"event_type": "work_dir_deleted", "work_dir": run['work_dir']}))


def _write_status_csv(run, isolates, status_csv_path):
    run_id = run['run_id']
    output_dir = run['output_dir']

    # fluscan cleans each ID into its own sample_id; sample_ids.csv records the mapping.
    sample_ids_path = os.path.join(output_dir, 'aggregate', 'sample_ids.csv')
    sample_ids = {}
    if os.path.exists(sample_ids_path):
        sample_ids = {row['input_id']: row['sample_id'] for row in parsers.read_csv(sample_ids_path)}

    status_rows = []
    for isolate in isolates:
        sample_id = sample_ids.get(isolate['FastQID'], '')
        paftools_vcfs = len(glob.glob(os.path.join(output_dir, sample_id, 'paftools', '*_final.vcf'))) if sample_id else 0
        nextclade_vcfs = len(glob.glob(os.path.join(output_dir, sample_id, 'nextclade', '*_final.vcf'))) if sample_id else 0
        status = isolate['status']
        if status == 'queued':
            status = 'analysed' if paftools_vcfs and nextclade_vcfs else 'no_output'
        status_rows.append({
            "run_id": run_id,
            "FastQID": isolate['FastQID'],
            "sample_id": sample_id,
            "subtype": isolate['subtype'],
            "db": isolate['db'],
            "status": status,
            "paftools_vcfs": paftools_vcfs,
            "nextclade_vcfs": nextclade_vcfs,
        })

    parsers.write_csv(status_rows, status_csv_path)
    logging.info(json.dumps({
        "event_type": "post_analysis_complete",
        "run_id": run_id,
        "status_csv_path": status_csv_path,
        "analysed_count": sum(1 for r in status_rows if r['status'] == 'analysed'),
        "no_output_count": sum(1 for r in status_rows if r['status'] == 'no_output'),
    }))
