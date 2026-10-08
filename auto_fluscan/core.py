"""
Discovery and orchestration for auto-fluscan.

``find_runs`` scans nf-flu summary folders (one per sequencing run, written by
auto-nfflu through nfflu-results-collector) for runs that are ready to process,
and ``analyze_run`` runs the three phases (sample sheet -> fluscan-nf -> collect)
for one run. Mirrors auto-nfflu's ``find_fastq_dirs`` / ``analyze_run`` split.
"""

import datetime
import glob
import json
import logging
import os
import re
import traceback

from auto_fluscan import analysis
from auto_fluscan import post_analysis
from auto_fluscan import pre_analysis

COMPLETION_MARKER_FILENAME = "fluscan_analysis_complete.json"


def parse_minor_version(version: str) -> str:
    """
    Reduce a version string to ``major.minor`` for output-dir naming
    (e.g. ``v1.1.0`` -> ``1.1``), matching fluscan's own ``fluscan-<minor>``.
    """
    return '.'.join(str(version).lstrip('vV').split('.')[:2])


def output_dir_for(config, run_id: str) -> str:
    minor = parse_minor_version(config['fluscan_pipeline']['pipeline_version'])
    run_dir = os.path.abspath(os.path.join(config['analysis_output_dir'], run_id))
    return os.path.join(run_dir, f'fluscan-{minor}-output')


def _attach_paths(config, run):
    """Populate the derived paths a run needs for its sample sheet, analysis, and gating."""
    run_id = run['run_id']
    run_dir = os.path.abspath(os.path.join(config['analysis_output_dir'], run_id))
    timestamp = datetime.datetime.now().strftime('%Y%m%d%H%M%S')

    run['run_dir'] = run_dir
    # fluscan names the run after the sample sheet, so this keeps run_name == run_id.
    run['samplesheet_path'] = os.path.join(run_dir, 'samplesheets', f'{run_id}.csv')
    run['output_dir'] = output_dir_for(config, run_id)
    run['work_dir'] = os.path.abspath(
        os.path.join(config['analysis_work_dir'], f'work-{run_id}_fluscan_{timestamp}')
    )
    run['nextflow_log_path'] = os.path.join(run_dir, f'{run_id}_fluscan-nf.nextflow.log')
    return run


def _completion_marker_path(config, run_id):
    return os.path.join(output_dir_for(config, run_id), COMPLETION_MARKER_FILENAME)


def _is_quiescent(paths, min_seconds_since_modified):
    """True if the most recently modified path is older than the threshold."""
    if min_seconds_since_modified <= 0:
        return True
    # lstat: a symlink's own mtime is when the collector wrote it.
    newest_mtime = max(os.lstat(p).st_mtime for p in paths)
    return datetime.datetime.now().timestamp() - newest_mtime >= min_seconds_since_modified


def find_runs(config):
    """
    Yield a run dict for each ``<nfflu_summary_dir>/<run_id>/<run_id>_run_summary.csv``
    that passes the filters, is not already complete, and has stopped changing.
    """
    nfflu_summary_dir = config['nfflu_summary_dir']
    run_id_regex = config.get('run_id_regex')

    try:
        entries = sorted(os.scandir(nfflu_summary_dir), key=lambda e: e.name,
                         reverse=bool(config.get('analyze_runs_in_reverse_order')))
    except FileNotFoundError:
        logging.error(json.dumps({"event_type": "nfflu_summary_dir_not_found", "nfflu_summary_dir": nfflu_summary_dir}))
        return

    for entry in entries:
        run_id = entry.name
        run_summary_path = os.path.join(entry.path, f'{run_id}_run_summary.csv')
        if not entry.is_dir() or not os.path.isfile(run_summary_path):
            continue
        if run_id_regex and not re.match(run_id_regex, run_id):
            continue
        if run_id in config['excluded_runs']:
            logging.debug(json.dumps({"event_type": "run_skipped", "run_id": run_id, "reason": "excluded"}))
            continue
        if os.path.exists(_completion_marker_path(config, run_id)):
            logging.debug(json.dumps({"event_type": "run_skipped", "run_id": run_id, "reason": "already_complete"}))
            continue

        # The collector writes the run summary before the FASTA symlinks, so wait for both.
        watched = [run_summary_path] + glob.glob(os.path.join(entry.path, '*.consensus.fasta'))
        if not _is_quiescent(watched, config['min_seconds_since_modified']):
            logging.debug(json.dumps({"event_type": "run_skipped", "run_id": run_id, "reason": "not_quiescent"}))
            continue

        logging.info(json.dumps({"event_type": "run_found", "run_id": run_id}))
        yield _attach_paths(config, {
            "run_id": run_id,
            "summary_dir": os.path.abspath(entry.path),
            "run_summary_path": os.path.abspath(run_summary_path),
        })


def _write_completion_marker(config, run, isolates):
    os.makedirs(run['output_dir'], exist_ok=True)
    marker_path = _completion_marker_path(config, run['run_id'])
    with open(marker_path, 'w') as outfile:
        json.dump({
            "run_id": run['run_id'],
            "timestamp": datetime.datetime.now().isoformat(),
            "isolate_count": len(isolates),
            "analysed_count": sum(1 for i in isolates if i['status'] == 'queued'),
            "samplesheet_path": run['samplesheet_path'],
            "output_dir": run['output_dir'],
        }, outfile, indent=2)
        outfile.write('\n')
    logging.debug(json.dumps({"event_type": "completion_marker_written", "marker_path": marker_path}))


def analyze_run(config, run, dry_run=False):
    """
    Write the run's sample sheet, run fluscan-nf on it, then collect results.
    A run with no isolate to analyse skips fluscan but is still marked complete,
    so it is not rescanned every cycle.
    """
    run_id = run['run_id']
    logging.info(json.dumps({"event_type": "run_analysis_started", "run_id": run_id, "dry_run": dry_run}))

    isolates = pre_analysis.write_samplesheet(config, run, dry_run=dry_run)

    if any(i['status'] == 'queued' for i in isolates):
        if not analysis.run_pipeline(config, run, dry_run=dry_run):
            logging.error(json.dumps({"event_type": "run_failed", "run_id": run_id, "reason": "analysis_failed"}))
            return

    try:
        post_analysis.collect_results(config, run, isolates, dry_run=dry_run)
    except Exception:
        logging.error(json.dumps({"event_type": "post_analysis_failed", "run_id": run_id, "error": traceback.format_exc()}))

    if not dry_run:
        _write_completion_marker(config, run, isolates)

    logging.info(json.dumps({"event_type": "run_analysis_complete", "run_id": run_id, "dry_run": dry_run}))
