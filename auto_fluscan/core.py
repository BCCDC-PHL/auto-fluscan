"""
Discovery and orchestration for auto-fluscan.

``find_runs`` scans nf-flu summary folders (one per sequencing run, written by
auto-nfflu through nfflu-results-collector) for runs that are ready to process,
and ``analyze_run`` writes the sample sheet, runs ``config['pipelines']`` in
order, then collects fluscan-nf's results for one run. Mirrors auto-nfflu's
``find_fastq_dirs`` / ``analyze_run`` split.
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

COMPLETION_MARKER_FILENAME = "analysis_complete.json"


def fluscan_pipeline(config):
    return next(p for p in config['pipelines'] if analysis.short_name(p) == 'fluscan-nf')


def _marker_path(output_dir):
    return os.path.join(output_dir, COMPLETION_MARKER_FILENAME)


def _attach_paths(config, run):
    """Populate the derived paths a run needs for its sample sheet, analysis, and gating."""
    run_id = run['run_id']
    run_dir = os.path.abspath(os.path.join(config['analysis_output_dir'], run_id))
    timestamp = datetime.datetime.now().strftime('%Y%m%d%H%M%S')

    run['run_dir'] = run_dir
    # fluscan names the run after the sample sheet, so this keeps run_name == run_id.
    run['samplesheet_path'] = os.path.join(run_dir, 'samplesheets', f'{run_id}.csv')
    # fluscan-nf's output dir, which post_analysis collects from.
    run['output_dir'] = analysis.pipeline_output_dir(config, run_id, fluscan_pipeline(config))
    # Each pipeline works in <work_dir>/<short_name>.
    run['work_dir'] = os.path.abspath(
        os.path.join(config['analysis_work_dir'], f'work-{run_id}_fluscan_{timestamp}')
    )
    return run


def _newest_mtime(paths):
    # lstat: a symlink's own mtime is when the collector wrote it.
    return max(os.lstat(p).st_mtime for p in paths)


def _is_quiescent(paths, min_seconds_since_modified):
    """True if the most recently modified path is older than the threshold."""
    if min_seconds_since_modified <= 0:
        return True
    return datetime.datetime.now().timestamp() - _newest_mtime(paths) >= min_seconds_since_modified


def find_runs(config):
    """
    Yield a run dict for each ``<nfflu_summary_dir>/<run_id>/<run_id>_run_summary.csv``
    that passes the filters, has a pipeline with no output dir yet, and has stopped
    changing. A failed or interrupted pipeline keeps its output dir without a
    completion marker, so the run waits for someone to delete it instead of
    re-running every scan.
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

        # The collector writes the run summary before the FASTA symlinks, so watch both.
        watched = [run_summary_path] + glob.glob(os.path.join(entry.path, '*.consensus.fasta'))

        output_dirs = [analysis.pipeline_output_dir(config, run_id, p) for p in config['pipelines']]
        incomplete = [d for d in output_dirs if os.path.exists(d) and not os.path.exists(_marker_path(d))]
        if incomplete:
            logging.warning(json.dumps({"event_type": "run_skipped", "run_id": run_id, "reason": "previous_analysis_incomplete", "output_dir": incomplete[0]}))
            continue
        if all(os.path.exists(d) for d in output_dirs):
            marker_path = _marker_path(output_dirs[-1])
            if _newest_mtime(watched) > os.path.getmtime(marker_path):
                logging.warning(json.dumps({"event_type": "upstream_changed_since_analysis", "run_id": run_id, "marker_path": marker_path}))
            else:
                logging.debug(json.dumps({"event_type": "run_skipped", "run_id": run_id, "reason": "already_complete"}))
            continue

        if not _is_quiescent(watched, config['min_seconds_since_modified']):
            logging.debug(json.dumps({"event_type": "run_skipped", "run_id": run_id, "reason": "not_quiescent"}))
            continue

        logging.info(json.dumps({"event_type": "run_found", "run_id": run_id}))
        yield _attach_paths(config, {
            "run_id": run_id,
            "summary_dir": os.path.abspath(entry.path),
            "run_summary_path": os.path.abspath(run_summary_path),
        })


def _write_completion_marker(run, output_dir, isolates):
    os.makedirs(output_dir, exist_ok=True)
    marker_path = _marker_path(output_dir)
    with open(marker_path, 'w') as outfile:
        json.dump({
            "run_id": run['run_id'],
            "timestamp": datetime.datetime.now().isoformat(),
            "isolate_count": len(isolates),
            "analysed_count": sum(1 for i in isolates if i['status'] == 'queued'),
            "samplesheet_path": run['samplesheet_path'],
            "output_dir": output_dir,
            "work_dir": run['work_dir'],
            "isolates": isolates,
        }, outfile, indent=2)
        outfile.write('\n')
    logging.debug(json.dumps({"event_type": "completion_marker_written", "marker_path": marker_path}))


def collect_missing_results(config):
    """
    Write any missing summary output for every run the configured fluscan-nf
    version completed, so a collection that failed or was interrupted is filled in later.
    """
    marker_glob = _marker_path(analysis.pipeline_output_dir(config, '*', fluscan_pipeline(config)))
    for marker_path in sorted(glob.glob(marker_glob)):
        run_id = os.path.basename(os.path.dirname(os.path.dirname(marker_path)))
        if run_id in config['excluded_runs']:
            continue
        # One run's failure must not cost the others, nor end the scan loop.
        try:
            with open(marker_path, 'r') as f:
                marker = json.load(f)
            run = _attach_paths(config, {"run_id": run_id})
            run['work_dir'] = marker['work_dir']
            post_analysis.collect_results(config, run, marker['isolates'], only_missing=True)
        except Exception:
            logging.error(json.dumps({"event_type": "results_collection_failed", "run_id": run_id, "error": traceback.format_exc()}))


def analyze_run(config, run, dry_run=False):
    """
    Write the run's sample sheet, run each pipeline not yet complete in order,
    marking each complete, then collect results. A run with nothing to analyse
    skips the pipelines but still marks each complete. ``collect_missing_results``
    fills in collection later. Returns False at the first failed pipeline.
    """
    run_id = run['run_id']
    logging.info(json.dumps({"event_type": "run_analysis_started", "run_id": run_id, "dry_run": dry_run}))

    isolates = pre_analysis.write_samplesheet(config, run, dry_run=dry_run)

    queued = any(i['status'] == 'queued' for i in isolates)
    for pipeline in config['pipelines']:
        output_dir = analysis.pipeline_output_dir(config, run_id, pipeline)
        if os.path.exists(_marker_path(output_dir)):
            continue
        if queued and not analysis.run_pipeline(config, pipeline, run, dry_run=dry_run):
            logging.error(json.dumps({"event_type": "run_failed", "run_id": run_id, "pipeline_name": pipeline['pipeline_name'], "reason": "analysis_failed"}))
            return False
        if not dry_run:
            _write_completion_marker(run, output_dir, isolates)

    try:
        post_analysis.collect_results(config, run, isolates, dry_run=dry_run)
    except Exception:
        logging.error(json.dumps({"event_type": "post_analysis_failed", "run_id": run_id, "error": traceback.format_exc()}))

    logging.info(json.dumps({"event_type": "run_analysis_complete", "run_id": run_id, "dry_run": dry_run}))
    return True
