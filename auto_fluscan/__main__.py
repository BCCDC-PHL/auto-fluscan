#!/usr/bin/env python

import argparse
import datetime
import json
import logging
import os
import sys
import time
import traceback

import auto_fluscan.config
import auto_fluscan.core as core
from auto_fluscan import post_analysis

DEFAULT_SCAN_INTERVAL_SECONDS = 3600.0


def _configure_logging(log_level_name):
    try:
        log_level = getattr(logging, log_level_name.upper())
    except AttributeError:
        log_level = logging.INFO

    logging.basicConfig(
        format='{"timestamp": "%(asctime)s.%(msecs)03d", "level": "%(levelname)s", "module": "%(module)s", "function_name": "%(funcName)s", "line_num": %(lineno)d, "message": %(message)s}',
        datefmt='%Y-%m-%dT%H:%M:%S',
        encoding='utf-8',
        level=log_level,
    )


def _load_config_or_none(config_path):
    try:
        return auto_fluscan.config.load_config(config_path)
    except (ValueError, KeyError, FileNotFoundError) as e:
        logging.error(json.dumps({
            "event_type": "load_config_failed",
            "config_file": os.path.abspath(config_path),
            "error": str(e),
        }))
        return None


def scan_once(config, dry_run=False):
    """
    Run one discovery + analysis cycle over every workflow, stopping at the first
    failed fluscan run, then the VCF group merge, VCF-to-GVF workflows and file
    collections across all workflows.
    """
    workflows = [{**config, **workflow} for workflow in config['workflows']]
    if not dry_run:
        for workflow in workflows:
            core.collect_missing_results(workflow)
    for workflow in workflows:
        logging.info(json.dumps({"event_type": "workflow_scan_started", "workflow": workflow['name'], "nfflu_summary_dir": workflow['nfflu_summary_dir']}))
        for run in core.find_runs(workflow):
            try:
                # A failed run keeps its output dir, so stopping here stops a broken setup from claiming every pending run.
                if not core.analyze_run(workflow, run, dry_run=dry_run):
                    return
            except Exception:
                logging.error(json.dumps({"event_type": "run_failed", "workflow": workflow['name'], "run_id": run['run_id'], "error": traceback.format_exc()}))
    vcf_groups_ready = False
    try:
        vcf_groups_ready = post_analysis.merge_vcf_groups(config, dry_run=dry_run)
    except Exception:
        logging.error(json.dumps({"event_type": "vcf_group_merge_failed", "error": traceback.format_exc()}))
    if vcf_groups_ready:
        try:
            post_analysis.run_vcf_to_gvf(config, dry_run=dry_run)
        except Exception:
            logging.error(json.dumps({"event_type": "vcf_to_gvf_failed", "error": traceback.format_exc()}))
    else:
        logging.warning(json.dumps({"event_type": "vcf_to_gvf_skipped", "reason": "vcf_group_merge_not_ready"}))
    post_analysis.collect_files(config, dry_run=dry_run)


def main():
    parser = argparse.ArgumentParser(description="Automation wrapper for the fluscan-nf pipeline.")
    parser.add_argument('-c', '--config', required=True, help='Path to configuration JSON file')
    parser.add_argument('--log-level', default='info', help='Logging level (debug, info, warning, error, critical). Default: info')
    parser.add_argument('--once', action='store_true', help='Run a single scan cycle and exit (instead of looping)')
    parser.add_argument('--dry-run', action='store_true', help='Log the planned sample sheet and nextflow command without writing anything or launching Nextflow')
    args = parser.parse_args()

    _configure_logging(args.log_level)
    logging.debug(json.dumps({"event_type": "startup", "once": args.once, "dry_run": args.dry_run}))

    # The first config load must succeed; later reloads fall back to the last good config.
    config = _load_config_or_none(args.config)
    if config is None:
        sys.exit(1)

    while True:
        try:
            reloaded = _load_config_or_none(args.config)
            if reloaded is not None:
                config = reloaded

            scan_start = datetime.datetime.now()
            logging.info(json.dumps({"event_type": "scan_started", "timestamp": scan_start.isoformat()}))

            scan_once(config, dry_run=args.dry_run)

            scan_duration_seconds = (datetime.datetime.now() - scan_start).total_seconds()
            logging.info(json.dumps({"event_type": "scan_complete", "scan_duration_seconds": scan_duration_seconds}))

            if args.once:
                sys.exit(0)

            try:
                scan_interval = float(str(config.get('scan_interval_seconds', DEFAULT_SCAN_INTERVAL_SECONDS)))
            except ValueError:
                scan_interval = DEFAULT_SCAN_INTERVAL_SECONDS
            time.sleep(scan_interval)
        except KeyboardInterrupt:
            # The interrupt already stopped any run in progress; collect_missing_results finishes an interrupted collection.
            logging.info(json.dumps({"event_type": "interrupted"}))
            sys.exit(0)


if __name__ == '__main__':
    main()
