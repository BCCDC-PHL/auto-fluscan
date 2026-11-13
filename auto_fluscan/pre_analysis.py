"""
Setup phase: turn a run summary into a fluscan-nf sample sheet.

Each isolate's final subtype call from nfflu-results-collector (the run
summary's ``subtype`` column) picks its reference bundle through the config's
``subtype_db`` map, and the collector's ``<FastQID>.consensus.fasta`` symlink
is its input. A workflow with ``fixed_subtype`` (one partner, one subtype) has no
run summary: every ``*.consensus.fasta`` in the run folder is an isolate of that
subtype. fluscan-nf only ever sees bundle paths.
"""

import glob
import json
import logging
import os

from auto_fluscan import parsers


def write_samplesheet(config, run, dry_run=False):
    """
    Write ``run['samplesheet_path']`` (``ID,FASTA,DB``) for the isolates that have
    both a mapped subtype and a consensus FASTA.

    :return: One dict per isolate, with ``status`` ``queued``,
        ``skipped_no_db`` or ``skipped_no_fasta``.
    """
    fixed_subtype = config.get('fixed_subtype')
    if fixed_subtype:
        suffix = '.consensus.fasta'
        source_rows = [{"FastQID": os.path.basename(path)[:-len(suffix)], "subtype": fixed_subtype}
                       for path in sorted(glob.glob(os.path.join(run['summary_dir'], f'*{suffix}')))]
    else:
        source_rows = parsers.read_csv(run['run_summary_path'])

    isolates = []
    for row in source_rows:
        fastq_id = row['FastQID']
        subtype = row['subtype']
        db = config['subtype_db'].get(subtype, '')
        fasta = os.path.join(run['summary_dir'], f'{fastq_id}.consensus.fasta')

        if not db:
            status = 'skipped_no_db'
        elif not os.path.exists(fasta):
            status = 'skipped_no_fasta'
        else:
            status = 'queued'
        if status != 'queued':
            logging.info(json.dumps({"event_type": "isolate_skipped", "run_id": run['run_id'],
                                     "FastQID": fastq_id, "subtype": subtype, "reason": status}))

        isolates.append({"FastQID": fastq_id, "subtype": subtype, "db": db, "fasta": fasta, "status": status})

    rows = [{"ID": i['FastQID'], "FASTA": i['fasta'], "DB": i['db']} for i in isolates if i['status'] == 'queued']
    if rows and not dry_run:
        os.makedirs(os.path.dirname(run['samplesheet_path']), exist_ok=True)
        parsers.write_csv(rows, run['samplesheet_path'])

    logging.info(json.dumps({
        "event_type": "samplesheet_planned" if dry_run else "samplesheet_written",
        "run_id": run['run_id'],
        "samplesheet_path": run['samplesheet_path'],
        "isolate_count": len(isolates),
        "queued": [row['ID'] for row in rows],
    }))
    return isolates
