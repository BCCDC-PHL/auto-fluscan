"""
Setup phase: turn a run summary into a fluscan-nf sample sheet.

Each isolate in the run summary from nfflu-results-collector is queued with its
``<FastQID>.consensus.fasta`` symlink; fluscan-nf picks its reference bundle
from ``--db_dir``. A workflow with ``fixed_subtype`` (one partner, one subtype)
has no run summary: every ``*.consensus.fasta`` in the run folder is an isolate,
labelled with that subtype.
"""

import glob
import json
import logging
import os

from auto_fluscan import parsers


def write_samplesheet(config, run, dry_run=False):
    """
    Write ``run['samplesheet_path']`` (``ID,FASTA``) for the isolates that have a
    consensus FASTA.

    :return: One dict per isolate, with ``status`` ``queued`` or ``skipped_no_fasta``.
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
        fasta = os.path.join(run['summary_dir'], f'{fastq_id}.consensus.fasta')

        status = 'queued' if os.path.exists(fasta) else 'skipped_no_fasta'
        if status != 'queued':
            logging.info(json.dumps({"event_type": "isolate_skipped", "run_id": run['run_id'],
                                     "FastQID": fastq_id, "subtype": subtype, "reason": status}))

        isolates.append({"FastQID": fastq_id, "subtype": subtype, "fasta": fasta, "status": status})

    rows = [{"ID": i['FastQID'], "FASTA": i['fasta']} for i in isolates if i['status'] == 'queued']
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
