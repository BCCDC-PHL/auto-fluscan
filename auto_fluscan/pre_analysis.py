"""
Setup phase: turn a run folder of consensus FASTAs into a fluscan-nf sample sheet.

Every ``<FastQID>.consensus.fasta`` file or symlink in the run folder is an isolate,
named by the file stem; fluscan-nf picks its reference bundle from ``--db_dir``.
"""

import glob
import json
import logging
import os

from auto_fluscan import parsers

FASTA_SUFFIX = '.consensus.fasta'


def write_samplesheet(config, run, dry_run=False):
    """
    Write ``run['samplesheet_path']`` (``ID,FASTA``) for the run folder's consensus FASTAs.

    :return: One dict per FASTA, with ``status`` ``queued``, or ``skipped_no_fasta`` for a broken symlink.
    """
    isolates = []
    for fasta in sorted(glob.glob(os.path.join(run['summary_dir'], f'*{FASTA_SUFFIX}'))):
        fastq_id = os.path.basename(fasta)[:-len(FASTA_SUFFIX)]
        status = 'queued' if os.path.exists(fasta) else 'skipped_no_fasta'
        if status != 'queued':
            logging.info(json.dumps({"event_type": "isolate_skipped", "run_id": run['run_id'],
                                     "FastQID": fastq_id, "reason": status}))
        isolates.append({"FastQID": fastq_id, "fasta": fasta, "status": status})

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
