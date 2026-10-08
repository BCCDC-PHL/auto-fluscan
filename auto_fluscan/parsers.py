"""
Small CSV helpers, ported from auto-nfflu so the tool feels familiar.

Kept dependency-free (standard library only) and using the same structured-JSON
logging convention as the rest of the package.
"""

import csv
import json
import logging


def read_csv(file_path, delimiter=','):
    """Read a CSV file and return its contents as a list of dictionaries."""
    with open(file_path, 'r', newline='') as infile:
        return list(csv.DictReader(infile, delimiter=delimiter))


def write_csv(row_data, output_path, delimiter=','):
    """
    Write a list of dictionaries to a CSV file. An empty ``row_data`` writes an
    empty file rather than raising, matching auto-nfflu's behaviour.
    """
    logging.debug(json.dumps({
        "event_type": "writing_csv",
        "output_path": output_path,
        "sample_row_data": row_data[0:3] if row_data else []
    }))

    if not row_data:
        logging.warning(json.dumps({"event_type": "row_data_empty", "output_path": output_path}))
        open(output_path, 'w').close()
        return

    with open(output_path, 'w', newline='') as outfile:
        writer = csv.DictWriter(
            outfile,
            fieldnames=list(row_data[0].keys()),
            dialect='unix',
            delimiter=delimiter,
            quoting=csv.QUOTE_MINIMAL,
            extrasaction='ignore',
        )
        writer.writeheader()
        writer.writerows(row_data)
