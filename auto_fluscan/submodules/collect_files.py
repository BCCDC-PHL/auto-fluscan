"""
File collections: concatenate CSV or TSV files that share a header into one output.

Inputs are a glob or a list of paths. Every input must have the same header as the
first, or the collection fails and the previous output is kept. The output is
written to a temporary file beside it and moved into place, so readers never see a
partial file.
"""

import argparse
import csv
import json
import logging
import os
import tempfile
from glob import glob

DELIMITERS = {"csv": ",", "tsv": "\t"}


def resolve_inputs(input, output):
    """
    Return the input paths: a glob's matches sorted, or a list's existing paths in
    the given order, without ``output`` itself.
    """
    if isinstance(input, str):
        paths = sorted(glob(input, recursive=True))
    else:
        paths = []
        for path in input:
            if os.path.isfile(path):
                paths.append(path)
            else:
                logging.warning(json.dumps({"event_type": "collect_input_missing", "output": output, "path": path}))
    output = os.path.abspath(output)
    return [p for p in paths if os.path.abspath(p) != output]


def collect_files(input, output, format="tsv"):
    """
    Write the rows of every file in ``input`` to ``output`` under one header. Returns
    the number of data rows written, or None when no input exists, leaving ``output`` alone.

    :raises ValueError: if an input's header differs from the first input's.
    """
    paths = resolve_inputs(input, output)
    if not paths:
        logging.warning(json.dumps({"event_type": "collect_files_empty", "input": input, "output": output}))
        return None

    delimiter = DELIMITERS[format]
    out_dir = os.path.dirname(os.path.abspath(output))
    os.makedirs(out_dir, exist_ok=True)
    tmp = tempfile.NamedTemporaryFile("w", newline="", dir=out_dir, prefix=".collect-", suffix=".tmp", delete=False)
    header = header_path = None
    file_count = row_count = 0
    try:
        with tmp:
            writer = csv.writer(tmp, delimiter=delimiter, lineterminator="\n")
            for path in paths:
                with open(path, newline="") as infile:
                    reader = csv.reader(infile, delimiter=delimiter)
                    file_header = next(reader, None)
                    if file_header is None:
                        logging.info(json.dumps({"event_type": "collect_input_empty", "output": output, "path": path}))
                        continue
                    if header is None:
                        header, header_path = file_header, path
                        writer.writerow(header)
                    elif file_header != header:
                        raise ValueError(f"Header of {path} {file_header} differs from {header_path} {header}")
                    for row in reader:
                        writer.writerow(row)
                        row_count += 1
                file_count += 1
        os.replace(tmp.name, output)
    except BaseException:
        os.unlink(tmp.name)
        raise

    logging.info(json.dumps({"event_type": "collect_files_complete", "output": output,
                             "file_count": file_count, "row_count": row_count}))
    return row_count


def main():
    from auto_fluscan import config, post_analysis

    parser = argparse.ArgumentParser(description="Run the file collections once, as an auto-fluscan scan would.")
    parser.add_argument("-c", "--config", required=True, help="auto-fluscan config JSON with submodule_params.collect_files")
    args = parser.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(message)s")
    post_analysis.collect_files(config.load_config(args.config))


if __name__ == "__main__":
    main()
