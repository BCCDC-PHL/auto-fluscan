"""
Config loading for auto-fluscan.

The config is a single JSON file (like auto-nfflu). ``load_config`` fills in
defaults for optional keys and expands the excluded-runs list, so the rest of
the code can read keys directly.
"""

import json
import logging
import os

# Defaults applied for any key the user omits from the config file.
DEFAULTS = {
    "run_id_regex": None,                    # optional filter on run directory names
    "min_seconds_since_modified": 300,       # quiescence guard against a summary still being written
    "scan_interval_seconds": 3600,
    "analyze_runs_in_reverse_order": True,
    "delete_work_dir": True,
}

# Keys with no safe default; their absence is a hard error caught at load time.
REQUIRED_KEYS = (
    "nfflu_summary_dir",
    "subtype_db",
    "analysis_output_dir",
    "analysis_work_dir",
    "summary_output_dir",
    "nextflow_path",
    "conda_cache_dir",
    "singularity_cache_base_dir",
    "fluscan_pipeline",
)


def load_config(config_path: str) -> dict:
    """
    Load the JSON config from ``config_path``, apply defaults, validate required
    keys, and expand the excluded-runs list.

    :raises KeyError: if a required top-level key is missing.
    """
    with open(config_path, 'r') as f:
        config = json.load(f)

    for key, value in DEFAULTS.items():
        config.setdefault(key, value)

    missing = [key for key in REQUIRED_KEYS if key not in config]
    if missing:
        logging.error(json.dumps({
            "event_type": "config_missing_required_keys",
            "config_path": os.path.abspath(config_path),
            "missing_keys": missing,
        }))
        raise KeyError(f"Config is missing required keys: {missing}")

    config['excluded_runs'] = []
    excluded_runs_list = config.get('excluded_runs_list')
    if excluded_runs_list and os.path.exists(excluded_runs_list):
        with open(excluded_runs_list, 'r') as f:
            for line in f.readlines():
                run_id = line.strip()
                if run_id:
                    config['excluded_runs'].append(run_id)

    return config
