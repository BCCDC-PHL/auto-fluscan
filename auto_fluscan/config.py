"""
Config loading for auto-fluscan.

The config is a single JSON file (like auto-nfflu). ``load_config`` fills in
defaults for optional keys and expands the excluded-runs list, so the rest of
the code can read keys directly. The JSON at ``notification.system_config_file``,
which holds the notification API credentials, is merged into ``notification``.
"""

import json
import logging
import os
import re

from auto_fluscan import analysis

# Defaults applied for any key the user omits from the config file.
DEFAULTS = {
    "run_id_regex": None,                    # optional filter on run directory names
    "input_marker": "symlinks_complete.json",  # file in each run folder that says it is ready; a workflow may override
    "scan_interval_seconds": 3600,
    "analyze_runs_in_reverse_order": True,
    "delete_work_dir": True,
    "summary_globs": [                       # relative to fluscan-nf's outdir; copied to the summary dir keeping that path
        "aggregate/consensus_qc_summary.tsv",
        "aggregate/paftools_qc_summary.tsv",
        "aggregate/sample_ids.csv",
        "aggregate/db_selection.tsv",
        "aggregate/genoflu_summary.tsv",
        "*_fluscan-nf_nextflow_report.html",
        "*/nextclade/*_final.vcf",
        "*/watchlist/*/*_watchlist_hits.tsv",
    ],
}

# Keys with no safe default; their absence is a hard error caught at load time.
REQUIRED_KEYS = (
    "workflows",
    "db_dir",
    "analysis_work_dir",
    "nextflow_path",
    "conda_cache_dir",
    "singularity_cache_base_dir",
    "pipelines",
)
REQUIRED_WORKFLOW_KEYS = ("name", "nfflu_summary_dir", "analysis_output_dir", "summary_output_dir")
VCF_GROUP_MERGE_KEYS = ("root", "programs")
COLLECT_FILES_REQUIRED_KEYS = ("input", "output")
# Required when notification.send_notification_emails is true; all but the first usually come from system_config_file.
NOTIFICATION_REQUIRED_KEYS = ("recipient_email_addresses", "auth_url", "email_url", "client_id", "client_secret", "sender_email")


def load_config(config_path: str) -> dict:
    """
    Load the JSON config from ``config_path``, apply defaults, validate required
    keys, and expand the excluded-runs list.

    :raises KeyError: if a required top-level, workflow or enabled submodule key is missing,
        or a notification key when ``notification.send_notification_emails`` is true.
    :raises FileNotFoundError: if ``notification.system_config_file`` is set but missing.
    :raises ValueError: if two workflows share a name or output dir, the pipelines
        lack fluscan-nf or include one with no prepare function, or
        ``submodule_params.vcf_group_merge`` has an unknown key, a program name that is
        not a folder name, or a program that is not a map of subtypes to non-empty lists of
        groupings; or
        ``submodule_params.collect_files`` is not a list of objects, or one has an
        unknown key, a ``format`` other than ``csv`` or ``tsv``, an ``input`` that is
        neither a string nor a non-empty list of strings, an input or output not
        ending in ``.csv`` or ``.tsv``, or an output another collection shares.
    """
    with open(config_path, 'r') as f:
        config = json.load(f)

    for key, value in DEFAULTS.items():
        config.setdefault(key, value)

    missing = [key for key in REQUIRED_KEYS if key not in config]
    missing += [f"workflows[{i}].{key}" for i, workflow in enumerate(config.get('workflows', []))
                for key in REQUIRED_WORKFLOW_KEYS if key not in workflow]
    vcf_group_merge = config.get('submodule_params', {}).get('vcf_group_merge')
    if vcf_group_merge is not None:
        missing += [f"submodule_params.vcf_group_merge.{key}" for key in VCF_GROUP_MERGE_KEYS
                    if not vcf_group_merge.get(key)]
    collections = config.get('submodule_params', {}).get('collect_files')
    if collections is not None:
        if not (isinstance(collections, list) and all(isinstance(c, dict) for c in collections)):
            raise ValueError(f"submodule_params.collect_files must be a list of objects: {collections!r}")
        missing += [f"submodule_params.collect_files[{i}].{key}" for i, collection in enumerate(collections)
                    for key in COLLECT_FILES_REQUIRED_KEYS if key not in collection]
    notification = config.get('notification')
    if notification is not None:
        system_config_file = notification.get('system_config_file')
        if system_config_file:
            with open(system_config_file, 'r') as f:
                notification.update(json.load(f))
        if notification.get('send_notification_emails'):
            missing += [f"notification.{key}" for key in NOTIFICATION_REQUIRED_KEYS if not notification.get(key)]
    if missing:
        logging.error(json.dumps({
            "event_type": "config_missing_required_keys",
            "config_path": os.path.abspath(config_path),
            "missing_keys": missing,
        }))
        raise KeyError(f"Config is missing required keys: {missing}")

    if vcf_group_merge is not None:
        unknown = sorted(set(vcf_group_merge) - set(VCF_GROUP_MERGE_KEYS))
        if unknown:
            raise ValueError(f"Unknown submodule_params.vcf_group_merge keys: {unknown}")
        programs = vcf_group_merge['programs']
        if not isinstance(programs, dict):
            raise ValueError(f"submodule_params.vcf_group_merge.programs must map program names to subtypes: {programs!r}")
        for program, subtypes in programs.items():
            if not re.fullmatch(r"[A-Za-z0-9_-][A-Za-z0-9._-]*", program):
                raise ValueError(f"submodule_params.vcf_group_merge program names must be folder names: {program!r}")
            if not (isinstance(subtypes, dict) and subtypes and all(
                    isinstance(names, list) and names and all(isinstance(name, str) for name in names)
                    for names in subtypes.values())):
                raise ValueError(f"submodule_params.vcf_group_merge.programs.{program} must map subtypes "
                                 f"to non-empty lists of groupings: {subtypes!r}")

    if collections is not None:
        for i, collection in enumerate(collections):
            name = f"submodule_params.collect_files[{i}]"
            unknown = sorted(set(collection) - set(COLLECT_FILES_REQUIRED_KEYS) - {'format'})
            if unknown:
                raise ValueError(f"Unknown {name} keys: {unknown}")
            if collection.get('format', 'tsv') not in ('csv', 'tsv'):
                raise ValueError(f"{name}.format must be csv or tsv: {collection['format']!r}")
            inputs = collection['input']
            if isinstance(inputs, str):
                inputs = [inputs]
            elif not (isinstance(inputs, list) and inputs and all(isinstance(p, str) for p in inputs)):
                raise ValueError(f"{name}.input must be a glob or a non-empty list of paths: {inputs!r}")
            not_flat = [p for p in [*inputs, collection['output']]
                        if not (isinstance(p, str) and p.lower().endswith(('.csv', '.tsv')))]
            if not_flat:
                raise ValueError(f"{name} input and output must end in .csv or .tsv: {not_flat}")
        outputs = [os.path.abspath(c['output']) for c in collections]
        if len(set(outputs)) != len(outputs):
            raise ValueError(f"submodule_params.collect_files outputs must be unique: {outputs}")

    for key in ('name', 'analysis_output_dir', 'summary_output_dir'):
        values = [workflow[key] for workflow in config['workflows']]
        if len(set(values)) != len(values):
            raise ValueError(f"Workflow {key} values must be unique: {values}")

    short_names = [analysis.short_name(pipeline) for pipeline in config['pipelines']]
    unsupported = [name for name in short_names if name not in analysis.PREPARE_BY_SHORT_NAME]
    if unsupported:
        raise ValueError(f"Pipelines not supported: {unsupported}")
    if 'fluscan-nf' not in short_names:
        raise ValueError(f"Pipelines must include fluscan-nf: {short_names}")

    config['excluded_runs'] = []
    excluded_runs_list = config.get('excluded_runs_list')
    if excluded_runs_list and os.path.exists(excluded_runs_list):
        with open(excluded_runs_list, 'r') as f:
            for line in f.readlines():
                run_id = line.strip()
                if run_id:
                    config['excluded_runs'].append(run_id)

    return config
