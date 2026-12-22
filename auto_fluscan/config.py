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
from pathlib import Path

from auto_fluscan import analysis

# Defaults applied for any key the user omits from the config file.
DEFAULTS = {
    "run_id_regex": None,                    # optional filter on run directory names
    "input_marker": "symlinks_complete.json",  # file in each run folder that says it is ready; a workflow may override
    "scan_interval_seconds": 3600,
    "analyze_runs_in_reverse_order": True,
    "delete_work_dir": True,
    "summary_globs": [                       # relative to fluscan-nf's outdir; a string keeps that path, {"glob", "dest"} sets it
        {"glob": "aggregate/consensus_qc_summary.tsv", "dest": "{name}"},
        {"glob": "aggregate/paftools_qc_summary.tsv", "dest": "{name}"},
        {"glob": "aggregate/nextclade_qc_summary.tsv", "dest": "{name}"},
        {"glob": "aggregate/sample_ids.csv", "dest": "{name}"},
        {"glob": "aggregate/db_selection.tsv", "dest": "{name}"},
        {"glob": "aggregate/genoflu_summary.tsv", "dest": "{name}"},
        "*_fluscan-nf_nextflow_report.html",
        {"glob": "*/nextclade/*_final.vcf", "dest": "nextclade/{name}"},
        {"glob": "*/watchlist/*/*_watchlist_hits.tsv", "dest": "watchlist_hits/{name}"},
        {"glob": "*/genoflu/*_genoflu.tsv", "dest": "genoflu/{name}"},
        {"glob": "*/flumut/*_flumut_mutations.tsv", "dest": "flumut/{name}"},
        {"glob": "*/db_selection/*_db_selection*.tsv", "dest": "db_selection/{name}"},
        {"glob": "*/qc/*_coverage_qc.tsv", "dest": "qc/{name}"},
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
GROUPING_OPTION_KEYS = ("match", "include_other")
FOLDER_NAME = re.compile(r"[A-Za-z0-9_-][A-Za-z0-9._-]*")
COLLECT_FILES_REQUIRED_KEYS = ("input", "output")
VCF_TO_GVF_KEYS = ("pipeline_dir", "samplesheet_dir", "output_dir", "work_dir", "programs",
                   "virus", "profile", "nextflow_version", "workflow_version")
VCF_TO_GVF_GROUPING_FACTORS = ("epiweeks", "nextclade_subclade", "outbreak")
# Required when notification.send_notification_emails is true; all but the first usually come from system_config_file.
NOTIFICATION_REQUIRED_KEYS = ("recipient_email_addresses", "auth_url", "email_url", "client_id", "client_secret", "sender_email")


def summary_dest(dest, rel_path):
    """Return ``dest`` with ``{name}``, ``{path}`` and ``{0}``, ``{1}``, ... filled from ``rel_path``."""
    parts = Path(rel_path).parts
    return dest.format(*parts, name=parts[-1], path=rel_path)


def load_config(config_path: str) -> dict:
    """
    Load the JSON config from ``config_path``, apply defaults, validate required
    keys, and expand the excluded-runs list.

    :raises KeyError: if a required top-level, workflow or submodule key is missing,
        or a notification key when ``notification.send_notification_emails`` is true.
    :raises FileNotFoundError: if emails are on and ``notification.system_config_file`` is missing.
    :raises ValueError: if two workflows share a name or output dir, the pipelines
        lack fluscan-nf or include one with no prepare function, or
        ``submodule_params.vcf_group_merge`` has an unknown key, a program name that is
        not a folder name, a program that is not a map of subtypes to a non-empty list of
        groupings or a non-empty map of groupings to options, or grouping options with an
        unknown key, options on ``epiweek``, a ``match`` that is not a non-empty map of
        folder-name labels other than ``other`` to valid regexes, or an ``include_other``
        that is not a bool or comes without ``match``; or
        ``submodule_params.vcf_to_gvf`` is missing or has unknown keys, invalid grouping
        factors or virus labels, or an output dir overlapping a workflow summary dir; or
        ``submodule_params.collect_files`` is not a list of objects, or one has an
        unknown key, a ``format`` other than ``csv`` or ``tsv``, an ``input`` that is
        neither a string nor a non-empty list of strings, an input or output not
        ending in ``.csv`` or ``.tsv``, or an output another collection shares; or a
        ``summary_globs`` entry is neither a string nor a ``glob``/``dest`` object, or its
        ``dest`` has an unknown placeholder, is absolute or contains ``..``.
    """
    with open(config_path, 'r') as f:
        config = json.load(f)

    for key, value in DEFAULTS.items():
        config.setdefault(key, value)

    missing = [key for key in REQUIRED_KEYS if key not in config]
    missing += [f"workflows[{i}].{key}" for i, workflow in enumerate(config.get('workflows', []))
                for key in REQUIRED_WORKFLOW_KEYS if key not in workflow]
    submodules = config.get('submodule_params', {})
    if not isinstance(submodules, dict):
        raise ValueError("submodule_params must be an object")
    vcf_group_merge = submodules.get('vcf_group_merge')
    if vcf_group_merge is None:
        missing.append("submodule_params.vcf_group_merge")
    else:
        if not isinstance(vcf_group_merge, dict):
            raise ValueError("submodule_params.vcf_group_merge must be an object")
        missing += [f"submodule_params.vcf_group_merge.{key}" for key in VCF_GROUP_MERGE_KEYS
                    if not vcf_group_merge.get(key)]
    vcf_to_gvf = submodules.get('vcf_to_gvf')
    if vcf_to_gvf is None:
        missing.append("submodule_params.vcf_to_gvf")
    else:
        if not isinstance(vcf_to_gvf, dict):
            raise ValueError("submodule_params.vcf_to_gvf must be an object")
        missing += [f"submodule_params.vcf_to_gvf.{key}" for key in
                    ("pipeline_dir", "samplesheet_dir", "output_dir", "work_dir", "programs", "virus")
                    if not vcf_to_gvf.get(key)]
    collections = submodules.get('collect_files')
    if collections is not None:
        if not (isinstance(collections, list) and all(isinstance(c, dict) for c in collections)):
            raise ValueError(f"submodule_params.collect_files must be a list of objects: {collections!r}")
        missing += [f"submodule_params.collect_files[{i}].{key}" for i, collection in enumerate(collections)
                    for key in COLLECT_FILES_REQUIRED_KEYS if key not in collection]
    notification = config.get('notification', {})
    if notification.get('send_notification_emails'):
        if notification.get('system_config_file'):
            with open(notification['system_config_file'], 'r') as f:
                notification.update(json.load(f))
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
            if not FOLDER_NAME.fullmatch(program):
                raise ValueError(f"submodule_params.vcf_group_merge program names must be folder names: {program!r}")
            if not (isinstance(subtypes, dict) and subtypes):
                raise ValueError(f"submodule_params.vcf_group_merge.programs.{program} must map subtypes to groupings: {subtypes!r}")
            for subtype, names in subtypes.items():
                where = f"submodule_params.vcf_group_merge.programs.{program}.{subtype}"
                if isinstance(names, list) and all(isinstance(name, str) for name in names):
                    names = dict.fromkeys(names, {})
                if not (isinstance(names, dict) and names and all(isinstance(o, dict) for o in names.values())):
                    raise ValueError(f"{where} must be a non-empty list of groupings or map of groupings to options: {names!r}")
                for name, options in names.items():
                    unknown = sorted(set(options) - set(GROUPING_OPTION_KEYS))
                    if unknown:
                        raise ValueError(f"Unknown {where}.{name} keys: {unknown}")
                    if options and name == "epiweek":
                        raise ValueError(f"{where}.epiweek takes no options: {options!r}")
                    match = options.get('match')
                    if 'include_other' in options and not (isinstance(options['include_other'], bool) and match is not None):
                        raise ValueError(f"{where}.{name}.include_other must be true or false and needs match: {options!r}")
                    if match is None:
                        continue
                    if not (isinstance(match, dict) and match and all(
                            FOLDER_NAME.fullmatch(label) and label.lower() != "other" and isinstance(pattern, str)
                            for label, pattern in match.items())):
                        raise ValueError(f"{where}.{name}.match must map folder-name labels other than 'other' "
                                         f"to regexes: {match!r}")
                    for label, pattern in match.items():
                        try:
                            re.compile(pattern)
                        except re.error as e:
                            raise ValueError(f"{where}.{name}.match.{label} is not a valid regex: {e}") from e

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

    if vcf_to_gvf is not None:
        unknown = sorted(set(vcf_to_gvf) - set(VCF_TO_GVF_KEYS))
        if unknown:
            raise ValueError(f"Unknown submodule_params.vcf_to_gvf keys: {unknown}")
        for key in ("pipeline_dir", "samplesheet_dir", "output_dir", "work_dir"):
            if not isinstance(vcf_to_gvf[key], str) or not vcf_to_gvf[key].strip():
                raise ValueError(f"submodule_params.vcf_to_gvf.{key} must be a non-empty path")
        for key in ("profile", "nextflow_version", "workflow_version"):
            if key in vcf_to_gvf and not (isinstance(vcf_to_gvf[key], str) and vcf_to_gvf[key].strip()):
                raise ValueError(f"submodule_params.vcf_to_gvf.{key} must be a non-empty string")
        if not (isinstance(vcf_to_gvf["virus"], str) and FOLDER_NAME.fullmatch(vcf_to_gvf["virus"])):
            raise ValueError("submodule_params.vcf_to_gvf.virus must be a folder-safe label")
        if "workflow_version" in vcf_to_gvf and not FOLDER_NAME.fullmatch(vcf_to_gvf["workflow_version"]):
            raise ValueError("submodule_params.vcf_to_gvf.workflow_version must be a folder-safe label")
        programs = vcf_to_gvf["programs"]
        if not (isinstance(programs, dict) and programs):
            raise ValueError("submodule_params.vcf_to_gvf.programs must map programs to grouping factors")
        for program, grouping_factors in programs.items():
            if not isinstance(program, str) or not FOLDER_NAME.fullmatch(program):
                raise ValueError(f"vcf_to_gvf program names must be folder names: {program!r}")
            if not (isinstance(grouping_factors, list) and grouping_factors
                    and all(isinstance(factor, str) for factor in grouping_factors)):
                raise ValueError(f"vcf_to_gvf.programs.{program} must be a non-empty list of grouping factors")
            if len(set(grouping_factors)) != len(grouping_factors) or any(
                    factor not in VCF_TO_GVF_GROUPING_FACTORS for factor in grouping_factors):
                raise ValueError(f"vcf_to_gvf.programs.{program} grouping factors must be unique values from "
                                 f"{VCF_TO_GVF_GROUPING_FACTORS}: {grouping_factors!r}")
        gvf_output_dir = os.path.abspath(vcf_to_gvf["output_dir"])
        for workflow in config['workflows']:
            summary_output_dir = os.path.abspath(workflow['summary_output_dir'])
            common_dir = os.path.commonpath((gvf_output_dir, summary_output_dir))
            if common_dir in (gvf_output_dir, summary_output_dir):
                raise ValueError("submodule_params.vcf_to_gvf.output_dir must be separate from workflow summary_output_dir")
    for entry in config['summary_globs']:
        if isinstance(entry, str):
            continue
        if not (isinstance(entry, dict) and set(entry) == {'glob', 'dest'} and all(isinstance(v, str) for v in entry.values())):
            raise ValueError(f"summary_globs entries must be a glob or an object with glob and dest: {entry!r}")
        # A glob's matches have its depth, so rendering it against itself checks the placeholders.
        try:
            dest = summary_dest(entry['dest'], entry['glob'])
        except (IndexError, KeyError, ValueError) as e:
            raise ValueError(f"summary_globs dest has an unknown placeholder: {entry!r}") from e
        if os.path.isabs(dest) or '..' in Path(dest).parts:
            raise ValueError(f"summary_globs dest must stay inside the run's summary folder: {entry!r}")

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
