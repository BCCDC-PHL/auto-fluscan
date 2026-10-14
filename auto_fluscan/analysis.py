"""
Analysis phase: build and run the ``nextflow run fluscan-nf`` command.

The run's sample sheet carries a bundle per isolate (``DB`` column), so no
``--db`` is passed. fluscan writes its own report/timeline/trace into
``--outdir`` via its ``nextflow.config``, so we do not pass ``-with-report`` etc.
"""

import json
import logging
import os
import shutil
import subprocess
import traceback


def _resolve_pipeline_ref(config, fluscan_pipeline):
    """
    Resolve what to hand ``nextflow run``: a local versioned directory when
    ``pipeline_base_dir`` is configured, otherwise the remote repo name plus a
    ``-r <version>`` revision flag.

    :return: (pipeline_ref, revision_args) where revision_args is [] or ['-r', version]
    """
    name = fluscan_pipeline['pipeline_name']
    version = fluscan_pipeline['pipeline_version']

    pipeline_base_dir = config.get('pipeline_base_dir')
    if pipeline_base_dir:
        versioned_dir = os.path.abspath(os.path.join(pipeline_base_dir, name, version))
        if not os.path.isdir(versioned_dir):
            logging.error(json.dumps({
                "event_type": "pipeline_directory_not_found",
                "pipeline_versioned_dir": versioned_dir,
            }))
            raise FileNotFoundError(f"Pipeline directory not found: {versioned_dir}")
        return versioned_dir, []

    return name, ['-r', version]


def build_pipeline_command(config, run):
    """Build the ``nextflow`` command (as a list of strings) for one run."""
    fluscan_pipeline = config['fluscan_pipeline']
    profile = fluscan_pipeline.get('pipeline_profile', 'conda')
    pipeline_ref, revision_args = _resolve_pipeline_ref(config, fluscan_pipeline)

    command = [
        str(config['nextflow_path']),
        '-log', run['nextflow_log_path'],
        'run', pipeline_ref,
    ]
    command += revision_args
    command += [
        '-profile', profile,
        '-work-dir', run['work_dir'],
    ]

    command += [
        '--samplesheet_input', run['samplesheet_path'],
        '--outdir', run['output_dir'],
    ]

    for flag, value in fluscan_pipeline.get('pipeline_parameters', {}).items():
        if value is None:
            command += ['--' + flag]
        else:
            command += ['--' + flag, str(value)]

    return [str(part) for part in command]


def prep_environment(config, run):
    """
    Build the subprocess environment the same way auto-nfflu does: pin the
    Nextflow version, point the conda and Singularity caches off /tmp, and copy
    ``<nextflow_config_path>/fluscan-nf_nextflow.config`` into the launch dir
    when it exists.
    """
    fluscan_pipeline = config['fluscan_pipeline']
    singularity_cache_dir = os.path.join(config['singularity_cache_base_dir'], fluscan_pipeline['pipeline_name'])
    os.makedirs(singularity_cache_dir, exist_ok=True)

    nextflow_config_path = config.get('nextflow_config_path')
    if nextflow_config_path:
        custom_config = os.path.join(nextflow_config_path, 'fluscan-nf_nextflow.config')
        if os.path.exists(custom_config):
            shutil.copy2(custom_config, os.path.join(run['work_dir'], 'nextflow.config'))
            logging.debug(json.dumps({"event_type": "custom_nextflow_config_loaded", "nextflow_config_path": custom_config}))

    environment = os.environ.copy()
    environment['NXF_VER'] = str(fluscan_pipeline['nextflow_version'])
    environment['NXF_SINGULARITY_CACHEDIR'] = singularity_cache_dir
    environment['NXF_CONDA_CACHEDIR'] = str(config['conda_cache_dir'])
    return environment


def run_pipeline(config, run, dry_run=False):
    """
    Run fluscan-nf for one run.

    :return: True on success (or dry-run), False on failure.
    """
    run_id = run['run_id']
    command = build_pipeline_command(config, run)

    logging.info(json.dumps({
        "event_type": "analysis_started",
        "run_id": run_id,
        "pipeline_command": command,
        "dry_run": dry_run,
    }))

    if dry_run:
        return True

    os.makedirs(run['work_dir'], exist_ok=True)
    os.makedirs(os.path.dirname(run['nextflow_log_path']), exist_ok=True)
    # find_runs skips a run with an output dir, so a failure here is not retried automatically.
    os.makedirs(run['output_dir'], exist_ok=True)

    try:
        subprocess.run(command, capture_output=True, check=True, cwd=run['work_dir'], env=prep_environment(config, run))
    except subprocess.CalledProcessError as e:
        stderr_tail = (e.stderr or b'').decode('utf-8', errors='replace')[-4000:]
        logging.error(json.dumps({
            "event_type": "subprocess_failed",
            "run_id": run_id,
            "returncode": e.returncode,
            "pipeline_command": command,
            "stderr_tail": stderr_tail,
        }))
        return False
    except Exception:
        logging.error(json.dumps({
            "event_type": "run_pipeline_failed",
            "run_id": run_id,
            "pipeline_command": command,
            "error": traceback.format_exc(),
        }))
        return False

    logging.info(json.dumps({"event_type": "analysis_complete", "run_id": run_id, "output_dir": run['output_dir']}))
    return True
