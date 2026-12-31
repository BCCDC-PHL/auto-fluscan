"""
Analysis phase: run each pipeline in ``config['pipelines']`` for one run, and
vcftogvf for ``submodules.vcf_to_gvf``.

Each entry is prepared by its ``PREPARE_BY_SHORT_NAME`` function, which adds
the run's inputs and ``outdir`` to its parameters. fluscan-nf gets ``--db_dir``
and picks each isolate's reference bundle itself, and it writes its own
report/timeline/trace into ``--outdir``.
"""

import json
import logging
import os
import shutil
import subprocess
import traceback


def short_name(pipeline):
    """Repo part of ``name`` (``BCCDC-PHL/fluscan-nf`` -> ``fluscan-nf``)."""
    return pipeline['name'].split('/')[1]


def parse_minor_version(version: str) -> str:
    """Reduce a version string to ``major.minor`` (e.g. ``v1.1.0`` -> ``1.1``)."""
    return '.'.join(str(version).lstrip('vV').split('.')[:2])


def pipeline_output_dir(config, run_id, pipeline):
    """Return ``<analysis_output_dir>/<run_id>/<short_name>-<minor>-output``."""
    minor = parse_minor_version(pipeline['version'])
    return os.path.abspath(os.path.join(config['analysis_output_dir'], run_id, f'{short_name(pipeline)}-{minor}-output'))


def prepare_fluscan(config, pipeline, run, output_dir):
    """Return a copy of the fluscan-nf entry with the run's sample sheet, ``db_dir`` and outdir added."""
    parameters = {'samplesheet_input': run['samplesheet_path'], 'db_dir': config['db_dir'], 'outdir': output_dir}
    return {**pipeline, 'parameters': {**parameters, **pipeline.get('parameters', {})}}


def prepare_vcftogvf(config, pipeline, run, output_dir):
    """Return a copy of the ``vcf_to_gvf`` entry with its sample sheet, genome configs and outdir added."""
    return {**pipeline, 'resume': True, 'parameters': {
        'input': run['samplesheet_path'],
        'genome_config_dir': os.path.abspath(os.path.join(pipeline['virus_mvp_config_dir'], 'viruses')),
        'outdir': output_dir,
    }}


# Every pipeline needs a prepare function here; load_config rejects others.
PREPARE_BY_SHORT_NAME = {
    'fluscan-nf': prepare_fluscan,
    'vcftogvf': prepare_vcftogvf,
}


def _work_dir(run, pipeline):
    return os.path.join(run['work_dir'], short_name(pipeline))


def _resolve_pipeline_ref(config, pipeline):
    """
    Resolve what to hand ``nextflow run``: a local versioned directory when
    ``pipeline_base_dir`` is configured, otherwise the remote repo name plus a
    ``-r <version>`` revision flag.

    :return: (pipeline_ref, revision_args) where revision_args is [] or ['-r', version]
    """
    name = pipeline['name']
    version = pipeline['version']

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


def build_pipeline_command(config, pipeline, run):
    """Build the ``nextflow`` command (as a list of strings) for one prepared pipeline on one run."""
    profile = pipeline.get('profile', 'conda')
    pipeline_ref, revision_args = _resolve_pipeline_ref(config, pipeline)
    log_path = os.path.join(run['run_dir'], f"{run['run_id']}_{short_name(pipeline)}.nextflow.log")

    command = [
        str(config['nextflow_path']),
        '-log', log_path,
        'run', pipeline_ref,
    ]
    command += revision_args
    command += [
        '-profile', profile,
        '-work-dir', _work_dir(run, pipeline),
    ]
    if pipeline.get('resume'):
        command.append('-resume')

    for flag, value in pipeline['parameters'].items():
        if value is None:
            command += ['--' + flag]
        else:
            command += ['--' + flag, str(value)]

    return [str(part) for part in command]


def prep_environment(config, pipeline, run):
    """
    Build the subprocess environment the same way auto-nfflu does: pin the
    Nextflow version, point the conda and Singularity caches off /tmp, and copy
    ``<nextflow_config_path>/<short_name>_nextflow.config`` into the launch dir
    when it exists.
    """
    singularity_cache_dir = os.path.join(config['singularity_cache_base_dir'], pipeline['name'])
    os.makedirs(singularity_cache_dir, exist_ok=True)

    nextflow_config_path = config.get('nextflow_config_path')
    if nextflow_config_path:
        custom_config = os.path.join(nextflow_config_path, f'{short_name(pipeline)}_nextflow.config')
        if os.path.exists(custom_config):
            shutil.copy2(custom_config, os.path.join(_work_dir(run, pipeline), 'nextflow.config'))
            logging.debug(json.dumps({"event_type": "custom_nextflow_config_loaded", "nextflow_config_path": custom_config}))

    environment = os.environ.copy()
    environment['NXF_VER'] = str(pipeline['nextflow_version'])
    environment['NXF_SINGULARITY_CACHEDIR'] = singularity_cache_dir
    environment['NXF_APPTAINER_CACHEDIR'] = singularity_cache_dir
    environment['NXF_CONDA_CACHEDIR'] = str(config['conda_cache_dir'])
    if config.get('mamba_always_yes'):
        # mamba 2 ignores CONDA_ALWAYS_YES, and Nextflow does not pass it --yes.
        environment['MAMBA_ALWAYS_YES'] = 'true'
    return environment


def run_pipeline(config, pipeline, run, dry_run=False):
    """
    Run one pipeline. ``run`` is a sequencing run for ``config['pipelines']`` entries, or a
    program and grouping for vcftogvf.

    :return: True on success (or dry-run), False on failure.
    """
    run_id = run['run_id']
    output_dir = pipeline_output_dir(config, run_id, pipeline)
    pipeline = PREPARE_BY_SHORT_NAME[short_name(pipeline)](config, pipeline, run, output_dir)
    command = build_pipeline_command(config, pipeline, run)

    logging.info(json.dumps({
        "event_type": "analysis_started",
        "run_id": run_id,
        "pipeline_name": pipeline['name'],
        "pipeline_command": command,
        "dry_run": dry_run,
    }))

    if dry_run:
        return True

    work_dir = _work_dir(run, pipeline)
    os.makedirs(work_dir, exist_ok=True)
    os.makedirs(run['run_dir'], exist_ok=True)
    # find_runs skips a run with an incomplete output dir, so a failure here is not retried automatically.
    os.makedirs(output_dir, exist_ok=True)

    try:
        subprocess.run(command, capture_output=True, check=True, cwd=work_dir, env=prep_environment(config, pipeline, run))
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

    logging.info(json.dumps({"event_type": "analysis_complete", "run_id": run_id, "pipeline_name": pipeline['name'], "output_dir": output_dir}))
    return True
