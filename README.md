# auto-fluscan

Automation wrapper for the [BCCDC-PHL/fluscan-nf](https://github.com/BCCDC-PHL/fluscan-nf)
influenza mutation-analysis pipeline, in its consensus-FASTA mode.

`auto-fluscan` is a small daemon, modelled on
[auto-nfflu](https://github.com/BCCDC-PHL/auto-nfflu). Each scan works through
a list of workflows, each pairing one summary folder with its own output
directory. For each sequencing run in a workflow it:

1. Reads the run's summary folder written by auto-nfflu through
   [nfflu-results-collector](https://github.com/BCCDC-PHL/nfflu-results-collector):
   `<run_id>_run_summary.csv` plus one `<FastQID>.consensus.fasta` symlink per sample.
2. Writes a fluscan-nf sample sheet (`ID,FASTA,DB`). Each isolate's final subtype call
   (the run summary's `subtype` column) picks its reference bundle from `subtype_db`.
3. Runs each pipeline in `pipelines`, in order. The default list holds only
   `nextflow run fluscan-nf --samplesheet_input <sheet>`.
4. Copies fluscan's run-level tables into a summary folder and writes a per-isolate
   status CSV.

It uses the Python standard library only, and the same structured-JSON logging as
auto-nfflu. It needs fluscan-nf v1.1.0 or later, which reads the `DB` column.

## Usage

```
auto-fluscan --config config.json                  # daemon: scan every scan_interval_seconds
auto-fluscan --config config.json --once           # one scan cycle, then exit (cron-friendly)
auto-fluscan --config config.json --once --dry-run # log the planned sample sheets and commands, write nothing
auto-fluscan --config config.json --log-level debug
```

Copy `config-template.json` and edit the paths.

| Key | Purpose |
|-----|---------|
| `workflows` | List of workflows to scan, in order. Each has the four keys below |
| `workflows[].name` | Unique name, used in log events |
| `workflows[].nfflu_summary_dir` | An auto-nfflu `summary_output_dir`: one `<run_id>/` folder per run |
| `workflows[].analysis_output_dir` | Unique per workflow: sample sheets, Nextflow logs and pipeline output, one `<run_id>/` folder per run |
| `workflows[].summary_output_dir` | Unique per workflow: collected tables and status CSV, one `<run_id>/` folder per run |
| `subtype_db` | Subtype (as the run summary spells it, e.g. `H5N1`) to fluscan reference bundle root. One bundle per subtype |
| `run_id_regex` | Optional filter on run folder names |
| `min_seconds_since_modified` | A run is processed only once its run summary and FASTA links are this old. Default 60 |
| `excluded_runs_list` | Optional file of run IDs to skip, one per line |
| `analysis_work_dir` | Nextflow work directories |
| `delete_work_dir` | Remove the Nextflow work directory after a run |
| `summary_globs` | Glob patterns, relative to fluscan-nf's output directory, for the files copied to the summary folder. Each copy keeps its relative path. Defaults to the aggregate QC tables, `sample_ids.csv`, the Nextflow report, nextclade final VCFs and all watchlist hit TSVs (see `config-template.json`) |
| `nextflow_path` | Path to the `nextflow` executable |
| `conda_cache_dir` | Exported as `NXF_CONDA_CACHEDIR` |
| `singularity_cache_base_dir` | `NXF_SINGULARITY_CACHEDIR` is `<this>/<name>`, keeping images off `/tmp` |
| `nextflow_config_path` | Optional: `<repo>_nextflow.config` here (e.g. `fluscan-nf_nextflow.config`) is copied into that pipeline's launch dir as `nextflow.config` |
| `pipeline_base_dir` | Optional: local `<base>/<name>/<version>` checkout. If omitted, the pipeline runs remotely with `-r <version>` |
| `pipelines` | Pipelines to run per run, in order, as in auto-nfflu. Must include `BCCDC-PHL/fluscan-nf` |
| `pipelines[].name`, `version` | `<org>/<repo>` and release tag. The repo part must have a prepare function in `analysis.PREPARE_BY_SHORT_NAME` |
| `pipelines[].profile` | Nextflow `-profile`. Default `conda` |
| `pipelines[].nextflow_version` | Exported as `NXF_VER` |
| `pipelines[].parameters` | Passed through as `--flag value` (`null` gives a bare `--flag`), e.g. `merge_flumut_mutations`, `emit_no_mature_vcf` |

Any other top-level key set inside a workflow, such as `subtype_db`, overrides it
for that workflow.

An isolate is left out of the sample sheet when its subtype has no entry in
`subtype_db` (including an empty subtype) or when its consensus FASTA link is
missing. It still gets a row in the status CSV. A run with nothing to analyse skips
every pipeline and marks each complete.

### Pipeline order

A pipeline runs only after every pipeline before it in the list has completed.
Each writes `analysis_complete.json` into its own output directory on success,
and completed pipelines are skipped. Changing one pipeline's version gives it a
new output directory, so the next scan runs it. Pipelines after it that already
completed are not re-run. Adding a pipeline means adding its prepare
function to `PREPARE_BY_SHORT_NAME`; it sets the pipeline's inputs and `outdir`.

### Completed and failed runs

Results are collected from fluscan-nf's output once its `analysis_complete.json` is
written. Each scan opens with a collection pass, across every
workflow, over every run the configured fluscan version completed: it writes any summary output that is
missing (a copy that failed, an interrupted collection) and leaves existing files
alone. Delete a file from the summary folder to have it rewritten. The work
directory is removed only once the status CSV exists.

A run is started only when some pipeline's output directory does not exist. A
failed or interrupted pipeline keeps its output directory, without
`analysis_complete.json`, and the run's work directory. The run is logged as
`previous_analysis_incomplete` on every scan and is not retried. To retry it,
delete that pipeline's `<analysis_output_dir>/<run_id>/<repo>-<minor>-output/`. A completed run
whose run summary or FASTA links have changed since is logged as
`upstream_changed_since_analysis` and is not re-run; delete the output directories
to re-run it.

A scan stops at the first failed pipeline run, skipping any workflows after it,
so a broken setup (a wrong `nextflow_path`, a conda environment that will not
build) fails one run per scan instead of every pending run. A run that fails before any pipeline starts, such as one
with an unreadable run summary, has no output directory yet: it is logged as
`run_failed` and tried again next scan.

## Directory conventions

Per workflow:

```
<nfflu_summary_dir>/<run_id>/<run_id>_run_summary.csv                 # input
<nfflu_summary_dir>/<run_id>/<FastQID>.consensus.fasta                # input (collector symlinks)
<analysis_output_dir>/<run_id>/samplesheets/<run_id>.csv              # ID,FASTA,DB; fluscan's run_name is <run_id>
<analysis_output_dir>/<run_id>/<run_id>_<repo>.nextflow.log         # one per pipeline
<analysis_output_dir>/<run_id>/<repo>-<minor>-output/                 # pipeline --outdir, e.g. fluscan-nf-1.1-output
<analysis_output_dir>/<run_id>/<repo>-<minor>-output/analysis_complete.json   # pipeline finished; fluscan-nf's enables the collection pass
<analysis_work_dir>/work-<run_id>_fluscan_<timestamp>/<repo>/         # nextflow -work-dir, shared by all workflows
<summary_output_dir>/<run_id>/<path>                                # summary_globs matches, at their path under fluscan-nf's outdir
```

The summary folder holds the fluscan-nf files matching `summary_globs`, at the same
relative path (for example `aggregate/sample_ids.csv`,
`<sample_id>/nextclade/<sample_id>_..._final.vcf`), plus `<run_id>_fluscan_status.csv`:

| Column | Meaning |
|--------|---------|
| `run_id`, `FastQID`, `subtype` | From the run summary |
| `sample_id` | fluscan's cleaned sample ID, from its `aggregate/sample_ids.csv`; names the per-sample output folder |
| `db` | Bundle root the isolate ran against |
| `status` | `analysed`, `no_output` (sent to fluscan, no VCF from one or both branches), `skipped_no_db` or `skipped_no_fasta` |
| `paftools_vcfs`, `nextclade_vcfs` | Final VCFs per branch, out of 8 segments |

## Nextcloud transfer

[sync_nextcloud_batches.sh](assets/sync_nextcloud_batches.sh) pulls run directories
from a Nextcloud remote with rclone. Run it from cron:

```cron
*/10 * * * * /usr/bin/flock -n /var/tmp/sync_nextcloud.lock /path/to/sync_nextcloud_batches.sh >> /path/to/sync_nextcloud.log 2>&1
```

Edit `RCLONE`, `REMOTE` and `LOCAL` at the top of the script, or set them in the
environment. `flock -n` makes a run that overlaps the next tick exit rather than
queue behind it.

Each run lists the remote (path and size of every file) and compares it to the
listing saved in `$LOCAL/.remote_listing`. Any change resets the count in
`$LOCAL/.stable_rounds`. Once the listing has been unchanged for `SETTLE_ROUNDS`
consecutive checks (default 2), the upload counts as finished: `rclone copy` runs,
and every run directory without one gets a `transfer_complete.json` holding the
time and its file count. With `*/10` and the default, the remote must stay quiet
for 20 minutes. The listing covers the whole remote, so a new upload in any run
directory delays copying all of them until it settles.

`copy` rather than `bisync` or `sync`: the transfer is one-way, and the marker is
written inside the destination tree. A bidirectional run would push the marker back
to Nextcloud. Nothing checks file contents; a partner who replaces a file in a
run directory after its marker is written will not be noticed.

## Package layout

| Module | Role |
|--------|------|
| `__main__.py` | CLI and daemon scan loop over workflows |
| `config.py` | JSON config loading and defaults |
| `core.py` | `find_runs()` (discovery and gating), `analyze_run()` |
| `pre_analysis.py` | Run summary to sample sheet |
| `analysis.py` | Prepare, build and run each pipeline's `nextflow run` command |
| `post_analysis.py` | Collect fluscan tables, write the status CSV |
| `parsers.py` | CSV helpers |

## Tests

```
PYTHONPATH=. python -m pytest tests
bash tests/test_sync_nextcloud_batches.sh
```
