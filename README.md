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

After every workflow, the optional [VCF groups](#vcf-groups) step merges
consensus VCFs across runs by subtype, then epiweek or another line-list column.

The core uses the Python standard library only, and the same structured-JSON
logging as auto-nfflu. The VCF groups step also needs pandas, epiweeks and
bcftools (all in `environment.yml`). It needs fluscan-nf v1.1.0 or later, which
reads the `DB` column.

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
| `submodule_params.vcf_group_merge` | Optional; its presence turns on [VCF groups](#vcf-groups). The four path keys below are required |
| `submodule_params.vcf_group_merge.group_by` | `epiweek` (default), or a line-list column whose value names the group, e.g. `genotype` |
| `submodule_params.vcf_group_merge.line_list_dir` | Directory of line-list CSVs |
| `submodule_params.vcf_group_merge.vcf_glob` | Absolute glob for the VCFs to group (`**` matches any depth), e.g. every workflow's `*/*/nextclade/*_nc_final.vcf` under its summary dir |
| `submodule_params.vcf_group_merge.groups_dir` | Group folders of VCF symlinks |
| `submodule_params.vcf_group_merge.output_dir` | Merged VCFs |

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

## VCF groups

`auto_fluscan.submodules.vcf_group_merge` runs once per scan, after every workflow,
when `submodule_params.vcf_group_merge` is set. A scan that stops at a failed run
skips it. It also runs by hand:

```
python -m auto_fluscan.submodules.vcf_group_merge --line-list-dir DIR --vcf-glob GLOB --groups-dir DIR --output-dir DIR [--group-by COLUMN]
```

Line lists are every `*.csv` in `line_list_dir`, with columns `FastQID`,
`subtype`, and `collection_date` (`YYYY-MM-DD`) or the `group_by` column; other
columns are ignored.

- Files are read in name order. When an ID appears more than once, the last row
  wins, so a dated suffix such as `AvianFluA_2026-10-14.csv` lets the newest list
  win. IDs whose rows disagree on group or subtype are logged.
- Rows with a blank or `NA` ID, or no group (a date that does not parse, or a
  blank or `NA` column value), are dropped.
- Only H1N1, H3N2 and H5N1 (any case) are kept. Partial calls such as `H5` are
  dropped, with counts logged.
- The epiweek is the CDC (MMWR) week, Sunday to Saturday, from the
  [epiweeks](https://github.com/dralshehri/epiweeks) package. Its year is the
  epiweek's own, so 2021-01-01 is `2020-epiweek53`.
- With `group_by` set to a column, its value is the label: characters other
  than letters, digits, `.`, `_` and `-` become `_`, and leading dots are
  dropped, so `D1.1` stays `D1.1` and `a/b` becomes `a_b`. Groups are
  `<subtype>/<value>`. Each grouping must have its own `groups_dir` and
  `output_dir`: folders of another grouping count as emptied groups and are
  deleted. A sample whose value changes, such as a Nextclade reclassification,
  leaves its old group and joins the new one. Both are merged again, or the old
  group is deleted if that leaves it with no VCFs.

Line-list IDs get the same cleaning as fluscan's `sample_id`: a trailing
`_consensus` is dropped, `_` becomes `-`, and a partner prefix is stripped, so
`25-7015--WLH25-1607` becomes `WLH25-1607`. A cleaned ID matches a VCF whose name
starts `<ID>__`.

`vcf_glob` must match consensus-derived VCFs (`*_nc_final.vcf` or
`*_paf_final.vcf`). Pooling counts a sample without the variant as one reference
observation, which is wrong for read-based VCFs.

When two matches share a sample and segment, such as a sample analysed in two runs,
the file with the newest mtime is used and the others are logged as
`vcf_duplicates_passed_over`. The choice is per segment, so if a rerun produced only
some segments, the sample's other segments still come from the older run. Copying an
old run's files again gives them a new mtime, so they can win.

`<label>` is `<year>-epiweek<NN>`, zero-padded so names sort in week order, or the
cleaned column value:

```
<groups_dir>/<subtype>/<label>/<VCF name> -> matched VCF
<groups_dir>/<subtype>/<label>/sha256.txt                    # shasum -a 256 -c sha256.txt checks it
<output_dir>/<subtype>/<label>.vcf.gz                        # one column per sample
<output_dir>/<subtype>/<label>.pooled.vcf.gz                 # one column named <label>
<output_dir>/<subtype>/by_segment/<label>.pooled_<SEGMENT>.vcf.gz
```

Each output has a `.csi` index. Each pass relinks every group folder to its VCFs
and hashes them. A group is merged again when the hashes differ from
`sha256.txt`, or when any of its outputs or indexes is missing. `sha256.txt` is
written only after a merge succeeds, so a failed group is retried next pass, and one
group's failure does not stop the others. A merge removes the per-segment VCF of any
segment the group no longer has. New outputs are built in a hidden `.merge-*` folder
beside the final files and moved into place once all are indexed. Samples with no
VCF are counted in `vcf_groups_complete`. A group with no VCFs at all gets no folder.

A group with a folder that now has no VCFs, or has dropped out of the line lists, has
its folder and outputs deleted and is logged as `vcf_group_removed`. It is built
again if it returns. Nothing is deleted on a pass where no group has VCFs, since that
points to a missing line list or VCF path.

The merge joins each sample's segment VCFs (`bcftools concat`), runs `bcftools
merge -m none`, and sorts the result with contigs in segment order (PB2, PB1, PA,
HA, NP, NA, M, NS).

- Different ALTs at one position stay on separate rows.
- A sample without a variant has a missing (`.`) genotype.
- Merged `ANN` comes from the first sample carrying the variant. A sample with a
  second change in the same codon can have a different amino acid, so read amino
  acids from the per-sample VCFs.

The pooled VCF has one `FORMAT` column per group:

- `GT` is `1`.
- `DP`, `AD`, `RO` and `AO` are summed over the samples. A sample with that segment
  but without the variant counts as one reference observation, so `AO/DP` is the
  fraction of the group's samples carrying it.
- A sample missing the segment, or carrying a different ALT at that position, adds
  nothing.
- `QR`, `QA`, `GL` and `GQ` are copied from the first carrier.
- `INFO` is left as merged, so `INFO/AF` stays at 1.
- A sample carrying a deletion over an SNV's position still counts as reference
  at that SNV.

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

## Package layout

| Module | Role |
|--------|------|
| `__main__.py` | CLI and daemon scan loop over workflows |
| `config.py` | JSON config loading and defaults |
| `core.py` | `find_runs()` (discovery and gating), `analyze_run()` |
| `pre_analysis.py` | Run summary to sample sheet |
| `analysis.py` | Prepare, build and run each pipeline's `nextflow run` command |
| `post_analysis.py` | Collect fluscan tables, write the status CSV, start the VCF group merge |
| `parsers.py` | CSV helpers |
| `submodules/vcf_group_merge.py` | VCF groups |

## Tests

```
PYTHONPATH=. python -m pytest tests
```

The end-to-end VCF group tests are skipped when `bcftools` is not on `PATH`.
