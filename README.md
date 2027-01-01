# auto-fluscan

Automation wrapper for the [BCCDC-PHL/fluscan-nf](https://github.com/BCCDC-PHL/fluscan-nf)
influenza mutation-analysis pipeline, in its consensus-FASTA mode.

`auto-fluscan` is a small daemon, modelled on
[auto-nfflu](https://github.com/BCCDC-PHL/auto-nfflu). Each scan works through
a list of workflows, each pairing one summary folder with its own output
directory. For each sequencing run in a workflow it:

1. Reads the run folder: one `<FastQID>.consensus.fasta` file or symlink per sample, such
   as the symlinks auto-nfflu writes through
   [nfflu-results-collector](https://github.com/BCCDC-PHL/nfflu-results-collector) or
   files pulled from a partner. Nothing else in the folder is read. A run folder is
   read only once its `input_marker` file exists.
2. Writes a fluscan-nf sample sheet (`ID,FASTA`) of every consensus FASTA, named by the
   file stem.
3. Runs each pipeline in `pipelines`, in order. The default list holds only
   `nextflow run fluscan-nf --samplesheet_input <sheet> --db_dir <db_dir>`; fluscan-nf
   picks each isolate's reference bundle from `db_dir` by its HA and NA.
4. Copies fluscan's run-level tables into a summary folder and writes a per-isolate
   status CSV.

After every workflow, the [VCF groups](#vcf-groups) step merges
consensus VCFs across runs and workflows into line-list groups for each configured
program, such as seasonal and avian, by subtype, then epiweek or another line-list
column, one output per segment and reference. The [VCF to GVF](#vcf-to-gvf) step
converts those groups to GVF for VIRUS-MVP with
[vcftogvf](https://github.com/BCCDC-PHL/vcftogvf). Then any configured
[file collections](#file-collections) concatenate CSV or TSV files, such as
per-sample flumut tables, into one file each.

It uses the same structured-JSON logging as auto-nfflu, and needs pandas, epiweeks,
requests, jinja2 and bcftools. `conda env create -f environment.yml`, run from a checkout, installs
these, auto-fluscan itself and [pyslurm](https://github.com/jpalmer37/pyslurm). It needs fluscan-nf v1.2.0 or later, which
selects bundles from `--db_dir`, lists unanalysed samples in `aggregate/sample_ids.csv`
and runs GenoFLU.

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
| `workflows` | List of workflows to scan, in order. Each has the four required keys below and may set `input_marker` |
| `workflows[].name` | Unique name, used in log events |
| `workflows[].nfflu_summary_dir` | Folder of runs, one `<run_id>/` folder of `*.consensus.fasta` files or symlinks per run, e.g. an auto-nfflu `summary_output_dir` |
| `workflows[].analysis_output_dir` | Unique per workflow: sample sheets, Nextflow logs and pipeline output, one `<run_id>/` folder per run |
| `workflows[].summary_output_dir` | Unique per workflow: collected tables and status CSV, one `<run_id>/` folder per run |
| `workflows[].input_marker` | Overrides the top-level `input_marker` for this workflow, e.g. `transfer_complete.json` for the `cfia_consensus` folders pulled from Nextcloud |
| `db_dir` | Directory of fluscan reference bundles, one per subtype, passed as `--db_dir`. fluscan-nf picks each isolate's bundle; see its `docs/database_bundles.md` |
| `run_id_regex` | Optional filter on run folder names |
| `input_marker` | File a run folder must contain before it is read. Default `symlinks_complete.json`, which auto-nfflu writes after the FASTA symlinks |
| `excluded_runs_list` | Optional file of run IDs to skip, one per line |
| `analysis_work_dir` | Nextflow work directories |
| `delete_work_dir` | Remove the Nextflow work directory after a run |
| `notification` | Optional; see [Notification emails](#notification-emails) |
| `summary_globs` | Glob patterns, relative to fluscan-nf's output directory, for the files copied to the summary folder. A string keeps the match's relative path; an object `{"glob": ..., "dest": ...}` sets it. The defaults give a flat layout; see [Summary layout](#summary-layout) |
| `nextflow_path` | Path to the `nextflow` executable |
| `conda_cache_dir` | Exported as `NXF_CONDA_CACHEDIR` |
| `mamba_always_yes` | Exports `MAMBA_ALWAYS_YES=true`, so mamba creates a pipeline's environment without asking to confirm. Default `true` |
| `singularity_cache_base_dir` | `NXF_SINGULARITY_CACHEDIR` and `NXF_APPTAINER_CACHEDIR` are both `<this>/<name>`, so launches of a pipeline share its images |
| `nextflow_config_path` | Folder of cluster configs: `<repo>_nextflow.config` here (e.g. `fluscan-nf_nextflow.config`) is copied into that pipeline's launch dir as `nextflow.config`. `vcftogvf_nextflow.config` is required |
| `pipeline_base_dir` | Optional: local `<base>/<name>/<version>` checkout. If omitted, the pipeline runs remotely with `-r <version>` |
| `pipelines` | Pipelines to run per run, in order, as in auto-nfflu. Must include `BCCDC-PHL/fluscan-nf` |
| `pipelines[].name`, `version` | `<org>/<repo>` and release tag. The repo part must have a prepare function in `analysis.PREPARE_BY_SHORT_NAME`. vcftogvf is set in `submodule_params.vcf_to_gvf` instead |
| `pipelines[].profile` | Nextflow `-profile`. Default `conda` |
| `pipelines[].nextflow_version` | Exported as `NXF_VER` |
| `pipelines[].parameters` | Passed through as `--flag value` (`null` gives a bare `--flag`), e.g. `merge_flumut_mutations`, `emit_no_mature_vcf` |
| `submodule_params.vcf_group_merge` | [VCF groups](#vcf-groups). Both keys below are required |
| `submodule_params.vcf_group_merge.root` | Existing folder holding one `<program>/` folder per program |
| `submodule_params.vcf_group_merge.programs` | Program name (its folder name) to `{subtype: [grouping, ...]}` or `{subtype: {grouping: options}}`. Each grouping is `epiweek` or a line-list column such as `Nextclade_subclade`. See [Subtypes and groupings](#subtypes-and-groupings) and [Matching values](#matching-values) |
| `submodule_params.vcf_to_gvf` | [VCF to GVF](#vcf-to-gvf). The keys below are required, except `profile` |
| `submodule_params.vcf_to_gvf.name`, `version`, `profile`, `nextflow_version` | As in `pipelines[]`; `name` is `BCCDC-PHL/vcftogvf` |
| `submodule_params.vcf_to_gvf.virus_mvp_config_dir` | Checkout of [VIRUS-MVP-config](https://github.com/BCCDC-PHL/VIRUS-MVP-config). Its `viruses/` folder is passed as `--genome_config_dir` |
| `submodule_params.vcf_to_gvf.output_dir` | Holds one `<program>_<grouping>/` folder per conversion |
| `submodule_params.collect_files` | Optional list of [file collections](#file-collections), each with the keys below |
| `submodule_params.collect_files[].input` | A glob (`**` allowed) or a list of paths. Each must end in `.csv` or `.tsv` |
| `submodule_params.collect_files[].output` | The collected file, ending in `.csv` or `.tsv`. Unique across collections |
| `submodule_params.collect_files[].format` | Optional, `tsv` (default) or `csv`: the delimiter for reading the inputs and writing the output |

Any other top-level key set inside a workflow, such as `db_dir`, overrides it
for that workflow.

A consensus FASTA symlink whose target is missing is left out of the sample sheet
and gets status `skipped_no_fasta` in the status CSV. An isolate that fluscan-nf cannot
match to a `db_dir` bundle, such as influenza B or a subtype with no bundle, is
`unassigned` in the status CSV. A run with nothing to analyse skips every pipeline
and marks each complete.

### Pipeline order

A pipeline runs only after every pipeline before it in the list has completed.
Each writes `analysis_complete.json` into its own output directory on success,
and completed pipelines are skipped. Changing one pipeline's version gives it a
new output directory, so the next scan runs it on every run not excluded by
`run_id_regex` or `excluded_runs_list`. Pipelines after it that already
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

## Notification emails

When `notification.send_notification_emails` is true, each run that finishes
analysis sends an HTML email listing every isolate's row from the status CSV,
with a count per status and a grid of each isolate's Nextclade QC status per
segment. The same transport and config are used by auto-cpo and
the other BCCDC-PHL auto-* tools.

```json
"notification": {
    "system_config_file": "/path/to/notification/config.json",
    "recipient_email_addresses": ["someone@example.org"],
    "send_notification_emails": true
}
```

`system_config_file` holds the notification API settings and credentials, kept out
of the main config. Its keys are merged into `notification`:

```json
{
    "auth_url": "https://notification.service/oauth2/token",
    "email_url": "https://notification.service/email",
    "client_id": "",
    "client_secret": "",
    "sender_email": "do-not-reply@institution.org"
}
```

With emails on, config loading fails if `system_config_file` is missing or any
of these keys or `recipient_email_addresses` is empty. Each email's HTML is also
written to `<analysis_output_dir>/<run_id>/<run_id>_notification_email.html`, before
sending, so a failed send can still be inspected. Send failures are logged as
`email_authentication_failed`, `email_send_failed` or
`send_notification_email_failed` and do not stop the scan; the email is not
retried.

## VCF groups

`auto_fluscan.submodules.vcf_group_merge` runs once per scan, after every workflow.
A scan that stops at a failed run skips it. It also runs by hand with the daemon's
config:

```
python -m auto_fluscan.submodules.vcf_group_merge -c config.json
```

### Inputs

Each program in `programs` has a folder under `root`:

```
<root>/<program>/line_lists/   # line lists are dropped here
<root>/<program>/groups/       # staging folders
<root>/<program>/outputs/      # merged VCFs
```

`root` must exist. When it does not, such as on an unmounted disk, the step logs
`vcf_group_root_not_found` and does nothing. A missing `line_lists/` is created.

A program's line list is the newest `*.csv` in its `line_lists/`: the last by name,
ignoring case, which an ISO date stamp such as `HumanFluA_2026-11-02.csv` makes the
latest. Older files are ignored. A line list needs `FastQID` and `subtype`, plus
`collection_date` (`YYYY-MM-DD`) for `epiweek` and each other grouping column.

- IDs get the same cleaning as fluscan's `sample_id`: a trailing `_consensus` is
  dropped, `_` becomes `-`, and a partner prefix is stripped, so
  `25-7015--WLH25-1607` becomes `WLH25-1607`. Rows with a blank or `NA` ID are
  dropped, and of repeated IDs the last row is kept.
- A row is kept only if its subtype is one of the program's subtypes, ignoring case.
  Its folder is spelled as in `programs` (`H1N1`). Partial calls such as `H5`, and
  subtypes the program does not list, are dropped and counted in the
  `line_list_read` log's `excluded_subtypes`.
- FastQIDs are unique across programs, and every program draws on the same VCFs.

The VCFs are every workflow's `<summary_output_dir>/<run_id>/**/*_nc_final.vcf`, at any depth,
which the default `summary_globs` entry for `*/nextclade/*_final.vcf` collects into `nextclade/`. A cleaned
ID matches a VCF whose name starts `<ID>__`. When two files share a sample, segment
and reference, such as a sample analysed in two runs, the newest by mtime is used and
the others are counted in a `vcf_duplicates_passed_over` warning. `--log-level debug`
adds a `vcf_duplicate_passed_over` line for each one, with its path and the path kept.
Copying an old run's files again gives them a new mtime, so they can win.

Only Nextclade (consensus) VCFs are merged. Pooling counts a sample without the
variant as one reference observation, which would be wrong for read-based VCFs.

`<summary_output_dir>/archive/` is not read, so runs moved there leave their groups.

### Subtypes and groupings

`programs` sets the subtypes each program merges and the groupings each subtype gets:

```json
"programs": {
    "seasonal": {"H1N1": ["epiweek", "Nextclade_subclade"], "H3N2": ["epiweek", "Nextclade_subclade"]},
    "avian": {"H5N1": ["epiweek", "GenoFLU_Genotype"], "H5N2": ["epiweek"]}
}
```

To add a subtype, such as H5N2 for avian:

1. Build its reference bundle and add it to `db_dir`, so new runs analyse it.
2. List it under the program with its groupings.

Runs analysed before step 1 left its isolates `unassigned` and are not
re-run; see [Completed and failed runs](#completed-and-failed-runs) to re-run one.

A subtype's groupings can also be an object keyed by grouping, where each value holds
that grouping's options. `{}` means no options, the same as listing the grouping:

```json
"seasonal": {
    "H1N1": {
        "epiweek": {},
        "outbreak_details": {
            "match": {
                "Pediatric_severe_outcome_Nov2026": "pediatric.*severe.*nov.*2026",
                "Pediatric_severe_outcome_Dec2026": "pediatric.*severe.*dec.*2026"
            },
            "include_other": false
        }
    },
    "H3N2": ["epiweek", "Nextclade_subclade"]
}
```

### Groupings and labels

Each grouping is built every pass, for the subtypes that list it:

- `epiweek` is the CDC (MMWR) week of `collection_date`, Sunday to Saturday, from the
  [epiweeks](https://github.com/dralshehri/epiweeks) package. The label is
  `<year>-epiweek<NN>`, zero-padded so names sort in week order, with the epiweek's
  own year, so 2021-01-01 is `2020-epiweek53`.
- Any other entry is a line-list column whose value is the label. Characters other
  than letters, digits, `.`, `_` and `-` become `_`, and leading dots are dropped, so
  `D1.1` stays `D1.1` and `a/b` becomes `a_b`. The grouping folder name gets the same
  cleaning.

### Matching values

For a free-text column such as `outbreak_details`, `match` maps each label to a regex.
The grouping then holds only those labels, instead of one group per value:

- A cell joins a label when the regex is found anywhere in it, ignoring case. Anchor
  with `^` and `$` to match the whole cell. A cell matching several regexes joins each
  of those groups, so `Pediatric severe outcome_Nov2026; Non-BC` can land in two.
- A label is its group's folder name, so it uses only letters, digits, `.`, `_` and
  `-` and does not start with a dot. It cannot be `other`.
- With `"include_other": true`, cells that match no regex go into an `other` group.
  Blank, `NA` and `unassigned` cells never do. `include_other` needs `match`.
- Values matching no regex are logged as `group_values_unmatched` with their counts,
  so new spellings can be caught and added to a regex.
- `epiweek` takes no options. It always reads `collection_date`.

A label taken out of `match`, or `other` once `include_other` is off, is removed like
any group that leaves its line list (see [Updates and removal](#updates-and-removal)).
Renaming a label removes the old group's outputs and builds them under the new name.

Rows with no group are dropped from that grouping only: a date that does not parse,
or a blank, `NA` or `unassigned` value. A grouping whose column is missing from a
program's line list is skipped for that program and logged as
`group_by_column_missing` with the subtypes affected; its existing outputs are kept.

### Outputs

```
<root>/<program>/groups/<subtype>/<group_by>/<label>/<VCF name> -> matched VCF
<root>/<program>/groups/<subtype>/<group_by>/<label>/sha256.txt                # shasum -a 256 -c sha256.txt checks it
<root>/<program>/outputs/<subtype>/<group_by>/<SEGMENT>/<ref>/<label>.vcf.gz         # one column per sample
<root>/<program>/outputs/<subtype>/<group_by>/<SEGMENT>/<ref>/<label>.pooled.vcf.gz  # one column named <label>
```

For example, `seasonal/outputs/H1N1/epiweek/HA/MW626062.1/2026-epiweek44.pooled.vcf.gz`.
`<ref>` is the VCF name's second `__` token, the segment's reference accession and
its `CHROM`, so each `<SEGMENT>/<ref>/` folder holds one coordinate system. A sample
is in a folder only if it has a VCF for that segment against that reference. When
`db_dir` swaps a subtype's bundle, new results land in a sibling `<ref>/`
folder. Each output has a `.csi` index.

### Updates and removal

Each pass relinks every staging folder to its group's VCFs, across all segments and
references, and hashes them. A group is merged again when the hashes differ from
`sha256.txt`, or when any of its outputs or indexes is missing.

- `sha256.txt` is written only after a merge succeeds, so a failed group is retried
  next pass, and one group's failure does not stop the others.
- New outputs are built in a hidden `.merge-*` folder and moved into place once all
  are indexed.
- A merge deletes the label's outputs from any other `<SEGMENT>/<ref>/` folder under
  its grouping, covering a lost segment and a reference switch, and removes folders
  left empty.

A group whose staging folder exists but that now has no VCFs, or has dropped out of
its line list, has its staging folder and outputs deleted and is logged as
`vcf_group_removed`. It is built again if it returns. Removal covers only the
subtype and grouping pairs in `programs` whose column is in the newest line list, so
a subtype or grouping taken out of `programs` keeps its outputs until they are deleted
by hand. Nothing is deleted for a program whose line list is
missing (`line_list_not_found`) or whose pass finds no group with VCFs
(`vcf_groups_empty`), since that points to a missing file or VCF path.
`vcf_groups_complete` gives each program's group counts per `<subtype>/<grouping>` and the number
of listed samples with no VCF.

### Merging and pooling

Each `<SEGMENT>/<ref>/` folder's VCFs are merged with `bcftools merge -m none`.

- Different ALTs at one position stay on separate rows.
- A sample without a variant has a missing (`.`) genotype.
- Merged `ANN` comes from the first sample carrying the variant. A sample with a
  second change in the same codon can have a different amino acid, so read amino
  acids from the per-sample VCFs.

The pooled VCF has one `FORMAT` column:

- `GT` is `1`.
- `DP`, `AD`, `RO` and `AO` are summed over the folder's samples. A sample without
  the variant counts as one reference observation, so `AO/DP` is the fraction of the
  group's samples with that segment carrying it.
- A sample carrying a different ALT at that position adds nothing.
- `QR`, `QA`, `GL` and `GQ` are copied from the first carrier.
- `INFO` is left as merged, so `INFO/AF` stays at 1.
- A sample carrying a deletion over an SNV's position still counts as reference
  at that SNV.

## VCF to GVF

`auto_fluscan.submodules.vcf_to_gvf` runs once per scan, after the VCF group merge, and
converts the pooled VCFs of every program and grouping in `vcf_group_merge.programs`.
Each program and grouping is one vcftogvf run. It also runs by hand, with `--dry-run` to
log the commands only:

```
python -m auto_fluscan.submodules.vcf_to_gvf -c config.json
```

vcftogvf is launched like fluscan-nf, with `vcftogvf_nextflow.config` from
`nextflow_config_path` copied into its launch folder, so its tasks go to the cluster
that file names. The step refuses to run without the file.
`assets/config/vcftogvf_nextflow.config` is an example for Slurm.

```
<output_dir>/<program>_<grouping>/samplesheets/<program>_<grouping>.csv
<output_dir>/<program>_<grouping>/<program>_<grouping>_vcftogvf.nextflow.log
<output_dir>/<program>_<grouping>/vcftogvf-<minor>-output/vcf2gvf/<label>_<subtype>_<segment>.gvf
```

For example, `seasonal_epiweek/vcftogvf-1.0-output/vcf2gvf/2026-epiweek44_H1N1_HA.gvf`.
Labels in `outbreak_details` get an `outbreak_` prefix.

- A conversion is skipped while its pooled VCFs, its settings and the
  `genome_config.json` files are unchanged and every GVF exists. Otherwise it runs with
  `-resume` from `<analysis_work_dir>/work-<program>_<grouping>_vcftogvf`, which is kept,
  so only the groups that changed are converted.
- The GVFs of a group the merge removed are deleted and logged as `gvf_removed`. Nothing
  is deleted for a program with no pooled VCFs at all (`vcf_to_gvf_inputs_not_found`),
  since that points to a missing disk.
- A pooled VCF with no variants gets no GVF and is logged in `gvf_groups_without_variants`.
- A failed conversion is logged and tried again next scan.
- GVF names leave out the reference. A group with one segment on two references fails
  with `Two references for <name>`, and that conversion's GVFs are left as they are. Move
  the runs on the old reference to `archive/` when `db_dir` swaps a bundle.
- Every reference needs a `genome_config.json` in VIRUS-MVP-config. vcftogvf stops the
  whole conversion if one is missing.

## File collections

Each entry in `submodule_params.collect_files` concatenates CSV or TSV files into one
output with a single header. Collections run once per scan, after the VCF to GVF step,
and are skipped when a scan stops at a failed run. They also run by hand:

```
python -m auto_fluscan.submodules.collect_files -c config.json
```

```json
"collect_files": [
    {"input": "/path/to/fluscan/*/summary/*/flumut/*_flumut_mutations.tsv",
     "output": "/path/to/collected/flumut_mutations.tsv"},
    {"input": "/path/to/fluscan/*/summary/*/genoflu_summary.tsv",
     "output": "/path/to/collected/genoflu_summary.tsv"},
    {"input": ["/path/to/run1_lineage.csv", "/path/to/run2_lineage.csv"],
     "output": "/path/to/collected/lineage.csv", "format": "csv"}
]
```

- A glob's matches are read in sorted path order. A list is read in its own order,
  and a listed path that does not exist is logged as `collect_input_missing` and skipped.
  The output is never read as one of its own inputs.
- Rows are copied as they are, with no added columns and no de-duplication.
- Every input must have the same header, in the same column order, as the first.
  A mismatch fails that collection (`collect_files_failed`), keeps its previous
  output, and does not stop the other collections. Zero-byte inputs are skipped.
- With no inputs, the collection logs `collect_files_empty` and keeps any previous output.
- The output is written beside itself to a hidden `.collect-*.tmp` file and then moved into
  place, so a reader never sees a partial file. Its folder is created if missing.
- Only CSV and TSV files are collected. Loading the config fails for an input or output
  that does not end in `.csv` or `.tsv`, which keeps VCFs out.

## Directory conventions

Per workflow:

```
<nfflu_summary_dir>/<run_id>/<FastQID>.consensus.fasta                # input (collector symlinks, or partner files)
<nfflu_summary_dir>/<run_id>/<input_marker>                            # input ready, e.g. symlinks_complete.json
<analysis_output_dir>/<run_id>/samplesheets/<run_id>.csv              # ID,FASTA; fluscan's run_name is <run_id>
<analysis_output_dir>/<run_id>/<run_id>_<repo>.nextflow.log         # one per pipeline
<analysis_output_dir>/<run_id>/<repo>-<minor>-output/                 # pipeline --outdir, e.g. fluscan-nf-1.2-output
<analysis_output_dir>/<run_id>/<repo>-<minor>-output/analysis_complete.json   # pipeline finished; fluscan-nf's enables the collection pass
<analysis_work_dir>/work-<run_id>_fluscan_<timestamp>/<repo>/         # nextflow -work-dir, shared by all workflows
<summary_output_dir>/<run_id>/<path>                                # summary_globs matches, at their path under fluscan-nf's outdir or their dest
```

The summary folder holds the fluscan-nf files matching `summary_globs`, at each entry's
`dest`, plus `<run_id>_fluscan_status.csv`. The defaults give one flat folder per run:

```
<summary_output_dir>/<run_id>/
├── <run_id>_fluscan_status.csv
├── <run_id>_fluscan-nf_nextflow_report.html
├── consensus_qc_summary.tsv  paftools_qc_summary.tsv  nextclade_qc_summary.tsv
├── sample_ids.csv  db_selection.tsv  genoflu_summary.tsv      # from aggregate/
├── nextclade/<sample_id>__..._final.vcf
├── watchlist_hits/<sample_id>_<segment>_<list>_<branch>_watchlist_hits.tsv
├── genoflu/<sample_id>_genoflu.tsv
├── flumut/<sample_id>_flumut_mutations.tsv
├── db_selection/<sample_id>_db_selection.tsv, <sample_id>_db_selection_blastn.tsv
└── qc/<sample_id>_<segment>_coverage_qc.tsv
```

The status CSV has these columns:

| Column | Meaning |
|--------|---------|
| `run_id`, `FastQID` | Run folder name and FASTA file stem |
| `subtype` | Subtype fluscan-nf detected, from `aggregate/db_selection.tsv`; blank unless `selection_status` is `assigned` |
| `sample_id` | fluscan's cleaned sample ID, from its `aggregate/sample_ids.csv`; names the per-sample output folder |
| `db` | Bundle fluscan-nf ran the isolate against, from `aggregate/sample_ids.csv`; blank when not analysed |
| `selection_status` | fluscan-nf's bundle selection result from `aggregate/db_selection.tsv`; see [`selection_status`](#selection_status) |
| `status` | The isolate's outcome in auto-fluscan; see [`status`](#status) |
| `paftools_vcfs`, `nextclade_vcfs` | Final VCFs per branch, out of 8 segments |
| `<segment>_status`, `<segment>_reasons`, `<segment>_coverage_pct` | Nextclade QC for each segment, in the order PB2, PB1, PA, HA, NP, NA, M, NS, copied from fluscan-nf's `aggregate/nextclade_qc_summary.tsv`; see [segment QC](#segment-qc). `coverage_pct` is the percentage of the reference covered by called (non-N) bases: `NA` when the segment did not align, blank when it is `MISSING` or Nextclade did not run on the isolate |

### Summary layout

A `summary_globs` entry is either a glob string, whose matches keep their path under
fluscan-nf's outdir, or an object that sets where its matches go in the run's summary
folder, leaving fluscan-nf's own layout unchanged:

```json
"summary_globs": [
    {"glob": "aggregate/sample_ids.csv", "dest": "{name}"},
    {"glob": "*/watchlist/*/*_watchlist_hits.tsv", "dest": "watchlist_hits/{name}"},
    {"glob": "*/qc/*_coverage_qc.tsv", "dest": "{0}/{name}"}
]
```

`dest` is a path relative to `<summary_output_dir>/<run_id>/`. Its placeholders come
from the match's path under fluscan-nf's outdir: `{name}` is the file name, `{path}` the
whole relative path (what a plain string uses), and `{0}`, `{1}`, ... its components, so
`{0}` is the sample folder for per-sample files. Above, `sample_ids.csv` lands at the top
of the run folder, every sample's watchlist hits share one `watchlist_hits/` folder, and
coverage QC TSVs sit in a per-sample folder without `qc/`. File names start with the
sample ID, so dropping the sample folder keeps them unique.

- `load_config` rejects a `dest` with an unknown placeholder, an absolute path or `..`.
- When two matches map to one path, the first (in `summary_globs` order, then sorted)
  is copied and the other is logged as `collect_dest_collision`.
- The VCF group merge finds `*_nc_final.vcf` at any depth, and takes the sample from the
  file name, so moving the VCFs does not change it.
- `collect_files` inputs that glob summary paths, such as `*/summary/*/flumut/...` in
  `config-template.json`, must follow the `dest` chosen here.

### Status values

#### `status`

| Value | Meaning |
|-------|---------|
| `analysed` | fluscan-nf wrote at least one paftools and one Nextclade final VCF |
| `no_output` | Sent to fluscan-nf, but one or both branches wrote no final VCF. Includes an isolate fluscan-nf dropped at consensus preparation, which is then missing from `sample_ids.csv` |
| `unassigned` | fluscan-nf chose no bundle, so neither branch ran; `selection_status` says why |
| `skipped_no_fasta` | The consensus FASTA symlink is broken, so the isolate was not sent to fluscan-nf |

#### `selection_status`

fluscan-nf BLASTs each sample's HA and NA against every bundle in `--db_dir` and checks
these in order; the first that applies is the value.

| Value | Meaning |
|-------|---------|
| `missing_segment` | The consensus has no HA or no NA |
| `no_hit` | HA or NA has no BLAST hit in any bundle |
| `disagree` | The top HA and top NA hits are in different bundles |
| `below_threshold` | Both top hits are in one bundle, but one is under `--db_select_min_identity` (default 75%) or `--db_select_min_coverage` (default 0.5) |
| `assigned` | Both top hits are in one bundle and pass both cutoffs; that bundle is `db` |
| blank | The sample did not go through selection: its bundle came from a samplesheet `DB` cell or `--db`, fluscan-nf is older than v1.2.0, or the isolate was not sent to fluscan-nf |

#### Segment QC

`<segment>_status`:

| Value | Meaning |
|-------|---------|
| `PASS` | No QC reasons; final VCF written |
| `WARN` | Only reason is `coverage`; final VCF still written |
| `FAIL` | `not_aligned`, `frameshift` or `stop_codons`, possibly with `coverage`; no final VCF for this segment |
| `MISSING` | Nextclade ran on the sample, but this segment is not in its consensus |
| blank | Nextclade did not run on the isolate; `status` says why |

`<segment>_reasons` is comma-separated, e.g. `stop_codons,coverage`:

| Value | Meaning |
|-------|---------|
| `coverage` | Called bases cover less than `--consensus_coverage_pass_pct` (default 90) percent of the reference |
| `not_aligned` | Nextclade could not align the segment |
| `frameshift` | Nextclade's frameshift QC is `mediocre` or `bad` |
| `stop_codons` | Nextclade's stop-codon QC is `bad` |
| `not_in_consensus` | Goes with `MISSING` |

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
listing the previous run saved in `$LOCAL/.remote_listing`. An unchanged listing is
the upload-finished signal, so the cron interval sets how long the remote must stay
quiet before anything is copied: `*/10` requires ten to twenty minutes with no file
added or grown. Only then does `rclone copy` run, and every run directory without
one gets a `transfer_complete.json` holding the time and its file count. There is
no manifest to verify against, so a run marked while the uploader was paused stays
marked; set the cron interval longer than the uploader's longest gap between files.
The listing covers the whole remote, so a new upload in any run directory delays
copying all of them until it settles. Point a workflow's `nfflu_summary_dir` at
`$LOCAL` with `"input_marker": "transfer_complete.json"`, as the `cfia_consensus`
workflow in `config-template.json` does, so it waits for the marker.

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
| `post_analysis.py` | Collect fluscan tables, write the status CSV, start the VCF group merge and file collections |
| `notification.py` | Run-complete email through the MCMS notification API; HTML template in `templates/` |
| `parsers.py` | CSV helpers |
| `submodules/vcf_group_merge.py` | VCF groups |
| `submodules/vcf_to_gvf.py` | VCF to GVF |
| `submodules/collect_files.py` | File collections |

## Tests

```
PYTHONPATH=. python -m pytest tests
bash tests/test_sync_nextcloud_batches.sh
```

The end-to-end VCF group tests are skipped when `bcftools` is not on `PATH`.
