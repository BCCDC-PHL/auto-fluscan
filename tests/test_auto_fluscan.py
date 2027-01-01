import json
import os
import shutil

import pytest

from auto_fluscan import analysis, config as config_module, core, parsers, post_analysis, pre_analysis
from auto_fluscan.__main__ import scan_once

RUN_ID = "260220_TEST"


def _config(tmp_path):
    """A config with one workflow, carrying that workflow's resolved keys so core functions can take it directly."""
    return {
        "workflows": [{"name": "test", "nfflu_summary_dir": str(tmp_path / "nfflu_summary"),
                       "analysis_output_dir": str(tmp_path / "analysis"), "summary_output_dir": str(tmp_path / "summary")}],
        "name": "test",
        "nfflu_summary_dir": str(tmp_path / "nfflu_summary"),
        "analysis_output_dir": str(tmp_path / "analysis"),
        "summary_output_dir": str(tmp_path / "summary"),
        "db_dir": "/refs/db_dir",
        "run_id_regex": None,
        "excluded_runs": [],
        "input_marker": "symlinks_complete.json",
        "analyze_runs_in_reverse_order": True,
        "analysis_work_dir": str(tmp_path / "work"),
        "delete_work_dir": True,
        "nextflow_path": "nextflow",
        "nextflow_config_path": str(tmp_path / "nextflow_configs"),
        "conda_cache_dir": str(tmp_path / "conda"),
        "singularity_cache_base_dir": str(tmp_path / "singularity"),
        "summary_globs": config_module.DEFAULTS["summary_globs"],
        "pipelines": [{"name": "BCCDC-PHL/fluscan-nf", "version": "v1.1.0",
                       "nextflow_version": "24.10.6",
                       "parameters": {"merge_flumut_mutations": None}}],
        "submodule_params": {
            "vcf_group_merge": {"root": str(tmp_path / "vcf_groups"), "programs": {"seasonal": {"H1N1": ["epiweek"]}}},
            "vcf_to_gvf": {"name": "BCCDC-PHL/vcftogvf", "version": "v1.0.0", "nextflow_version": "24.10.6",
                           "virus_mvp_config_dir": str(tmp_path / "mvp_config"), "output_dir": str(tmp_path / "gvf")},
        },
    }


def _fluscan_dir(config, run_id):
    return analysis.pipeline_output_dir(config, run_id, core.fluscan_pipeline(config))


def _summary_folder(tmp_path, summary_dir_name="nfflu_summary"):
    """A run folder of consensus FASTA symlinks, S4's broken, plus a file that is not a consensus FASTA."""
    run_dir = tmp_path / summary_dir_name / RUN_ID
    run_dir.mkdir(parents=True)
    for fastq_id in ("S1", "25-7015--WLH25-1607", "S3", "S4"):
        target = tmp_path / f"{fastq_id}.consensus.fasta"
        if fastq_id != "S4":
            target.write_text(">x_HA\nACGT\n")
        os.symlink(target, run_dir / f"{fastq_id}.consensus.fasta")
    (run_dir / f"{RUN_ID}_run_summary.csv").write_text("ignored\n")
    (run_dir / "symlinks_complete.json").write_text("{}\n")
    (tmp_path / summary_dir_name / "not_a_run").mkdir()


def test_samplesheet_and_status(tmp_path):
    config = _config(tmp_path)
    _summary_folder(tmp_path)

    runs = list(core.find_runs(config))
    assert [r["run_id"] for r in runs] == [RUN_ID]
    run = runs[0]

    isolates = pre_analysis.write_samplesheet(config, run)
    assert {i["FastQID"]: i["status"] for i in isolates} == {
        "S1": "queued", "25-7015--WLH25-1607": "queued", "S3": "queued", "S4": "skipped_no_fasta",
    }
    sheet = parsers.read_csv(run["samplesheet_path"])
    assert os.path.basename(run["samplesheet_path"]) == f"{RUN_ID}.csv"
    assert list(sheet[0]) == ["ID", "FASTA"]
    assert [r["ID"] for r in sheet] == ["25-7015--WLH25-1607", "S1", "S3"]
    assert all(os.path.exists(r["FASTA"]) for r in sheet)

    fluscan = core.fluscan_pipeline(config)
    command = analysis.build_pipeline_command(config, analysis.prepare_fluscan(config, fluscan, run, run["output_dir"]), run)
    assert run["output_dir"].endswith(os.path.join(RUN_ID, "fluscan-nf-1.1-output"))
    assert command[command.index("--samplesheet_input") + 1] == run["samplesheet_path"]
    assert command[command.index("--db_dir") + 1] == "/refs/db_dir"
    assert command[command.index("--outdir") + 1] == run["output_dir"]
    assert command[command.index("-work-dir") + 1] == os.path.join(run["work_dir"], "fluscan-nf")
    assert "--fasta_input" not in command and "--db" not in command
    assert command[-1] == "--merge_flumut_mutations"

    env = analysis.prep_environment(config, fluscan, run)
    assert env["NXF_SINGULARITY_CACHEDIR"] == env["NXF_APPTAINER_CACHEDIR"] == str(tmp_path / "singularity" / "BCCDC-PHL" / "fluscan-nf")
    assert env["NXF_CONDA_CACHEDIR"] == config["conda_cache_dir"] and env["NXF_VER"] == "24.10.6"
    assert analysis.prep_environment({**config, "mamba_always_yes": True}, fluscan, run)["MAMBA_ALWAYS_YES"] == "true"

    # Fake fluscan output: S1 produced both branches, the H1N1 isolate nothing, and S3 had no bundle.
    aggregate = os.path.join(run["output_dir"], "aggregate")
    os.makedirs(aggregate)
    parsers.write_csv([{"input_id": "S1", "sample_id": "S1", "db": "chicken2021"},
                       {"input_id": "25-7015--WLH25-1607", "sample_id": "WLH25-1607", "db": "wisconsin588"},
                       {"input_id": "S3", "sample_id": "S3", "db": ""}],
                      os.path.join(aggregate, "sample_ids.csv"))
    parsers.write_csv([{"sample_id": s, "status": status, "subtype": subtype} for s, status, subtype in
                       (("S1", "assigned", "H5N1"), ("S3", "no_hit", ""), ("WLH25-1607", "assigned", "H1N1"))],
                      os.path.join(aggregate, "db_selection.tsv"), delimiter="\t")
    # S1's PA is absent from its consensus, so Nextclade has no row for it.
    parsers.write_csv([{"sample_id": "S1", "segment": segment, "status": status, "reasons": reasons, "coverage_pct": coverage}
                       for segment, status, reasons, coverage in (
                           ("PB2", "FAIL", "not_aligned", "NA"), ("PB1", "FAIL", "stop_codons,coverage", "72.418"),
                           ("HA", "WARN", "coverage", "85.000"), ("NP", "PASS", "", "100.000"),
                           ("NA", "PASS", "", "100.000"), ("M", "PASS", "", "100.000"), ("NS", "PASS", "", "99.954"))],
                      os.path.join(aggregate, "nextclade_qc_summary.tsv"), delimiter="\t")
    for branch in ("paftools", "nextclade"):
        os.makedirs(os.path.join(run["output_dir"], "S1", branch))
        open(os.path.join(run["output_dir"], "S1", branch, f"S1__ref__H5N1__HA_{branch}_final.vcf"), "w").close()
    os.makedirs(os.path.join(run["output_dir"], "S1", "watchlist", "nai"))
    for tag in ("pf", "nc"):
        open(os.path.join(run["output_dir"], "S1", "watchlist", "nai", f"S1_HA_nai_{tag}_watchlist_hits.tsv"), "w").close()

    post_analysis.collect_results(config, run, isolates)
    summary_dir = os.path.join(config["summary_output_dir"], RUN_ID)
    for rel_path in ("sample_ids.csv", "db_selection.tsv", "nextclade_qc_summary.tsv", "nextclade/S1__ref__H5N1__HA_nextclade_final.vcf",
                     "watchlist_hits/S1_HA_nai_nc_watchlist_hits.tsv", "watchlist_hits/S1_HA_nai_pf_watchlist_hits.tsv"):
        assert os.path.exists(os.path.join(summary_dir, rel_path))
    assert not os.path.exists(os.path.join(summary_dir, "S1/paftools/S1__ref__H5N1__HA_paftools_final.vcf"))
    status = parsers.read_csv(os.path.join(summary_dir, f"{RUN_ID}_fluscan_status.csv"))
    assert {r["FastQID"]: (r["sample_id"], r["subtype"], r["db"], r["selection_status"], r["status"]) for r in status} == {
        "S1": ("S1", "H5N1", "chicken2021", "assigned", "analysed"),
        "25-7015--WLH25-1607": ("WLH25-1607", "H1N1", "wisconsin588", "assigned", "no_output"),
        "S3": ("S3", "", "", "no_hit", "unassigned"),
        "S4": ("", "", "", "", "skipped_no_fasta"),
    }
    by_id = {r["FastQID"]: r for r in status}
    assert [(segment, *(by_id["S1"][f"{segment}_{field}"] for field in ("status", "reasons", "coverage_pct")))
            for segment in post_analysis.SEGMENTS] == [
        ("PB2", "FAIL", "not_aligned", "NA"), ("PB1", "FAIL", "stop_codons,coverage", "72.418"),
        ("PA", "MISSING", "not_in_consensus", ""), ("HA", "WARN", "coverage", "85.000"),
        ("NP", "PASS", "", "100.000"), ("NA", "PASS", "", "100.000"), ("M", "PASS", "", "100.000"),
        ("NS", "PASS", "", "99.954"),
    ]
    assert all(by_id["S3"][f"{segment}_status"] == "" for segment in post_analysis.SEGMENTS)

    core._write_completion_marker(run, run["output_dir"], isolates)
    assert list(core.find_runs(config)) == []


def _completed_run(tmp_path, monkeypatch):
    """A run whose fluscan-nf succeeded but whose status CSV write raised."""
    config = _config(tmp_path)
    _summary_folder(tmp_path)
    run = next(core.find_runs(config))

    def fake_pipeline(config, pipeline, run, dry_run=False):
        os.makedirs(os.path.join(run["output_dir"], "aggregate"))
        parsers.write_csv([{"input_id": "S1", "sample_id": "S1", "db": "gsgd"}],
                          os.path.join(run["output_dir"], "aggregate", "sample_ids.csv"))
        return True

    def broken_status_csv(*args):
        raise RuntimeError("disk full")

    monkeypatch.setattr(analysis, "run_pipeline", fake_pipeline)
    monkeypatch.setattr(post_analysis, "_write_status_csv", broken_status_csv)
    os.makedirs(run["work_dir"])
    core.analyze_run(config, run)
    monkeypatch.undo()
    return config, run


def test_failed_collection_is_filled_in_later(tmp_path, monkeypatch):
    config, run = _completed_run(tmp_path, monkeypatch)
    summary_dir = os.path.join(config["summary_output_dir"], RUN_ID)
    status_csv = os.path.join(summary_dir, f"{RUN_ID}_fluscan_status.csv")

    assert os.path.exists(os.path.join(run["output_dir"], core.COMPLETION_MARKER_FILENAME))
    assert not os.path.exists(status_csv)
    assert os.path.isdir(run["work_dir"])
    assert list(core.find_runs(config)) == []

    core.collect_missing_results(config)
    assert {r["FastQID"]: r["status"] for r in parsers.read_csv(status_csv)}["S1"] == "no_output"
    assert not os.path.isdir(run["work_dir"])

    # Outputs already on disk are left alone.
    with open(os.path.join(summary_dir, "sample_ids.csv"), "w") as f:
        f.write("kept\n")
    os.remove(status_csv)
    core.collect_missing_results(config)
    assert open(os.path.join(summary_dir, "sample_ids.csv")).read() == "kept\n"
    assert os.path.exists(status_csv)


def test_summary_dest(tmp_path, caplog):
    config = {**_config(tmp_path), "delete_work_dir": False, "summary_globs": [
        {"glob": "*/genoflu/*_genoflu.tsv", "dest": "{name}"},
        {"glob": "*/qc/*_coverage_qc.tsv", "dest": "{0}/coverage.tsv"}]}
    run = {"run_id": RUN_ID, "output_dir": str(tmp_path / "out"), "work_dir": str(tmp_path / "work")}
    for rel_path in ("S1/genoflu/S1_genoflu.tsv", "S2/genoflu/S2_genoflu.tsv", "S1/qc/S1_HA_coverage_qc.tsv", "S1/qc/S1_NA_coverage_qc.tsv"):
        os.makedirs(os.path.dirname(os.path.join(run["output_dir"], rel_path)), exist_ok=True)
        with open(os.path.join(run["output_dir"], rel_path), "w") as f:
            f.write(rel_path)
    post_analysis.collect_results(config, run, [{"status": "queued"}])
    summary_dir = os.path.join(config["summary_output_dir"], RUN_ID)
    assert sorted(os.listdir(summary_dir))[:3] == ["S1", "S1_genoflu.tsv", "S2_genoflu.tsv"]
    assert open(os.path.join(summary_dir, "S1", "coverage.tsv")).read() == "S1/qc/S1_HA_coverage_qc.tsv"
    collision = next(json.loads(r.message) for r in caplog.records if "collect_dest_collision" in r.message)
    assert collision["skipped"] == "S1/qc/S1_NA_coverage_qc.tsv"


def test_failed_run_is_not_retried(tmp_path, caplog):
    config = _config(tmp_path)
    _summary_folder(tmp_path)
    os.makedirs(_fluscan_dir(config, RUN_ID))

    assert list(core.find_runs(config)) == []
    assert "previous_analysis_incomplete" in caplog.text


def test_run_without_input_marker_waits(tmp_path, caplog):
    config = _config(tmp_path)
    _summary_folder(tmp_path)
    os.remove(tmp_path / "nfflu_summary" / RUN_ID / "symlinks_complete.json")
    caplog.set_level("DEBUG")

    assert list(core.find_runs(config)) == []
    assert "input_not_ready" in caplog.text


def test_workflow_input_marker_override(tmp_path):
    config = _config(tmp_path)
    config["input_marker"] = "transfer_complete.json"
    _summary_folder(tmp_path)
    assert list(core.find_runs(config)) == []

    (tmp_path / "nfflu_summary" / RUN_ID / "transfer_complete.json").write_text("{}\n")
    assert [run["run_id"] for run in core.find_runs(config)] == [RUN_ID]


def test_partner_files_are_read_without_a_run_summary(tmp_path):
    config = {**_config(tmp_path), "input_marker": "transfer_complete.json"}
    run_dir = tmp_path / "nfflu_summary" / RUN_ID
    run_dir.mkdir(parents=True)
    for fastq_id in ("24-7712_WIN-AH-2024-FAV-0289-2-1C2d", "24-7716_IP175"):
        (run_dir / f"{fastq_id}.consensus.fasta").write_text(">x_HA\nACGT\n")
    (run_dir / "transfer_complete.json").write_text("{}\n")

    [run] = core.find_runs(config)
    isolates = pre_analysis.write_samplesheet(config, run)

    assert [(i["FastQID"], i["status"]) for i in isolates] == [
        ("24-7712_WIN-AH-2024-FAV-0289-2-1C2d", "queued"), ("24-7716_IP175", "queued")]
    assert [r["ID"] for r in parsers.read_csv(run["samplesheet_path"])] == [
        "24-7712_WIN-AH-2024-FAV-0289-2-1C2d", "24-7716_IP175"]


def test_upstream_change_after_analysis_is_flagged(tmp_path, monkeypatch, caplog):
    config, run = _completed_run(tmp_path, monkeypatch)
    os.utime(os.path.join(run["output_dir"], core.COMPLETION_MARKER_FILENAME), (0, 0))

    assert list(core.find_runs(config)) == []
    assert "upstream_changed_since_analysis" in caplog.text


def test_scan_stops_at_first_failed_run(tmp_path):
    config = _config(tmp_path)
    config["nextflow_path"] = shutil.which("false")
    _summary_folder(tmp_path)
    newer = tmp_path / "nfflu_summary" / "260221_TEST"
    shutil.copytree(tmp_path / "nfflu_summary" / RUN_ID, newer, symlinks=True)

    scan_once(config)
    assert os.path.exists(_fluscan_dir(config, "260221_TEST"))
    assert not os.path.exists(_fluscan_dir(config, RUN_ID))


def test_scan_covers_every_workflow(tmp_path, monkeypatch):
    config = _config(tmp_path)
    config["workflows"].append({"name": "nanopore", "nfflu_summary_dir": str(tmp_path / "nanopore_summary"),
                                "analysis_output_dir": str(tmp_path / "nanopore_analysis"), "summary_output_dir": str(tmp_path / "nanopore_summary_out")})
    _summary_folder(tmp_path)
    _summary_folder(tmp_path, "nanopore_summary")
    monkeypatch.setattr(analysis, "run_pipeline", lambda config, pipeline, run, dry_run=False: True)

    scan_once(config)
    for workflow in config["workflows"]:
        analysis_dir = os.path.join(workflow["analysis_output_dir"], RUN_ID)
        assert os.path.exists(os.path.join(analysis_dir, "fluscan-nf-1.1-output", core.COMPLETION_MARKER_FILENAME))
        assert os.path.exists(os.path.join(workflow["summary_output_dir"], RUN_ID, f"{RUN_ID}_fluscan_status.csv"))
        sheet = parsers.read_csv(os.path.join(analysis_dir, "samplesheets", f"{RUN_ID}.csv"))
        assert all(r["FASTA"].startswith(workflow["nfflu_summary_dir"]) for r in sheet)


def test_pipelines_run_in_order_and_stop_at_a_failure(tmp_path, monkeypatch, caplog):
    config = _config(tmp_path)
    config["pipelines"].insert(0, {"name": "BCCDC-PHL/tiny-nf", "version": "v0.1.0",
                                   "nextflow_version": "24.10.6", "parameters": {}})
    monkeypatch.setitem(analysis.PREPARE_BY_SHORT_NAME, "tiny-nf", analysis.prepare_fluscan)
    _summary_folder(tmp_path)
    calls = []

    def fake_pipeline(config, pipeline, run, dry_run=False):
        calls.append(analysis.short_name(pipeline))
        os.makedirs(analysis.pipeline_output_dir(config, run["run_id"], pipeline))
        return analysis.short_name(pipeline) != "tiny-nf"

    monkeypatch.setattr(analysis, "run_pipeline", fake_pipeline)
    scan_once(config)
    assert calls == ["tiny-nf"]
    assert list(core.find_runs(config)) == []
    assert "previous_analysis_incomplete" in caplog.text

    shutil.rmtree(os.path.join(config["analysis_output_dir"], RUN_ID, "tiny-nf-0.1-output"))
    calls.clear()
    monkeypatch.setattr(analysis, "run_pipeline", lambda config, pipeline, run, dry_run=False: calls.append(analysis.short_name(pipeline)) or True)
    scan_once(config)
    assert calls == ["tiny-nf", "fluscan-nf"]
    for name in ("tiny-nf-0.1-output", "fluscan-nf-1.1-output"):
        assert os.path.exists(os.path.join(config["analysis_output_dir"], RUN_ID, name, core.COMPLETION_MARKER_FILENAME))


def test_config_rejects_unsupported_pipelines(tmp_path):
    config = {key: value for key, value in _config(tmp_path).items() if key in config_module.REQUIRED_KEYS}
    config_path = tmp_path / "config.json"
    for pipelines in ([{"name": "BCCDC-PHL/unknown-nf"}], []):
        config_path.write_text(json.dumps({**config, "pipelines": pipelines}))
        with pytest.raises(ValueError):
            config_module.load_config(str(config_path))


def test_config_rejects_shared_output_dirs(tmp_path):
    config = {key: value for key, value in _config(tmp_path).items() if key in config_module.REQUIRED_KEYS}
    second = {**config["workflows"][0], "name": "nanopore", "analysis_output_dir": str(tmp_path / "nanopore_analysis")}
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps({**config, "workflows": config["workflows"] + [second]}))
    with pytest.raises(ValueError, match="summary_output_dir"):
        config_module.load_config(str(config_path))


def test_config_rejects_bad_summary_dest(tmp_path):
    config = {key: value for key, value in _config(tmp_path).items() if key in config_module.REQUIRED_KEYS}
    config_path = tmp_path / "config.json"
    for dest in ("../{name}", "{5}", "{sample}"):
        config_path.write_text(json.dumps({**config, "summary_globs": [{"glob": "*/genoflu/*.tsv", "dest": dest}]}))
        with pytest.raises(ValueError, match="summary_globs"):
            config_module.load_config(str(config_path))


def test_config_requires_db_dir(tmp_path):
    config = {key: value for key, value in _config(tmp_path).items() if key in config_module.REQUIRED_KEYS and key != "db_dir"}
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps(config))
    with pytest.raises(KeyError, match="db_dir"):
        config_module.load_config(str(config_path))


def test_config_merges_notification_system_config(tmp_path):
    config = {key: value for key, value in _config(tmp_path).items() if key in config_module.REQUIRED_KEYS}
    system_config = {"auth_url": "https://auth", "email_url": "https://email", "client_id": "id",
                     "client_secret": "secret", "sender_email": "noreply@example.org"}
    system_config_path = tmp_path / "notification.json"
    system_config_path.write_text(json.dumps(system_config))
    notification = {"system_config_file": str(system_config_path),
                    "recipient_email_addresses": ["someone@example.org"], "send_notification_emails": True}
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps({**config, "notification": notification}))
    assert config_module.load_config(str(config_path))["notification"] == {**notification, **system_config}

    system_config_path.write_text(json.dumps({**system_config, "client_secret": ""}))
    with pytest.raises(KeyError, match="notification.client_secret"):
        config_module.load_config(str(config_path))

    system_config_path.unlink()
    with pytest.raises(FileNotFoundError):
        config_module.load_config(str(config_path))
