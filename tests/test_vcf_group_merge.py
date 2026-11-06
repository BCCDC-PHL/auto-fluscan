import json
import os
import shutil
import subprocess

import pytest

from auto_fluscan import config as config_module, post_analysis
from auto_fluscan.__main__ import scan_once
from auto_fluscan.submodules import vcf_group_merge as vgm

from test_auto_fluscan import _config

FMT = "GT:DP:AD:RO:QR:AO:QA:GL:GQ"
HIT = "1:1:0,1:0:0:1:60:-6,0:60"
MISS = ".:.:.:.:.:.:.:.:."
HEADER = """##fileformat=VCFv4.2
##contig=<ID={contig},length=100>
##INFO=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype">
##FORMAT=<ID=DP,Number=1,Type=Integer,Description="Depth">
##FORMAT=<ID=AD,Number=R,Type=Integer,Description="Allele depths">
##FORMAT=<ID=RO,Number=1,Type=Integer,Description="Reference count">
##FORMAT=<ID=QR,Number=1,Type=Integer,Description="Reference quality">
##FORMAT=<ID=AO,Number=A,Type=Integer,Description="Alternate count">
##FORMAT=<ID=QA,Number=A,Type=Integer,Description="Alternate quality">
##FORMAT=<ID=GL,Number=G,Type=Float,Description="Likelihoods">
##FORMAT=<ID=GQ,Number=1,Type=Integer,Description="Genotype quality">
#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t{sample}
"""
CONTIGS = {"HA": "refHA", "NA": "refNA"}


def _row(chrom, pos, ref, alt, *cells):
    return "\t".join([chrom, str(pos), ".", ref, alt, "60", "PASS", "DP=1", FMT, *cells])


def _vcf(vcf_dir, sample, segment, positions):
    """Write one fluscan-style segment VCF with a G>A carrier call at each position."""
    contig = CONTIGS[segment]
    path = vcf_dir / f"{sample}__{contig}__H1N1__{segment}_nc_final.vcf"
    rows = "".join(_row(contig, pos, "G", "A", HIT) + "\n" for pos in positions)
    path.write_text(HEADER.format(contig=contig, sample=sample) + rows)
    return path


def _line_list(path, rows):
    path.write_text("FastQID,collection_date,subtype\n" + "".join(",".join(r) + "\n" for r in rows))


def test_pool_lines():
    lines = [
        "##fileformat=VCFv4.2",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB\tC",
        _row("seg1", 10, "G", "A", HIT, MISS, MISS),  # B has seg1 -> reference; C lacks seg1 -> skipped
        _row("seg1", 20, "C", "T", HIT, MISS, MISS),  # B carries the other ALT at 20 -> not reference
        _row("seg1", 20, "C", "A", MISS, HIT, MISS),
        _row("seg1", 30, "T", "C", "1:1:0,1:0:5:1:30:-3.5,0:30", HIT, MISS),  # QR/QA/GL/GQ from the first carrier
    ]
    out = list(vgm.pool_lines(lines, {"A": {"seg1"}, "B": {"seg1"}, "C": {"seg2"}}, "week"))
    assert out[1].split("\t")[9:] == ["week"]
    assert [line.split("\t")[9] for line in out[2:]] == [
        "1:2:1,1:1:0:1:60:-6,0:60",
        "1:1:0,1:0:0:1:60:-6,0:60",
        "1:1:0,1:0:0:1:60:-6,0:60",
        "1:2:0,2:0:5:2:30:-3.5,0:30",
    ]


def test_read_line_lists(tmp_path, caplog):
    caplog.set_level("INFO")
    _line_list(tmp_path / "list_2026-01-01.csv", [
        ("S1", "2026-03-02", "H1N1"),
        ("S2", "2021-01-01", "h5n1"),
        ("S3", "2026-03-02", "H5"),
        ("NA", "2026-03-02", "NA"),
        ("S4", "NA", "H1N1"),
    ])
    _line_list(tmp_path / "list_2026-02-01.csv", [("S1", "2026-03-09", "H1N1")])

    assert vgm.read_line_lists(tmp_path) == {
        ("h1n1", "2026-epiweek10"): ["S1"],
        ("h5n1", "2020-epiweek53"): ["S2"],
    }
    event = json.loads(next(r.message for r in caplog.records if "line_lists_read" in r.message))
    assert event["invalid_rows"] == 2
    assert event["conflicting_ids"] == ["S1"]
    assert event["excluded_subtypes"] == {"h5": 1}


def test_read_line_lists_by_column(tmp_path, caplog):
    caplog.set_level("INFO")
    (tmp_path / "list.csv").write_text(
        "FastQID,subtype,genotype\nS1,H5N1,D1.1\nS2,H5N1,B3.13\nS3,H5N1,D1.1\n"
        "S4,H5N1,NA\nS5,H5N1,\nS6,H5N1,a/b\nS7,H5N1,..\n")

    assert vgm.read_line_lists(tmp_path, "genotype") == {
        ("h5n1", "B3.13"): ["S2"],
        ("h5n1", "D1.1"): ["S1", "S3"],
        ("h5n1", "a_b"): ["S6"],
    }
    event = json.loads(next(r.message for r in caplog.records if "line_lists_read" in r.message))
    assert event["invalid_rows"] == 3


def test_index_vcfs(tmp_path, caplog):
    (tmp_path / "S1__refHA__H1N1__HA_nc_final.vcf").touch()
    (tmp_path / "S1__refM__H1N1__M_paf_final.vcf").touch()
    assert vgm.index_vcfs(str(tmp_path / "*.vcf")) == {
        "S1": {"HA": tmp_path / "S1__refHA__H1N1__HA_nc_final.vcf", "M": tmp_path / "S1__refM__H1N1__M_paf_final.vcf"},
    }

    (tmp_path / "other").mkdir()
    first = tmp_path / "S1__refHA__H1N1__HA_nc_final.vcf"
    second = tmp_path / "other" / "S1__refHA__H1N1__HA_nc_final.vcf"
    second.touch()
    for newer, older in ((first, second), (second, first)):
        os.utime(older, (1000, 1000))
        os.utime(newer, (2000, 2000))
        caplog.clear()
        assert vgm.index_vcfs(str(tmp_path / "**" / "*.vcf"))["S1"]["HA"] == newer
        event = json.loads(next(r.message for r in caplog.records if "vcf_duplicates_passed_over" in r.message))
        assert event["paths"] == [str(older)]


def test_config_requires_vcf_group_merge_keys(tmp_path):
    config = {key: value for key, value in _config(tmp_path).items() if key in config_module.REQUIRED_KEYS}
    config_path = tmp_path / "config.json"
    config_path.write_text(json.dumps({**config, "submodule_params": {"vcf_group_merge": {"line_list_dir": "x"}}}))
    with pytest.raises(KeyError, match="vcf_group_merge.groups_dir"):
        config_module.load_config(str(config_path))


def test_scan_runs_vcf_group_merge_once(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(vgm, "merge_vcf_groups", calls.append)
    config = _config(tmp_path)
    config["workflows"].append({**config["workflows"][0], "name": "nanopore"})

    scan_once(config)
    assert calls == []

    params = {"line_list_dir": "a", "vcf_glob": "b", "groups_dir": "c", "output_dir": "d"}
    scan_once({**config, "submodule_params": {"vcf_group_merge": params}})
    assert calls == [params]


@pytest.fixture
def groups(tmp_path):
    """Two H1N1 weeks: S1 (NA only), S2 and S3 in week 9; S4 alone in week 10."""
    vcf_dir = tmp_path / "vcfs"
    vcf_dir.mkdir()
    _vcf(vcf_dir, "S1", "NA", [5])
    _vcf(vcf_dir, "S2", "HA", [10])
    _vcf(vcf_dir, "S2", "NA", [5])
    _vcf(vcf_dir, "S3", "HA", [20])
    _vcf(vcf_dir, "S3", "NA", [5, 8])
    _vcf(vcf_dir, "S4", "HA", [10])
    _vcf(vcf_dir, "S5", "HA", [10])
    (tmp_path / "line_lists").mkdir()
    _line_list(tmp_path / "line_lists" / "a.csv", [
        ("S1", "2026-03-02", "H1N1"), ("S2", "2026-03-03", "H1N1"),
        ("S3", "2026-03-04", "H1N1"), ("S4", "2026-03-09", "H1N1"),
    ])
    return {
        "line_list_dir": str(tmp_path / "line_lists"),
        "vcf_glob": str(vcf_dir / "*_nc_final.vcf"),
        "groups_dir": str(tmp_path / "groups"),
        "output_dir": str(tmp_path / "merged_vcfs"),
    }


def _records(path, fields):
    out = subprocess.run(["bcftools", "query", "-f", fields, str(path)], capture_output=True, check=True, text=True)
    return out.stdout.splitlines()


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="needs bcftools")
def test_merge_vcf_groups(tmp_path, groups):
    week9, week10 = "h1n1/2026-epiweek09", "h1n1/2026-epiweek10"
    assert vgm.merge_vcf_groups(groups) == [week9, week10]

    group_dir = tmp_path / "groups" / week9
    assert sorted(p.name for p in group_dir.iterdir() if p.is_symlink()) == sorted(
        p.name for p in (tmp_path / "vcfs").glob("S[123]__*"))
    check = subprocess.run(["shasum", "-a", "256", "-c", "sha256.txt"], cwd=group_dir, capture_output=True, text=True)
    assert check.returncode == 0, check.stdout

    out = tmp_path / "merged_vcfs" / "h1n1"
    merged = out / "2026-epiweek09.vcf.gz"
    assert _records(merged, "%CHROM\n") == ["refHA", "refHA", "refNA", "refNA"]
    # S1 has no HA, so the HA rows count S2 and S3 only; all three have NA.
    assert _records(out / "2026-epiweek09.pooled.vcf.gz", "%CHROM:%POS [%GT %DP %AD %RO %AO]\n") == [
        "refHA:10 1 2 1,1 1 1", "refHA:20 1 2 1,1 1 1", "refNA:5 1 3 0,3 0 3", "refNA:8 1 3 2,1 2 1",
    ]
    assert _records(out / "by_segment" / "2026-epiweek09.pooled_NA.vcf.gz", "%CHROM:%POS\n") == ["refNA:5", "refNA:8"]
    assert (out / "by_segment" / "2026-epiweek09.pooled_HA.vcf.gz.csi").exists()

    mtime = merged.stat().st_mtime_ns
    assert vgm.merge_vcf_groups(groups) == []
    assert merged.stat().st_mtime_ns == mtime

    _vcf(tmp_path / "vcfs", "S4", "HA", [10, 30])
    assert vgm.merge_vcf_groups(groups) == [week10]

    _line_list(tmp_path / "line_lists" / "b.csv", [("S5", "2026-03-05", "H1N1")])
    assert vgm.merge_vcf_groups(groups) == [week9]
    assert (group_dir / "S5__refHA__H1N1__HA_nc_final.vcf").is_symlink()


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="needs bcftools")
def test_rerun_vcf_replaces_older(tmp_path, groups):
    groups = {**groups, "vcf_glob": str(tmp_path / "vcfs" / "**" / "*_nc_final.vcf")}
    vgm.merge_vcf_groups(groups)
    week9 = tmp_path / "merged_vcfs" / "h1n1" / "2026-epiweek09.vcf.gz"
    mtime = week9.stat().st_mtime_ns

    (tmp_path / "vcfs" / "rerun").mkdir()
    rerun = _vcf(tmp_path / "vcfs" / "rerun", "S4", "HA", [10, 30])
    os.utime(tmp_path / "vcfs" / rerun.name, (1000, 1000))
    assert vgm.merge_vcf_groups(groups) == ["h1n1/2026-epiweek10"]
    assert (tmp_path / "groups" / "h1n1" / "2026-epiweek10" / rerun.name).resolve() == rerun.resolve()
    assert _records(tmp_path / "merged_vcfs" / "h1n1" / "2026-epiweek10.vcf.gz", "%POS\n") == ["10", "30"]
    assert week9.stat().st_mtime_ns == mtime


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="needs bcftools")
def test_lost_segment_output_removed(tmp_path, groups):
    na_vcf = _vcf(tmp_path / "vcfs", "S4", "NA", [5])
    vgm.merge_vcf_groups(groups)
    by_segment = tmp_path / "merged_vcfs" / "h1n1" / "by_segment"
    stale = by_segment / "2026-epiweek10.pooled_NA.vcf.gz"
    assert stale.exists() and (by_segment / f"{stale.name}.csi").exists()

    na_vcf.unlink()
    assert vgm.merge_vcf_groups(groups) == ["h1n1/2026-epiweek10"]
    assert not stale.exists() and not (by_segment / f"{stale.name}.csi").exists()
    assert (by_segment / "2026-epiweek10.pooled_HA.vcf.gz").exists()
    assert (by_segment / "2026-epiweek09.pooled_NA.vcf.gz").exists()


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="needs bcftools")
def test_failed_merge_is_retried(tmp_path, groups, monkeypatch, caplog):
    def fail(*args):
        raise subprocess.CalledProcessError(1, "bcftools")

    monkeypatch.setattr(vgm, "merge_group", fail)
    assert vgm.merge_vcf_groups(groups) == []
    assert "vcf_group_merge_failed" in caplog.text
    assert not (tmp_path / "groups" / "h1n1" / "2026-epiweek09" / "sha256.txt").exists()

    monkeypatch.undo()
    assert vgm.merge_vcf_groups(groups) == ["h1n1/2026-epiweek09", "h1n1/2026-epiweek10"]


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="needs bcftools")
def test_emptied_group_outputs_removed(tmp_path, groups):
    out = tmp_path / "merged_vcfs" / "h1n1"
    vgm.merge_vcf_groups(groups)
    assert list(out.glob("2026-epiweek10*"))

    # S4, week 10's only sample, moves to week 9.
    _line_list(tmp_path / "line_lists" / "b.csv", [("S4", "2026-03-05", "H1N1")])
    assert vgm.merge_vcf_groups(groups) == ["h1n1/2026-epiweek09"]
    assert not list(out.rglob("2026-epiweek10*"))
    assert not (tmp_path / "groups" / "h1n1" / "2026-epiweek10").exists()
    assert "S4" in subprocess.run(["bcftools", "query", "-l", str(out / "2026-epiweek09.vcf.gz")],
                                  capture_output=True, check=True, text=True).stdout


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="needs bcftools")
def test_listed_group_without_vcfs_removed(tmp_path, groups):
    out = tmp_path / "merged_vcfs" / "h1n1"
    vgm.merge_vcf_groups(groups)
    assert (tmp_path / "groups" / "h1n1" / "2026-epiweek10").is_dir()

    s4_vcf = tmp_path / "vcfs" / "S4__refHA__H1N1__HA_nc_final.vcf"
    content = s4_vcf.read_text()
    s4_vcf.unlink()
    assert vgm.merge_vcf_groups(groups) == []
    assert not list(out.rglob("2026-epiweek10*"))
    assert not (tmp_path / "groups" / "h1n1" / "2026-epiweek10").exists()

    s4_vcf.write_text(content)
    assert vgm.merge_vcf_groups(groups) == ["h1n1/2026-epiweek10"]
    assert (out / "2026-epiweek10.pooled.vcf.gz").exists()


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="needs bcftools")
@pytest.mark.parametrize("change", ["line_lists", "vcfs"])
def test_nothing_removed_when_no_group_has_vcfs(tmp_path, groups, change):
    vgm.merge_vcf_groups(groups)
    before = sorted((tmp_path / "merged_vcfs").rglob("*"))
    if change == "line_lists":
        (tmp_path / "line_lists" / "a.csv").unlink()
    else:
        groups = {**groups, "vcf_glob": str(tmp_path / "unmounted" / "*.vcf")}
    assert vgm.merge_vcf_groups(groups) == []
    assert sorted((tmp_path / "merged_vcfs").rglob("*")) == before
    assert (tmp_path / "groups" / "h1n1" / "2026-epiweek09" / "sha256.txt").exists()


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="needs bcftools")
@pytest.mark.parametrize("name", ["by_segment/2026-epiweek10.pooled_HA.vcf.gz", "2026-epiweek10.pooled.vcf.gz.csi"])
def test_missing_output_is_rebuilt(tmp_path, groups, name):
    vgm.merge_vcf_groups(groups)
    path = tmp_path / "merged_vcfs" / "h1n1" / name
    path.unlink()
    assert vgm.merge_vcf_groups(groups) == ["h1n1/2026-epiweek10"]
    assert path.exists()
    assert vgm.merge_vcf_groups(groups) == []


@pytest.mark.parametrize("name, cleaned", [
    ("25-7015--WLH25-1607", "WLH25-1607"),
    ("24-1234-IP7-SAMPLE-A", "SAMPLE-A"),
    ("S_1_consensus", "S-1"),
    ("R3530049011-2015-4-B11", "R3530049011-2015-4-B11"),
])
def test_clean_sample_id(name, cleaned):
    assert vgm.clean_sample_id(name) == cleaned


def test_read_line_lists_matches_cleaned_ids(tmp_path, caplog):
    caplog.set_level("INFO")
    _line_list(tmp_path / "a.csv", [("25-7015--S1", "2026-03-02", "H1N1"), ("S2", "2026-03-02", "H1N1")])
    _line_list(tmp_path / "b.csv", [("S2", "2026-03-02", "h1n1")])
    assert vgm.read_line_lists(tmp_path) == {("h1n1", "2026-epiweek09"): ["S1", "S2"]}
    event = json.loads(next(r.message for r in caplog.records if "line_lists_read" in r.message))
    assert event["conflicting_ids"] == []


@pytest.mark.skipif(shutil.which("bcftools") is None, reason="needs bcftools")
def test_failed_index_keeps_old_outputs_and_logs_stderr(tmp_path, groups, monkeypatch, caplog):
    vgm.merge_vcf_groups(groups)
    out = tmp_path / "merged_vcfs" / "h1n1"
    before = {p: p.stat().st_mtime_ns for p in out.rglob("2026-epiweek10*")}
    _vcf(tmp_path / "vcfs", "S4", "HA", [10, 30])

    bcftools = vgm._bcftools
    # by_segment outputs are indexed last, after the pooled VCF is complete.
    def fail_on_segment_index(*args):
        if args[0] == "index" and "pooled_" in str(args[-1]):
            return bcftools("index", tmp_path / "no_such_file.vcf.gz")
        return bcftools(*args)

    monkeypatch.setattr(vgm, "_bcftools", fail_on_segment_index)
    assert vgm.merge_vcf_groups(groups) == []
    assert "bcftools index failed" in caplog.text and "no_such_file" in caplog.text
    assert {p: p.stat().st_mtime_ns for p in out.rglob("2026-epiweek10*")} == before
    assert not list(out.glob(".merge-*"))


def test_dry_run_merges_nothing(tmp_path, monkeypatch, caplog):
    caplog.set_level("INFO")
    monkeypatch.setattr(vgm, "merge_vcf_groups", lambda params: pytest.fail("ran on a dry run"))
    params = {"line_list_dir": "a", "vcf_glob": "b", "groups_dir": "c", "output_dir": "d"}
    post_analysis.merge_vcf_groups({"submodule_params": {"vcf_group_merge": params}}, dry_run=True)
    assert "vcf_group_merge_planned" in caplog.text
