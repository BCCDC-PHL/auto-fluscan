import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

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
REFS = {"HA": "refHA", "NA": "refNA"}
H1N1_WEEK = Path("H1N1", "epiweek")
WEEK9, WEEK10 = "seasonal/H1N1/epiweek/2026-epiweek09", "seasonal/H1N1/epiweek/2026-epiweek10"
AVIAN_WEEK9 = "avian/H5N1/epiweek/2026-epiweek09"
needs_bcftools = pytest.mark.skipif(shutil.which("bcftools") is None, reason="needs bcftools")


def _row(chrom, pos, ref, alt, *cells):
    return "\t".join([chrom, str(pos), ".", ref, alt, "60", "PASS", "DP=1", FMT, *cells])


def _vcf(summary_dir, sample, segment, positions, ref=None):
    """Write one fluscan-style segment VCF at its summary path, with a G>A carrier call at each position."""
    ref = ref or REFS[segment]
    vcf_dir = summary_dir / "run1" / sample / "nextclade"
    vcf_dir.mkdir(parents=True, exist_ok=True)
    path = vcf_dir / f"{sample}__{ref}__H1N1__{segment}_nc_final.vcf"
    rows = "".join(_row(ref, pos, "G", "A", HIT) + "\n" for pos in positions)
    path.write_text(HEADER.format(contig=ref, sample=sample) + rows)
    return path


def _line_list(path, rows, columns="FastQID,collection_date,subtype"):
    path.write_text(columns + "\n" + "".join(",".join(r) + "\n" for r in rows))


def _records(path, fields):
    out = subprocess.run(["bcftools", "query", "-f", fields, str(path)], capture_output=True, check=True, text=True)
    return out.stdout.splitlines()


def _samples(path):
    out = subprocess.run(["bcftools", "query", "-l", str(path)], capture_output=True, check=True, text=True)
    return out.stdout.split()


def _mtimes(folder):
    return {p: p.stat().st_mtime_ns for p in folder.rglob("*") if p.is_file()}


def _event(caplog, event_type):
    return json.loads(next(r.message for r in caplog.records if f'"{event_type}"' in r.message))


def _outputs(tmp_path, program="seasonal"):
    return tmp_path / "vcf_groups" / program / "outputs"


def _staging(tmp_path, program="seasonal"):
    return tmp_path / "vcf_groups" / program / "groups"


def test_clean_sample_id():
    assert vgm.clean_sample_id("25-7015--WLH25-1607") == "WLH25-1607"
    assert vgm.clean_sample_id("24-1234-IP7-SAMPLE-A") == "SAMPLE-A"
    assert vgm.clean_sample_id("S_1_consensus") == "S-1"
    assert vgm.clean_sample_id("R3530049011-2015-4-B11") == "R3530049011-2015-4-B11"


def test_latest_line_list(tmp_path):
    for name in ("HumanFluA_2026-01-01.csv", "humanflua_2026-02-01.CSV", "HumanFluA_2026-03-01.txt"):
        (tmp_path / name).touch()
    assert vgm.latest_line_list(tmp_path) == tmp_path / "humanflua_2026-02-01.CSV"
    assert vgm.latest_line_list(tmp_path / "missing") is None


def test_read_line_list(tmp_path, caplog):
    caplog.set_level("INFO")
    path = tmp_path / "HumanFluA_2026-01-01.csv"
    _line_list(path, [
        ("S1", "2026-03-02", "h1n1"), ("S2", "2026-03-02", "H5N1"), ("S3", "2026-03-02", "H5"),
        ("NA", "2026-03-02", "H1N1"), ("", "2026-03-02", "H1N1"), ("25-7015--S6", "2026-03-02", "H1N1"),
        ("S1", "2026-03-09", "H1N1"),
    ])
    df = vgm.read_line_list(path, ["H1N1", "H5N1"])
    assert df[["FastQID", "collection_date", "subtype"]].values.tolist() == [
        ["S2", "2026-03-02", "H5N1"], ["S6", "2026-03-02", "H1N1"], ["S1", "2026-03-09", "H1N1"],
    ]
    event = _event(caplog, "line_list_read")
    assert (event["rows_without_id"], event["excluded_subtypes"], event["duplicate_ids"]) == (2, {"H5": 1}, 1)


def test_group_samples(tmp_path):
    path = tmp_path / "list.csv"
    _line_list(path, [
        ("S1", "2026-03-02", "H1N1", "D1.1"), ("S2", "2021-01-01", "H1N1", "B3.13"), ("S3", "NA", "H1N1", "D1.1"),
        ("S4", "2026-03-02", "H1N1", "NA"), ("S5", "2026-03-02", "H1N1", ""), ("S6", "2026-03-02", "H1N1", "a/b"),
        ("S7", "2026-03-02", "H1N1", ".."), ("S8", "2026-03-02", "H1N1", "unassigned"),
    ], columns="FastQID,collection_date,subtype,Nextclade_subclade")
    df = vgm.read_line_list(path, ["H1N1"])
    assert vgm.group_samples(df, "epiweek") == {
        ("H1N1", "2020-epiweek53"): ["S2"],
        ("H1N1", "2026-epiweek09"): ["S1", "S4", "S5", "S6", "S7", "S8"],
    }
    assert vgm.group_samples(df, "Nextclade_subclade") == {
        ("H1N1", "B3.13"): ["S2"], ("H1N1", "D1.1"): ["S1", "S3"], ("H1N1", "a_b"): ["S6"],
    }
    assert vgm.group_samples(df, "GenoFLU_Genotype") is None


def test_group_samples_match(tmp_path, caplog):
    caplog.set_level("INFO")
    path = tmp_path / "list.csv"
    _line_list(path, [
        ("S1", "", "H1N1", "Pediatric severe outcome_Nov2026"), ("S2", "", "H1N1", "pediatric  severe outcome - nov 2026"),
        ("S3", "", "H1N1", "Non-BC"), ("S4", "", "H1N1", "NA"), ("S5", "", "H1N1", "Pediatric severe outcome_Nov2026; Non-BC"),
    ], columns="FastQID,collection_date,subtype,outbreak_details")
    df = vgm.read_line_list(path, ["H1N1"])
    nov = {"PSO_Nov2026": r"pediatric.*severe.*nov.*2026"}
    assert vgm.group_samples(df, "outbreak_details", {**nov, "Non-BC": "^non-bc"}) == {
        ("H1N1", "PSO_Nov2026"): ["S1", "S2", "S5"], ("H1N1", "Non-BC"): ["S3"],
    }
    assert vgm.group_samples(df, "outbreak_details", nov, include_other=True) == {
        ("H1N1", "PSO_Nov2026"): ["S1", "S2", "S5"], ("H1N1", "other"): ["S3"],
    }
    assert vgm.group_samples(df, "outbreak_details", nov) == {("H1N1", "PSO_Nov2026"): ["S1", "S2", "S5"]}
    assert _event(caplog, "group_values_unmatched")["values"] == {"Non-BC": 1}


def test_index_vcfs(tmp_path, caplog):
    caplog.set_level("DEBUG")
    first = _vcf(tmp_path / "a", "S1", "HA", [1])
    other_ref = _vcf(tmp_path / "a", "S1", "HA", [1], ref="refHA2")
    second = _vcf(tmp_path / "b", "S1", "HA", [1])
    globs = [str(tmp_path / d / "*" / "*" / "nextclade" / "*.vcf") for d in ("a", "b")]
    for newer, older in ((first, second), (second, first)):
        os.utime(older, (1000, 1000))
        os.utime(newer, (2000, 2000))
        caplog.clear()
        assert vgm.index_vcfs(globs) == {"S1": {("HA", "refHA"): newer, ("HA", "refHA2"): other_ref}}
        assert _event(caplog, "vcf_duplicates_passed_over")["vcf_count"] == 1
        duplicate = _event(caplog, "vcf_duplicate_passed_over")
        assert (duplicate["path"], duplicate["kept"]) == (str(older), str(newer))


def test_index_vcfs_any_depth(tmp_path):
    nested = _vcf(tmp_path, "S1", "HA", [1])
    flat = tmp_path / "run1" / "S2__refHA__H1N1__HA_nc_final.vcf"
    flat.write_text(nested.read_text())
    index = vgm.index_vcfs([str(tmp_path / post_analysis.SUMMARY_VCF_GLOB)])
    assert index == {"S1": {("HA", "refHA"): nested}, "S2": {("HA", "refHA"): flat}}


def test_index_vcfs_skips_archive(tmp_path):
    # An archive folder above the summary folder does not count.
    summary = tmp_path / "archive" / "summary"
    live = _vcf(summary, "S1", "HA", [1])
    _vcf(summary / "archive" / "2026-11-18", "S1", "HA", [1], ref="refHA2")
    assert vgm.index_vcfs([str(summary / post_analysis.SUMMARY_VCF_GLOB)]) == {"S1": {("HA", "refHA"): live}}


def test_pool_lines():
    lines = [
        "##fileformat=VCFv4.2",
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tA\tB",
        _row("seg1", 10, "G", "A", HIT, MISS),  # B counts as reference
        _row("seg1", 20, "C", "T", HIT, MISS),  # B carries the other ALT at 20, so it is not reference
        _row("seg1", 20, "C", "A", MISS, HIT),
        _row("seg1", 30, "T", "C", "1:1:0,1:0:5:1:30:-3.5,0:30", HIT),  # QR/QA/GL/GQ from the first carrier
    ]
    out = list(vgm.pool_lines(lines, "week"))
    assert out[1].split("\t")[9:] == ["week"]
    assert [line.split("\t")[9] for line in out[2:]] == [
        "1:2:1,1:1:0:1:60:-6,0:60",
        "1:1:0,1:0:0:1:60:-6,0:60",
        "1:1:0,1:0:0:1:60:-6,0:60",
        "1:2:0,2:0:5:2:30:-3.5,0:30",
    ]


@pytest.fixture
def groups(tmp_path):
    """
    Two workflows' summary dirs and a ``vcf_groups`` root. Seasonal H1N1: S1 (NA only), S2
    and S3 in week 9, S4 alone in week 10, S5 unlisted. Avian H5N1: A1 in week 9.
    """
    summary_a, summary_b = tmp_path / "summary_a", tmp_path / "summary_b"
    _vcf(summary_a, "S1", "NA", [5])
    _vcf(summary_a, "S2", "HA", [10])
    _vcf(summary_a, "S2", "NA", [5])
    _vcf(summary_b, "S3", "HA", [20])
    _vcf(summary_b, "S3", "NA", [5, 8])
    _vcf(summary_b, "S4", "HA", [10])
    _vcf(summary_a, "S5", "HA", [10])
    _vcf(summary_b, "A1", "HA", [40], ref="refH5HA")
    root = tmp_path / "vcf_groups"
    for program in ("seasonal", "avian"):
        (root / program / "line_lists").mkdir(parents=True)
    _line_list(root / "seasonal" / "line_lists" / "HumanFluA_2026-01-01.csv", [
        ("S1", "2026-03-02", "H1N1"), ("S2", "2026-03-03", "H1N1"),
        ("S3", "2026-03-04", "H1N1"), ("S4", "2026-03-09", "H1N1"),
    ])
    _line_list(root / "avian" / "line_lists" / "AvianFluA_2026-01-01.csv", [("A1", "2026-03-02", "H5N1")])
    return {
        "root": str(root),
        "programs": {"seasonal": {"H1N1": ["epiweek"]}, "avian": {"H5N1": ["epiweek"]}},
        "vcf_globs": [str(d / post_analysis.SUMMARY_VCF_GLOB) for d in (summary_a, summary_b)],
    }


def _relist(tmp_path, rows, name="HumanFluA_2026-02-01.csv", columns="FastQID,collection_date,subtype"):
    """Drop a newer seasonal line list, which replaces the older one."""
    _line_list(tmp_path / "vcf_groups" / "seasonal" / "line_lists" / name, rows, columns)


def _with(groups, **programs):
    """Return ``groups`` with the given programs' subtypes and groupings replaced."""
    return {**groups, "programs": {**groups["programs"], **programs}}


@needs_bcftools
def test_merge_vcf_groups(tmp_path, groups):
    assert vgm.merge_vcf_groups(**groups) == [WEEK9, WEEK10, AVIAN_WEEK9]

    staging = _staging(tmp_path) / H1N1_WEEK / "2026-epiweek09"
    assert sorted(p.name for p in staging.iterdir() if p.is_symlink()) == sorted(
        p.name for p in tmp_path.glob("summary_*/run1/S[123]/nextclade/*.vcf"))
    check = subprocess.run(["shasum", "-a", "256", "-c", "sha256.txt"], cwd=staging, capture_output=True, text=True)
    assert check.returncode == 0, check.stdout

    root = tmp_path / "vcf_groups"
    assert sorted(str(p.relative_to(root)) for p in root.rglob("*.vcf.gz")) == sorted(
        f"{program}/outputs/{leaf}/{label}{kind}.vcf.gz"
        for program, leaf, label in [("seasonal", "H1N1/epiweek/HA/refHA", "2026-epiweek09"),
                                     ("seasonal", "H1N1/epiweek/NA/refNA", "2026-epiweek09"),
                                     ("seasonal", "H1N1/epiweek/HA/refHA", "2026-epiweek10"),
                                     ("avian", "H5N1/epiweek/HA/refH5HA", "2026-epiweek09")]
        for kind in ("", ".pooled"))
    assert all(Path(f"{p}.csi").exists() for p in root.rglob("*.vcf.gz"))

    # S1 has no HA, so the HA leaf holds S2 and S3 only; all three have NA.
    ha, na = _outputs(tmp_path) / H1N1_WEEK / "HA" / "refHA", _outputs(tmp_path) / H1N1_WEEK / "NA" / "refNA"
    assert _samples(ha / "2026-epiweek09.vcf.gz") == ["S2", "S3"]
    assert _records(ha / "2026-epiweek09.pooled.vcf.gz", "%CHROM:%POS [%GT %DP %AD %RO %AO]\n") == [
        "refHA:10 1 2 1,1 1 1", "refHA:20 1 2 1,1 1 1"]
    assert _records(na / "2026-epiweek09.pooled.vcf.gz", "%CHROM:%POS [%GT %DP %AD %RO %AO]\n") == [
        "refNA:5 1 3 0,3 0 3", "refNA:8 1 3 2,1 2 1"]

    before = _mtimes(root)
    assert vgm.merge_vcf_groups(**groups) == []
    assert _mtimes(root) == before

    _vcf(tmp_path / "summary_b", "S4", "HA", [10, 30])
    assert vgm.merge_vcf_groups(**groups) == [WEEK10]
    assert _records(ha / "2026-epiweek10.vcf.gz", "%POS\n") == ["10", "30"]

    _relist(tmp_path, [("S1", "2026-03-02", "H1N1"), ("S2", "2026-03-03", "H1N1"), ("S3", "2026-03-04", "H1N1"),
                       ("S4", "2026-03-09", "H1N1"), ("S5", "2026-03-05", "H1N1")])
    assert vgm.merge_vcf_groups(**groups) == [WEEK9]
    assert (staging / "S5__refHA__H1N1__HA_nc_final.vcf").is_symlink()


@needs_bcftools
def test_only_newest_line_list_is_read(tmp_path, groups):
    vgm.merge_vcf_groups(**groups)
    _relist(tmp_path, [("S4", "2026-03-09", "H1N1")])
    assert vgm.merge_vcf_groups(**groups) == []
    assert not (_staging(tmp_path) / H1N1_WEEK / "2026-epiweek09").exists()
    assert not list((_outputs(tmp_path) / H1N1_WEEK).rglob("2026-epiweek09*"))
    assert (_outputs(tmp_path, "avian") / "H5N1/epiweek/HA/refH5HA/2026-epiweek09.pooled.vcf.gz").exists()


@needs_bcftools
def test_program_merges_only_its_subtypes(tmp_path, groups, caplog):
    caplog.set_level("INFO")
    _relist(tmp_path, [("S2", "2026-03-03", "H1N1"), ("S4", "2026-03-09", "H1N1"), ("A1", "2026-03-02", "H5N1")])
    assert vgm.merge_vcf_groups(**groups) == [WEEK9, WEEK10, AVIAN_WEEK9]
    assert _event(caplog, "line_list_read")["excluded_subtypes"] == {"H5N1": 1}
    assert not (_outputs(tmp_path) / "H5N1").exists()

    with_h5 = _with(groups, seasonal={"H1N1": ["epiweek"], "H5N1": ["epiweek"]})
    assert vgm.merge_vcf_groups(**with_h5) == ["seasonal/H5N1/epiweek/2026-epiweek09"]
    h5 = _mtimes(_outputs(tmp_path) / "H5N1")
    assert h5

    # Taken out of config again, seasonal H5N1 keeps its outputs while H1N1's emptied week 10 goes.
    _relist(tmp_path, [("S2", "2026-03-03", "H1N1"), ("A1", "2026-03-02", "H5N1")], name="HumanFluA_2026-03-01.csv")
    assert vgm.merge_vcf_groups(**groups) == []
    assert not (_staging(tmp_path) / H1N1_WEEK / "2026-epiweek10").exists()
    assert _mtimes(_outputs(tmp_path) / "H5N1") == h5
    assert (_staging(tmp_path) / "H5N1" / "epiweek" / "2026-epiweek09").is_dir()


@needs_bcftools
def test_groupings_per_subtype(tmp_path, groups, caplog):
    caplog.set_level("INFO")
    _vcf(tmp_path / "summary_b", "A2", "HA", [40], ref="refH5HA")
    _line_list(tmp_path / "vcf_groups" / "avian" / "line_lists" / "AvianFluA_2026-02-01.csv",
               [("A1", "2026-03-02", "H5N1", "D1.1"), ("A2", "2026-03-02", "H5N2", "B3.13")],
               columns="FastQID,collection_date,subtype,GenoFLU_Genotype")
    avian = {"H5N1": ["epiweek", "GenoFLU_Genotype"], "H5N2": ["epiweek"]}
    assert vgm.merge_vcf_groups(**_with(groups, avian=avian)) == [
        WEEK9, WEEK10, AVIAN_WEEK9, "avian/H5N2/epiweek/2026-epiweek09", "avian/H5N1/GenoFLU_Genotype/D1.1"]
    assert not (_outputs(tmp_path, "avian") / "H5N2" / "GenoFLU_Genotype").exists()
    # The seasonal list has no genotype column, and seasonal is not grouped by it.
    assert "group_by_column_missing" not in caplog.text
    complete = [json.loads(r.message) for r in caplog.records if '"vcf_groups_complete"' in r.message]
    assert complete[-1]["group_counts"] == {"H5N1/epiweek": 1, "H5N2/epiweek": 1, "H5N1/GenoFLU_Genotype": 1}


@needs_bcftools
def test_match_groups(tmp_path, groups):
    _relist(tmp_path, [("S2", "2026-03-03", "H1N1", "Peds Nov"), ("S3", "2026-03-04", "H1N1", "peds  nov"),
                       ("S4", "2026-03-09", "H1N1", "Non-BC")], columns="FastQID,collection_date,subtype,outbreak_details")
    match = {"match": {"Peds_Nov": r"peds\s*nov"}}
    assert vgm.merge_vcf_groups(**_with(groups, seasonal={"H1N1": {"outbreak_details": {**match, "include_other": True}}})) == [
        "seasonal/H1N1/outbreak_details/Peds_Nov", "seasonal/H1N1/outbreak_details/other", AVIAN_WEEK9]
    out = _outputs(tmp_path) / "H1N1" / "outbreak_details"
    assert _samples(out / "HA" / "refHA" / "Peds_Nov.vcf.gz") == ["S2", "S3"]

    # Without include_other, the other group is removed.
    assert vgm.merge_vcf_groups(**_with(groups, seasonal={"H1N1": {"outbreak_details": match}})) == []
    assert not list(out.rglob("other*"))
    assert not (_staging(tmp_path) / "H1N1" / "outbreak_details" / "other").exists()


@needs_bcftools
def test_lost_segment_and_reference_switch(tmp_path, groups):
    out = _outputs(tmp_path) / H1N1_WEEK
    old = _vcf(tmp_path / "summary_b", "S4", "NA", [5], ref="refNAold")
    vgm.merge_vcf_groups(**groups)
    assert (out / "NA" / "refNAold" / "2026-epiweek10.pooled.vcf.gz").exists()
    week9 = _mtimes(out / "NA" / "refNA")

    old.unlink()
    assert vgm.merge_vcf_groups(**groups) == [WEEK10]
    assert not (out / "NA" / "refNAold").exists()

    _vcf(tmp_path / "summary_b", "S4", "NA", [5], ref="refNAnew")
    assert vgm.merge_vcf_groups(**groups) == [WEEK10]
    assert (out / "NA" / "refNAnew" / "2026-epiweek10.pooled.vcf.gz").exists()
    assert (out / "HA" / "refHA" / "2026-epiweek10.pooled.vcf.gz").exists()
    assert _mtimes(out / "NA" / "refNA") == week9


@needs_bcftools
def test_emptied_group_removed(tmp_path, groups):
    out = _outputs(tmp_path) / H1N1_WEEK
    vgm.merge_vcf_groups(**groups)

    # S4, week 10's only sample, moves to week 9.
    _relist(tmp_path, [("S1", "2026-03-02", "H1N1"), ("S2", "2026-03-03", "H1N1"),
                       ("S3", "2026-03-04", "H1N1"), ("S4", "2026-03-05", "H1N1")])
    assert vgm.merge_vcf_groups(**groups) == [WEEK9]
    assert not list(out.rglob("2026-epiweek10*"))
    assert not (_staging(tmp_path) / H1N1_WEEK / "2026-epiweek10").exists()
    assert "S4" in _samples(out / "HA" / "refHA" / "2026-epiweek09.vcf.gz")


@needs_bcftools
def test_listed_group_without_vcfs_removed(tmp_path, groups):
    out = _outputs(tmp_path) / H1N1_WEEK
    vgm.merge_vcf_groups(**groups)
    s4_vcf = tmp_path / "summary_b" / "run1" / "S4" / "nextclade" / "S4__refHA__H1N1__HA_nc_final.vcf"
    content = s4_vcf.read_text()
    s4_vcf.unlink()
    assert vgm.merge_vcf_groups(**groups) == []
    assert not list(out.rglob("2026-epiweek10*"))
    assert not (_staging(tmp_path) / H1N1_WEEK / "2026-epiweek10").exists()

    s4_vcf.write_text(content)
    assert vgm.merge_vcf_groups(**groups) == [WEEK10]


@needs_bcftools
def test_removal_matches_exact_label(tmp_path, groups):
    groups = _with(groups, seasonal={"H1N1": ["Nextclade_subclade"]})
    columns = "FastQID,collection_date,subtype,Nextclade_subclade"
    _relist(tmp_path, [("S2", "2026-03-03", "H1N1", "D1"), ("S3", "2026-03-04", "H1N1", "D1.1")], columns=columns)
    vgm.merge_vcf_groups(**groups)
    out = _outputs(tmp_path) / "H1N1" / "Nextclade_subclade" / "HA" / "refHA"
    kept = {p: t for p, t in _mtimes(out).items() if p.name.startswith("D1.1.")}

    _relist(tmp_path, [("S2", "2026-03-03", "H1N1", "NA"), ("S3", "2026-03-04", "H1N1", "D1.1")],
            name="HumanFluA_2026-03-01.csv", columns=columns)
    assert vgm.merge_vcf_groups(**groups) == []
    assert not list(out.glob("D1.vcf.gz*")) and not list(out.glob("D1.pooled.vcf.gz*"))
    assert {p: p.stat().st_mtime_ns for p in kept} == kept and len(kept) == 4


@needs_bcftools
@pytest.mark.parametrize("change", ["no_seasonal_list", "no_vcfs"])
def test_nothing_removed_without_input(tmp_path, groups, change):
    vgm.merge_vcf_groups(**groups)
    seasonal = _mtimes(_outputs(tmp_path))
    if change == "no_seasonal_list":
        (tmp_path / "vcf_groups" / "seasonal" / "line_lists" / "HumanFluA_2026-01-01.csv").unlink()
        _vcf(tmp_path / "summary_b", "A1", "HA", [40, 50], ref="refH5HA")
        assert vgm.merge_vcf_groups(**groups) == [AVIAN_WEEK9]
    else:
        assert vgm.merge_vcf_groups(**{**groups, "vcf_globs": [str(tmp_path / "unmounted" / "*.vcf")]}) == []
        assert (_outputs(tmp_path, "avian") / "H5N1/epiweek/HA/refH5HA/2026-epiweek09.pooled.vcf.gz").exists()
    assert _mtimes(_outputs(tmp_path)) == seasonal
    assert (_staging(tmp_path) / H1N1_WEEK / "2026-epiweek09" / "sha256.txt").exists()


def test_missing_root_or_line_list(tmp_path, groups, caplog):
    assert vgm.merge_vcf_groups(**{**groups, "root": str(tmp_path / "unmounted")}) == []
    assert "vcf_group_root_not_found" in caplog.text and not (tmp_path / "unmounted").exists()

    root = Path(groups["root"])
    shutil.rmtree(root / "avian")
    assert vgm.merge_vcf_groups(**{**groups, "programs": {"avian": groups["programs"]["avian"]}}) == []
    assert (root / "avian" / "line_lists").is_dir()
    assert _event(caplog, "line_list_not_found")["program"] == "avian"


@needs_bcftools
def test_skipped_or_dropped_grouping_keeps_outputs(tmp_path, groups, caplog):
    columns = "FastQID,collection_date,subtype,Nextclade_subclade"
    _relist(tmp_path, [("S2", "2026-03-03", "H1N1", "D1"), ("S4", "2026-03-09", "H1N1", "D1")], columns=columns)
    both = _with(groups, seasonal={"H1N1": ["epiweek", "Nextclade_subclade"]})
    vgm.merge_vcf_groups(**both)
    subclade = _outputs(tmp_path) / "H1N1" / "Nextclade_subclade"
    before = _mtimes(subclade)
    assert before

    # A newer seasonal list without the column, then the grouping dropped from config.
    _relist(tmp_path, [("S2", "2026-03-03", "H1N1"), ("S4", "2026-03-10", "H1N1")], name="HumanFluA_2026-03-01.csv")
    assert vgm.merge_vcf_groups(**both) == []
    assert _event(caplog, "group_by_column_missing")["subtypes"] == ["H1N1"]
    assert vgm.merge_vcf_groups(**groups) == []
    assert _mtimes(subclade) == before
    assert (_staging(tmp_path) / "H1N1" / "Nextclade_subclade" / "D1").is_dir()


@needs_bcftools
@pytest.mark.parametrize("name", ["HA/refHA/2026-epiweek10.pooled.vcf.gz", "HA/refHA/2026-epiweek10.vcf.gz.csi"])
def test_missing_output_is_rebuilt(tmp_path, groups, name):
    vgm.merge_vcf_groups(**groups)
    path = _outputs(tmp_path) / H1N1_WEEK / name
    path.unlink()
    assert vgm.merge_vcf_groups(**groups) == [WEEK10]
    assert path.exists()
    assert vgm.merge_vcf_groups(**groups) == []


@needs_bcftools
def test_failed_index_keeps_old_outputs_and_logs_stderr(tmp_path, groups, monkeypatch, caplog):
    vgm.merge_vcf_groups(**groups)
    out = _outputs(tmp_path) / H1N1_WEEK
    before = _mtimes(out)
    _vcf(tmp_path / "summary_b", "S3", "HA", [20, 30])

    bcftools = vgm._bcftools
    # Indexing runs after every leaf is built; failing on a pooled file leaves the merged one indexed.
    def fail_on_pooled_index(*args):
        if args[0] == "index" and ".pooled." in str(args[-1]):
            return bcftools("index", tmp_path / "no_such_file.vcf.gz")
        return bcftools(*args)

    monkeypatch.setattr(vgm, "_bcftools", fail_on_pooled_index)
    assert vgm.merge_vcf_groups(**groups) == []
    assert "bcftools index failed" in caplog.text and "no_such_file" in caplog.text
    assert _mtimes(out) == before
    assert not list(out.glob(".merge-*"))


@needs_bcftools
def test_failed_merge_is_retried(tmp_path, groups, monkeypatch, caplog):
    def fail(*args):
        raise RuntimeError("bcftools merge failed")

    monkeypatch.setattr(vgm, "merge_group", fail)
    assert vgm.merge_vcf_groups(**groups) == []
    assert "vcf_group_merge_failed" in caplog.text
    assert not (_staging(tmp_path) / H1N1_WEEK / "2026-epiweek09" / "sha256.txt").exists()

    monkeypatch.undo()
    assert len(vgm.merge_vcf_groups(**groups)) == 3


def _config_file(tmp_path, vcf_group_merge):
    config = {key: value for key, value in _config(tmp_path).items() if key in config_module.REQUIRED_KEYS}
    path = tmp_path / "config.json"
    config["submodule_params"]["vcf_group_merge"] = vcf_group_merge
    path.write_text(json.dumps(config))
    return str(path)


def test_config_vcf_group_merge(tmp_path):
    params = {"root": "vcf_groups",
              "programs": {"seasonal": {"H1N1": ["epiweek"], "H3N2": {"epiweek": {}, "outbreak_details": {
                  "match": {"PSO_Nov2026": "pediatric.*nov"}, "include_other": True}}},
                           "avian": {"H5N1": ["epiweek", "GenoFLU_Genotype"]}}}
    assert config_module.load_config(_config_file(tmp_path, params))["submodule_params"]["vcf_group_merge"] == params
    for missing in ({"root": "vcf_groups"}, {**params, "programs": {}}):
        with pytest.raises(KeyError, match="vcf_group_merge.programs"):
            config_module.load_config(_config_file(tmp_path, missing))
    for bad in ({"group_by": ["epiweek"]}, {"programs": ["seasonal"]}, {"programs": {"../x": {"H1N1": ["epiweek"]}}},
                {"programs": {".x": {"H1N1": ["epiweek"]}}}, {"programs": {"seasonal": {}}},
                {"programs": {"seasonal": {"H1N1": []}}}, {"programs": {"seasonal": {"H1N1": "epiweek"}}},
                *({"programs": {"seasonal": {"H1N1": {"outbreak_details": options}}}} for options in (
                    {"values": ["x"]}, {"include_other": True}, {"match": {}}, {"match": {"other": "x"}},
                    {"match": {"a b": "x"}}, {"match": {"x": "("}}, {"match": {"x": "x"}, "include_other": "yes"})),
                {"programs": {"seasonal": {"H1N1": {"epiweek": {"match": {"x": "x"}}}}}}):
        with pytest.raises(ValueError, match="vcf_group_merge"):
            config_module.load_config(_config_file(tmp_path, {**params, **bad}))



def test_post_analysis_derives_globs(tmp_path, monkeypatch):
    calls = []
    monkeypatch.setattr(vgm, "merge_vcf_groups", lambda **kwargs: calls.append(kwargs))
    config = _config(tmp_path)
    config["workflows"].append({**config["workflows"][0], "name": "nanopore", "summary_output_dir": str(tmp_path / "nano")})

    scan_once(config)
    assert calls == [{**config["submodule_params"]["vcf_group_merge"], "vcf_globs": sorted(str(tmp_path / d / post_analysis.SUMMARY_VCF_GLOB) for d in ("nano", "summary"))}]


def test_dry_run_merges_nothing(tmp_path, monkeypatch, caplog):
    caplog.set_level("INFO")
    monkeypatch.setattr(vgm, "merge_vcf_groups", lambda **kwargs: pytest.fail("ran on a dry run"))
    post_analysis.merge_vcf_groups(_config(tmp_path), dry_run=True)
    assert _event(caplog, "vcf_group_merge_planned")["programs"] == {"seasonal": {"H1N1": ["epiweek"]}}


@needs_bcftools
def test_cli(tmp_path, groups):
    config = {key: value for key, value in _config(tmp_path).items() if key in config_module.REQUIRED_KEYS}
    config["workflows"] = [
        {"name": name, "nfflu_summary_dir": str(tmp_path / f"nfflu_{name}"),
         "analysis_output_dir": str(tmp_path / f"analysis_{name}"), "summary_output_dir": str(tmp_path / f"summary_{name}")}
        for name in ("a", "b")]
    config["submodule_params"]["vcf_group_merge"] = {key: groups[key] for key in ("root", "programs")}
    (tmp_path / "config.json").write_text(json.dumps(config))
    repo = Path(__file__).resolve().parents[1]
    subprocess.run([sys.executable, "-m", "auto_fluscan.submodules.vcf_group_merge", "-c", str(tmp_path / "config.json")],
                   check=True, capture_output=True, env={**os.environ, "PYTHONPATH": str(repo)})
    assert (_outputs(tmp_path) / H1N1_WEEK / "HA" / "refHA" / "2026-epiweek10.pooled.vcf.gz").exists()
