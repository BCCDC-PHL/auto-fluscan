import gzip
import json
import os
import shutil

import pytest

from auto_fluscan import config as config_module, parsers
from auto_fluscan.submodules.vcf_to_gvf import convert_groups

from test_auto_fluscan import _config

# Logs its launch folder's nextflow.config and arguments, then publishes one GVF per sample sheet row.
FAKE_NEXTFLOW = """#!/bin/bash
echo "$(cat nextflow.config) $*" >> "{log}"
while [ $# -gt 0 ]; do case $1 in --input) input=$2;; --outdir) outdir=$2;; esac; shift; done
mkdir -p "$outdir/vcf2gvf"
tail -n +2 "$input" | cut -d, -f1 | while read -r sample; do touch "$outdir/vcf2gvf/$sample.gvf"; done
"""


@pytest.fixture
def config(tmp_path):
    """A config whose seasonal program has two epiweek groups and one outbreak group on disk."""
    config = _config(tmp_path)
    nextflow = tmp_path / "nextflow"
    nextflow.write_text(FAKE_NEXTFLOW.format(log=tmp_path / "launches.txt"))
    nextflow.chmod(0o755)
    config["nextflow_path"] = str(nextflow)
    (tmp_path / "nextflow_configs").mkdir()
    (tmp_path / "nextflow_configs" / "vcftogvf_nextflow.config").write_text("executor=slurm")
    config["submodule_params"]["vcf_group_merge"]["programs"] = {
        "seasonal": {"H1N1": ["epiweek"], "H3N2": {"epiweek": {}, "outbreak_details": {}}}}
    _pooled(tmp_path, "H1N1/epiweek/HA/refHA/2026-epiweek10")
    _pooled(tmp_path, "H3N2/epiweek/NA/refNA/2026-epiweek11")
    _pooled(tmp_path, "H3N2/outbreak_details/HA/refHA3/PSO")
    return config


def _pooled(tmp_path, group, rows="refHA\t1\n"):
    path = tmp_path / "vcf_groups" / "seasonal" / "outputs" / f"{group}.pooled.vcf.gz"
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as f:
        f.write("#CHROM\tPOS\n" + rows)
    return path


def _launches(tmp_path):
    """Return the launches logged since the last call."""
    log = tmp_path / "launches.txt"
    lines = log.read_text().splitlines() if log.exists() else []
    log.unlink(missing_ok=True)
    return lines


def _gvfs(tmp_path, name):
    return sorted(p.stem for p in (tmp_path / "gvf" / name).glob("vcftogvf-1.0-output/vcf2gvf/*.gvf"))


def test_converts_each_grouping_on_the_cluster_config(tmp_path, config):
    convert_groups(config)
    epiweek, outbreak = _launches(tmp_path)
    assert epiweek.startswith("executor=slurm ") and " -resume" in epiweek
    assert f"--genome_config_dir {tmp_path / 'mvp_config' / 'viruses'}" in epiweek
    assert _gvfs(tmp_path, "seasonal_epiweek") == ["2026-epiweek10_H1N1_HA", "2026-epiweek11_H3N2_NA"]
    assert _gvfs(tmp_path, "seasonal_outbreak_details") == ["outbreak_PSO_H3N2_HA"]
    sheet = parsers.read_csv(tmp_path / "gvf" / "seasonal_epiweek" / "samplesheets" / "seasonal_epiweek.csv")
    assert sheet[0] == {"sample": "2026-epiweek10_H1N1_HA", "virus": "influenza", "subtype": "H1N1", "segment": "HA", "ref_id": "refHA",
                        "vcf": str(tmp_path / "vcf_groups/seasonal/outputs/H1N1/epiweek/HA/refHA/2026-epiweek10.pooled.vcf.gz")}


def test_reruns_only_what_changed(tmp_path, config):
    convert_groups(config)
    _launches(tmp_path)
    convert_groups(config)
    assert _launches(tmp_path) == []

    _pooled(tmp_path, "H1N1/epiweek/HA/refHA/2026-epiweek10", rows="refHA\t1\nrefHA\t2\n")
    convert_groups(config)
    assert len(_launches(tmp_path)) == 1

    genome_config = tmp_path / "mvp_config" / "viruses" / "H1N1" / "genome_config.json"
    genome_config.parent.mkdir(parents=True)
    genome_config.write_text("{}")
    convert_groups(config)
    assert len(_launches(tmp_path)) == 2

    (tmp_path / "gvf/seasonal_epiweek/vcftogvf-1.0-output/vcf2gvf/2026-epiweek10_H1N1_HA.gvf").unlink()
    convert_groups(config)
    assert len(_launches(tmp_path)) == 1


def test_removed_groups_lose_their_gvfs(tmp_path, config):
    convert_groups(config)
    outputs = tmp_path / "vcf_groups" / "seasonal" / "outputs"
    (outputs / "H3N2/epiweek/NA/refNA/2026-epiweek11.pooled.vcf.gz").unlink()
    shutil.rmtree(outputs / "H3N2" / "outbreak_details")
    convert_groups(config, dry_run=True)
    assert len(_gvfs(tmp_path, "seasonal_epiweek")) == 2

    convert_groups(config)
    assert _gvfs(tmp_path, "seasonal_epiweek") == ["2026-epiweek10_H1N1_HA"]
    assert _gvfs(tmp_path, "seasonal_outbreak_details") == []

    # No pooled VCFs at all looks like an unmounted disk.
    shutil.rmtree(tmp_path / "vcf_groups")
    convert_groups(config)
    assert _gvfs(tmp_path, "seasonal_epiweek") == ["2026-epiweek10_H1N1_HA"]


def test_group_without_variants_is_left_out(tmp_path, config):
    _pooled(tmp_path, "H1N1/epiweek/M/refM/2026-epiweek10", rows="")
    convert_groups(config)
    assert _gvfs(tmp_path, "seasonal_epiweek") == ["2026-epiweek10_H1N1_HA", "2026-epiweek11_H3N2_NA"]


def test_two_references_fail_one_grouping(tmp_path, config, caplog):
    _pooled(tmp_path, "H1N1/epiweek/HA/refHA2/2026-epiweek10")
    convert_groups(config)
    assert "Two references for 2026-epiweek10_H1N1_HA" in caplog.text
    assert _gvfs(tmp_path, "seasonal_epiweek") == []
    assert _gvfs(tmp_path, "seasonal_outbreak_details") == ["outbreak_PSO_H3N2_HA"]


def test_needs_the_cluster_config(tmp_path, config, caplog):
    os.unlink(tmp_path / "nextflow_configs" / "vcftogvf_nextflow.config")
    convert_groups(config)
    assert "vcftogvf_nextflow.config" in caplog.text
    assert _launches(tmp_path) == []


def test_failed_conversion_is_retried(tmp_path, config, caplog):
    working = config["nextflow_path"]
    convert_groups({**config, "nextflow_path": shutil.which("false")})
    assert "subprocess_failed" in caplog.text
    convert_groups({**config, "nextflow_path": shutil.which("true")})
    assert "gvf_missing" in caplog.text
    convert_groups({**config, "nextflow_path": working})
    assert len(_launches(tmp_path)) == 2


def test_config_vcf_to_gvf(tmp_path, config):
    config = {key: value for key, value in config.items() if key in config_module.REQUIRED_KEYS}
    path = tmp_path / "config.json"
    params = config["submodule_params"]["vcf_to_gvf"]

    def load(vcf_to_gvf, **overrides):
        submodules = {**config["submodule_params"], "vcf_to_gvf": vcf_to_gvf}
        path.write_text(json.dumps({**config, "submodule_params": submodules, **overrides}))
        return config_module.load_config(str(path))

    assert load(params)["submodule_params"]["vcf_to_gvf"] == params
    with pytest.raises(KeyError, match="vcf_to_gvf.virus_mvp_config_dir"):
        load({key: value for key, value in params.items() if key != "virus_mvp_config_dir"})
    for bad in ({"programs": {}}, {"name": "BCCDC-PHL/fluscan-nf"}):
        with pytest.raises(ValueError, match="vcf_to_gvf"):
            load({**params, **bad})
    with pytest.raises(ValueError, match="not supported"):
        load(params, pipelines=[*config["pipelines"], {"name": "BCCDC-PHL/vcftogvf"}])
