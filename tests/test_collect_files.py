import json

import pytest

from auto_fluscan import config as config_module
from auto_fluscan.__main__ import scan_once
from auto_fluscan.submodules.collect_files import collect_files

from test_auto_fluscan import _config


def _write(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text(text)
    return path


def _config_file(tmp_path, collections):
    config = {key: value for key, value in _config(tmp_path).items() if key in config_module.REQUIRED_KEYS}
    path = tmp_path / "config.json"
    config["submodule_params"]["collect_files"] = collections
    path.write_text(json.dumps(config))
    return str(path)


def test_glob_collects_in_sorted_order(tmp_path):
    _write(tmp_path / "run2" / "b_flumut.tsv", "Sample\tMarker\nb\tm2\n")
    _write(tmp_path / "run1" / "a_flumut.tsv", "Sample\tMarker\na\tm1\na\tm3\n")
    output = tmp_path / "out" / "flumut.tsv"
    assert collect_files(str(tmp_path / "*" / "*_flumut.tsv"), str(output)) == 3
    assert output.read_text() == "Sample\tMarker\na\tm1\na\tm3\nb\tm2\n"


def test_list_keeps_order_and_reads_csv(tmp_path):
    b = _write(tmp_path / "b.csv", 'Strain,Genotype\nb,"D1.1, minor"\n')
    a = _write(tmp_path / "a.csv", "Strain,Genotype\na,B3.13\n")
    output = tmp_path / "genoflu.csv"
    collect_files([str(b), str(tmp_path / "missing.csv"), str(a)], str(output), format="csv")
    assert output.read_text() == 'Strain,Genotype\nb,"D1.1, minor"\na,B3.13\n'


def test_header_mismatch_keeps_previous_output(tmp_path):
    _write(tmp_path / "a.tsv", "Sample\tMarker\na\tm1\n")
    _write(tmp_path / "b.tsv", "Sample\tPaper\nb\tp1\n")
    output = _write(tmp_path / "out" / "all.tsv", "previous\n")
    with pytest.raises(ValueError, match="differs"):
        collect_files(str(tmp_path / "*.tsv"), str(output))
    assert output.read_text() == "previous\n"
    assert [p.name for p in output.parent.iterdir()] == ["all.tsv"]


def test_empty_glob_keeps_previous_output(tmp_path):
    output = _write(tmp_path / "all.tsv", "previous\n")
    assert collect_files(str(tmp_path / "none" / "*.tsv"), str(output)) is None
    assert output.read_text() == "previous\n"


def test_output_inside_its_glob_is_not_read(tmp_path):
    _write(tmp_path / "a.tsv", "Sample\na\n")
    output = tmp_path / "all.tsv"
    for _ in range(2):
        collect_files(str(tmp_path / "*.tsv"), str(output))
    assert output.read_text() == "Sample\na\n"


def test_config_collect_files(tmp_path):
    good = {"input": "/x/*.tsv", "output": "/y/all.tsv"}
    assert config_module.load_config(_config_file(tmp_path, [good]))["submodule_params"]["collect_files"] == [good]
    with pytest.raises(KeyError):
        config_module.load_config(_config_file(tmp_path, [{"input": "/x/*.tsv"}]))
    for bad in ([{**good, "input": "/x/*.vcf"}],
                [{**good, "output": "/y/all.vcf.gz"}],
                [{**good, "input": []}],
                [{**good, "format": "xlsx"}],
                [{**good, "delimiter": ","}],
                [good, {**good, "input": "/z/*.tsv"}],
                {"input": "/x/*.tsv"}):
        with pytest.raises(ValueError):
            config_module.load_config(_config_file(tmp_path, bad))


def test_scan_runs_collections_past_a_failure(tmp_path, caplog):
    _write(tmp_path / "a.tsv", "Sample\na\n")
    _write(tmp_path / "b.tsv", "Strain\nb\n")
    _write(tmp_path / "a.csv", "Strain\na\n")
    output = tmp_path / "collected" / "all.csv"
    config = _config(tmp_path)
    config["submodule_params"]["collect_files"] = [
        {"input": str(tmp_path / "*.tsv"), "output": str(tmp_path / "out" / "mismatch.tsv")},
        {"input": str(tmp_path / "*.csv"), "output": str(output), "format": "csv"},
    ]
    (tmp_path / "nfflu_summary").mkdir()
    scan_once(config)
    assert "collect_files_failed" in caplog.text
    assert output.read_text() == "Strain\na\n"
