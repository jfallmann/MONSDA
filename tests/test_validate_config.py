"""Tests of the ChIP-seq checks of the agent skill's scripts/validate_config.py

The script is run as a subprocess on configs derived from the shipped
ChIP-seq example, the checks follow MONSDA's own startup checks.
"""
import copy
import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
VALIDATOR = REPO / ".agents" / "skills" / "monsda" / "scripts" / "validate_config.py"
EXAMPLE = REPO / "configs" / "tutorial_chipseq.json"

if not VALIDATOR.is_file() or not EXAMPLE.is_file():
    pytest.skip("skill script or example config not part of this tree", allow_module_level=True)


@pytest.fixture()
def rundir(tmp_path):
    """run directory with the files the example config names"""
    for name in ("ecoli.fa.gz", "ecoli.gtf.gz", "ecoli.gff.gz", "blacklist.bed"):
        (tmp_path / "GENOMES" / "Ecoli").mkdir(parents=True, exist_ok=True)
        (tmp_path / "GENOMES" / "Ecoli" / name).write_text("")
    return tmp_path


def _base():
    config = json.loads(EXAMPLE.read_text())
    try:
        import MONSDA

        config["VERSION"] = MONSDA.__version__
    except ImportError:
        pass
    return config


def _run(tmp_path, rundir, mutate=None, *args):
    config = _base()
    if mutate:
        mutate(config)
    path = tmp_path / "config.json"
    path.write_text(json.dumps(config))
    result = subprocess.run(
        [sys.executable, str(VALIDATOR), str(path), "--base", str(rundir), *args],
        capture_output=True,
        text=True,
    )
    return result.returncode, result.stdout + result.stderr


def _opts(config, cond="WT"):
    return config["PEAKS"]["Ecoli"][cond]["macs3"]["OPTIONS"]


def test_example_config_is_accepted(tmp_path, rundir):
    code, out = _run(tmp_path, rundir)
    assert code == 0, out
    assert "warning" not in out, out


def test_missing_blacklist_file_is_a_warning(tmp_path, rundir):
    (rundir / "GENOMES" / "Ecoli" / "blacklist.bed").unlink()
    code, out = _run(tmp_path, rundir)
    assert code == 0, out
    assert "BLACKLIST file not found" in out


@pytest.mark.parametrize(
    "mutate, message",
    [
        (lambda c: c["DE"].__setitem__("COUNTON", "peek"), "DE.COUNTON has to be"),
        (
            lambda c: c.__setitem__("WORKFLOWS", "MAPPING, DEDUP, DE"),
            "PEAKS is not in WORKFLOWS",
        ),
        (
            lambda c: c.__setitem__("WORKFLOWS", "MAPPING, DEDUP, DE, PEAKS"),
            "please list PEAKS before DE",
        ),
        (lambda c: c["DE"].__setitem__("PEAKTOOL", "macs2"), "not a tool of the PEAKS step"),
        (lambda c: c["DE"].__setitem__("PEAKTOOL", "piranha"), "only written by macs2, macs3"),
        (
            lambda c: c["DE"]["Ecoli"]["WT"]["deseq2"]["OPTIONS"].__setitem__("COUNTON", "peaks"),
            "would be ignored: COUNTON and PEAKTOOL",
        ),
        (
            lambda c: _opts(c).__setitem__("BLACKLIST", "x.bed"),
            "PEAKS.Ecoli.WT.macs3.OPTIONS.BLACKLIST",
        ),
        (
            lambda c: c["PEAKS"]["Ecoli"]["KO"].__setitem__("FILTER", "-q 30"),
            "PEAKS.Ecoli.KO.FILTER",
        ),
        (lambda c: c["PEAKS"].__setitem__("FILTER", "-q 30"), "PEAKS.FILTER"),
        (lambda c: c["PEAKS"].__setitem__("IDR", "maybe"), "PEAKS.IDR has to be true or false"),
        (lambda c: c["PEAKS"].__setitem__("CHIPQC", 2), "PEAKS.CHIPQC has to be true or false"),
        (lambda c: _opts(c).__setitem__("CONSENSUS", "2"), "CONSENSUS has to be"),
        (lambda c: _opts(c).__setitem__("CONSENSUS", "minreps=0"), "CONSENSUS has to be"),
        (lambda c: _opts(c).__setitem__("FILTER", ["-q", "30"]), "FILTER has to be a string"),
        (lambda c: _opts(c).__setitem__("PRESEQ", 5), "PRESEQ has to be a string"),
        (lambda c: c["PEAKS"].__setitem__("BLACKLIST", ["a.bed"]), "BLACKLIST has to be"),
    ],
)
def test_mistakes_are_errors(tmp_path, rundir, mutate, message):
    code, out = _run(tmp_path, rundir, mutate)
    assert code == 1, out
    assert message in out, out


def test_ip_without_control_is_a_warning(tmp_path, rundir):
    code, out = _run(tmp_path, rundir, lambda c: c["PEAKS"]["COMPARABLE"].pop("KO_ip2"))
    assert code == 0, out
    assert "no control in COMPARABLE" in out
    assert "Ecoli/KO/KO_ip2" in out


def test_accepted_spellings_and_levels(tmp_path, rundir):
    def mutate(config):
        config["PEAKS"]["IDR"] = "yes"
        config["PEAKS"]["CHIPQC"] = 1
        config["PEAKS"].pop("BLACKLIST")
        config["PEAKS"]["Ecoli"]["KO"]["BLACKLIST"] = "GENOMES/Ecoli/blacklist.bed"
        _opts(config)["CONSENSUS"] = " MinReps = 3 "
        config["DE"]["COUNTON"] = "Peaks"
        config["DE"]["PEAKTOOL"] = ""

    code, out = _run(tmp_path, rundir, mutate)
    assert code == 0, out


def test_qc_options_are_only_checked_with_chipqc(tmp_path, rundir):
    def mutate(config):
        config["PEAKS"]["CHIPQC"] = False
        _opts(config)["PRESEQ"] = 5

    code, out = _run(tmp_path, rundir, mutate)
    assert code == 0, out


def test_nextflow_ignores_peaks_keys_and_refuses_counton(tmp_path, rundir):
    def mutate(config):
        config["PEAKS"]["IDR"] = "maybe"

    code, out = _run(tmp_path, rundir, mutate, "--nextflow")
    assert code == 1, out
    assert "only available for Snakemake" in out
    assert "PEAKS.IDR" not in out

    def genes(config):
        mutate(config)
        config["DE"]["COUNTON"] = "genes"

    code, out = _run(tmp_path, rundir, genes, "--nextflow")
    assert code == 0, out


def test_other_peak_callers_get_a_warning(tmp_path, rundir):
    def mutate(config):
        config["DE"].pop("COUNTON")
        config["DE"].pop("PEAKTOOL")
        config["PEAKS"]["TOOLS"] = {"piranha": "piranha"}
        for cond in ("WT", "KO"):
            config["PEAKS"]["Ecoli"][cond] = {"piranha": {"OPTIONS": {}}}

    code, out = _run(tmp_path, rundir, mutate)
    assert code == 0, out
    assert "only applies to macs2, macs3" in out


def test_config_without_chipseq_keys_is_unchanged(tmp_path, rundir):
    def mutate(config):
        config["WORKFLOWS"] = "MAPPING, DEDUP"
        config.pop("PEAKS")
        config.pop("DE")

    code, out = _run(tmp_path, rundir, mutate)
    assert code == 0, out
    assert "warning" not in out, out
