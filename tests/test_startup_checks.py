"""Checks MONSDA makes on the whole config when it starts, before a step is generated

Each check is called on a config derived from the shipped ChIP-seq example, and once
through ``main()`` of MONSDA with the engine call replaced, so that the test also holds
for the place the check is called from and for ``--save``.
"""
import json
import subprocess
import sys
from pathlib import Path

import pytest

REPO = Path(__file__).resolve().parents[1]
EXAMPLE = REPO / "configs" / "tutorial_chipseq.json"
VALIDATOR = REPO / ".agents" / "skills" / "monsda" / "scripts" / "validate_config.py"

if not EXAMPLE.is_file():
    pytest.skip("example config not part of this tree", allow_module_level=True)

import MONSDA  # noqa: E402
import MONSDA.Params as mp  # noqa: E402
import MONSDA.Utils as mu  # noqa: E402

GENOME_FILES = ("ecoli.fa.gz", "ecoli.gtf.gz", "ecoli.gff.gz", "blacklist.bed")


def _config(mutate=None):
    config = json.loads(EXAMPLE.read_text())
    config["VERSION"] = MONSDA.__version__
    if mutate:
        mutate(config)
    return config


@pytest.fixture()
def rundir(tmp_path, monkeypatch):
    """working directory with the genome files the example config names"""
    genomes = tmp_path / "GENOMES" / "Ecoli"
    genomes.mkdir(parents=True)
    for name in GENOME_FILES:
        (genomes / name).write_text("")
    monkeypatch.chdir(tmp_path)
    return tmp_path


def _start(rundir, monkeypatch, config, *args):
    """main() of MONSDA on the config, the engine call replaced

    Returns the message MONSDA stopped with (None if it did not stop) and whether the
    start reached the engine call, which is where the startup checks are behind it.
    """
    import MONSDA.RunMONSDA as mr

    path = rundir / "config.json"
    path.write_text(json.dumps(config))
    reached = list()
    monkeypatch.setattr(mr, "run_snakemake", lambda *a, **k: reached.append("snakemake"))
    monkeypatch.setattr(mr, "run_nextflow", lambda *a, **k: reached.append("nextflow"))
    monkeypatch.setattr(mr.mw, "sm_check_version", lambda *a, **k: True)
    monkeypatch.setattr(mr.mw, "nf_check_version", lambda *a, **k: "99.0.0")
    monkeypatch.setenv("MONSDA_SHELL_EXECUTABLE", "/bin/bash")
    monkeypatch.setattr(
        sys, "argv", ["monsda", "-c", str(path), "-d", str(rundir), "-j", "1", *args]
    )
    level = mr.log.level
    try:
        mr.main()
    except SystemExit as stop:
        return str(stop.code), bool(reached)
    finally:
        mr.log.setLevel(level)
    return None, bool(reached)


def _records(caplog, level, text):
    return [
        r.getMessage()
        for r in caplog.records
        if r.levelname == level and text in r.getMessage()
    ]


# --- a binary name that is known to be wrong ---------------------------------


def _bwa2(binary):
    def mutate(config):
        mapping = config["MAPPING"]
        mapping["TOOLS"] = {"bwa2": binary}
        for condition in mapping["Ecoli"].values():
            condition["bwa2"] = condition.pop("bwa")
    return mutate


@pytest.mark.parametrize("args", [(), ("--save",), ("--nextflow", "--save")])
def test_wrong_binary_of_bwa2_stops_a_run_and_a_save(rundir, monkeypatch, caplog, args):
    with caplog.at_level("ERROR"):
        message, reached = _start(rundir, monkeypatch, _config(_bwa2("bwa2-mem")), *args)
    assert not reached
    assert message.startswith("TOOLS config invalid: MAPPING.TOOLS has")
    assert 'Please write "bwa2": "bwa-mem2"' in message
    assert len(_records(caplog, "ERROR", "bwa2-mem")) == 1


def test_only_the_known_wrong_binary_of_a_step_in_workflows_is_refused():
    mp.check_tool_binaries(_config(_bwa2("bwa-mem2")))
    # a binary this table does not know is not judged
    mp.check_tool_binaries(_config(_bwa2("my-bwa")))
    # MAPPING not in WORKFLOWS: nothing calls the binary
    config = _config(_bwa2("bwa2-mem"))
    config["WORKFLOWS"] = "PEAKS"
    mp.check_tool_binaries(config)
    # arguments behind the binary are kept in the replacement
    with pytest.raises(mu.ConfigError, match='Please write "bwa2": "bwa-mem2 -x"'):
        mp.check_tool_binaries(_config(_bwa2("bwa2-mem -x")))


def _validate(rundir, config):
    path = rundir / "config.json"
    path.write_text(json.dumps(config))
    result = subprocess.run(
        [sys.executable, str(VALIDATOR), str(path), "--base", str(rundir)],
        capture_output=True,
        text=True,
    )
    return result.returncode, result.stdout + result.stderr


@pytest.mark.skipif(not VALIDATOR.is_file(), reason="skill script not part of this tree")
def test_validator_of_the_skill_refuses_the_wrong_binary_of_bwa2(rundir):
    code, out = _validate(rundir, _config(_bwa2("bwa2-mem")))
    assert code == 1, out
    assert 'Please write "bwa2": "bwa-mem2"' in out
    code, out = _validate(rundir, _config(_bwa2("bwa-mem2")))
    assert code == 0, out


# --- an IP sample without control --------------------------------------------


def _without_sample(config, condition, name):
    leaf = config["SETTINGS"]["Ecoli"][condition]
    idx = leaf["SAMPLES"].index(name)
    for key in ("SAMPLES", "GROUPS"):
        leaf[key].pop(idx)


def _ko_ip2_without_entry(config):
    # its input goes too: an input that is the control of no IP is called as IP itself
    config["PEAKS"]["COMPARABLE"].pop("KO_ip2")
    _without_sample(config, "KO", "KO_input2")


def test_ip_without_entry_in_comparable_is_one_warning_and_no_stop(rundir, monkeypatch, caplog):
    with caplog.at_level("WARNING"):
        message, reached = _start(
            rundir, monkeypatch, _config(_ko_ip2_without_entry), "--save"
        )
    assert message is None and reached
    warnings = _records(caplog, "WARNING", "WITHOUT control")
    assert len(warnings) == 1, warnings
    assert "1 IP sample has no entry in PEAKS.COMPARABLE" in warnings[0]
    # the IP, not the controls and not the IPs that have one
    assert warnings[0].split("macs3: ")[1].split(". ")[0] == "Ecoli/KO/KO_ip2"


def test_no_warning_for_controls_and_conditions_that_are_not_called(caplog):
    with caplog.at_level("WARNING"):
        mp.check_peak_options(_config())
    assert not _records(caplog, "WARNING", "WITHOUT control")

    def mutate(config):
        _ko_ip2_without_entry(config)
        config["PEAKS"]["Ecoli"].pop("KO")  # no peaks are called for KO

    with caplog.at_level("WARNING"):
        mp.check_peak_options(_config(mutate))
    assert not _records(caplog, "WARNING", "WITHOUT control")


def test_no_sample_with_a_control_is_one_warning_that_says_so(caplog):
    with caplog.at_level("WARNING"):
        mp.check_peak_options(_config(lambda c: c["PEAKS"].pop("COMPARABLE")))
    warnings = _records(caplog, "WARNING", "WITHOUT control")
    assert len(warnings) == 1, warnings
    assert "no sample has a control in PEAKS.COMPARABLE, all 8 samples" in warnings[0]
