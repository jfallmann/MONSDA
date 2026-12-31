"""Nextflow passthrough flags: checks must match the dashed CLI options."""

import pytest

pytest.importorskip("snakemake")

import MONSDA.RunMONSDA as mr  # noqa: E402


@pytest.mark.parametrize(
    "args,names,expected",
    [
        (["-resume"], ["resume"], True),
        (["--resume"], ["resume"], True),
        (["resume"], ["resume"], True),
        (["-with-conda"], ["with-conda"], True),
        (["-with-apptainer"], ["apptainer", "with-apptainer"], True),
        (["-with-singularity=x"], ["with-singularity"], True),
        (["-profile", "slurm"], ["resume", "with-conda"], False),
        (None, ["resume"], False),
    ],
)
def test_nextflow_option_present(args, names, expected):
    assert mr._nextflow_option_present(args, *names) is expected


@pytest.fixture
def stub_nextflow(monkeypatch, tmp_path):
    monkeypatch.chdir(tmp_path)
    (tmp_path / "JOBS").mkdir()
    cfg = {
        "MAXTHREADS": "2",
        "BINS": "/opt/MONSDA/scripts",
        "VERSION": mr.__version__,
    }
    writeouts = []
    monkeypatch.setattr(mr, "load_configfile", lambda path: dict(cfg))
    monkeypatch.setattr(mr.mu, "link_bgz_to_gz", lambda config: config)
    monkeypatch.setattr(mr.mp, "create_skeleton", lambda *a, **k: None)
    monkeypatch.setattr(mr.mp, "get_conditions", lambda config: {})
    monkeypatch.setattr(mr.mv, "write_versions", lambda *a, **k: None)
    monkeypatch.setattr(mr.mu, "makeoutdir", lambda *a, **k: None)
    monkeypatch.setattr(mr, "_fastq_steps", lambda *a: False)
    monkeypatch.setattr(mr, "_check_peak_samples", lambda *a: None)
    monkeypatch.setattr(mr, "_check_de_peak_samples", lambda *a: None)
    monkeypatch.setattr(mr.mw, "nf_get_processes", lambda config: (["QC"], [], []))

    def fake_make_pre(*args, **kwargs):
        writeouts.append(kwargs.get("writeout"))
        return [("pre.nf", "pre.json", "", {})]

    def fail_runjob(command):
        raise AssertionError("save=True must not execute " + command)

    monkeypatch.setattr(mr.mw, "nf_make_pre", fake_make_pre)
    monkeypatch.setattr(mr, "runjob", fail_runjob)
    configfile = tmp_path / "config.json"
    configfile.write_text("{}")
    return tmp_path, configfile, writeouts


def _run(stub, optionalargs):
    tmp_path, configfile, writeouts = stub
    commands = tmp_path / "JOBS" / "MONSDA.commands"
    if commands.exists():
        commands.unlink()
    mr.run_nextflow(
        str(configfile),
        ".",
        True,
        2,
        False,
        "INFO",
        save=True,
        optionalargs=optionalargs,
    )
    return commands.read_text(), writeouts


def test_with_conda_is_not_appended_twice(stub_nextflow):
    text, _ = _run(stub_nextflow, ["-with-conda"])
    assert text.count("-with-conda") == 1
    assert "-resume" not in text


@pytest.mark.parametrize("flag", ["-with-apptainer", "-with-singularity"])
def test_container_flag_suppresses_with_conda(stub_nextflow, flag):
    text, _ = _run(stub_nextflow, [flag])
    assert "-with-conda" not in text
    assert flag in text


def test_resume_is_detected_and_workflows_are_still_written(stub_nextflow):
    text, writeouts = _run(stub_nextflow, ["-resume"])
    assert "-resume" in text
    assert text.count("-with-conda") == 1
    assert writeouts == [True]
