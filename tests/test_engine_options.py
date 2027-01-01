"""Options of Snakemake and Nextflow on the command line of MONSDA: conda or a container

Each test starts ``main()`` with ``--save``: the sub-workflows and ``JOBS/MONSDA.commands`` are
written and nothing runs. The options are on the calls, and ``BINS`` of the sub-configs is where
the rules look for the scripts of MONSDA: its own directory, or the one inside the container.
"""
import json
import sys
from pathlib import Path

import pytest

pytest.importorskip("snakemake.utils")

import MONSDA  # noqa: E402
import MONSDA.RunMONSDA as mr  # noqa: E402

CONTAINER = "/opt/MONSDA/scripts"
WARNING = "You are not making use of conda or singularity/apptainer"


@pytest.fixture()
def save(tmp_path, monkeypatch, caplog, tree_paths):
    """start MONSDA with these options: (options of the calls, BINS, warning of no conda)"""
    (tmp_path / "FASTQ" / "E" / "wt").mkdir(parents=True)
    (tmp_path / "GENOMES").mkdir()
    for name in ("FASTQ/E/wt/a.fastq.gz", "GENOMES/ref.fa.gz", "GENOMES/ref.gtf.gz"):
        (tmp_path / name).touch()
    (tmp_path / "config.json").write_text(json.dumps({
        "WORKFLOWS": "MAPPING", "BINS": "", "MAXTHREADS": "2", "VERSION": MONSDA.__version__,
        "SETTINGS": {"E": {"wt": {
            "SAMPLES": ["a"], "GROUPS": ["wt"], "SEQUENCING": "single", "REFERENCE": "GENOMES/ref.fa.gz",
            "ANNOTATION": {"GTF": "GENOMES/ref.gtf.gz", "GFF": ""}, "INDEX": "", "PREFIX": ""}}},
        "MAPPING": {"TOOLS": {"star": "STAR"}, "E": {"wt": {"star": {"OPTIONS": {"INDEX": "", "MAP": ""}}}}},
    }))
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(mr.mw, "sm_check_version", lambda *a, **k: True)
    monkeypatch.setattr(mr.mw, "nf_check_version", lambda *a, **k: "99.0.0")
    monkeypatch.setenv("MONSDA_SHELL_EXECUTABLE", "/bin/bash")

    def start(nextflow, options):
        caplog.clear()
        monkeypatch.setattr(sys, "argv", [
            "monsda", "-c", "config.json", "-d", str(tmp_path), "-j", "2", "--save",
            *(["--nextflow"] if nextflow else []), *options.split()])
        level = mr.log.level
        try:
            with caplog.at_level("WARNING"):
                mr.main()
        finally:
            mr.log.setLevel(level)
        call = (tmp_path / "JOBS" / "MONSDA.commands").read_text().splitlines()[-1]
        if nextflow:
            given = call.split("/NextFlowWork ", 1)[1].split(" --BINS ")[0]
        else:
            given = call.split(f" --directory {tmp_path} ", 1)[1].replace("--printshellcmds --show-failed-logs ", "")
        bins = {json.loads(x.read_text())["BINS"] for x in
                (tmp_path / ("SubFlows" if nextflow else "SubSnakes")).glob("*subconfig.json")}
        assert len(bins) == 1
        if nextflow:
            assert f"--BINS {min(bins)} " in call
        return given.strip(), bins.pop(), any(WARNING in r.getMessage() for r in caplog.records)

    return start


SMK_CONDA = "--conda-frontend conda --software-deployment-method conda"


@pytest.mark.parametrize("nextflow,options,call,container,warned", [
    (True, "", "-with-conda", False, False),
    (True, "-with-conda", "-with-conda", False, False),
    (True, "-with-conda /envs/monsda", "-with-conda /envs/monsda", False, False),
    (True, "-without-conda", "-without-conda", False, True),
    (True, "-with-apptainer", "-with-apptainer", True, False),
    (True, "-with-singularity monsda.sif", "-with-singularity monsda.sif", True, False),
    (True, "-with-apptainer=monsda.sif", "-with-apptainer=monsda.sif", True, False),
    (True, "-without-conda -with-apptainer", "-without-conda -with-apptainer", True, False),
    (True, "-profile apptainer", "-profile apptainer", True, False),
    (True, "-profile slurm,singularity", "-profile slurm,singularity", True, False),
    (True, "-profile slurm", "-with-conda -profile slurm", False, False),
    (False, "", SMK_CONDA, False, False),
    (False, "--use-apptainer", "--use-apptainer", True, False),
    (False, "--sdm apptainer", "--sdm apptainer", True, False),
    (False, "--software-deployment-method=apptainer", "--software-deployment-method=apptainer", True, False),
    (False, "--sdm conda", SMK_CONDA + " --sdm conda", False, False),
])
def test_conda_or_container(save, nextflow, options, call, container, warned):
    given, bins, warning = save(nextflow, options)
    assert given == call
    assert (bins == CONTAINER) == container and (container or Path(bins).is_dir())
    assert warning == warned


def test_a_resumed_run_does_not_use_an_old_workflow(save, tmp_path):
    save(True, "")
    [flow] = (tmp_path / "SubFlows").glob("*_subflow.nf")
    text = flow.read_text()
    flow.write_text("// of an older config\n")
    given, _bins, _warning = save(True, "-resume")
    assert given == "-with-conda -resume"
    assert flow.read_text() == text


@pytest.mark.parametrize("container", ["--use-apptainer", "--sdm apptainer"])
def test_the_options_that_only_prepare_the_environments_know_every_container_option(save, container):
    given, bins, _warning = save(False, container + " --apptainer-create-envs-only")
    assert container in given and bins == CONTAINER
    with pytest.raises(SystemExit):
        save(False, container + " --conda-create-envs-only")
