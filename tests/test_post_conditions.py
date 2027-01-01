"""Sub-workflows of the post-processing steps as both engines generate them

The steps run over the conditions of a config together. The configs are small ones with
empty placeholder files for reads, BAMs, reference and annotation. Snakemake sub-workflows
are read with a dry run, which needs no tool and runs no job.
"""
import json
import os
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("snakemake.utils")

import MONSDA.Params as mp  # noqa: E402
import MONSDA.Workflows as mw  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
SAMPLES = {"wt": ["a", "b"], "ko": ["c", "d"], "het": ["e", "f"]}
BINS = {
    ("COUNTING", "countreads"): "featureCounts",
    ("MAPPING", "star"): "STAR",
    ("DE", "deseq2"): "Analysis/DE/DESEQ2.R",
    ("DE", "edger"): "Analysis/DE/EDGER.R",
    ("DAS", "diego"): "diego.py",
}


def _config(step, tools, mapping=True, sequencing="single", without=()):
    """the step with these tools for three conditions of two samples, after MAPPING with STAR

    The conditions in without have no entry in the step.
    """
    config = {
        "WORKFLOWS": f"MAPPING,{step}" if mapping else step,
        "BINS": "",
        "MAXTHREADS": "2",
        "SETTINGS": {"E": {}},
        step: {"TOOLS": {x: BINS.get((step, x), x) for x in tools}, "E": {}},
    }
    if step == "COUNTING":
        config[step]["FEATURES"] = {"exon": "Parent"}
    if mapping:
        config["MAPPING"] = {"TOOLS": {"star": "STAR"}, "E": {}}
    for condition, names in SAMPLES.items():
        config["SETTINGS"]["E"][condition] = {
            "SAMPLES": list(names), "GROUPS": [condition] * len(names), "SEQUENCING": sequencing,
            "REFERENCE": "GENOMES/ref.fa.gz", "ANNOTATION": {"GTF": "GENOMES/ref.gtf.gz", "GFF": ""},
            "TYPES": "", "BATCHES": "", "INDEX": "", "PREFIX": "",
        }
        config[step]["E"][condition] = {x: {"OPTIONS": {"INDEX": "", step: ""}} for x in tools}
        if mapping:
            config["MAPPING"]["E"][condition] = {"star": {"OPTIONS": {"INDEX": "", "MAP": ""}}}
        if condition in without:
            del config[step]["E"][condition]
    return config


@pytest.fixture()
def root(tmp_path, monkeypatch, tree_paths):
    """run directory with empty reads, BAMs and genome files"""
    monkeypatch.chdir(tmp_path)
    for name in ("ref.fa.gz", "ref.gtf.gz"):
        (tmp_path / "GENOMES").mkdir(exist_ok=True)
        (tmp_path / "GENOMES" / name).touch()
    for condition, names in SAMPLES.items():
        for top, suffixes in (
            ("FASTQ", (".fastq.gz",)),
            ("MAPPED/star", ("_mapped_sorted.bam", "_mapped_sorted_unique.bam")),
        ):
            (tmp_path / top / "E" / condition).mkdir(parents=True)
            for name in names:
                for suffix in suffixes:
                    (tmp_path / top / "E" / condition / (name + suffix)).touch()
    return tmp_path


def _generate(config, step, nextflow=False):
    """the jobs of the step as RunMONSDA asks for them"""
    _pre, sub, _post = mw.get_processes(config)
    conditions = mp.get_conditions(config)
    mp.create_skeleton("SubFlows" if nextflow else "SubSnakes", None)
    return (mw.nf_make_post if nextflow else mw.make_post)(
        step,
        config,
        mp.get_samples_postprocess(config, step),
        conditions,
        "SubFlows" if nextflow else "SubSnakes",
        "INFO",
        combinations=mw.get_combo(sub, config, conditions) if sub else None,
    )


def _dry_run(job, root):
    """the files the jobs of a Snakemake sub-workflow write, from its dry run"""
    done = subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", job[0], "--configfile", job[1],
         "--directory", str(root), "-j", "1", "-n"],
        capture_output=True, text=True, env={**os.environ, "PYTHONPATH": str(REPO)},
    )
    assert done.returncode == 0, done.stdout[-3000:] + done.stderr[-3000:]
    files = set()
    for line in (done.stdout + done.stderr).splitlines():
        if line.strip().startswith("output:"):
            files.update(x.strip() for x in line.split("output:", 1)[1].split(","))
    return files


@pytest.mark.parametrize("mapping", [True, False], ids=["after-mapping", "counting-alone"])
@pytest.mark.parametrize("tool", ["kallisto", "salmon"])
def test_a_quantifier_without_trimming_builds_its_job_list(root, tool, mapping):
    """kallisto asked for <sample>_counts.sf.gz, which no rule of the sub-workflow writes"""
    [job] = _generate(_config("COUNTING", [tool], mapping=mapping), "COUNTING")
    written = _dry_run(job, root)
    combo = "star/" if mapping else ""
    for condition, names in SAMPLES.items():
        for name in names:
            assert f"COUNTS/{combo}{tool}/E/{condition}/{name}_counts.gz" in written


# --- a condition without an entry in the step --------------------------------


@pytest.mark.parametrize("nextflow", [False, True], ids=["snakemake", "nextflow"])
@pytest.mark.parametrize("without", ["wt", "het"], ids=["first", "last"])
@pytest.mark.parametrize("step,tools", [
    ("COUNTING", ["countreads", "salmon"]), ("TRACKS", ["ucsc"]), ("PEAKS", ["piranha"]),
    ("PEAKS", ["macs3", "scyphy"]), ("DE", ["deseq2", "edger"]), ("DEU", ["edger"]),
    ("DAS", ["edger", "diego"]), ("DTU", ["drimseq"]), ("CIRCS", ["ciri2"]), ("FUSIONS", ["starfusion"]),
], ids=lambda x: x if isinstance(x, str) else "-".join(x))
def test_the_step_runs_for_the_conditions_with_an_entry(root, caplog, step, tools, without, nextflow):
    """Generation ended at a template None.smk or None.nf"""
    config = _config(step, tools, without=[without])
    if step == "CIRCS":  # CIRI2 reads the BAMs of BWA
        config["MAPPING"]["TOOLS"] = {"bwa": "bwa"}
        for entry in config["MAPPING"]["E"].values():
            entry["bwa"] = entry.pop("star")
    with caplog.at_level("WARNING"):
        jobs = _generate(config, step, nextflow)
    # COUNTING of Nextflow is one call per feature, more than one job can have the same files
    assert len({x[1] for x in jobs}) == len(tools)
    left = [x for x in SAMPLES if x != without]
    for job in jobs:
        sub = json.loads(Path(job[1]).read_text())
        assert set(sub["SETTINGS"]["E"]) == set(left) == set(sub[step]["E"])
        assert sorted(sub["SAMPLES"]) == sorted(f"E/{c}/{x}" for c in left for x in SAMPLES[c])
        assert f"E/{without}/" not in Path(job[0]).read_text()
        assert f"E/{without}/" not in str(job[2:])
    said = [r.getMessage() for r in caplog.records if f"skipping {step} for its samples" in r.getMessage()]
    assert len(said) == 1 and f"Condition E/{without} has no entry for {step}" in said[0]


@pytest.mark.parametrize("step,tool", [("COUNTING", "salmon"), ("DE", "deseq2"), ("TRACKS", "ucsc")])
def test_the_job_list_is_the_one_of_a_config_without_the_condition(root, step, tool):
    [job] = _generate(_config(step, [tool], without=["wt"]), step)
    written = _dry_run(job, root)
    assert any("E/ko/" in x for x in written) and not any("E/wt/" in x for x in written)
    config = _config(step, [tool])
    for section in ("SETTINGS", "MAPPING", step):
        del config[section]["E"]["wt"]
    [job] = _generate(config, step)
    assert _dry_run(job, root) == written


@pytest.mark.parametrize("nextflow", [False, True], ids=["snakemake", "nextflow"])
@pytest.mark.parametrize("unmapped", list(SAMPLES))
def test_a_condition_that_is_not_mapped_does_not_stop_the_step(root, unmapped, nextflow):
    """The combinations of the first condition decide, without an entry in MAPPING it had none"""
    config = _config("DE", ["edger"])
    expected = [Path(x[0]).name for x in _generate(config, "DE", nextflow)]
    assert len(expected) == 1
    del config["MAPPING"]["E"][unmapped]
    jobs = _generate(config, "DE", nextflow)
    assert [Path(x[0]).name for x in jobs] == expected
    if not nextflow:  # the BAMs of all conditions are in place
        counted = {x.split("/")[-2] for x in _dry_run(jobs[0], root) if x.endswith(".counts.gz")}
        assert counted == set(SAMPLES)


def test_de_on_consensus_peaks_decides_itself_which_condition_it_needs():
    """mp.de_peak_conditions stops for a condition with samples to count, it must see it"""
    config = _config("DE", ["deseq2"], without=["wt"])
    conditions = mp.get_conditions(config)
    assert mw.step_conditions(config, "DE", conditions)[1] == [("E", "wt")]
    config["DE"]["COUNTON"] = "peaks"
    assert mw.step_conditions(config, "DE", conditions) == (conditions, [])
