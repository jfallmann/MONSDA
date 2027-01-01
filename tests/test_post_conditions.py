"""Sub-workflows of the post-processing steps as both engines generate them

The steps run over the conditions of a config together. The configs are small ones with
empty placeholder files for reads, BAMs, reference and annotation. Snakemake sub-workflows
are read with a dry run, which needs no tool and runs no job.
"""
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
}


def _config(step, tools, mapping=True, sequencing="single"):
    """the step with these tools for three conditions of two samples, after MAPPING with STAR"""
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
