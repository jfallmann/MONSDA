"""Sub-workflows of the post-processing steps as both engines generate them

The steps run over the conditions of a config together. The configs are small ones with
empty placeholder files for reads, BAMs, reference and annotation. Snakemake sub-workflows
are read with a dry run, which needs no tool and runs no job.
"""
import json
import os
import shlex
import shutil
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


# --- strandedness of kallisto -------------------------------------------------

KALLISTO = """#!/bin/sh
echo "$@" >> "$KALLISTO_CALLS"
mode=$1
while [ $# -gt 0 ]; do case $1 in -i) idx=$2;; -o) out=$2;; esac; shift; done
if [ $mode = index ]; then touch $idx; exit 0; fi
mkdir -p $out && touch $out/abundance.tsv $out/abundance.h5 $out/run_info.json
"""


def _strand_options(calls):
    """the options of the kallisto quant calls that are about the strand or the fragment length"""
    calls = {x.split("quant ", 1)[1] for x in calls if "quant " in x}  # a dry run can print a call twice
    assert len(calls) == sum(map(len, SAMPLES.values())), calls
    options = ("--fr-stranded", "--rf-stranded", "-rf-stranded", "-l", "SF", "SR", "U")
    return {" ".join(y for y in x.split() if y in options) for x in calls}


@pytest.mark.parametrize("layout,strand,option,trimming", [
    ("single", ",rf", "--rf-stranded", True), ("paired", ",rf", "--rf-stranded", True),
    ("single", ",rf", "--rf-stranded", False), ("paired", ",rf", "--rf-stranded", False),
    # the expression is the same in all rules, see the test below
    ("single", "", "", False), ("single", ",unstranded", "", False),
    ("single", ",fr", "--fr-stranded", False), ("single", ",SF", "--fr-stranded", False),
    ("single", ",ISF", "--fr-stranded", False), ("single", ",SR", "--rf-stranded", False),
    ("single", ",ISR", "--rf-stranded", False),
])
def test_kallisto_gets_the_strandedness(root, layout, strand, option, trimming):
    """kallisto warns about -rf-stranded with one dash and counts the reads as unstranded"""
    config = _config("COUNTING", ["kallisto"], mapping=False, sequencing=layout + strand)
    if trimming:
        config["WORKFLOWS"] = "TRIMMING,COUNTING"
        entry = {"trimgalore": {"OPTIONS": {"TRIM": ""}}}
        config["TRIMMING"] = {"TOOLS": {"trimgalore": "trim_galore"}, "E": {x: entry for x in SAMPLES}}
    for condition, names in SAMPLES.items():
        for name in names:
            for mate in ("_R1", "_R2") if layout == "paired" else ("",):
                for path in (f"FASTQ/E/{condition}/{name}{mate}.fastq.gz",
                             f"TRIMMED_FASTQ/trimgalore/E/{condition}/{name}{mate}_trimmed.fastq.gz"):
                    if trimming or path.startswith("FASTQ"):
                        (root / path).parent.mkdir(parents=True, exist_ok=True)
                        (root / path).touch()
    [job] = _generate(config, "COUNTING")
    done = subprocess.run(
        [sys.executable, "-m", "snakemake", "-s", job[0], "--configfile", job[1],
         "--directory", str(root), "-j", "1", "-n", "-p"],
        capture_output=True, text=True, env={**os.environ, "PYTHONPATH": str(REPO)},
    )
    assert done.returncode == 0, done.stdout[-3000:] + done.stderr[-3000:]
    assert _strand_options((done.stdout + done.stderr).splitlines()) == {option}


def test_all_rules_of_kallisto_translate_the_strandedness_alike():
    lines = [
        x.strip() for name in ("kallisto.smk", "kallisto_trim.smk")
        for x in (REPO / "workflows" / name).read_text().splitlines() if "stranded = lambda" in x]
    assert len(lines) == 4 and len(set(lines)) == 1


@pytest.mark.engine
@pytest.mark.parametrize("strand,option", [
    ("", ""), (",fr", "--fr-stranded"), (",ISR", "--rf-stranded")], ids=["none", "fr", "ISR"])
def test_kallisto_of_nextflow_gets_the_strandedness_of_single_end_reads(
    root, monkeypatch, strand, option
):
    """-l SF is an option of salmon, for kallisto -l is the length of the fragments"""
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    (root / "bin").mkdir()
    (root / "bin" / "kallisto").write_text(KALLISTO)
    (root / "bin" / "kallisto").chmod(0o755)
    monkeypatch.setenv("PATH", f"{root / 'bin'}{os.pathsep}{os.environ['PATH']}")
    monkeypatch.setenv("KALLISTO_CALLS", str(root / "calls"))
    config = _config("COUNTING", ["kallisto"], mapping=False, sequencing="single" + strand)
    workflow, _, options, params = _generate(config, "COUNTING", nextflow=True)[0]
    call = ["nextflow", "run", workflow, "-ansi-log", "false", "-w", str(root / "work")]
    for key, value in params.items():
        call += [f"--{key}", str(value)]
    done = subprocess.run(
        call + shlex.split(options),
        capture_output=True, text=True, timeout=300, cwd=root,
        env={**os.environ, "JAVA_TOOL_OPTIONS": "-XX:-UseContainerSupport"},
    )
    assert done.returncode == 0, done.stdout[-3000:] + done.stderr[-3000:]
    assert _strand_options((root / "calls").read_text().splitlines()) == {option}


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
