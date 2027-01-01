"""INDEX: a finished index for the quantifiers of COUNTING and DTU, used as it is in both engines

INDEX stands in the entry of the tool, at the condition in the step or in SETTINGS
(mp.step_index). In a config with a MAPPING section the one of SETTINGS is the mapper's.
Without it MONSDA builds one, whose name says what it was made of.
"""
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("snakemake")

import MONSDA.Params as mp  # noqa: E402
import MONSDA.Utils as mu  # noqa: E402
import MONSDA.Workflows as mw  # noqa: E402

CONDS = {"ko": ["a", "b"], "wt": ["c", "d"]}
TOOLS = [("COUNTING", "salmon"), ("COUNTING", "kallisto"), ("COUNTING", "simpleaf"), ("DTU", "dexseq"),
         ("DTU", "drimseq"), ("DTU", "spit")]
INDEX = "IDX/mine.idx"  # as MONSDA calls its own links


def config(step, tool, level=None, trimming=False, **options):
    """one tool of COUNTING or DTU for two conditions, INDEX at a level: tool, condition or SETTINGS"""
    layout = "singlecell" if tool == "simpleaf" else "paired"
    settings, entries = dict(), dict()
    for cond, samples in CONDS.items():
        settings[cond] = {
            "SAMPLES": list(samples), "GROUPS": [cond] * 2, "SEQUENCING": layout, "REFERENCE": "GENOMES/t.fa.gz",
            "ANNOTATION": {"GTF": "GENOMES/t.gtf.gz", "GFF": ""}, "INDEX": "", "PREFIX": "",
        }
        entries[cond] = {tool: {"OPTIONS": {"INDEX": "", "QUANT": "", **options}}}
        node = {"tool": entries[cond][tool], "condition": entries[cond], "SETTINGS": settings[cond]}.get(level)
        if node is not None:
            node["INDEX"] = INDEX
    ret = {
        "WORKFLOWS": ("TRIMMING," if trimming else "") + step, "BINS": "", "MAXTHREADS": "1",
        "SETTINGS": {"T": settings}, step: {"TOOLS": {tool: tool}, "T": entries},
    }
    if step == "DTU":
        ret[step]["COMPARABLE"] = {"ko-vs-wt": [["ko"], ["wt"]]}
    if trimming:
        ret["TRIMMING"] = {"TOOLS": {"cutadapt": "cutadapt"},
                           "T": {x: {"cutadapt": {"OPTIONS": {"TRIM": ""}}} for x in CONDS}}
    return ret


@pytest.fixture()
def rundir(tmp_path, monkeypatch, tree_paths):
    monkeypatch.chdir(tmp_path)
    for name in ("GENOMES/t.fa.gz", "GENOMES/t.gtf.gz", INDEX + "/info.json", "LOGS/x") + tuple(
        f"FASTQ/T/{cond}/{x}_{r}.fastq.gz" for cond, samples in CONDS.items() for x in samples for r in ("R1", "R2")
    ):
        Path(name).parent.mkdir(parents=True, exist_ok=True)
        Path(name).write_text("")
    return tmp_path


def jobs(conf, step, engine):
    """the jobs of the step, one per SET, as the generator of the engine returns them"""
    conds = mp.get_conditions(conf)
    sub = mw.get_processes(conf)[1]
    combos = mw.get_combo(sub, conf, conds) if sub else None
    subdir, make = ("SubFlows", mw.nf_make_post) if engine == "nf" else ("SubSnakes", mw.make_post)
    mp.create_skeleton(subdir, None)
    return make(step, conf, mp.get_samples_postprocess(conf, step), conds, subdir, "INFO", combinations=combos)


def generate(conf, step, engine):
    """the job of a step without SET"""
    (job,) = jobs(conf, step, engine)
    return job


def dry_run(job):
    """the commands of a dry run of a generated Snakemake workflow"""
    run = subprocess.run(
        [sys.executable, "-m", "snakemake", "-n", "-p", "-s", job[0], "--configfile", job[1], "--directory", "."],
        capture_output=True, text=True,
    )
    assert run.returncode == 0, run.stdout + run.stderr
    return run.stdout


def trimmed_files():
    for x in (f"TRIMMED_FASTQ/cutadapt/T/{c}/{s}_{r}_trimmed.fastq.gz"
              for c, samples in CONDS.items() for s in samples for r in ("R1", "R2")):
        Path(x).parent.mkdir(parents=True, exist_ok=True)
        Path(x).write_text("")


INDEX_RULE = re.compile(r"^rule (?:salmon_index|kallisto_index|generate_index):.*?^ +output: (.*?)$", re.M | re.S)
# simpleaf reads the trimmed FASTQ files of a run with TRIMMING
SNAKEMAKE = pytest.mark.parametrize("step, tool, trimming", [
    (*x, y) for x in TOOLS for y in (False, True) if y or x[1] != "simpleaf"
])


@SNAKEMAKE
def test_snakemake_takes_the_finished_index_and_builds_none(rundir, step, tool, trimming):
    if trimming:
        trimmed_files()
    out = dry_run(generate(config(step, tool, "condition", trimming), step, "smk"))
    assert not INDEX_RULE.search(out)
    wanted = f"{rundir}/{INDEX}" + ("/index" if tool == "simpleaf" else "")
    assert out.count(f" {wanted} ") == 4, out


@SNAKEMAKE
def test_snakemake_builds_no_index_over_one_of_its_own_that_is_given(rundir, step, tool, trimming):
    if trimming:
        trimmed_files()
    conf = config(step, tool, "condition", trimming)
    for leaf in conf["SETTINGS"]["T"].values():
        leaf["REFERENCE"] = f"{rundir}/GENOMES/t.fa.gz"
    own = config(step, tool, None, trimming)
    own["SETTINGS"] = conf["SETTINGS"]
    (built,) = INDEX_RULE.findall(dry_run(generate(own, step, "smk")))
    built = [x for x in built.split(", ") if "/INDICES/" in x and not x.endswith(".json")]
    assert len(built) == (1 if tool == "simpleaf" else 2), built
    for path in built:
        Path(path, "index").mkdir(parents=True, exist_ok=True)
        os.utime(path, (1, 1))  # older than the reference
        for entry in conf[step]["T"].values():
            entry["INDEX"] = path
        out = dry_run(generate(conf, step, "smk"))
        assert not INDEX_RULE.search(out), path
        assert out.count(f" {path}{'/index' if tool == 'simpleaf' else ''} ") == 4, out


@pytest.mark.parametrize("path, text", [
    ("", ""), (None, None),
    ("GENOMES/one.txt", "GENOMES/one.txt"),
    ("./GENOMES/one.txt", "./GENOMES/one.txt"),
    ("GENOMES/a/b/one.txt", "GENOMES/a/b/one.txt"),
    ("/first/GENOMES/one.txt", "/first/GENOMES/one.txt"),
    ("/data/one.txt", "/data/one.txt"),
    ("own/one.txt", "{}/own/one.txt"),
    ("GENOMES/../own/one.txt", "{}/own/one.txt"),
    ("GENOMES_own/one.txt", "{}/GENOMES_own/one.txt"),
])
def test_a_path_below_the_reference_is_named_as_in_the_config(monkeypatch, path, text):
    """a file next to the index is the same one for all directories, any other is known by its absolute path"""
    for directory in ("/first", "/second"):
        monkeypatch.setattr(os, "getcwd", lambda: directory)
        for reference in ("GENOMES/t.fa.gz", "./GENOMES/t.fa.gz"):
            assert mu.path_for_name(path, reference) == (text and text.format(directory))


@pytest.mark.parametrize("step, tool, trimming, key, value, text", [
    ("COUNTING", "salmon", False, "DECOY", "", None),
    *(("COUNTING", "salmon", x, "DECOY", y, f"-d {y}") for x in (False, True) for y in ("GENOMES/one.txt", "GENOMES/two.txt")),
    *(("COUNTING", "salmon", x, "DECOY", "own/one.txt", "-d {}/own/one.txt") for x in (False, True)),
    *((*x, y, "DECOY", "GENOMES/one.txt", "GENOMES/one.txt") for x in TOOLS[1:] for y in (False, True) if y or x[1] == "kallisto"),
    *((*x, y, "DECOY", "own/one.txt", "{}/own/one.txt") for x in TOOLS[1:] for y in (False, True) if y or x[1] == "kallisto"),
    *(("COUNTING", "simpleaf", True, "ANNOTATION", x, y) for x, y in (
        ("GENOMES/t.gtf.gz", "GENOMES/t.gtf.gz"), ("GENOMES/new.gtf.gz", "GENOMES/new.gtf.gz"), ("own/t.gtf.gz", "{}/own/t.gtf.gz"))),
])
def test_an_index_is_named_by_what_it_is_made_of(rundir, monkeypatch, step, tool, trimming, key, value, text):
    """one index for all directories with the same GENOMES and for both engines (DTU: one for each), another
    one for other decoys or another annotation, and not the one that was built without its decoys"""
    Path("GENOMES/new.gtf.gz").write_text("")
    Path("second").mkdir()
    for name in ("GENOMES", "FASTQ"):
        Path("second", name).symlink_to(rundir / name)
    conf = config(step, tool, trimming=trimming)
    for leaf in conf["SETTINGS"]["T"].values():
        leaf[key] = {tool: value} if key == "DECOY" else {"GTF": value, "GFF": ""}
    made_of = {"INDEX": "", "REF": "GENOMES/t.fa.gz", "DECOY": None, "ENV": tool}
    if tool == "simpleaf":
        made_of["ANNOTATION"] = "GENOMES/t.gtf.gz"
    for directory in (rundir, rundir / "second"):
        monkeypatch.chdir(directory)
        trimmed_files()
        Path("own").mkdir()
        Path("own/t.gtf.gz").write_text("")
        made_of[key] = text and text.format(directory)
        *_, para = generate(conf, step, "nf")
        name = para[step + "UIDXNAME"]
        assert name == f"{tool}_{mu.get_dict_hash(made_of)}"
        # the path the tool is given does not depend on the directory it runs in
        assert para[step + "DECOY"] == (f"{directory}/{value}" if key == "DECOY" and value else None)
        (built,) = INDEX_RULE.findall(dry_run(generate(conf, step, "smk")))
        if step == "DTU":
            name = f"salmon_{mu.get_dict_hash({**made_of, 'ENV': tool + '_DTU'})}"
        assert f"/INDICES/{name}" in built, built


@pytest.mark.parametrize("step, tool, trimming", [
    ("COUNTING", "salmon", False), ("COUNTING", "salmon", True), ("COUNTING", "kallisto", False), ("DTU", "dexseq", True)])
def test_decoys_directly_below_the_step_are_those_of_all_its_conditions(rundir, step, tool, trimming):
    """DECOY of SETTINGS comes after the step, and there the tool before the condition before the step"""
    trimmed_files()
    conf = config(step, tool, trimming=trimming)
    conf[step]["DECOY"] = "GENOMES/step.txt"
    entries = conf[step]["T"].values()
    for place, nodes in (("step", ()), ("condition", entries), ("tool", [x[tool] for x in entries])):
        for leaf in conf["SETTINGS"]["T"].values():
            leaf["DECOY"] = {tool: "GENOMES/settings.txt"}
        for node in nodes:
            node["DECOY"] = f"GENOMES/{place}.txt"
        *_, para = generate(conf, step, "nf")
        assert para[step + "DECOY"] == f"{rundir}/GENOMES/{place}.txt"
        assert f" index  -d {rundir}/GENOMES/{place}.txt " in dry_run(generate(conf, step, "smk"))


@pytest.mark.parametrize("step, tool", TOOLS)
def test_nextflow_gets_the_finished_index_as_the_one_to_read(rundir, step, tool):
    *_, para = generate(config(step, tool, "condition"), step, "nf")
    assert para[step + "UIDX"] == f"{rundir}/{INDEX}"
    # the link to an index that is built stays below INDICES
    assert para[step + "IDX"] == f"{rundir}/GENOMES/INDICES/{tool}.idx"
    *_, para = generate(config(step, tool), step, "nf")
    ending = "" if tool in ("salmon", "simpleaf") else ".idx"
    assert para[step + "UIDX"] == f"GENOMES/INDICES/{para[step + 'UIDXNAME']}{ending}"


@pytest.mark.parametrize("level", ["tool", "condition", "SETTINGS"])
@pytest.mark.parametrize("step, tool", [("COUNTING", "salmon"), ("DTU", "dexseq")])
def test_the_levels_of_index(rundir, step, tool, level):
    conf = config(step, tool, level)
    conds = mp.get_conditions(conf)
    assert mp.step_index(conf, step, conds[0], tool) == (INDEX, level)
    for engine in ("smk", "nf"):
        assert f'"FINISHED_INDEX": "{INDEX}"' in Path(generate(conf, step, engine)[1]).read_text()
    # the index of the mapper is none of a quantifier
    conf["MAPPING"] = {"TOOLS": {"star": "STAR"}, "T": {x: {"star": {"OPTIONS": {}}} for x in CONDS}}
    assert mp.step_index(conf, step, conds[0], tool) == ((None, None) if level == "SETTINGS" else (INDEX, level))


@pytest.mark.parametrize("step, tool, options, read", [
    ("COUNTING", "salmon", {}, True), ("COUNTING", "salmon", {"BAM": "genome"}, False), ("COUNTING", "kallisto", {}, True),
    ("COUNTING", "simpleaf", {}, True), ("COUNTING", "countreads", {}, False),
    ("DTU", "spit", {}, True), ("DTU", "spit", {"COUNTTOOL": "oarfish"}, False),
])
def test_a_missing_index_stops_a_run(rundir, step, tool, options, read):
    conf = config(step, tool, "condition", **options)
    assert mp.check_reference_files(conf) == []
    shutil.rmtree("IDX")
    if read:
        with pytest.raises(mu.ConfigError, match=rf"{INDEX} \({step}\.T\.ko\.INDEX, {step}\.T\.wt\.INDEX; "):
            mp.check_reference_files(conf)
        assert mp.check_reference_files(conf, run=False) == [INDEX]
    else:
        assert mp.check_reference_files(conf) == []


FAKE_SALMON = """#!/usr/bin/env bash
echo "$*" >> "$CALLS"
while [[ $# -gt 1 ]]; do case "$1" in -i) idx=$2 ;; -o) out=$2 ;; esac; shift; done
mkdir -p $out; ls -L $idx > $out/quant.sf
"""


@pytest.mark.engine
def test_nextflow_quantifies_with_the_finished_index(rundir, monkeypatch):
    """salmon.nf cut '.idx' out of the path of the index"""
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    nfo, _conf, tools, para = generate(config("COUNTING", "salmon", "condition"), "COUNTING", "nf")
    Path("bin").mkdir()
    Path("bin/salmon").write_text(FAKE_SALMON)
    Path("bin/salmon").chmod(0o755)
    pars = " ".join(f"--{k} {v}" for k, v in para.items())
    run = subprocess.run(
        f"nextflow run {nfo} -ansi-log false -w {rundir}/NextFlowWork {pars} {tools}", shell=True, capture_output=True,
        text=True, env=dict(os.environ, CALLS=f"{rundir}/calls", PATH=f"{rundir}/bin:{os.environ['PATH']}"),
    )
    assert run.returncode == 0, run.stdout + run.stderr
    calls = Path("calls").read_text().splitlines()
    assert len(calls) == 4 and all(x.startswith("quant ") and " -i mine.idx " in x for x in calls), calls


@pytest.mark.engine
@pytest.mark.parametrize("step, tool", TOOLS)
def test_nextflow_builds_no_index_if_the_finished_one_is_missing(rundir, step, tool):
    """a call that --save wrote, and the index is not there when it runs"""
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    trimmed_files()
    shutil.rmtree("IDX")
    for level in ("condition", None):
        nfo, _conf, tools, para = generate(config(step, tool, level, True), step, "nf")
        pars = " ".join(f"--{k} {v}" for k, v in para.items())
        run = subprocess.run(f"nextflow run {nfo} -preview -ansi-log false -w {rundir}/NextFlowWork {pars} {tools}",
                             shell=True, capture_output=True, text=True)
        text = run.stdout + run.stderr
        assert run.returncode == (1 if level else 0), text
        assert (f"{rundir}/{INDEX}" in text) == bool(level), text
