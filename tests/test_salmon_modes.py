"""salmon of COUNTING on the BAM files of the mapper (OPTIONS.BAM) and with DECOY, the same in all templates

salmon.smk, salmon_trim.smk (Snakemake without TRIMMING) and salmon.nf.
"""
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

pytest.importorskip("snakemake")

from test_finished_index import CONDS, config, dry_run, generate, jobs, rundir  # noqa: E402, F401

import MONSDA.Workflows as mw  # noqa: E402

# salmon takes the format of the annotation from the ending and does not know .gz
GENOME = r" --annotation \S*/?[abcd]/t\.gtf --genome \S*t\.fa\.gz "
TRANSCRIPTOME = r" -t \S*t\.fa\.gz -a \S*namecollated\.bam --deterministic "
MODES = [("genome", GENOME), ("Genome", GENOME), ("transcriptome", TRANSCRIPTOME), (" TRANSCRIPTOME", TRANSCRIPTOME)]


def mapped(trimming=False, **options):
    """salmon after star, whose BAM files are there"""
    conf = config("COUNTING", "salmon", trimming=trimming, **options)
    conf["WORKFLOWS"] = conf["WORKFLOWS"].replace("COUNTING", "MAPPING,COUNTING")
    conf["MAPPING"] = {"TOOLS": {"star": "STAR"}, "T": {x: {"star": {"OPTIONS": {}}} for x in CONDS}}
    for cond, samples in CONDS.items():
        for x in samples:
            path = Path(f"MAPPED/{'cutadapt-' * trimming}star/T/{cond}/{x}_mapped_sorted.bam")
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text("")
    return conf


@pytest.mark.parametrize("trimming", [False, True])
@pytest.mark.parametrize("mode, text", MODES)
def test_snakemake_counts_the_bam_files_with_and_without_trimming(rundir, trimming, mode, text):  # noqa: F811
    conf = mapped(trimming, BAM=mode)
    out = dry_run(generate(conf, "COUNTING", "smk"))
    assert out.count("samtools collate") == 4 and out.count("salmon quant") == 4
    assert len(re.findall(text, out)) == 4, out
    assert "salmon index" not in out and "rule simulate_trim" not in out
    assert mw.tool_templates(conf, "COUNTING", "salmon", "salmon") == ["salmon.smk"]


def test_a_set_on_bam_files_and_a_set_on_reads_have_their_own_rules(rundir):  # noqa: F811
    conf = mapped()
    conf["COUNTING"]["T"]["ko"]["salmon"]["OPTIONS"]["BAM"] = "transcriptome"
    for cond, leaf in conf["SETTINGS"]["T"].items():
        leaf["SET"] = cond
    on_bam, on_reads = [dry_run(x) for x in jobs(conf, "COUNTING", "smk")]
    assert on_bam.count("samtools collate") == 2 and "rule simulate_trim" not in on_bam
    assert on_reads.count("salmon index") and "rule simulate_trim" in on_reads and "samtools collate" not in on_reads


@pytest.mark.parametrize("trimming", [False, True])
@pytest.mark.parametrize("decoy", ["", "GENOMES/decoys.txt"])
def test_snakemake_builds_the_index_with_the_decoys_with_and_without_trimming(rundir, trimming, decoy):  # noqa: F811
    conf = config("COUNTING", "salmon", trimming=trimming)
    for leaf in conf["SETTINGS"]["T"].values():
        leaf["DECOY"] = {"salmon": decoy}
    for cond, samples in CONDS.items():
        for x in samples:
            for r in ("R1", "R2") if trimming else ():
                path = Path(f"TRIMMED_FASTQ/cutadapt/T/{cond}/{x}_{r}_trimmed.fastq.gz")
                path.parent.mkdir(parents=True, exist_ok=True)
                path.write_text("")
    (index,) = re.findall("^Shell command: (salmon index .*)$", dry_run(generate(conf, "COUNTING", "smk")), re.M)
    assert (f" -d {rundir}/{decoy} " in index) if decoy else (" -d " not in index)


FAKE = """#!/usr/bin/env bash
echo "$*" >> "$CALLS"
while [[ $# -gt 1 ]]; do case "$1" in -o) out=$2 ;; -t|--annotation|--genome) [[ -e $2 ]] || exit 3 ;; esac; shift; done
if [[ $(basename $0) == salmon ]]; then mkdir -p $out; echo x > $out/quant.sf; else echo x > $out; fi
"""


@pytest.mark.engine
@pytest.mark.parametrize("mode, text", [MODES[1], MODES[3]])
def test_nextflow_reads_bam_as_snakemake_does(rundir, mode, text):  # noqa: F811
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    nfo, _conf, tools, para = generate(mapped(BAM=mode), "COUNTING", "nf")
    Path("bin").mkdir()
    for name in ("salmon", "samtools"):
        Path("bin", name).write_text(FAKE)
        Path("bin", name).chmod(0o755)
    pars = " ".join(f"--{k} {v}" for k, v in para.items())
    run = subprocess.run(
        f"nextflow run {nfo} -ansi-log false -w {rundir}/NextFlowWork {pars} {tools}", shell=True, capture_output=True,
        text=True, env=dict(os.environ, CALLS=f"{rundir}/calls", PATH=f"{rundir}/bin:{os.environ['PATH']}"),
    )
    assert run.returncode == 0, run.stdout + run.stderr
    calls = [x for x in Path("calls").read_text().splitlines() if x.startswith("quant ")]
    assert len(calls) == 4
    assert all(re.search(text, x) for x in calls), calls
