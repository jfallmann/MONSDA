"""The QC of a run for every combination of QC with TRIMMING, DEDUP and MAPPING.

Both engines run the same QC jobs and one MultiQC behind all of them. The Snakemake
sub-workflows are read with a dry run, those of Nextflow as text and, as engine test,
with -preview, which compiles them.
"""
import json
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

pytest.importorskip("snakemake")

import MONSDA  # noqa: E402
import MONSDA.RunMONSDA as mr  # noqa: E402
import MONSDA.Workflows as mw  # noqa: E402
from test_lane_samples import STUB_FASTQC, STUB_MULTIQC  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
# QC job: a rule of the Snakemake workflow, the workflow of the Nextflow one
JOBS = {"raw": ("qc_raw", "QC_RAW"), "dedup": ("qc_dedup", "QC_DEDUP"), "trimmed": ("qc_trimmed", "QC_TRIMMING"),
        "mapped": ("qc_mapped", "QC_MAPPING"), "rustqc": ("rustqc_mapped", "RUSTQC_MAPPING")}
# steps, QC tools, DEDUP tool: the QC jobs of the run. rustqc reads BAM files only, picard
# needs them, the other DEDUP tools extract the UMIs of the reads first.
CASES = {
    ("QC", "fastqc", ""): "raw",
    ("QC", "fastqc+rustqc", ""): "raw",
    ("QC,TRIMMING", "rastqc", ""): "raw trimmed",
    ("QC,TRIMMING", "fastqc+rustqc", ""): "raw trimmed",
    ("QC,TRIMMING", "rustqc", ""): "",
    ("QC,DEDUP", "fastqc", "umitools"): "raw dedup",
    ("QC,DEDUP", "fastqc", "picard"): "raw",
    ("QC,TRIMMING,DEDUP", "fastqc", "fgumi"): "raw dedup trimmed",
    ("QC,TRIMMING,DEDUP", "rastqc", "picard"): "raw trimmed",
    ("QC,TRIMMING,MAPPING", "rustqc", ""): "rustqc",
    ("QC,TRIMMING,MAPPING", "fastqc+rustqc", ""): "raw trimmed mapped rustqc",
    ("QC,TRIMMING,DEDUP,MAPPING", "rastqc", "umicollapse"): "raw dedup trimmed mapped",
}


def _step(tool, **options):
    return {"TOOLS": {tool: tool}, "Test": {tool: {"OPTIONS": options}}}


def _commands(root, engine, steps, qc, dedup, sequencing, trimming="cutadapt", trim="", samples=("S1", "S2"), **more):
    """The calls MONSDA writes for the steps, for two samples without content."""
    reads = ["_R1", "_R2"] if sequencing == "paired" else [""]
    for name in [f"FASTQ/Test/{s}{r}.fastq.gz" for s in samples for r in reads] + ["GENOMES/g.fa.gz", "GENOMES/g.gtf.gz"]:
        (root / name).parent.mkdir(parents=True, exist_ok=True)
        (root / name).touch()
    config = {
        "WORKFLOWS": steps, "BINS": "", "MAXTHREADS": "2", "VERSION": MONSDA.__version__,
        "SETTINGS": {"Test": {"SAMPLES": list(samples), "GROUPS": ["a", "b"], "SEQUENCING": sequencing,
                              "REFERENCE": "GENOMES/g.fa.gz", "INDEX": "", "PREFIX": "",
                              "ANNOTATION": {"GTF": "GENOMES/g.gtf.gz", "GFF": "GENOMES/g.gtf.gz"}}},
        "TRIMMING": _step(trimming, TRIM=trim), "MAPPING": _step("bowtie2", INDEX="", MAP="", EXTENSION=""),
        "DEDUP": _step(dedup, EXTRACT="", DEDUP=""),
        "QC": {"TOOLS": {x: x for x in qc.split("+")},
               "Test": {x: {"OPTIONS": {"QC": f"--of_{x}", "MULTI": f"--title {x}"}} for x in qc.split("+")}},
        **more,
    }
    for step in ("TRIMMING", "DEDUP", "MAPPING"):
        if step not in steps.split(","):
            del config[step]
    (root / "config.json").write_text(json.dumps(config))
    run = mr.run_nextflow if engine == "nf" else mr.run_snakemake
    run("config.json", ".", False, 2, None, "INFO", save=True, optionalargs=[])
    return [x for x in Path("JOBS/MONSDA.commands").read_text().splitlines() if x.strip()]


@pytest.fixture
def root(tmp_path, monkeypatch):
    monkeypatch.setattr(mw, "workflowpath", str(REPO / "workflows"))
    monkeypatch.setattr(mw, "envpath", str(REPO / "envs") + os.sep)
    monkeypatch.chdir(tmp_path)
    return tmp_path


@pytest.mark.parametrize("case,sequencing", [(x, "paired") for x in CASES] + [(x, "single") for x in (
    ("QC", "fastqc", ""), ("QC,TRIMMING,DEDUP,MAPPING", "rastqc", "umicollapse"))],
    ids=lambda x: x if isinstance(x, str) else "-".join(x))
def test_snakemake_plans_the_qc_of_every_step_of_the_run(root, case, sequencing):
    [command] = _commands(root, "smk", *case, sequencing)
    done = subprocess.run(re.sub(r" --(conda-frontend|software-deployment-method) conda", "", command) + " -n",
                          shell=True, capture_output=True, text=True, env={**os.environ, "PYTHONPATH": str(REPO)})
    out = done.stdout + done.stderr
    assert done.returncode == 0, out[-3000:]
    rules = re.findall(r"^rule (\w+):", out, re.M)
    jobs = CASES[case].split()
    assert {x for x in JOBS if JOBS[x][0] in rules} == set(jobs)
    assert rules.count("multiqc") == bool(jobs)
    assert "contains double '/'" not in out
    # every tool gets its own options, MultiQC those of the first tool
    for tool in case[1].split("+"):
        assert (f"--of_{tool}" in out) == (tool != "rustqc" or "rustqc" in jobs)
    for call in re.findall(r"(?:fastqc|rastqc|rustqc rna) .*--of_\w+", out):
        assert "--of_" + call.split()[0] in call, call
    assert re.findall(r"^Shell command: .*multiqc -f .*(--title \w+) \$MODS", out, re.M) == [
        f"--title {case[1].split('+')[0]}"] * bool(jobs)


@pytest.mark.parametrize("case", CASES, ids="-".join)
def test_nextflow_runs_the_qc_of_every_step_of_the_run(root, case):
    [command] = _commands(root, "nf", *case, "paired")
    workflow = Path(command.split(" run ")[1].split()[0]).read_text().rsplit("workflow {", 1)[1]
    jobs = CASES[case].split()
    assert {x for x in JOBS if re.search(rf"^ *{JOBS[x][1]}\(", workflow, re.M)} == set(jobs)
    # MultiQC starts when all of them are done
    waits = re.findall(r"^ *MULTIQC\((.*)\)$", workflow, re.M)
    assert [set(re.findall(r"(\w+)\.out\.qc", x)) for x in waits] == [{JOBS[x][1] for x in jobs}] * bool(jobs)


@pytest.mark.engine
@pytest.mark.parametrize("case", [x for x in CASES if "rastqc" in x[1] or "rustqc" in x[1]], ids="-".join)
def test_nextflow_compiles_the_workflow(root, case):
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    [command] = _commands(root, "nf", *case, "paired")
    done = subprocess.run(command + " -preview", shell=True, capture_output=True, text=True, timeout=300,
                          env={**os.environ, "NXF_OFFLINE": "true"})
    assert done.returncode == 0, done.stdout[-3000:] + done.stderr[-3000:]


def _trim_calls(root, tool, sequencing, trim):
    """the shell commands of a dry run with Snakemake that have the options of TRIM"""
    [command] = _commands(root, "smk", "QC,TRIMMING", "rastqc", "", sequencing, tool, trim)
    done = subprocess.run(re.sub(r" --(conda-frontend|software-deployment-method) conda", "", command) + " -n",
                          shell=True, capture_output=True, text=True, env={**os.environ, "PYTHONPATH": str(REPO)})
    calls = re.findall(rf"^Shell command: (.* {trim}.*)$", done.stdout, re.M)
    assert len(calls) == 2, done.stdout[-3000:] + done.stderr[-3000:]
    return sorted(calls, key=lambda x: "/S2" in x)


@pytest.mark.parametrize("sequencing", ["paired", "single"])
@pytest.mark.parametrize("tool", sorted(x.stem for x in (REPO / "workflows").glob("*.smk") if "'TRIM'" in x.read_text()))
def test_snakemake_gives_each_trimming_tool_its_options(root, tool, sequencing):
    _trim_calls(root, tool, sequencing, "--length_required 40")


@pytest.mark.parametrize("sequencing,reads", [("paired", "--in1 {}_R1.fastq.gz --in2 {}_R2.fastq.gz "), ("single", "-i {}.fastq.gz ")])
def test_snakemake_gives_fastp_its_reads_and_keeps_its_reports(root, sequencing, reads):
    for sample, call in zip(("S1", "S2"), _trim_calls(root, "fastp", sequencing, "--length_required 40")):
        assert reads.replace("{}", f"FASTQ/Test/{sample}") in call
        out = f"TRIMMED_FASTQ/rastqc-fastp/Test/{sample}_fastp"
        log = f"LOGS/rastqc-fastp/Test/{sample}/TRIMMING/fastp/trim.log"
        assert call.endswith(f" --json {out}.json --html {out}.html --length_required 40 &> {log}")


STUB_TRIMMING = {
    "cutadapt": """while [ $# -gt 0 ]; do case "$1" in -o|-p) touch "$2";; esac; shift; done; echo report""",
    # stops at an option fastp does not have
    "fastp": """while [ $# -gt 0 ]; do case "$1" in --in1|--in2|-i) [ -e "$2" ] || exit 1;; --thread|--length_required) ;;
--out1|--out2|-o|--json|--html) touch "$2";; *) exit 255;; esac; shift 2; done; echo report""",
    "trimgalore": """n=0; for f in "$@"; do case "$f" in *.fastq.gz) n=$((n+1)); touch "${f%.fastq.gz}_val_$n.fq.gz"
for x in txt json; do echo report > "${f}_trimming_report.$x"; done;; esac; done""",
    "rename": """e=$1; shift; for f in "$@"; do n=$(sed -E "$e" <<< "$f"); [ "$f" = "$n" ] || mv -f "$f" "$n"; done""",
}


@pytest.mark.engine
@pytest.mark.parametrize("trimming,sequencing,reports", [
    ("cutadapt", "paired", []),
    ("trimgalore", "paired", [f"{s}_{r}.fastq.gz_trimming_report.json" for s in ("S1", "S2") for r in ("R1", "R2")]),
    ("fastp", "paired", ["S1_fastp.json", "S2_fastp.json"]),
    ("fastp", "single", ["S1_fastp.json", "S2_fastp.json"])])
def test_nextflow_reads_the_trimmed_reads_and_their_trimming_reports(root, trimming, sequencing, reports):
    """A QC process gets the trimmed mates of a sample together"""
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    [command] = _commands(root, "nf", "QC,TRIMMING", "rastqc", "", sequencing, trimming,
                          "--length_required 40" if trimming == "fastp" else "")
    (root / "bin").mkdir()
    stubs = {x: "#!/usr/bin/env bash\n" + text + "\n" for x, text in STUB_TRIMMING.items()}
    for name, text in {"rastqc": STUB_FASTQC, "multiqc": STUB_MULTIQC, **stubs}.items():
        (root / "bin" / name).write_text(text)
        (root / "bin" / name).chmod(0o755)
    done = subprocess.run(command, shell=True, capture_output=True, text=True, timeout=300, env={
        **os.environ, "PATH": f"{root}/bin:{os.environ['PATH']}", "NXF_OFFLINE": "true", "MQC_ARGV_LOG": str(root / "argv")})
    assert done.returncode == 0, done.stdout[-3000:] + done.stderr[-3000:]
    combo = f"rastqc-{trimming}/Test"
    assert sorted(x.name for x in (root / "QC" / combo).glob("*.zip")) == sorted(
        f"{s}{r}{t}_fastqc.zip" for s in ("S1", "S2") for r in (("_R1", "_R2") if sequencing == "paired" else ("",))
        for t in ("", "_trimmed"))
    # the trimming reports are next to the trimmed reads
    assert sorted(x.name for x in (root / "TRIMMED_FASTQ" / combo).glob("*.json")) == reports
    assert [os.path.relpath(x, root) for x in (root / "argv").read_text().split() if x.startswith("/")][1:] == [
        f"TRIMMED_FASTQ/{combo}", f"QC/{combo}"]
