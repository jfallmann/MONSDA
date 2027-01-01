"""FETCH writes the files the later steps read: R1 and R2 of paired and single-cell samples, one file of single ones"""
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

FILES = {"paired": ["SRR1_R1.fastq.gz", "SRR1_R2.fastq.gz"], "singlecell": ["SRR1_R1.fastq.gz", "SRR1_R2.fastq.gz"],
         "single": ["SRR1.fastq.gz"]}
CASES = [(x, y) for x in ("sra", "kingfisher") for y in FILES]
# the files as the tools name them: <run>_1 and <run>_2, or <run> for single reads
FAKE = {
    "kingfisher": """for r in $READS; do echo x > "$3${r#0}.fastq.gz"; done""",
    "prefetch": "mkdir -p $3/$1; echo x > $3/$1/$1.sra",
    "fasterq-dump": """for r in $READS; do echo x > "SRR1${r#0}.fastq"; done""",
    "pigz": """gzip "$3" """,
    "rename": """for f in "${@:2}"; do n=$(sed -E 's/_([12])\\./_R\\1./' <<< "$f"); [ "$f" = "$n" ] || mv -f "$f" "$n"; done""",
}


def command(root, monkeypatch, engine, tool, sequencing):
    """the call MONSDA writes for the download of one sample"""
    monkeypatch.chdir(root)
    Path("FASTQ/Test").mkdir(parents=True)
    Path("g.fa.gz").touch()
    config = {
        "WORKFLOWS": "FETCH", "BINS": "", "MAXTHREADS": "2", "VERSION": MONSDA.__version__,
        "SETTINGS": {"Test": {"SAMPLES": ["SRR1"], "GROUPS": ["a"], "SEQUENCING": sequencing, "REFERENCE": "g.fa.gz",
                              "INDEX": "", "PREFIX": "", "ANNOTATION": {"GTF": "", "GFF": ""}}},
        "FETCH": {"TOOLS": {tool: tool}, "Test": {tool: {"OPTIONS": {"DOWNLOAD": ""}}}},
    }
    Path("config.json").write_text(json.dumps(config))
    run = mr.run_nextflow if engine == "nf" else mr.run_snakemake
    run("config.json", ".", False, 2, None, "INFO", save=True, optionalargs=[])
    (call,) = [x for x in Path("JOBS/MONSDA.commands").read_text().splitlines() if x.strip()]
    return call


@pytest.mark.parametrize("tool, sequencing", CASES)
def test_snakemake_expects_the_files_of_the_sequencing(tmp_path, monkeypatch, tree_paths, tool, sequencing):
    call = command(tmp_path, monkeypatch, "smk", tool, sequencing)
    done = subprocess.run(re.sub(r" --(conda-frontend|software-deployment-method) conda", "", call) + " -n",
                          shell=True, capture_output=True, text=True)
    assert done.returncode == 0, done.stdout + done.stderr
    assert f"output: {', '.join('FASTQ/Test/' + x for x in FILES[sequencing])}\n" in done.stdout


@pytest.mark.engine
@pytest.mark.parametrize("tool, sequencing", CASES)
def test_nextflow_writes_the_files_of_the_sequencing(tmp_path, monkeypatch, tree_paths, tool, sequencing):
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    call = command(tmp_path, monkeypatch, "nf", tool, sequencing)
    Path("bin").mkdir()
    for name, text in FAKE.items():
        Path("bin", name).write_text(f"#!/usr/bin/env bash\n{text}\n")
        Path("bin", name).chmod(0o755)
    done = subprocess.run(call, shell=True, capture_output=True, text=True, env={
        **os.environ, "PATH": f"{tmp_path}/bin:{os.environ['PATH']}", "NXF_OFFLINE": "true",
        "READS": "_1 _2" if len(FILES[sequencing]) == 2 else "0"})
    assert done.returncode == 0, done.stdout + done.stderr
    assert sorted(x.name for x in Path("FASTQ/Test").iterdir()) == FILES[sequencing]
