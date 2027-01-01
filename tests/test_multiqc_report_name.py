"""The MultiQC rule of a run with QC keeps the name of its report.

With a title in the tool option ``MULTI`` (``--title``, ``-i``) MultiQC puts the title in
front of the file name of the report and names the data after it; with ``-n`` it takes that
name. The report is the output of the rule and a target of the run, so the rule sets the
names itself, after the tool option.

The shell is read from the template and formatted with the formatter of Snakemake.
MultiQC is replaced by a script that names its files the way MultiQC 1.35 does.
"""
import ast
import os
import re
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

from MONSDA.Versions import multiqc_module

ROOT = Path(__file__).resolve().parents[1]
WORKFLOWS = ROOT / "workflows"

smk_utils = pytest.importorskip("snakemake.utils")

# as MultiQC 1.35 names its files: a title is put in front of the name of the report unless a
# name is given, the last name wins; the data is multiqc_data without title and name,
# otherwise it is named after the report unless data_dir_name is set
FAKE_MULTIQC = r"""#!/usr/bin/env bash
echo "multiqc $*" >> "$FAKE_CALLS"
title=""; name=""; data=""; out="."
while [[ $# -gt 0 ]]; do
    case "$1" in -o) out=$2; shift 2 ;; -i|--title) title=$2; shift 2 ;; -n|--filename) name=$2; shift 2 ;;
        --cl-config) case "$2" in data_dir_name:*) data=${2#data_dir_name: } ;; esac; shift 2 ;; *) shift ;; esac
done
if [[ -z "$data" ]]; then if [[ -z "$name$title" ]]; then data=multiqc_data; else data=x; fi; fi
if [[ -z "$name" ]]; then name=${title:+${title}_}multiqc_report.html; fi
if [[ "$data" == x ]]; then data=${name%.html}_data; fi
echo report > "$out/$name"; echo data > "$out/$data.zip"
"""


def test_module_of_trim_galore():
    # Trim Galore 2 is no wrapper of cutadapt, MultiQC has a module for its JSON reports
    assert multiqc_module("trimgalore") == multiqc_module("trim-galore") == "trim_galore"


def _shell():
    [line] = re.findall(r'^ +shell: +(".*")$', (WORKFLOWS / "multiqc.smk").read_text(), re.M)
    return ast.literal_eval(line)


@pytest.mark.parametrize("mpara", ["", "--title ChIP_QC", "-i ChIP -n my_report.html", "--filename other"])
@pytest.mark.parametrize("modules", [["fastqc", "-", "custom_content,samtools", "fastqc"], ["-"]], ids=["tools", "none"])
def test_report_keeps_its_name(tmp_path, mpara, modules):
    bindir = tmp_path / "bin"
    bindir.mkdir()
    (bindir / "multiqc").write_text(FAKE_MULTIQC)
    (bindir / "multiqc").chmod(0o755)
    combo, condition = "fastqc-bwa", "ID/cond"
    out = f"QC/Multi/{combo}/{condition}/multiqc_report.html"
    log = f"LOGS/{combo}/MULTIQC/multiqc/{condition}_multiqc.log"
    versions = tmp_path / "LOGS/versions.txt"
    for path in (tmp_path / log, *(tmp_path / x / combo / condition / "x" for x in ("QC", "TRIMMED_FASTQ"))):
        path.parent.mkdir(parents=True, exist_ok=True)
    versions.write_text("#tool\tversion\tmodule\n" + "".join(f"tool\t1\t{x}\n" for x in modules))
    cmd = smk_utils.format(
        _shell(), output=SimpleNamespace(html=out), log=log,
        wildcards=SimpleNamespace(combo=combo, condition=condition),
        params=SimpleNamespace(qpara=mpara), input=SimpleNamespace(versions="LOGS/versions.txt"))
    calls = tmp_path / "calls.txt"
    env = dict(os.environ, FAKE_CALLS=str(calls))
    env["PATH"] = str(bindir) + os.pathsep + os.path.dirname(sys.executable) + os.pathsep + env["PATH"]
    # Snakemake runs the shell of a rule in bash strict mode
    proc = subprocess.run(["bash", "-c", "set -euo pipefail; " + cmd], cwd=tmp_path, env=env,
                          capture_output=True, text=True, timeout=60)
    assert proc.returncode == 0, proc.stderr
    # the modules of the tools of the run, every one once, and the directories that exist
    wanted = "-m fastqc -m custom_content -m samtools " if len(modules) > 1 else ""
    [call] = calls.read_text().splitlines()
    call, cleaned = re.subn(r"--cl-config fn_clean_trim: \[('[^']+'(, )?)+\] ", "", call)
    assert cleaned == 1
    assert call.split() == (f"multiqc -f {mpara} {wanted}-n multiqc_report.html --cl-config data_dir_name: multiqc_data "
                            f"-k json -z -o QC/Multi/{combo}/{condition} TRIMMED_FASTQ/{combo}/{condition} "
                            f"QC/{combo}/{condition}").split()
    written = sorted(x.name for x in (tmp_path / out).parent.iterdir())
    assert written == ["multiqc_data.zip", "multiqc_report.html", "versions.txt"]
