"""The MultiQC rules of the QC templates keep the name of their report.

With a title in the tool option ``MULTI`` (``--title``, ``-i``) MultiQC puts the title in
front of the file name of the report and names the data after it; with ``-n`` it takes that
name. The report is the output of the rule and a target of the run, so the rule sets the
names itself, after the tool option.

The shells are read from the templates and formatted with the formatter of Snakemake.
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

ROOT = Path(__file__).resolve().parents[1]
WORKFLOWS = ROOT / "workflows"

smk_utils = pytest.importorskip("snakemake.utils")

# templates with a rule multiqc that reads the tool option MULTI and writes multiqc_report.html
TEMPLATES = ["multiqc.smk", "multiqc_rustqc.smk", "fastqc_raw.smk", "fastqc_trim.smk", "fastqc_dedup.smk",
             "rastqc_raw.smk", "rastqc_trim.smk", "rastqc_dedup.smk"]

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


def _shells(name):
    """The shell strings of the rules multiqc of a template."""
    text = (WORKFLOWS / name).read_text()
    shells = []
    for rule in re.split(r"^\s*rule multiqc:", text, flags=re.M)[1:]:
        match = re.search(r'^\s*shell:\s+(".*")\s*$', rule, flags=re.M)
        assert match, name
        shells.append(ast.literal_eval(match.group(1)))
    assert shells, name
    return shells


CASES = [(name, i) for name in TEMPLATES for i in range(len(_shells(name)))]


def _distinct():
    """The first rule of every different shell text. Most of the rules share their text, a
    rule that gets a text of its own becomes a case of its own."""
    first = {}
    for name, index in CASES:
        first.setdefault(_shells(name)[index], (name, index))
    return list(first.values())


def test_names_are_set_after_the_tool_option():
    names = ' -n multiqc_report.html --cl-config "data_dir_name: multiqc_data" '
    wrong = []
    for name, index in CASES:
        shell = _shells(name)[index]
        if not (shell.count("{params.qpara}") == 1 and names in shell
                and shell.index("{params.qpara}") < shell.index(names)):
            wrong.append((name, index))
    assert wrong == []


@pytest.mark.parametrize("mpara", ["", "--title ChIP_QC", "-i ChIP -n my_report.html", "--filename other"])
@pytest.mark.parametrize("name,index", _distinct())
def test_report_keeps_its_name(tmp_path, name, index, mpara):
    bindir = tmp_path / "bin"
    bindir.mkdir()
    (bindir / "multiqc").write_text(FAKE_MULTIQC)
    (bindir / "multiqc").chmod(0o755)
    combo, condition = "fastqc-bwa", "ID/cond"
    out = f"QC/Multi/{combo}/{condition}/multiqc_report.html"
    log = f"LOGS/{combo}/MULTIQC/multiqc/{condition}_multiqc.log"
    versions = tmp_path / "LOGS/versions.txt"
    for path in (tmp_path / log, tmp_path / f"LOGS/{combo}/{condition}/x", tmp_path / f"QC/{combo}/{condition}/x"):
        path.parent.mkdir(parents=True, exist_ok=True)
    versions.write_text("#rule\ttool\tmodule\nqc_raw\tfastqc\tfastqc\n")
    cmd = smk_utils.format(
        _shells(name)[index], output=SimpleNamespace(html=out), log=log,
        wildcards=SimpleNamespace(combo=combo, condition=condition),
        params=SimpleNamespace(qpara=mpara, preqcenv="fastqc"), input=SimpleNamespace(versions="LOGS/versions.txt"))
    calls = tmp_path / "calls.txt"
    env = dict(os.environ, FAKE_CALLS=str(calls))
    env["PATH"] = str(bindir) + os.pathsep + os.path.dirname(sys.executable) + os.pathsep + env["PATH"]
    # Snakemake runs the shell of a rule in bash strict mode
    proc = subprocess.run(["bash", "-c", "set -euo pipefail; " + cmd], cwd=tmp_path, env=env,
                          capture_output=True, text=True, timeout=60)
    assert proc.returncode == 0, proc.stderr
    assert len(calls.read_text().splitlines()) == 1
    written = sorted(x.name for x in (tmp_path / out).parent.iterdir() if x.name != "versions.txt")
    assert written == ["multiqc_data.zip", "multiqc_report.html"]
