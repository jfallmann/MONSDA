"""Sample key helpers of workflows/header.nf, run with Nextflow.

A post-processing sub-workflow covers all conditions, so its processes carry the
sample key '<condition path>/<sample>' and publish with it. This runs the helpers
of header.nf in a small workflow with the same sample name in two conditions.
"""

import os
import shutil
import subprocess
from pathlib import Path

import pytest

from MONSDA.Workflows import nf_paramize

REPO = Path(__file__).resolve().parents[1]
HEADER = REPO / "workflows" / "header.nf"

PREFIX = """def get_always(parameter){
    return params.containsKey(parameter) ? params[parameter] : null
}
LONGSAMPLES = get_always('LONGSAMPLES').split(',')
SCOMBO = 'map/tool'
"""

WORKFLOW = """
process Publish{
    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename -> "OUT/${SCOMBO}/${sample}_result.txt"}

    input:
    tuple val(sample), path(x)

    output:
    tuple val(sample), path("*_result.txt")

    script:
    def on = name_of(sample)+'_result.txt'
    \"\"\"
    cat $x > $on
    \"\"\"
}

workflow {
    Publish(sample_inputs("MAPPED/map", "_in*.txt"))
    Publish.out.map{ sample, f -> "KEY "+sample+" COND "+cond_of(sample)+" NAME "+name_of(sample) }.view()
}
"""


def _helpers():
    text = HEADER.read_text()
    return text[text.index("//Post-processing sub-workflows run once"):text.index("//Params from CL")]


def _run(tmp_path, samples):
    workflow = tmp_path / "samplekey.nf"
    workflow.write_text(nf_paramize(PREFIX + _helpers() + WORKFLOW))
    return subprocess.run(
        ["nextflow", "run", str(workflow), "-work-dir", str(tmp_path / "work"),
         "--LONGSAMPLES", ",".join(samples)],
        cwd=tmp_path, capture_output=True, text=True, timeout=300,
        env={**os.environ, "JAVA_TOOL_OPTIONS": "-XX:-UseContainerSupport"},
    )


@pytest.fixture
def mapped(tmp_path):
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    for sample, content in (("A/x/s1", "a\n"), ("B/s1", "b\n")):
        infile = tmp_path / "MAPPED" / "map" / f"{sample}_in.txt"
        infile.parent.mkdir(parents=True)
        infile.write_text(content)
    return tmp_path


def test_same_sample_name_in_two_conditions_is_published_per_condition(mapped):
    result = _run(mapped, ["A/x/s1", "B/s1"])
    assert result.returncode == 0, result.stdout + result.stderr
    out = mapped / "OUT" / "map" / "tool"
    assert (out / "A" / "x" / "s1_result.txt").read_text() == "a\n"
    assert (out / "B" / "s1_result.txt").read_text() == "b\n"
    published = sorted(str(p.relative_to(mapped)) for p in (mapped / "OUT").rglob("*") if p.is_file())
    assert published == ["OUT/map/tool/A/x/s1_result.txt", "OUT/map/tool/B/s1_result.txt"]
    assert "KEY A/x/s1 COND A/x NAME s1" in result.stdout
    assert "KEY B/s1 COND B NAME s1" in result.stdout


def test_sample_without_input_file_is_an_error(mapped):
    result = _run(mapped, ["A/x/s1", "B/s2"])
    assert result.returncode != 0, result.stdout + result.stderr
    assert "sample_files: no file found for sample 'B/s2'" in result.stdout + result.stderr
