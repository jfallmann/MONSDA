"""Memory of the sort calls of the Nextflow templates.

``get_sortmem`` of ``header.nf`` gives it, as ``get_sortmem`` of ``header.smk`` does for the
Snakemake rules: in GB, 2 GB of the memory of the task are kept back for the other commands, and
4 GB for a run that sets no ``process.memory``. ``task.memory`` is null in such a run, reading it
without the function stopped the run (``Cannot get property 'giga' on null object``).
"""

import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

WORKFLOWS = Path(__file__).resolve().parents[1] / "workflows"


def _processes():
    """(template, process, body) of all templates."""
    for path in sorted(WORKFLOWS.glob("*.nf")):
        parts = re.split(r"^process (\w+)\s*\{", path.read_text(), flags=re.M)
        for name, body in zip(parts[1::2], parts[2::2]):
            yield path.name, name, re.split(r"^(?:workflow\b|def )", body, maxsplit=1, flags=re.M)[0]


def test_sort_gets_gigabytes_and_an_existing_directory():
    """A number without a unit is kilobytes for sort: it then writes temporary files for any real
    input. It stops if the directory of -T does not exist."""
    found = set()
    for template, process, body in _processes():
        used = [x for x in body.splitlines() if "task.memory" in x]
        for line in (x for x in body.splitlines() if re.search(r"\bsort\b.* -S ", x)):
            found.add(template)
            assert re.findall(r"-S (\S+)", line) == ["${sortmem}G"] * line.count("-S "), (template, process)
            assert "-T TMP" not in line or "mkdir -p TMP" in line.split("-T TMP")[0], (template, process)
            # two sorts in one pipe run at the same time
            sorts = max(len(re.findall(r"\bsort\b[^|]* -S ", x)) for x in re.split(r"&&|;|\|\|", line))
            call = "get_sortmem(task.memory)" if sorts == 1 else f"get_sortmem(task.memory, {sorts})"
            assert [x.strip() for x in used] == [f"def sortmem = {call}"], (template, process)
            used = used[:1]
        assert all("get_sortmem(task.memory" in x for x in used), (template, process)
    assert {"macs3.nf", "ucsc.nf", "mapping.nf", "peaks.nf", "scyphy.nf", "countreads.nf"} <= found


@pytest.mark.engine
def test_sort_memory_with_and_without_process_memory(tmp_path):
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    header = (WORKFLOWS / "header.nf").read_text()
    function = re.search(r"^def get_sortmem\(.*?^\}\n", header, flags=re.S | re.M).group(0)
    given = {"none": None, "small": "2 GB", "task": "16 GB"}
    workflow = tmp_path / "sorted.nf"
    workflow.write_text(function + "".join(f'''
process {name}{{
    output:
    stdout

    script:
    def one = get_sortmem(task.memory)
    def two = get_sortmem(task.memory, 2)
    """
    printf 'b\\na\\n' | sort -S ${{one}}G > /dev/null
    echo {name} ${{one}} ${{two}}
    """
}}
''' for name in given) + "\nworkflow {\n" + "".join(f"    {name}().view()\n" for name in given) + "}\n")
    (tmp_path / "test.config").write_text("process {\n" + "".join(
        f"withName: {name} {{ memory = '{memory}' }}\n" for name, memory in given.items() if memory)
        + "}\nexecutor.memory = '32 GB'\n")
    result = subprocess.run(
        ["nextflow", "run", str(workflow), "-ansi-log", "false", "-work-dir", str(tmp_path / "work"),
         "-c", str(tmp_path / "test.config")],
        cwd=tmp_path, capture_output=True, text=True, timeout=600,
        env=dict(os.environ, JAVA_TOOL_OPTIONS="-XX:-UseContainerSupport"))
    assert result.returncode == 0, result.stdout + result.stderr
    assert {"none 4 2", "small 1 1", "task 14 7"} <= set(result.stdout.splitlines()), result.stdout
