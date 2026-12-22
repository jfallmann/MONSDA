"""No Nextflow run of the ChIP-seq path needs ``process.memory``.

A process that reads ``task.memory`` without a ``memory`` directive stops a run whose
Nextflow config sets no ``process.memory`` (``Cannot get property 'giga' on null object``).
The Snakemake rules of the same steps take the memory of their sort calls from
``get_sortmem`` of ``header.smk``, which gives 4 GB without a memory resource. The
templates a ChIP-seq run can reach do the same: the memory of the task if one is set, else
4 GB.

The first tests read the templates only. The last one runs the line of the templates in a
small Nextflow workflow, without and with ``process.memory``.
"""

import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
WORKFLOWS = ROOT / "workflows"

SORTMEM = "def sortmem = task.memory ? (Math.ceil(task.memory.giga as double) as int) : 4"

# templates a ChIP-seq run can reach: QC and MultiQC, MAPPING, DEDUP, the PEAKS chain of the
# MACS tools, DE on consensus peaks, TRACKS with ucsc, the summary, and what all runs share
CHIP_PATH = sorted(
    ["header.nf", "footer.nf", "manipulate_genome.nf", "mapping.nf", "macs2.nf", "macs3.nf", "peakfilter.nf",
     "peakconsensus.nf", "peakidr.nf", "peaksummary.nf", "peakqc.nf", "deseq2_DE_peaks.nf", "edger_DE_peaks.nf",
     "ucsc.nf", "multiqc.nf", "multiqc_rustqc.nf", "premultiqc.nf", "summary.nf", "bwa.nf", "bwa2.nf",
     "bowtie2.nf", "picard_dedup.nf", "umitools_dedup.nf", "umicollapse_dedup.nf", "fgumi_dedup.nf"]
    + [x.name for x in WORKFLOWS.glob("fastqc*.nf")] + [x.name for x in WORKFLOWS.glob("rastqc*.nf")]
    + ["rustqc.nf", "trimgalore.nf", "cutadapt.nf", "fastp.nf", "bbduk.nf"])

# templates outside the ChIP-seq path that still read task.memory in a process without a
# memory directive, with the number of such processes. Known and not changed here: a run
# of them needs process.memory. The list can only shrink.
NEEDS_PROCESS_MEMORY = {"ciri2.nf": 1, "peaks.nf": 7, "piranha.nf": 7, "scyphy.nf": 12}


def _processes(name):
    """(process name, body) of a template."""
    parts = re.split(r"^process (\w+)\s*\{", (WORKFLOWS / name).read_text(), flags=re.M)
    return list(zip(parts[1::2], (re.split(r"^(?:workflow\b|def )", x, maxsplit=1, flags=re.M)[0] for x in parts[2::2])))


def _unguarded(name):
    """Processes that read task.memory, set no memory directive and have no fallback."""
    found = []
    for process, body in _processes(name):
        reads = [x for x in body.splitlines() if "task.memory" in x]
        if not reads or re.search(r"^\s*memory\s", body, flags=re.M):
            continue
        if all("task.memory ?" in x for x in reads):
            continue
        found.append(process)
    return found


def test_chip_path_templates_exist():
    missing = [x for x in CHIP_PATH if not (WORKFLOWS / x).is_file()]
    assert not missing, missing
    assert {"macs2.nf", "macs3.nf", "ucsc.nf", "mapping.nf", "deseq2_DE_peaks.nf"} <= set(CHIP_PATH)


@pytest.mark.parametrize("name", CHIP_PATH)
def test_chip_path_needs_no_process_memory(name):
    assert _unguarded(name) == [], name


@pytest.mark.parametrize("name,processes", [
    ("macs2.nf", ["AddSequenceToPeak", "PeakToBedg", "NormalizeBedg"]),
    ("macs3.nf", ["AddSequenceToPeak", "PeakToBedg", "NormalizeBedg"]),
    ("ucsc.nf", ["BamToBed", "BedToBedg", "NormalizeBedg"]),
])
def test_sort_memory_falls_back_as_get_sortmem_does(name, processes):
    """The memory of the task if the run sets one (unchanged for such a run), else the
    4 GB of get_sortmem. No memory directive: that would overrule the process.memory of a
    config that sets more."""
    bodies = dict(_processes(name))
    for process in processes:
        body = bodies[process]
        assert [x.strip() for x in body.splitlines() if "task.memory" in x] == [SORTMEM], (name, process)
        assert not re.search(r"^\s*memory\s", body, flags=re.M), (name, process)
        assert "-S ${sortmem}G" in body, (name, process)
    assert [p for p, body in _processes(name) if "task.memory" in body] == processes
    # the fallback of the Snakemake side
    header = (WORKFLOWS / "header.smk").read_text()
    sortmem = header.split("def get_sortmem(w, resources):")[1].split("\nif ")[0]
    assert sortmem.rstrip().endswith("return 4  # 4 GB")


def test_templates_outside_the_chip_path_that_need_process_memory():
    found = {}
    for path in sorted(WORKFLOWS.glob("*.nf")):
        hits = _unguarded(path.name)
        if hits:
            found[path.name] = len(hits)
    assert found == NEEDS_PROCESS_MEMORY
    assert not set(found) & set(CHIP_PATH)


RUN = '''
process sorted{
    cpus 1
    publishDir "${workflow.launchDir}/out", mode: 'copy'

    output:
    path "sortmem.txt"

    script:
    %s

    """
    printf 'b\\na\\n' | sort -S ${sortmem}G > /dev/null
    printf '%%s\\n' ${sortmem} > sortmem.txt
    """
}

workflow {
    sorted()
}
'''


@pytest.mark.parametrize("config,expected", [
    (None, "4"),
    ("process { memory = '3 GB' }\n", "3"),
    ("process { withName: sorted { memory = '2 GB' } }\n", "2"),
])
@pytest.mark.engine
def test_sort_memory_with_and_without_process_memory(tmp_path, config, expected):
    """The line of the templates in a process without memory directive, run by Nextflow:
    without process.memory the run ends and sorts with 4 GB, with one the value is the
    memory of the task as before, also where that is less than 4 GB."""
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    for name in ("macs2.nf", "macs3.nf", "ucsc.nf"):
        assert SORTMEM in (WORKFLOWS / name).read_text(), name
    workflow = tmp_path / "sorted.nf"
    workflow.write_text(RUN % SORTMEM)
    cmd = ["nextflow", "run", str(workflow), "-ansi-log", "false", "-work-dir", str(tmp_path / "work")]
    if config is not None:
        (tmp_path / "test.config").write_text(config)
        cmd += ["-c", str(tmp_path / "test.config")]
    env = dict(os.environ, JAVA_TOOL_OPTIONS="-XX:-UseContainerSupport")
    result = subprocess.run(cmd, cwd=tmp_path, capture_output=True, text=True, timeout=600, env=env)
    output = result.stdout + result.stderr
    assert result.returncode == 0, output
    assert "Cannot get property 'giga' on null object" not in output
    assert (tmp_path / "out" / "sortmem.txt").read_text().strip() == expected


@pytest.mark.engine
def test_old_line_stops_a_run_without_process_memory(tmp_path):
    """What the fallback is for: the line as it was stops such a run."""
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    workflow = tmp_path / "sorted.nf"
    workflow.write_text(RUN % "def sortmem = Math.ceil(task.memory.giga as double) as int")
    result = subprocess.run(
        ["nextflow", "run", str(workflow), "-ansi-log", "false", "-work-dir", str(tmp_path / "work")],
        cwd=tmp_path, capture_output=True, text=True, timeout=600,
        env=dict(os.environ, JAVA_TOOL_OPTIONS="-XX:-UseContainerSupport"))
    assert result.returncode != 0
    assert "Cannot get property 'giga' on null object" in result.stdout + result.stderr
