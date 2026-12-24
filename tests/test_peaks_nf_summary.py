"""PeakSummary of the Nextflow MACS templates (peaksummary.nf), run with Nextflow.

The process and its channel functions are taken from ``workflows/peaksummary.nf`` and called
as the workflow of ``workflows/macs{2,3}.nf`` calls them, on files that stand for the output
of FilterPeakBam and FindPeaks. samtools is the fake of ``test_peak_summary.py``,
``PeakSummary.py`` runs for real. The shell of the Snakemake rule runs on the same input in
a second directory. What both engines write has to be the same: the table, the log and the
calls of samtools, and the lines the rule prints for a peak call without its control or
without fragments have to be in the output of the Nextflow run.

So this checks the script and the wiring of the channels, not the real samtools.
"""

import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

pytest.importorskip("snakemake.utils")

import test_peak_summary as smksum  # noqa: E402

from MONSDA.Workflows import nf_paramize  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
WORKFLOWS = REPO / "workflows"
TOOLS = ["macs2", "macs3"]
TYPES = smksum.TYPES
IPS, CONTROLS, READS, PEAKS = smksum.IPS, smksum.CONTROLS, smksum.READS, smksum.PEAKS

# the names of test_peak_summary.py: combo map/macs3
PREFIX = """def get_always(parameter){
    return params.containsKey(parameter) ? params[parameter] : null
}
BINS = get_always('BINS')
COMBO = 'map'
SCOMBO = 'map/macs3'
PEAKSENV = 'macs3'
LONGSAMPLES = []
PEAKTYPES = ['sorted', 'sorted_unique']
"""

# FilterPeakBam.out.bam (sample, type, bam, bai) for the samples of SUMBAMS and
# FindPeaks.out.peak (sample, type, peak file) for the samples of SUMPEAKS
CHANNELS = """    top = "${workflow.workDir}/../PEAKS/${SCOMBO}"
    filtered = Channel.fromList(get_always('SUMBAMS').split(',') as List).flatMap{ sample ->
        return PEAKTYPES.collect{ type -> tuple(sample, type, file("${top}/FILTERED/${sample}_mapped_${type}.bam"), file("${top}/FILTERED/${sample}_mapped_${type}.bam.bai")) }
    }
    peaks = Channel.fromList(get_always('SUMPEAKS').split(',') as List).flatMap{ sample ->
        return PEAKTYPES.collect{ type -> tuple(sample, type, file("${top}/${sample}_peak_${type}.bed.gz")) }
    }
"""
OUTPUTS = [("FilterPeakBam.out.bam", "filtered"), ("FindPeaks.out.peak", "peaks")]

# the reads of test_peak_summary.py with one IP of a few hundred reads, and the lines of the
# rule for them: a call without its control, one that was not made, one on few fragments
FEW_READS = dict(READS)
FEW_READS[("B/ip1", "sorted")] = 315
WARNINGS = [
    "WARNING: PEAKS: A/ip2 (sorted) was called WITHOUT control, its control B/in1 has no fragments",
    "WARNING: PEAKS: A/ip2 (sorted_unique) was not called, it has no fragments",
    "WARNING: PEAKS: B/ip1 (sorted) was called on 315 fragments only, fewer than 1000",
    f"WARNING: PEAKS: 3 of 6 {smksum.COUNTED} {smksum.OUT}",
]


def _call(tool):
    """The two lines of the workflow of the template: the task and its lines for the console."""
    macs = (WORKFLOWS / f"{tool}.nf").read_text()
    call = re.search(r"\n(    PeakSummary\(.*?\n    peak_summary_lines\(.*?\n)", macs, flags=re.S).group(1)
    assert call.count("\n") == 2, call
    return call


def _source(tool="macs3"):
    header = (WORKFLOWS / "header.nf").read_text()
    helpers = header[header.index("//Post-processing sub-workflows run once"):header.index("//Params from CL")]
    call = _call(tool)
    for old, new in OUTPUTS:
        assert call.count(old) == 1, (old, call)
        call = call.replace(old, new)
    workflow = "\nworkflow {\n" + CHANNELS + call + "}\n"
    # peak_run_meta and peak_stage_links are defined in peakconsensus.nf
    return (PREFIX + helpers + (WORKFLOWS / "peakconsensus.nf").read_text() + (WORKFLOWS / "peaksummary.nf").read_text()
            + workflow)


def _controlbams(controls):
    return sorted(set(controls) - {"-"})


def _tree(root, ips=IPS, controls=CONTROLS, reads=READS, peaks=PEAKS):
    """The files test_peak_summary.py gives the rule, with the indices Nextflow stages."""
    for sample in list(ips) + _controlbams(controls):
        for bamtype in TYPES:
            bam = smksum._bam(root, sample, bamtype, reads[(sample, bamtype)])
            (root / (bam + ".bai")).write_text("index\n")
    for sample in ips:
        for bamtype in TYPES:
            smksum.peakfile(root / f"PEAKS/{smksum.COMBO}/{sample}_peak_{bamtype}.bed.gz", peaks.get((sample, bamtype), 0))


@pytest.fixture
def bindir(tmp_path):
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    path = tmp_path / "nfbin"
    path.mkdir()
    (path / "samtools").write_text(smksum.FAKE_SAMTOOLS)
    (path / "samtools").chmod(0o755)
    return path


def _nextflow(root, bindir, ips=IPS, controls=CONTROLS, extra=None, bams=None, files=None, meta=True, tool="macs3",
              formats=None):
    """bams are the samples FilterPeakBam has BAMs for, files the ones FindPeaks has a peak
    file for; meta: with the parameter PEAKSUMMARY, as nf_peak_summary writes it; formats:
    BAM or BAMPE of every sample and BAM type, all BAM if not given."""
    workflow = root / "peaks.nf"
    workflow.write_text(nf_paramize(_source(tool)))
    args = ["--BINS", str(REPO / "scripts"),
            "--SUMBAMS", ",".join(list(ips) + _controlbams(controls) if bams is None else bams),
            "--SUMPEAKS", ",".join(ips if files is None else files)]
    if meta:
        args += ["--PEAKSUMMARY", json.dumps({"samples": list(ips), "controls": list(controls),
                                              "controlbams": _controlbams(controls), "types": TYPES,
                                              "formats": (formats if formats is not None
                                                          else ["BAM"] * (len(ips) * len(TYPES)))})]
    env = dict(os.environ, FAKE_CALLS=str(root / "calls.txt"), JAVA_TOOL_OPTIONS="-XX:-UseContainerSupport", **(extra or {}))
    if "FAKE_FAIL" not in (extra or {}):
        env.pop("FAKE_FAIL", None)
    # python3 of the rule is the interpreter of the tests
    env["PATH"] = str(bindir) + os.pathsep + os.path.dirname(sys.executable) + os.pathsep + env["PATH"]
    return subprocess.run(
        ["nextflow", "run", str(workflow), "-ansi-log", "false", "-work-dir", str(root / "work")] + args,
        cwd=root, capture_output=True, text=True, timeout=600, env=env)


def _tasks(root):
    return len(list((root / "work").glob("*/*/.command.sh")))


def test_both_macs_templates_call_the_summary_the_same_way():
    assert _call("macs2") == _call("macs3")
    assert "PeakSummary(peak_summary_inputs(FilterPeakBam.out.bam, FindPeaks.out.peak))" in _call("macs3")


@pytest.mark.engine
def test_nextflow_writes_what_snakemake_writes(tmp_path, bindir):
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    smk.mkdir()
    proc, calls = smksum._run(smk, IPS, CONTROLS, FEW_READS, PEAKS)
    assert proc.returncode == 0, proc.stderr
    _tree(nf, reads=FEW_READS)
    # a table of an earlier run is replaced
    (nf / smksum.OUT).write_text("old\n")
    result = _nextflow(nf, bindir)
    output = result.stdout + result.stderr
    assert result.returncode == 0, output
    assert _tasks(nf) == 1

    # the table, a regular file, and the log
    assert not (nf / smksum.OUT).is_symlink()
    assert (nf / smksum.OUT).read_text() == (smk / smksum.OUT).read_text()
    header, columns, rows = smksum.read_table(nf / smksum.OUT)
    assert columns == smksum.COLUMNS and len(rows) == len(IPS) * len(TYPES)
    assert [x[:3] for x in rows if x[0] == "B/ip1"] == [["B/ip1", "sorted", "NA"], ["B/ip1", "sorted_unique", "NA"]]
    # the IP of a few hundred reads is called and marked, the same IP with enough reads is not
    assert [x[3:] for x in rows if x[0] == "B/ip1"] == [["315", "NA", "1", smksum.FEW_NO_CONTROL],
                                                        ["1003", "NA", "1", smksum.NO_CONTROL]]
    assert (nf / smksum.LOG).read_text() == (smk / smksum.LOG).read_text()
    assert (nf / smksum.LOG).read_text().splitlines() == WARNINGS
    # samtools is called on the same paths, in the same order
    assert (nf / "calls.txt").read_text().splitlines() == calls and len(calls) == 10
    # what the rule prints on its error stream is in the output of the Nextflow run
    for line in WARNINGS:
        assert f"WARN: {line}" in output, output
    # nothing else is published
    published = sorted(str(p.relative_to(nf)) for top in ("PEAKS", "LOGS") for p in (nf / top).rglob("*")
                       if p.is_file() and "/FILTERED/" not in str(p) and not p.name.endswith(".bed.gz"))
    assert published == sorted([smksum.LOG, smksum.OUT])


@pytest.mark.engine
def test_nextflow_counts_the_fragments_of_a_paired_end_call_as_snakemake_does(tmp_path, bindir):
    """Format BAMPE: fragments (samtools view -c -f 3 -F 2956), format BAM: reads from the
    index. The format of each call is part of PEAKSUMMARY; table, log and the calls of
    samtools are those of the rule."""
    ips, controls, reads, peaks = smksum.PE_IPS, smksum.PE_CONTROLS, smksum.PE_READS, smksum.PE_PEAKS
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    smk.mkdir()
    proc, calls = smksum._run(smk, ips, controls, reads, peaks, formats=smksum.PE_FORMATS)
    assert proc.returncode == 0, proc.stderr
    _tree(nf, ips, controls, reads, peaks)
    result = _nextflow(nf, bindir, ips, controls, formats=smksum.PE_FORMATS)
    output = result.stdout + result.stderr
    assert result.returncode == 0, output
    assert (nf / smksum.OUT).read_bytes() == (smk / smksum.OUT).read_bytes()
    rows = smksum.read_table(nf / smksum.OUT)[2]
    assert [x[3:5] for x in rows] == [["1005", "6"], ["1004", "6"], ["1003", "0"], ["0", "2"], ["1008", "9"], ["1007", "9"]]
    assert [x[-1] for x in rows[2:4]] == [smksum.EMPTY_CONTROL, smksum.EMPTY_IP]
    assert (nf / smksum.LOG).read_text() == (smk / smksum.LOG).read_text()
    assert (nf / "calls.txt").read_text().splitlines() == calls
    assert len([x for x in calls if x.startswith("samtools view -c -f 3 -F 2956 ")]) == 8
    assert "WARN: WARNING: PEAKS: A/ip2 (sorted_unique) was not called, it has no fragments" in output


@pytest.mark.engine
def test_run_without_the_format_of_a_call_stops(tmp_path, bindir):
    """A PEAKSUMMARY of an older MONSDA has no formats: the task is not run on a guess."""
    nf = tmp_path / "nf"
    _tree(nf)
    result = _nextflow(nf, bindir, formats=[])
    assert result.returncode != 0, result.stdout + result.stderr
    assert not (nf / smksum.OUT).exists()


@pytest.mark.engine
def test_run_as_planned_prints_no_line(tmp_path, bindir):
    reads = dict(READS)
    reads[("B/in1", "sorted")] = reads[("B/in1", "sorted_unique")] = 2
    reads[("A/ip2", "sorted_unique")] = 1000
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    smk.mkdir()
    proc, _ = smksum._run(smk, IPS, CONTROLS, reads, PEAKS)
    assert proc.returncode == 0 and proc.stderr == ""
    _tree(nf, reads=reads)
    result = _nextflow(nf, bindir)
    output = result.stdout + result.stderr
    assert result.returncode == 0, output
    assert (nf / smksum.OUT).read_text() == (smk / smksum.OUT).read_text()
    assert (nf / smksum.LOG).read_text() == ""
    assert "WARNING: PEAKS" not in output


@pytest.mark.engine
def test_bam_that_cannot_be_read_stops_both_engines(tmp_path, bindir):
    """A BAM samtools cannot read must not become a sample without reads. The log of a
    failed Nextflow task is not published, its content is shown with the error."""
    bam = f"PEAKS/{smksum.COMBO}/FILTERED/A/in1_mapped_sorted.bam"
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    smk.mkdir()
    proc, _ = smksum._run(smk, IPS, CONTROLS, READS, PEAKS, env={"FAKE_FAIL": bam})
    assert proc.returncode != 0 and "failed to open" in (smk / smksum.LOG).read_text()
    _tree(nf)
    result = _nextflow(nf, bindir, extra={"FAKE_FAIL": bam})
    output = result.stdout + result.stderr
    assert result.returncode != 0, output
    assert "PeakSummary" in output and f"samtools idxstats: failed to open {bam}" in output
    assert not (nf / smksum.OUT).exists() and not (nf / smksum.LOG).exists()
    # the temporary directory of the task is removed as by the rule
    for script in (nf / "work").glob("*/*/.command.sh"):
        assert list((script.parent / "TMP").iterdir()) == []


@pytest.mark.parametrize("missing,message", [
    ("A/ip2", "peak_summary_inputs: no filtered BAM for [A/ip2 sorted, A/ip2 sorted_unique]"),
    ("B/in1", "peak_summary_inputs: no filtered BAM of the control for [B/in1 sorted, B/in1 sorted_unique]"),
])
@pytest.mark.engine
def test_sample_without_filtered_bam_stops_the_run(tmp_path, bindir, missing, message):
    """Snakemake does not start a job with a missing input, the table is never written from
    fewer files than the run has peak calls."""
    nf = tmp_path / "nf"
    _tree(nf)
    result = _nextflow(nf, bindir, bams=[x for x in IPS + _controlbams(CONTROLS) if x != missing])
    output = result.stdout + result.stderr
    assert result.returncode != 0, output
    assert message in output, output
    assert _tasks(nf) == 0 and not (nf / smksum.OUT).exists()


@pytest.mark.engine
def test_sample_without_peak_file_stops_the_run(tmp_path, bindir):
    nf = tmp_path / "nf"
    _tree(nf)
    result = _nextflow(nf, bindir, files=[x for x in IPS if x != "B/ip1"])
    output = result.stdout + result.stderr
    assert result.returncode != 0, output
    assert "peak_summary_inputs: no peak file for [B/ip1 sorted, B/ip1 sorted_unique]" in output, output
    assert _tasks(nf) == 0


@pytest.mark.engine
def test_run_without_the_summary_parameter_stops(tmp_path, bindir):
    """The samples, their controls and the BAM types are never guessed in the template."""
    nf = tmp_path / "nf"
    _tree(nf)
    result = _nextflow(nf, bindir, meta=False)
    assert result.returncode != 0, result.stdout + result.stderr
    assert "peak_run_meta: parameter 'PEAKSUMMARY' is not set" in result.stdout + result.stderr
    assert _tasks(nf) == 0
