"""Runs the shell of the rule FindPeaks of ``workflows/macs2.smk`` and ``macs3.smk``.

The command is read from the template and formatted with the formatter of Snakemake.
``samtools`` and the peak caller are replaced by small scripts, a text file stands for a
BAM (lines starting with ``@`` are the header, the second column of a read is its flag).
So this checks the logic of the shell: the second run in the same directory, the control
without reads, the IP without reads, and for the format BAMPE the control and the IP
without a fragment MACS counts. It does not check MACS.
"""

import ast
import gzip
import os
import re
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

smk_utils = pytest.importorskip("snakemake.utils")

REPO = Path(__file__).resolve().parents[1]
TOOLS = ["macs2", "macs3"]
# The rule FindPeaks of macs2.smk is the one of macs3.smk without MACS3_NUM_THREADS
# (test_findpeaks_rule_is_the_same_for_both_tools), so its shell is run for macs3. Both
# tools stay where the input differs: the messages of MACS2 and MACS3 without a model.
ONE_TOOL = ["macs3"]

HEADER = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n"
READS = HEADER + "r1\t0\tchr1\n"

# samtools view [-f INT] [-F INT] FILE: the reads of the text file whose flag (second column)
# has all bits of -f and none of -F
FAKE_SAMTOOLS = "#!" + sys.executable + r"""
import sys
args = sys.argv[1:]
if not args or args[0] != "view":
    sys.exit(2)
need = skip = 0
files = []
rest = args[1:]
while rest:
    arg = rest.pop(0)
    if arg == "-f":
        need = int(rest.pop(0))
    elif arg == "-F":
        skip = int(rest.pop(0))
    elif arg.startswith("-"):
        sys.exit(2)
    else:
        files.append(arg)
if len(files) != 1:
    sys.exit(2)
try:
    for line in open(files[0]):
        if line.startswith("@"):
            continue
        flag = int(line.split("\t")[1])
        if flag & need == need and not flag & skip:
            sys.stdout.write(line)
    sys.stdout.flush()
except BrokenPipeError:
    sys.stderr.close()
"""

# paired-end reads: a proper pair (first mate 99, second mate 147), and alignments MACS builds
# no fragment from in the format BAMPE: second mates, a first mate that is no proper pair
# (65), whose mate is unmapped (73), secondary (355), QC-failed (611), supplementary (2147),
# and an unmapped read (77)
PAIR = HEADER + "p1\t99\tchr1\np1\t147\tchr1\n"
NO_FRAGMENT = HEADER + "".join(f"q{i}\t{flag}\tchr1\n" for i, flag in enumerate((147, 65, 73, 355, 611, 2147, 77)))
NOTE = " of fragments (first mates of proper pairs, the format is BAMPE)"

# writes what MACS writes: the peak file of the kind asked for, the table and the summits
FAKE_MACS = r"""#!/usr/bin/env bash
echo "$*" >> "$FAKE_CALLS"
echo "threads=${MACS3_NUM_THREADS:-unset}" >> "$FAKE_CALLS"
[[ "$1" == callpeak ]] || exit 2
if [[ -n "${FAKE_FAIL:-}" ]]; then echo "${FAKE_FAIL_MSG:-macs failed}" >&2; exit ${FAKE_FAIL_RC:-3}; fi
ext=narrowPeak; outdir=""; name=""
while [[ $# -gt 0 ]]; do
    case "$1" in
        --outdir) outdir=$2; shift 2 ;;
        -n) name=$2; shift 2 ;;
        --broad) ext=broadPeak; shift ;;
        *) shift ;;
    esac
done
echo "INFO fake macs" >&2
if [[ -n "${FAKE_OTHER_KIND:-}" ]]; then ext=otherPeak; fi
printf 'chr1\t1\t10\t%s\n' "${FAKE_PEAK:-peak}" > "$outdir/${name}_peaks.$ext"
echo "# table" > "$outdir/${name}_peaks.xls"
[[ $ext == broadPeak ]] || echo "summit" > "$outdir/${name}_summits.bed"
"""

IP = "PEAKS/map/tool/FILTERED/A/ip1_mapped_sorted.bam"
CONTROL = "PEAKS/map/tool/FILTERED/A/in1_mapped_sorted.bam"
OUTDIR = "PEAKS/map/tool/A"
NAME = "ip1_peak_sorted"
OUT = f"{OUTDIR}/ip1_peak_sorted.bed.gz"
LOG = "LOGS/map/tool/A/ip1/PEAKS/tool/findpeaks_macs_sorted.log"


def _shell(tool):
    text = (REPO / "workflows" / f"{tool}.smk").read_text()
    rule = re.split(r"\n(?=\S)", text.split("rule FindPeaks:")[1], maxsplit=1)[0]
    return ast.literal_eval("(" + rule.split("shell:")[1] + ")")


def _run(tmp_path, tool, ip=READS, control=READS, ppara="-g 1", env=None, threads=1, mapmode="BAM"):
    """Run the rule in tmp_path as Snakemake does: the declared output is removed first.
    control None: a sample without control. Returns (process, calls of the peak caller)."""
    bindir = tmp_path / "bin"
    bindir.mkdir(exist_ok=True)
    for name, script in (("samtools", FAKE_SAMTOOLS), ("fakemacs", FAKE_MACS)):
        (bindir / name).write_text(script)
        (bindir / name).chmod(0o755)
    for path in (IP, OUT, LOG):
        (tmp_path / path).parent.mkdir(parents=True, exist_ok=True)
    (tmp_path / IP).write_text(ip)
    if control is not None:
        (tmp_path / CONTROL).write_text(control)
    if (tmp_path / OUT).is_symlink() or (tmp_path / OUT).exists():
        (tmp_path / OUT).unlink()
    cmd = smk_utils.format(
        _shell(tool),
        input=SimpleNamespace(bam=IP, control=CONTROL if control is not None else ""),
        output=SimpleNamespace(peak=OUT),
        params=SimpleNamespace(
            pairing=f"-c {CONTROL}" if control is not None else "",
            ppara=ppara,
            peak="fakemacs",
            outdir=OUTDIR,
            outname=NAME,
            peakext="broadPeak" if "--broad" in ppara.split() else "narrowPeak",
            mapmode=mapmode,
        ),
        log=LOG,
        threads=threads,
    )
    calls = tmp_path / "calls.txt"
    if calls.exists():
        calls.unlink()
    runenv = dict(os.environ, FAKE_CALLS=str(calls), **(env or {}))
    runenv.pop("MACS3_NUM_THREADS", None)
    runenv["PATH"] = str(bindir) + os.pathsep + runenv["PATH"]
    # Snakemake runs the shell of a rule in bash strict mode
    proc = subprocess.run(
        ["bash", "-c", "set -euo pipefail; " + cmd], cwd=tmp_path, env=runenv, capture_output=True, text=True
    )
    return proc, (calls.read_text().splitlines() if calls.exists() else [])


def _peaks(tmp_path):
    with gzip.open(tmp_path / OUT, "rt") as fh:
        return fh.read()


def _macs_files(tmp_path):
    return sorted(x.name for x in (tmp_path / OUTDIR).iterdir())


@pytest.mark.parametrize("tool", ONE_TOOL)
def test_findpeaks_shell_calls_with_the_control(tmp_path, tool):
    proc, calls = _run(tmp_path, tool)
    assert proc.returncode == 0, proc.stderr
    assert calls[0] == f"callpeak -t {IP} -c {CONTROL} --outdir {OUTDIR} -n {NAME} -f BAM -g 1"
    out = tmp_path / OUT
    assert out.is_symlink() and os.readlink(out) == f"{NAME}_peaks.narrowPeak.gz"
    assert _peaks(tmp_path) == "chr1\t1\t10\tpeak\n"
    assert _macs_files(tmp_path) == [
        "ip1_peak_sorted.bed.gz", f"{NAME}_peaks.narrowPeak.gz", f"{NAME}_peaks.xls", f"{NAME}_summits.bed"]
    log = (tmp_path / LOG).read_text()
    assert "INFO fake macs" in log and "WARNING" not in log


@pytest.mark.parametrize("tool", ONE_TOOL)
def test_findpeaks_shell_runs_a_second_time(tmp_path, tool):
    """The gzipped peak file of the first run is no declared output, it stayed
    and stopped gzip ("already exists; not overwritten") in every later run of the sample."""
    proc, _ = _run(tmp_path, tool)
    assert proc.returncode == 0, proc.stderr
    proc, _ = _run(tmp_path, tool, env={"FAKE_PEAK": "second"})
    assert proc.returncode == 0, proc.stderr + (tmp_path / LOG).read_text()
    assert _peaks(tmp_path) == "chr1\t1\t10\tsecond\n"
    assert "already exists" not in (tmp_path / LOG).read_text()
    assert "macs failed" not in (tmp_path / LOG).read_text()


@pytest.mark.parametrize("tool", ONE_TOOL)
def test_findpeaks_shell_removes_the_files_of_the_other_kind(tmp_path, tool):
    """narrowPeak, then --broad for the same sample: no narrowPeak and no summits are left
    next to the broadPeak, the other samples of the directory are not touched."""
    proc, _ = _run(tmp_path, tool)
    assert proc.returncode == 0, proc.stderr
    other = ["ip1_peak_sorted_unique_peaks.narrowPeak.gz", "ip11_peak_sorted_peaks.narrowPeak.gz"]
    for name in other:
        (tmp_path / OUTDIR / name).write_text("other")
    proc, _ = _run(tmp_path, tool, ppara="-g 1 --broad")
    assert proc.returncode == 0, proc.stderr
    assert os.readlink(tmp_path / OUT) == f"{NAME}_peaks.broadPeak.gz"
    assert _macs_files(tmp_path) == sorted(
        ["ip1_peak_sorted.bed.gz", f"{NAME}_peaks.broadPeak.gz", f"{NAME}_peaks.xls"] + other)


@pytest.mark.parametrize("tool", ONE_TOOL)
def test_findpeaks_shell_control_without_reads_is_no_control(tmp_path, tool):
    """MACS ends with a TypeError for a control without reads. The
    IP is called without -c, like a sample that has no control."""
    proc, calls = _run(tmp_path, tool, control=HEADER)
    assert proc.returncode == 0, proc.stderr
    assert calls[0] == f"callpeak -t {IP} --outdir {OUTDIR} -n {NAME} -f BAM -g 1"
    log = (tmp_path / LOG).read_text()
    warning = f"WARNING: control {CONTROL} has no reads, calling {IP} WITHOUT control"
    assert warning in log
    # also on the error stream of the job: the log of one job of many is easy to miss
    assert proc.stderr.splitlines() == [warning]
    # the messages of MACS are still in the log
    assert "INFO fake macs" in log
    assert _peaks(tmp_path) == "chr1\t1\t10\tpeak\n"


@pytest.mark.parametrize("tool", ONE_TOOL)
def test_findpeaks_shell_sample_without_control(tmp_path, tool):
    proc, calls = _run(tmp_path, tool, control=None)
    assert proc.returncode == 0, proc.stderr
    assert calls[0] == f"callpeak -t {IP} --outdir {OUTDIR} -n {NAME} -f BAM -g 1"
    assert "WARNING" not in (tmp_path / LOG).read_text() and proc.stderr == ""


@pytest.mark.parametrize("tool", ONE_TOOL)
@pytest.mark.parametrize("control", [READS, HEADER])
def test_findpeaks_shell_ip_without_reads_gives_an_empty_peak_file(tmp_path, tool, control):
    """An IP without reads keeps giving an empty peak file, and the peaks of an earlier
    run with reads do not stay next to it."""
    proc, _ = _run(tmp_path, tool)
    assert proc.returncode == 0, proc.stderr
    proc, calls = _run(tmp_path, tool, ip=HEADER, control=control)
    assert proc.returncode == 0, proc.stderr
    assert calls == []
    assert not (tmp_path / OUT).is_symlink()
    assert _peaks(tmp_path) == ""
    assert f"File {IP} empty" in (tmp_path / LOG).read_text()
    assert _macs_files(tmp_path) == ["ip1_peak_sorted.bed.gz"]


@pytest.mark.parametrize("tool", ONE_TOOL)
def test_findpeaks_shell_bampe_calls_with_the_control(tmp_path, tool):
    """Paired-end sample: IP and control hold a fragment, so MACS gets both."""
    proc, calls = _run(tmp_path, tool, ip=PAIR, control=PAIR + NO_FRAGMENT.replace(HEADER, ""), mapmode="BAMPE")
    assert proc.returncode == 0, proc.stderr
    assert calls[0] == f"callpeak -t {IP} -c {CONTROL} --outdir {OUTDIR} -n {NAME} -f BAMPE -g 1"
    assert "WARNING" not in (tmp_path / LOG).read_text() and proc.stderr == ""


@pytest.mark.parametrize("tool", ONE_TOOL)
def test_findpeaks_shell_bampe_control_without_fragments_is_no_control(tmp_path, tool):
    """MACS 3.1.0 and 2.2.9.1 end with a ZeroDivisionError on a BAMPE file they read no
    fragment from, also if it holds alignments. Such a control is left out like one without
    reads, and the summary of the run (which counts the same alignments) says so."""
    proc, calls = _run(tmp_path, tool, ip=PAIR, control=NO_FRAGMENT, mapmode="BAMPE")
    assert proc.returncode == 0, proc.stderr
    assert calls[0] == f"callpeak -t {IP} --outdir {OUTDIR} -n {NAME} -f BAMPE -g 1"
    warning = f"WARNING: control {CONTROL} has no fragments, calling {IP} WITHOUT control"
    assert warning in (tmp_path / LOG).read_text() and proc.stderr.splitlines() == [warning]
    assert _peaks(tmp_path) == "chr1\t1\t10\tpeak\n"


@pytest.mark.parametrize("tool", ONE_TOOL)
@pytest.mark.parametrize("control", [PAIR, NO_FRAGMENT])
def test_findpeaks_shell_bampe_ip_without_fragments_gives_an_empty_peak_file(tmp_path, tool, control):
    proc, calls = _run(tmp_path, tool, ip=NO_FRAGMENT, control=control, mapmode="BAMPE")
    assert proc.returncode == 0, proc.stderr
    assert calls == []
    assert _peaks(tmp_path) == "" and not (tmp_path / OUT).is_symlink()
    assert (tmp_path / LOG).read_text() == f"File {IP} empty{NOTE}\n"
    assert _macs_files(tmp_path) == ["ip1_peak_sorted.bed.gz"]


@pytest.mark.parametrize("tool", ONE_TOOL)
def test_findpeaks_shell_format_bam_looks_at_every_alignment(tmp_path, tool):
    """The same files read as BAM (a single-end sample): every alignment is a read, as before."""
    proc, calls = _run(tmp_path, tool, ip=NO_FRAGMENT, control=NO_FRAGMENT)
    assert proc.returncode == 0, proc.stderr
    assert calls[0] == f"callpeak -t {IP} -c {CONTROL} --outdir {OUTDIR} -n {NAME} -f BAM -g 1"
    assert "WARNING" not in (tmp_path / LOG).read_text() and proc.stderr == ""
    # and the log line of an IP without reads is the one it was
    proc, calls = _run(tmp_path, tool, ip=HEADER)
    assert proc.returncode == 0 and calls == []
    assert (tmp_path / LOG).read_text() == f"File {IP} empty\n"


@pytest.mark.parametrize("tool", ONE_TOOL)
def test_findpeaks_shell_counts_fragments_as_the_summary_does(tool):
    """FindPeaks and the rule PeakSummary decide with the same samtools filter whether a
    BAMPE file has fragments: the status of the summary is what FindPeaks did."""
    find = _shell(tool)
    assert ('what=reads; counted=""; note=""; if [[ "{params.mapmode}" == BAMPE ]]; then what=fragments; '
            'counted="-f 3 -F 2956"; ') in find
    assert find.count("samtools view $counted {input.") == 2 and find.count("samtools view") == 2
    summary = (REPO / "workflows" / "peaksummary.smk").read_text()
    assert "samtools view -c -f 3 -F 2956 " in summary


@pytest.mark.parametrize("tool", ONE_TOOL)
def test_findpeaks_shell_fails_if_the_peak_caller_fails(tmp_path, tool):
    proc, _ = _run(tmp_path, tool, env={"FAKE_FAIL": "1"})
    assert proc.returncode != 0
    assert "macs failed" in (tmp_path / LOG).read_text()
    assert not (tmp_path / OUT).exists()
    # no advice for a failure the rule does not know
    assert "--nomodel" not in proc.stderr + (tmp_path / LOG).read_text()


# the last lines of MACS3 3.1.0 and MACS2 2.2.9.1 for an IP without enough paired peaks, exit status 1
NO_MODEL = {
    "macs3": "WARNING @ 22 Dec 2026 09:46:05: [69 MB] #2 MACS3 needs at least 100 paired peaks at + and - strand to "
             "build the model, but can only find 0! Please make your MFOLD range broader and try again. If MACS3 "
             "still can't build the model, we suggest to use --nomodel and --extsize 147 or other fixed number "
             "instead. \nWARNING @ 22 Dec 2026 09:46:05: [69 MB] #2 Process for pairing-model is terminated! ",
    "macs2": "WARNING @ Tue, 22 Dec 2026 09:46:07: Too few paired peaks (0) so I can not build the model! Broader "
             "your MFOLD range parameter may erase this error. If it still can't build the model, we suggest to "
             "use --nomodel and --extsize 147 or other fixed number instead. \n"
             "WARNING @ Tue, 22 Dec 2026 09:46:07: Process for pairing-model is terminated!",
}


@pytest.mark.parametrize("tool", TOOLS)
def test_findpeaks_shell_no_model_is_a_failure_that_names_the_remedy(tmp_path, tool):
    """MACS ends with exit status 1 if it cannot build its model (a weak IP and FINDPEAKS
    without --nomodel). That stays a failure and gives no empty peak file, but the log and
    the error stream say what to set."""
    proc, calls = _run(tmp_path, tool, env={"FAKE_FAIL": "1", "FAKE_FAIL_MSG": NO_MODEL[tool], "FAKE_FAIL_RC": "1"})
    assert proc.returncode == 1
    assert len([x for x in calls if x.startswith("callpeak")]) == 1
    log = (tmp_path / LOG).read_text()
    hint = [x for x in log.splitlines() if x.startswith("ERROR: ")]
    assert len(hint) == 1 and hint[0] in proc.stderr
    assert IP in hint[0] and "--nomodel --extsize <n>" in hint[0] and "FINDPEAKS" in hint[0]
    # after the messages of MACS
    assert log.index("Process for pairing-model is terminated!") < log.index(hint[0])
    assert not (tmp_path / OUT).exists() and not (tmp_path / OUT).is_symlink()
    assert _macs_files(tmp_path) == []


@pytest.mark.parametrize("tool", ONE_TOOL)
def test_findpeaks_shell_fails_if_the_peak_file_cannot_be_packed(tmp_path, tool):
    """MACS ended well but wrote no peak file of the kind the rule expects."""
    proc, _ = _run(tmp_path, tool, ppara="-g 1", env={"FAKE_OTHER_KIND": "1"})
    assert proc.returncode != 0
    assert not (tmp_path / OUT).exists() and not (tmp_path / OUT).is_symlink()


def test_findpeaks_shell_macs3_gets_the_threads_of_the_rule(tmp_path):
    """Macs3 3.1.0 takes 8 threads unless told otherwise (--threads or
    MACS3_NUM_THREADS), the rule declares one. A --threads in FINDPEAKS still wins."""
    proc, calls = _run(tmp_path, "macs3", threads=3)
    assert proc.returncode == 0, proc.stderr
    assert calls[1] == "threads=3"
    assert "MACS3_NUM_THREADS" not in (REPO / "workflows" / "macs2.smk").read_text()


def test_findpeaks_rule_is_the_same_for_both_tools():
    def rule(tool):
        text = (REPO / "workflows" / f"{tool}.smk").read_text()
        return text.split("rule FindPeaks:")[1].split("rule AddSequenceToPeak:")[0]

    assert rule("macs2").replace("macs2", "macs3") == rule("macs3").replace("export MACS3_NUM_THREADS={threads}; ", "")
