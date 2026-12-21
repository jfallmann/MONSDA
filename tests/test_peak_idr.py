"""Runs the shells of the rules PeakIDR and PeakIDRSummary of ``workflows/peakidr.smk``.

The commands are read from the template and formatted with the formatter of Snakemake.
``idr`` is replaced by a small script that records its arguments and writes one result
line per peak of the first sample, with column 5 of that peak as scaled IDR. So this
checks the logic of the shells: when idr is called and with what, when a pair is skipped,
the files that are written and the numbers of the table. It does not check the real tool.
The table is written by ``scripts/Analysis/PeakQCSummary.py idr``, which is run for real.
"""

import ast
import gzip
import os
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

smk_utils = pytest.importorskip("snakemake.utils")

REPO = Path(__file__).resolve().parents[1]

# as idr: a gzip file is read by its name, the log file is opened before anything is read,
# below 20 merged peaks the merged peaks are written and the error goes to stderr
FAKE_IDR = r"""#!/usr/bin/env bash
echo "idr $*" >> "$FAKE_CALLS"
while [[ $# -gt 0 ]]; do
    case "$1" in
        --samples) a=$2; b=$3; shift 3 ;;
        --output-file) out=$2; shift 2 ;;
        --log-output-file) ilog=$2; shift 2 ;;
        *) shift ;;
    esac
done
[[ "$a" == *.gz && "$b" == *.gz ]] || exit 2
: > "$ilog"
case "${FAKE_IDR:-ok}" in
    ok)
        zcat "$a" | awk 'BEGIN{OFS="\t"} {print $1, $2, $3, ".", $5, "."}' > "$out"
        echo "Number of reported peaks - $(wc -l < "$out")" >> "$ilog" ;;
    fewmerged)
        printf 'chr1\t1\t2\t.\t0\t.\n' > "$out"
        echo "ValueError: Peak files must contain at least 20 peaks post-merge" >&2
        exit 1 ;;
    *)
        echo "boom" >&2
        exit 1 ;;
esac
"""

PAIR = "g/A_ip1_vs_A_ip2"
PEAK_A = "PEAKS/map/macs3/A/ip1_peak_sorted.bed.gz"
PEAK_B = "PEAKS/map/macs3/A/ip2_peak_sorted.bed.gz"
OUT = f"PEAKS/map/macs3/IDR/{PAIR}_sorted.idr.txt.gz"
ILOG = f"PEAKS/map/macs3/IDR/{PAIR}_sorted.idr.log"
TXT = f"PEAKS/map/macs3/IDR/{PAIR}_sorted.idr.txt"
LOG = f"LOGS/map/macs3/PEAKS/macs3/IDR/{PAIR}_sorted.log"
TABLE = "PEAKS/map/macs3/IDR/idr_sorted_mqc.tsv"
TABLE_LOG = "LOGS/map/macs3/PEAKS/macs3/peakidr_sorted.log"
COLUMNS = "pair\tpeaks_tested\tpeaks_passing_idr_0.05"
# BINS of the workflow, the script that writes the table is below it
TABLE_PARAMS = SimpleNamespace(bins=str(REPO / "scripts"))


def _shell(rule):
    """The shell of a rule: the string literals that follow its 'shell:'."""
    text = (REPO / "workflows" / "peakidr.smk").read_text()
    lines = []
    for line in text.split(f"rule {rule}:")[1].split("shell:")[1].splitlines():
        if not line.strip().startswith('"'):
            break
        lines.append(line.strip())
    return ast.literal_eval("(" + " ".join(lines) + ")")


def _write_peaks(path, scores):
    """A narrowPeak file with one peak per score, the score is column 5."""
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        for i, score in enumerate(scores):
            fh.write(f"chr1\t{i * 100}\t{i * 100 + 50}\tpeak{i}\t{score}\t.\t5.0\t10.0\t8.0\t25\n")


def _gz_lines(path):
    with gzip.open(path, "rt") as fh:
        return fh.read().splitlines()


def _bash(tmp_path, cmd, env=None):
    bindir = tmp_path / "bin"
    bindir.mkdir(exist_ok=True)
    (bindir / "idr").write_text(FAKE_IDR)
    (bindir / "idr").chmod(0o755)
    calls = tmp_path / "calls.txt"
    runenv = dict(os.environ, FAKE_CALLS=str(calls), **(env or {}))
    # python3 of the rule is the interpreter of the tests
    runenv["PATH"] = str(bindir) + os.pathsep + os.path.dirname(sys.executable) + os.pathsep + runenv["PATH"]
    # Snakemake runs the shell of a rule in bash strict mode
    proc = subprocess.run(
        ["bash", "-c", "set -euo pipefail; " + cmd], cwd=tmp_path, env=runenv, capture_output=True, text=True,
        timeout=60)
    return proc, (calls.read_text().splitlines() if calls.exists() else [])


def _run_pair(tmp_path, scores_a, scores_b, ptype="narrowPeak", opts="", env=None):
    """Run the shell of PeakIDR in tmp_path, returns (process, list of the idr calls)."""
    _write_peaks(tmp_path / PEAK_A, scores_a)
    _write_peaks(tmp_path / PEAK_B, scores_b)
    # Snakemake creates the directories of the outputs and of the log
    for path in (OUT, LOG):
        (tmp_path / path).parent.mkdir(parents=True, exist_ok=True)
    cmd = smk_utils.format(
        _shell("PeakIDR"),
        input=SimpleNamespace(a=PEAK_A, b=PEAK_B),
        output=SimpleNamespace(idr=OUT, ilog=ILOG, txt=TXT),
        params=SimpleNamespace(ptype=ptype, opts=opts),
        wildcards=SimpleNamespace(pair=PAIR, type="sorted"),
        log=LOG,
        threads=1,
    )
    return _bash(tmp_path, cmd, env)


def _run_table(tmp_path, results):
    """Run the shell of PeakIDRSummary in tmp_path for {pair: lines of its result}."""
    files = []
    for pair, lines in results.items():
        path = tmp_path / f"PEAKS/map/macs3/IDR/{pair}_sorted.idr.txt.gz"
        path.parent.mkdir(parents=True, exist_ok=True)
        with gzip.open(path, "wt") as fh:
            fh.write("".join(x + "\n" for x in lines))
        files.append(str(path.relative_to(tmp_path)))
    for path in (TABLE, TABLE_LOG):
        (tmp_path / path).parent.mkdir(parents=True, exist_ok=True)
    cmd = smk_utils.format(
        _shell("PeakIDRSummary"),
        input=SimpleNamespace(idr=" ".join(files)),
        output=SimpleNamespace(tab=TABLE),
        params=TABLE_PARAMS,
        wildcards=SimpleNamespace(type="sorted"),
        log=TABLE_LOG,
        threads=1,
    )
    proc, _ = _bash(tmp_path, cmd)
    return proc


def _result(scores):
    return [f"chr1\t{i}\t{i + 1}\t.\t{score}\t.\t1.0\t-1\t-1\t0\t0.5\t0.5" for i, score in enumerate(scores)]


def _table(tmp_path):
    lines = (tmp_path / TABLE).read_text().splitlines()
    header = [x for x in lines if x.startswith("#")]
    return header, lines[len(header):]


def test_pair_runs_idr_on_the_published_peak_files(tmp_path):
    proc, calls = _run_pair(tmp_path, [1000] * 5 + [100] * 20, [700] * 30, opts="--plot --idr-threshold 0.1")
    assert proc.returncode == 0, proc.stderr
    assert calls == [
        f"idr --samples {PEAK_A} {PEAK_B} --input-file-type narrowPeak --rank signal.value "
        f"--output-file {TXT} --log-output-file {ILOG} --plot --idr-threshold 0.1"]
    lines = _gz_lines(tmp_path / OUT)
    assert len(lines) == 25 and [x.split("\t")[4] for x in lines] == ["1000"] * 5 + ["100"] * 20
    # the log idr writes is kept next to the result
    assert (tmp_path / ILOG).read_text() == "Number of reported peaks - 25\n"
    log = (tmp_path / LOG).read_text()
    assert log.startswith(f"IDR of {PAIR}: 25 peaks in {PEAK_A}, 30 peaks in {PEAK_B}\n"), log
    assert "skipped" not in log


def test_pair_passes_the_file_type(tmp_path):
    proc, calls = _run_pair(tmp_path, [600] * 20, [600] * 20, ptype="broadPeak")
    assert proc.returncode == 0, proc.stderr
    assert len(calls) == 1 and " --input-file-type broadPeak --rank signal.value " in calls[0]
    assert len(_gz_lines(tmp_path / OUT)) == 20


@pytest.mark.parametrize("na,nb", [(19, 30), (30, 19), (0, 30), (0, 0)])
def test_pair_with_fewer_than_20_peaks_is_skipped(tmp_path, na, nb):
    """idr stops on too few peaks; a sample of an empty BAM has an empty peak file."""
    proc, calls = _run_pair(tmp_path, [900] * na, [900] * nb)
    assert proc.returncode == 0, proc.stderr
    assert calls == []
    assert _gz_lines(tmp_path / OUT) == []
    line = f"IDR skipped for {PAIR}: fewer than 20 peaks in a sample\n"
    assert (tmp_path / ILOG).read_text() == line
    log = (tmp_path / LOG).read_text()
    assert log == f"IDR of {PAIR}: {na} peaks in {PEAK_A}, {nb} peaks in {PEAK_B}\n" + line


def test_pair_that_idr_refuses_after_merging_is_skipped(tmp_path):
    """Enough peaks in both samples, but fewer than 20 are left after merging: idr writes
    the merged peaks and stops. They are no result."""
    proc, calls = _run_pair(tmp_path, [900] * 25, [900] * 25, env={"FAKE_IDR": "fewmerged"})
    assert proc.returncode == 0, proc.stderr
    assert len(calls) == 1
    assert _gz_lines(tmp_path / OUT) == []
    line = f"IDR skipped for {PAIR}: fewer than 20 peaks left after merging the two samples\n"
    assert (tmp_path / ILOG).read_text() == line
    log = (tmp_path / LOG).read_text()
    assert "Peak files must contain at least 20 peaks post-merge" in log and log.endswith(line)


def test_pair_fails_if_idr_fails_for_another_reason(tmp_path):
    proc, calls = _run_pair(tmp_path, [900] * 25, [900] * 25, env={"FAKE_IDR": "fail"})
    assert proc.returncode == 1
    assert len(calls) == 1
    assert not (tmp_path / OUT).exists()
    log = (tmp_path / LOG).read_text()
    assert "boom" in log and "skipped" not in log


def test_pair_of_narrow_and_broad_peaks_is_skipped(tmp_path):
    proc, calls = _run_pair(tmp_path, [900] * 25, [900] * 25, ptype="")
    assert proc.returncode == 0, proc.stderr
    assert calls == []
    assert _gz_lines(tmp_path / OUT) == []
    line = f"IDR skipped for {PAIR}: one sample has narrow and one has broad peaks\n"
    assert (tmp_path / ILOG).read_text() == line
    assert (tmp_path / LOG).read_text().endswith(line)


def test_table_counts_the_peaks_of_each_pair(tmp_path):
    """Peaks tested are the peaks of the result, peaks passing those with a scaled IDR of
    540 and above (IDR 0.05). A skipped pair is a row of zeros."""
    proc = _run_table(tmp_path, {
        "g/A_ip1_vs_A_ip2": _result([1000, 540, 539, 0, 541]),
        "g/A_ip1_vs_A_ip3": [],
        "h_1/B_x_ip1_vs_B_x_ip2": _result([12, 100]),
    })
    assert proc.returncode == 0, proc.stderr
    header, rows = _table(tmp_path)
    # custom content of MultiQC
    assert header[0] == "# id: 'peak_idr_sorted'"
    assert [x.split(":")[0] for x in header] == ["# id", "# section_name", "# description", "# plot_type"]
    assert header[1] == "# section_name: 'IDR between replicates (sorted)'" and header[3] == "# plot_type: 'table'"
    assert rows == [COLUMNS, "A_ip1_vs_A_ip2\t5\t3", "A_ip1_vs_A_ip3\t0\t0", "B_x_ip1_vs_B_x_ip2\t2\t0"]
    assert (tmp_path / TABLE_LOG).read_text() == ""


def test_table_without_pairs_has_the_header_only(tmp_path):
    """No group with two IP samples: the table is still written."""
    proc = _run_table(tmp_path, {})
    assert proc.returncode == 0, proc.stderr
    header, rows = _table(tmp_path)
    assert len(header) == 4 and rows == [COLUMNS]


def test_table_of_a_pair_the_rule_wrote(tmp_path):
    proc, _ = _run_pair(tmp_path, [1000] * 7 + [100] * 20, [700] * 30)
    assert proc.returncode == 0, proc.stderr
    cmd = smk_utils.format(
        _shell("PeakIDRSummary"), input=SimpleNamespace(idr=OUT), output=SimpleNamespace(tab=TABLE),
        params=TABLE_PARAMS, wildcards=SimpleNamespace(type="sorted"), log=TABLE_LOG, threads=1)
    (tmp_path / TABLE_LOG).parent.mkdir(parents=True, exist_ok=True)
    proc, _ = _bash(tmp_path, cmd)
    assert proc.returncode == 0, proc.stderr
    assert _table(tmp_path)[1] == [COLUMNS, "A_ip1_vs_A_ip2\t27\t7"]
