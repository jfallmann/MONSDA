"""Summary table of the peak calls of a PEAKS run: PeakSummary.py and the rule PeakSummary.

A control without fragments is like no control (the IP is called without it), an IP without
fragments is not called, an IP with fewer than 1000 fragments is called on next to nothing.
All of that must be easy to see: a table below ``PEAKS/{combo}/`` that is
always written, lines for the console, and with CHIPQC a table in the MultiQC report.
Fragments are what MACS counts for the call: the reads of a call in the format BAM
(single-end sample), the read pairs of a call in the format BAMPE (paired-end sample).

The shell of the rule is read from ``workflows/peaksummary.smk`` and formatted with the
formatter of Snakemake. ``samtools`` is replaced by a script (a text file stands for a BAM,
one alignment per line, its second column is the flag), ``PeakSummary.py`` is run for real.
"""
import ast
import gzip
import importlib.util
import os
import re
import subprocess
import sys
from pathlib import Path
from types import SimpleNamespace

import pytest

ROOT = Path(__file__).resolve().parents[1]
WORKFLOWS = ROOT / "workflows"
SCRIPT = ROOT / "scripts/Analysis/PeakSummary.py"

spec = importlib.util.spec_from_file_location("PeakSummary", SCRIPT)
ps = importlib.util.module_from_spec(spec)
spec.loader.exec_module(ps)

COLUMNS = ["sample", "bam_type", "control", "fragments_ip", "fragments_control", "peaks", "status"]
WITH_CONTROL = "called with control"
NO_CONTROL = "called without control: none assigned"
EMPTY_CONTROL = "WARNING: called without control: the control has no fragments"
EMPTY_IP = "WARNING: not called: the IP has no fragments"
# an IP with fewer than 1000 fragments: the status of its call, as a WARNING
FEW_WITH_CONTROL = "WARNING: called with control: the IP has fewer than 1000 fragments"
FEW_NO_CONTROL = "WARNING: called without control: none assigned and the IP has fewer than 1000 fragments"
FEW_EMPTY_CONTROL = ("WARNING: called without control: the control has no fragments "
                     "and the IP has fewer than 1000 fragments")
COUNTED = "peak calls without their control, on few fragments or without fragments, see"


def run_cli(*args):
    return subprocess.run([sys.executable, str(SCRIPT), *map(str, args)], capture_output=True, text=True, timeout=60)


def write_gz(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        fh.write(text)
    return path


def peakfile(path, n):
    return write_gz(path, "".join(f"chr1\t{i * 100}\t{i * 100 + 50}\tp{i}\t250\t.\t8.1\t30.2\t27.5\t4\n" for i in range(n)))


def read_table(path):
    lines = Path(path).read_text().splitlines()
    header = [x for x in lines if x.startswith("#")]
    body = [x.split("\t") for x in lines[len(header):]]
    return header, body[0], body[1:]


# --------------------------------------------------------------------------- #
# PeakSummary.py
# --------------------------------------------------------------------------- #

@pytest.mark.parametrize("control,fragments_ip,fragments_control,expected", [
    ("A/in1", 1000, 5, WITH_CONTROL),
    (None, 1000, None, NO_CONTROL),
    ("A/in1", 1000, 0, EMPTY_CONTROL),
    ("A/in1", 999, 5, FEW_WITH_CONTROL),
    (None, 315, None, FEW_NO_CONTROL),
    ("A/in1", 1, 0, FEW_EMPTY_CONTROL),
    ("A/in1", 0, 5, EMPTY_IP),
    ("A/in1", 0, 0, EMPTY_IP),
    (None, 0, None, EMPTY_IP),
])
def test_status_says_what_the_peak_caller_was_given(control, fragments_ip, fragments_control, expected):
    assert ps.status(control, fragments_ip, fragments_control) == expected


def test_status_has_no_comma():
    """MultiQC 1.35 breaks a table cell at a comma."""
    for text in (ps.WITH_CONTROL, ps.NO_CONTROL, ps.EMPTY_CONTROL, ps.EMPTY_IP,
                 ps.status("A/in1", 1, 5), ps.status(None, 1, None), ps.status("A/in1", 1, 0)):
        assert "," not in text and "\t" not in text


def test_the_limit_of_a_few_fragments_is_one_constant():
    """The limit is one constant of the script: the status names it and the first count
    that is no WARNING is the limit itself. That MONSDA takes the number from the status is
    test_monsda_reads_the_limit_of_a_few_fragments_from_the_status."""
    assert ps.MIN_IP_FRAGMENTS == 1000
    assert ps.FEW_IP == "the IP has fewer than %d fragments" % ps.MIN_IP_FRAGMENTS
    assert ps.status("A/in1", ps.MIN_IP_FRAGMENTS - 1, 5).endswith(ps.FEW_IP)
    assert ps.status("A/in1", ps.MIN_IP_FRAGMENTS, 5) == WITH_CONTROL


def _rows(tmp_path, few=False):
    """Four peak calls: with control, control without fragments, no control, IP without fragments.
    few: three more, of IPs with a few hundred fragments, one for each of the three calls."""
    pk = [peakfile(tmp_path / f"p{i}.bed.gz", n) for i, n in enumerate((3, 2, 1, 0))]
    rows = tmp_path / "rows.tsv"
    rows.write_text(
        f"ID/A/ip1\tsorted\tID/A/in1\t1100\t80\t{pk[0]}\n"
        f"ID/A/ip2\tsorted\tID/B/in.2\t1090\t0\t{pk[1]}\n"
        f"ID/B/ip-3\tsorted\t-\t1070\t-\t{pk[2]}\n"
        f"ID/B/ip4\tsorted_unique\tID/A/in1\t0\t80\t{pk[3]}\n")
    if few:
        with open(rows, "a") as fh:
            fh.write(f"ID/C/ip5\tsorted\tID/A/in1\t315\t80\t{pk[0]}\n"
                     f"ID/C/ip6\tsorted\tID/B/in.2\t999\t0\t{pk[1]}\n"
                     f"ID/C/ip7\tsorted\t-\t268\t-\t{pk[2]}\n")
    return rows


def test_table_has_one_line_per_peak_call(tmp_path):
    out = tmp_path / "peak_summary.tsv"
    proc = run_cli("table", "--rows", _rows(tmp_path), "--out", out)
    assert proc.returncode == 0, proc.stderr
    header, columns, rows = read_table(out)
    assert header == [] and columns == COLUMNS
    assert rows == [
        ["ID/A/ip1", "sorted", "ID/A/in1", "1100", "80", "3", WITH_CONTROL],
        ["ID/A/ip2", "sorted", "ID/B/in.2", "1090", "0", "2", EMPTY_CONTROL],
        ["ID/B/ip-3", "sorted", "NA", "1070", "NA", "1", NO_CONTROL],
        ["ID/B/ip4", "sorted_unique", "ID/A/in1", "0", "80", "0", EMPTY_IP],
    ]
    assert sorted(x.name for x in tmp_path.iterdir() if x.name.startswith("peak_summary")) == ["peak_summary.tsv"]


def test_table_prints_a_line_for_every_call_without_its_control_or_without_fragments(tmp_path):
    out = tmp_path / "peak_summary.tsv"
    proc = run_cli("table", "--rows", _rows(tmp_path), "--out", out)
    assert proc.returncode == 0 and proc.stderr == ""
    assert proc.stdout.splitlines() == [
        "WARNING: PEAKS: ID/A/ip2 (sorted) was called WITHOUT control, its control ID/B/in.2 has no fragments",
        "WARNING: PEAKS: ID/B/ip4 (sorted_unique) was not called, it has no fragments",
        f"WARNING: PEAKS: 2 of 4 {COUNTED} {out}",
    ]
    # a run needs none of these words to end: MONSDA stops on them in the output of a workflow
    assert not re.search(r"error|exception", proc.stdout, flags=re.IGNORECASE)


def test_table_names_an_ip_with_a_few_hundred_fragments(tmp_path):
    """MACS calls an IP of a few hundred reads (about one peak per read in test runs) and
    nothing said so: such a call keeps its status and becomes a WARNING line."""
    out = tmp_path / "peak_summary.tsv"
    proc = run_cli("table", "--rows", _rows(tmp_path, few=True), "--out", out)
    assert proc.returncode == 0 and proc.stderr == ""
    assert [x[3:] for x in read_table(out)[2][4:]] == [
        ["315", "80", "3", FEW_WITH_CONTROL], ["999", "0", "2", FEW_EMPTY_CONTROL], ["268", "NA", "1", FEW_NO_CONTROL]]
    assert proc.stdout.splitlines()[2:] == [
        "WARNING: PEAKS: ID/C/ip5 (sorted) was called on 315 fragments only, fewer than 1000",
        "WARNING: PEAKS: ID/C/ip6 (sorted) was called WITHOUT control, its control ID/B/in.2 has no fragments "
        "and it was called on 999 fragments only, fewer than 1000",
        "WARNING: PEAKS: ID/C/ip7 (sorted) was called on 268 fragments only, fewer than 1000",
        f"WARNING: PEAKS: 5 of 7 {COUNTED} {out}",
    ]
    assert not re.search(r"error|exception", proc.stdout, flags=re.IGNORECASE)
    # the table of MultiQC shows the status and says what it means
    mqc = tmp_path / "peak_summary_mqc.tsv"
    assert run_cli("mqc", "--summary", out, "--type", "sorted", "--out", mqc).returncode == 0
    header, _, rows = read_table(mqc)
    assert "those that were called on fewer than 1000 fragments.'" in header[2] and header[2].count("'") == 2
    assert [x[-1] for x in rows[3:]] == [FEW_WITH_CONTROL, FEW_EMPTY_CONTROL, FEW_NO_CONTROL]


def test_table_of_a_run_without_such_a_call_prints_nothing(tmp_path):
    pk = peakfile(tmp_path / "p.bed.gz", 2)
    rows = tmp_path / "rows.tsv"
    rows.write_text(f"A/ip1\tsorted\tA/in1\t1000\t5\t{pk}\nA/ip2\tsorted\t-\t1000\t-\t{pk}\n")
    proc = run_cli("table", "--rows", rows, "--out", tmp_path / "t.tsv")
    assert proc.returncode == 0 and proc.stdout == "" and proc.stderr == ""
    assert [x[-1] for x in read_table(tmp_path / "t.tsv")[2]] == [WITH_CONTROL, NO_CONTROL]


@pytest.mark.parametrize("rows,reason", [
    ("", "no line"),
    ("A/ip1\tsorted\tA/in1\t5\t5\n", "six fields expected"),
    ("A/ip1\tsorted\tA/in1\tx\t5\t{pk}\n", "fragments of the IP are not a count"),
    ("A/ip1\tsorted\tA/in1\t5\t-3\t{pk}\n", "fragments of the control are not a count"),
    ("A/ip1\tsorted\tA/in1\t5\t-\t{pk}\n", "given together or not at all"),
    ("A/ip1\tsorted\t-\t5\t7\t{pk}\n", "given together or not at all"),
    ("A/ip1\tsorted\tA/in1\t5\t5\t{pk}\nA/ip1\tsorted\tA/in1\t5\t5\t{pk}\n", "second line for A/ip1 (sorted)"),
    ("A/ip1\tsorted\tA/in1\t5\t5\tmissing.bed.gz\n", "missing.bed.gz: No such file or directory"),
])
def test_table_is_not_written_from_bad_rows(tmp_path, rows, reason):
    pk = peakfile(tmp_path / "p.bed.gz", 1)
    (tmp_path / "rows.tsv").write_text(rows.format(pk=pk))
    out = tmp_path / "t.tsv"
    proc = run_cli("table", "--rows", tmp_path / "rows.tsv", "--out", out)
    assert proc.returncode == 1 and proc.stderr.startswith("ERROR: ") and reason in proc.stderr
    assert not out.exists()


def test_mqc_table_holds_one_bam_type_and_labels(tmp_path):
    summary = tmp_path / "peak_summary.tsv"
    assert run_cli("table", "--rows", _rows(tmp_path), "--out", summary).returncode == 0
    out = tmp_path / "peak_summary_mqc.tsv"
    proc = run_cli("mqc", "--summary", summary, "--type", "sorted", "--out", out)
    assert proc.returncode == 0, proc.stderr
    header, columns, rows = read_table(out)
    assert header[0] == "# id: 'peak_summary'" and header[1] == "# section_name: 'Peak calling'"
    assert header[2].startswith("# description: '") and "(sorted)" in header[2] and header[3] == "# plot_type: 'table'"
    # the section says what a fragment is, and holds no quote that would end the description
    assert "the reads of a single-end sample and the read pairs of a paired-end sample" in header[2]
    assert header[2].count("'") == 2 and header[2].endswith("'") and "reads_" not in header[2]
    assert len(header) == 4
    assert columns == ["sample", "control", "fragments_ip", "fragments_control", "peaks", "status"]
    assert rows == [
        ["ID_A_ip1", "ID_A_in1", "1100", "80", "3", WITH_CONTROL],
        ["ID_A_ip2", "ID_B_in_2", "1090", "0", "2", EMPTY_CONTROL],
        ["ID_B_ip_3", "NA", "1070", "NA", "1", NO_CONTROL],
    ]


def test_mqc_label_is_the_label_of_the_other_tables():
    mp = pytest.importorskip("MONSDA.Params")
    for sample in ("ID/A/ip1", "ID/B/in.2", "x-y z/ä"):
        assert ps.label(sample) == mp.peak_label(sample)


@pytest.mark.parametrize("bamtype,reason", [("sorted_dedup", "no line of BAM type sorted_dedup"), ("so'rted", "--type")])
def test_mqc_table_needs_lines_of_the_type(tmp_path, bamtype, reason):
    summary = tmp_path / "peak_summary.tsv"
    assert run_cli("table", "--rows", _rows(tmp_path), "--out", summary).returncode == 0
    out = tmp_path / "peak_summary_mqc.tsv"
    proc = run_cli("mqc", "--summary", summary, "--type", bamtype, "--out", out)
    assert proc.returncode == 1 and reason in proc.stderr and not out.exists()


def test_mqc_table_needs_a_summary_table(tmp_path):
    other = tmp_path / "other.tsv"
    other.write_text("sample\tpeaks\nA\t1\n")
    proc = run_cli("mqc", "--summary", other, "--type", "sorted", "--out", tmp_path / "x.tsv")
    assert proc.returncode == 1 and "not a summary table of this script" in proc.stderr


# --------------------------------------------------------------------------- #
# the shell of the rule PeakSummary
# --------------------------------------------------------------------------- #

smk_utils = pytest.importorskip("snakemake.utils")

# a BAM of the fake samtools is a text file with one alignment per line, its second column is
# the flag. idxstats gives the alignments as samtools does, mapped and unmapped per chromosome
# and those without one in the last line; view -c -f INT -F INT counts the alignments whose
# flag has all bits of -f and none of -F
FAKE_SAMTOOLS = "#!" + sys.executable + r"""
import os, sys
args = sys.argv[1:]
with open(os.environ["FAKE_CALLS"], "a") as fh:
    fh.write("samtools " + " ".join(args) + "\n")
if args[:1] == ["idxstats"] and len(args) == 2:
    path, need, skip = args[1], None, None
elif args[:2] == ["view", "-c"] and len(args) == 7 and args[2] == "-f" and args[4] == "-F":
    path, need, skip = args[6], int(args[3]), int(args[5])
else:
    sys.exit(2)
if os.environ.get("FAKE_FAIL") == path:
    sys.stderr.write("samtools %s: failed to open %s\n" % (args[0], path))
    sys.exit(1)
flags = [int(line.split("\t")[1]) for line in open(path)]
if need is None:
    n = len(flags)
    print("chr1\t1000\t%d\t0\nchr2\t500\t0\t0\n*\t0\t0\t%d" % (n - n // 2, n // 2))
else:
    print(sum(1 for flag in flags if flag & need == need and not flag & skip))
"""

COMBO = "map/macs3"
TYPES = ["sorted", "sorted_unique"]
LOG = f"LOGS/{COMBO}/PEAKS/macs3/peaksummary.log"
OUT = f"PEAKS/{COMBO}/peak_summary.tsv"


def _shell(rule="PeakSummary", template="peaksummary.smk"):
    """The shell of a rule: the string literals that follow its 'shell:'."""
    text = (WORKFLOWS / template).read_text()
    lines = []
    for line in text.split(f"rule {rule}:")[1].split("shell:")[1].splitlines():
        if not line.strip().startswith('"'):
            break
        lines.append(line.strip())
    return ast.literal_eval("(" + " ".join(lines) + ")")


# flags of the alignments of a paired-end BAM that are no fragment for MACS (format BAMPE):
# second mate of a proper pair, first mate that is no proper pair, whose mate is unmapped,
# secondary, QC-failed, supplementary, unmapped
NO_FRAGMENT = (147, 65, 73, 355, 611, 2147, 77)


def _bam(tmp_path, sample, bamtype, reads):
    """reads: a number of single-end reads (flag 0), or (pairs, others) for a paired-end BAM:
    pairs proper pairs (first mate 99, second mate 147) and others alignments that are no
    fragment, taken in turn from NO_FRAGMENT."""
    path = tmp_path / f"PEAKS/{COMBO}/FILTERED/{sample}_mapped_{bamtype}.bam"
    path.parent.mkdir(parents=True, exist_ok=True)
    if isinstance(reads, tuple):
        pairs, others = reads
        flags = [99, 147] * pairs + [NO_FRAGMENT[i % len(NO_FRAGMENT)] for i in range(others)]
    else:
        flags = [0] * reads
    path.write_text("".join(f"read\t{flag}\n" for flag in flags))
    return str(path.relative_to(tmp_path))


def _run(tmp_path, ips, controls, reads, peaks, env=None, damaged=None, formats=None):
    """ips: samples; controls: control of each or '-'; reads: {(sample, type): n}, see _bam;
    peaks: {(sample, type): n}; damaged: (sample, type) of a peak file that cannot be read;
    formats: BAM or BAMPE of each sample and type in the order of the BAMs, all BAM if not given."""
    bindir = tmp_path / "bin"
    bindir.mkdir(exist_ok=True)
    (bindir / "samtools").write_text(FAKE_SAMTOOLS)
    (bindir / "samtools").chmod(0o755)
    (tmp_path / "TMP").mkdir(exist_ok=True)
    for path in (LOG, OUT):
        (tmp_path / path).parent.mkdir(parents=True, exist_ok=True)
    bams, pks = [], []
    for sample in ips:
        for t in TYPES:
            bams.append(_bam(tmp_path, sample, t, reads[(sample, t)]))
            pk = tmp_path / f"PEAKS/{COMBO}/{sample}_peak_{t}.bed.gz"
            peakfile(pk, peaks.get((sample, t), 0))
            if (sample, t) == damaged:
                pk.write_bytes(b"\x1f\x8bnot gzip")
            pks.append(str(pk.relative_to(tmp_path)))
    cbams = [_bam(tmp_path, c, t, reads[(c, t)]) for c in sorted(set(controls) - {"-"}) for t in TYPES]
    cmd = smk_utils.format(
        _shell(), input=SimpleNamespace(bams=" ".join(bams), peaks=" ".join(pks), controls=" ".join(cbams)),
        output=SimpleNamespace(tab=OUT), log=LOG, threads=1, wildcards=SimpleNamespace(combo=COMBO),
        params=SimpleNamespace(bins=str(ROOT / "scripts"), samples=" ".join(ips), controls=" ".join(controls),
                               types=" ".join(TYPES), bamdir=f"PEAKS/{COMBO}/FILTERED",
                               formats=" ".join(formats if formats is not None else ["BAM"] * len(bams))))
    calls = tmp_path / "calls.txt"
    runenv = dict(os.environ, FAKE_CALLS=str(calls), **(env or {}))
    runenv["PATH"] = str(bindir) + os.pathsep + os.path.dirname(sys.executable) + os.pathsep + runenv["PATH"]
    # Snakemake runs the shell of a rule in bash strict mode
    proc = subprocess.run(["bash", "-c", "set -euo pipefail; " + cmd], cwd=tmp_path, env=runenv,
                          capture_output=True, text=True, timeout=120)
    return proc, (calls.read_text().splitlines() if calls.exists() else [])


IPS = ["A/ip1", "A/ip2", "B/ip1"]
CONTROLS = ["A/in1", "B/in1", "-"]
# an IP that is called has 1000 reads and more, fewer would be a WARNING of their own
READS = {("A/ip1", "sorted"): 1007, ("A/ip1", "sorted_unique"): 1005, ("A/ip2", "sorted"): 1004,
         ("A/ip2", "sorted_unique"): 0,
         ("B/ip1", "sorted"): 1003, ("B/ip1", "sorted_unique"): 1003, ("A/in1", "sorted"): 6, ("A/in1", "sorted_unique"): 6,
         ("B/in1", "sorted"): 0, ("B/in1", "sorted_unique"): 0}
PEAKS = {("A/ip1", "sorted"): 3, ("A/ip1", "sorted_unique"): 2, ("A/ip2", "sorted"): 1, ("B/ip1", "sorted"): 1,
         ("B/ip1", "sorted_unique"): 1}


def test_rule_writes_the_table_of_all_samples_and_types(tmp_path):
    proc, calls = _run(tmp_path, IPS, CONTROLS, READS, PEAKS)
    log = (tmp_path / LOG).read_text()
    assert proc.returncode == 0, proc.stderr + log
    header, columns, rows = read_table(tmp_path / OUT)
    assert header == [] and columns == COLUMNS
    assert rows == [
        ["A/ip1", "sorted", "A/in1", "1007", "6", "3", WITH_CONTROL],
        ["A/ip1", "sorted_unique", "A/in1", "1005", "6", "2", WITH_CONTROL],
        ["A/ip2", "sorted", "B/in1", "1004", "0", "1", EMPTY_CONTROL],
        ["A/ip2", "sorted_unique", "B/in1", "0", "0", "0", EMPTY_IP],
        ["B/ip1", "sorted", "NA", "1003", "NA", "1", NO_CONTROL],
        ["B/ip1", "sorted_unique", "NA", "1003", "NA", "1", NO_CONTROL],
    ]
    # the reads of a call in the format BAM are taken from the index, the BAM of an IP and
    # that of its control
    assert all(x.startswith("samtools idxstats ") for x in calls) and len(calls) == 10
    assert sorted(x.name for x in (tmp_path / "TMP").iterdir()) == []


# A/ip1 and its control are paired-end (format BAMPE), B/ip1 is single-end (format BAM).
# (pairs, others): the BAM holds 2 * pairs + others alignments and pairs fragments
PE_IPS = ["A/ip1", "A/ip2", "B/ip1"]
PE_CONTROLS = ["A/in1", "A/in2", "B/in1"]
PE_FORMATS = ["BAMPE", "BAMPE", "BAMPE", "BAMPE", "BAM", "BAM"]
PE_READS = {("A/ip1", "sorted"): (1005, 3), ("A/ip1", "sorted_unique"): (1004, 0),
            ("A/ip2", "sorted"): (1003, 2), ("A/ip2", "sorted_unique"): (0, 1006),
            ("A/in1", "sorted"): (6, 7), ("A/in1", "sorted_unique"): (6, 0),
            ("A/in2", "sorted"): (0, 9), ("A/in2", "sorted_unique"): (2, 1),
            ("B/ip1", "sorted"): 1008, ("B/ip1", "sorted_unique"): 1007,
            ("B/in1", "sorted"): 9, ("B/in1", "sorted_unique"): 9}
PE_PEAKS = {("A/ip1", "sorted"): 3, ("A/ip1", "sorted_unique"): 2, ("A/ip2", "sorted"): 1, ("B/ip1", "sorted"): 1,
            ("B/ip1", "sorted_unique"): 1}


def test_rule_counts_the_fragments_of_a_paired_end_call(tmp_path):
    """Format BAMPE: the table holds what MACS prints as total fragments, the first mates of
    proper pairs, not the alignment records (twice as many and more). Format BAM: the reads."""
    proc, calls = _run(tmp_path, PE_IPS, PE_CONTROLS, PE_READS, PE_PEAKS, formats=PE_FORMATS)
    assert proc.returncode == 0, proc.stderr + (tmp_path / LOG).read_text()
    _, columns, rows = read_table(tmp_path / OUT)
    assert columns == COLUMNS
    assert rows == [
        ["A/ip1", "sorted", "A/in1", "1005", "6", "3", WITH_CONTROL],
        ["A/ip1", "sorted_unique", "A/in1", "1004", "6", "2", WITH_CONTROL],
        # 9 alignments of the control, none of them a fragment: FindPeaks leaves the control out
        ["A/ip2", "sorted", "A/in2", "1003", "0", "1", EMPTY_CONTROL],
        # 1006 alignments of the IP, none of them a fragment: FindPeaks does not call it
        ["A/ip2", "sorted_unique", "A/in2", "0", "2", "0", EMPTY_IP],
        ["B/ip1", "sorted", "B/in1", "1008", "9", "1", WITH_CONTROL],
        ["B/ip1", "sorted_unique", "B/in1", "1007", "9", "1", WITH_CONTROL],
    ]
    bamdir = f"PEAKS/{COMBO}/FILTERED"
    fragments = "samtools view -c -f 3 -F 2956 "
    assert calls == [
        f"{fragments}{bamdir}/A/in1_mapped_sorted.bam", f"{fragments}{bamdir}/A/ip1_mapped_sorted.bam",
        f"{fragments}{bamdir}/A/in1_mapped_sorted_unique.bam", f"{fragments}{bamdir}/A/ip1_mapped_sorted_unique.bam",
        f"{fragments}{bamdir}/A/in2_mapped_sorted.bam", f"{fragments}{bamdir}/A/ip2_mapped_sorted.bam",
        f"{fragments}{bamdir}/A/in2_mapped_sorted_unique.bam", f"{fragments}{bamdir}/A/ip2_mapped_sorted_unique.bam",
        f"samtools idxstats {bamdir}/B/in1_mapped_sorted.bam", f"samtools idxstats {bamdir}/B/ip1_mapped_sorted.bam",
        f"samtools idxstats {bamdir}/B/in1_mapped_sorted_unique.bam",
        f"samtools idxstats {bamdir}/B/ip1_mapped_sorted_unique.bam",
    ]
    assert proc.stderr.splitlines() == [
        "WARNING: PEAKS: A/ip2 (sorted) was called WITHOUT control, its control A/in2 has no fragments",
        "WARNING: PEAKS: A/ip2 (sorted_unique) was not called, it has no fragments",
        f"WARNING: PEAKS: 2 of 6 {COUNTED} {OUT}",
    ]


def test_rule_counts_the_alignments_of_a_paired_end_bam_that_is_read_as_bam(tmp_path):
    """The format of the call decides, not the BAM: a paired-end IP whose control is
    single-end is read as BAM by MACS (peak_bam_format), its alignments are counted."""
    proc, calls = _run(tmp_path, PE_IPS, PE_CONTROLS, PE_READS, PE_PEAKS, formats=["BAM"] * 6)
    assert proc.returncode == 0, proc.stderr
    rows = read_table(tmp_path / OUT)[2]
    assert [x[3:5] for x in rows[:4]] == [["2013", "19"], ["2008", "12"], ["2008", "9"], ["1006", "5"]]
    assert {x[-1] for x in rows} == {WITH_CONTROL}
    assert all(x.startswith("samtools idxstats ") for x in calls) and len(calls) == 12


def test_rule_fails_without_the_format_of_a_call(tmp_path):
    """No guess in the shell: a call without its format is an error, not a count of reads."""
    proc, _ = _run(tmp_path, PE_IPS, PE_CONTROLS, PE_READS, PE_PEAKS, formats=PE_FORMATS[:5])
    assert proc.returncode != 0 and not (tmp_path / OUT).exists()
    assert "formats[$k]" in proc.stderr or "unbound variable" in proc.stderr


@pytest.mark.parametrize("bam", ["A/ip1_mapped_sorted_unique.bam", "A/in1_mapped_sorted.bam"])
def test_rule_fails_if_the_fragments_cannot_be_counted(tmp_path, bam):
    proc, _ = _run(tmp_path, PE_IPS, PE_CONTROLS, PE_READS, PE_PEAKS, formats=PE_FORMATS,
                   env={"FAKE_FAIL": f"PEAKS/{COMBO}/FILTERED/{bam}"})
    assert proc.returncode != 0 and not (tmp_path / OUT).exists()
    assert "samtools view: failed to open" in (tmp_path / LOG).read_text()
    assert sorted(x.name for x in (tmp_path / "TMP").iterdir()) == []


def test_rule_puts_the_warnings_on_the_error_stream_and_in_the_log(tmp_path):
    proc, _ = _run(tmp_path, IPS, CONTROLS, READS, PEAKS)
    assert proc.returncode == 0, proc.stderr
    expected = [
        "WARNING: PEAKS: A/ip2 (sorted) was called WITHOUT control, its control B/in1 has no fragments",
        "WARNING: PEAKS: A/ip2 (sorted_unique) was not called, it has no fragments",
        f"WARNING: PEAKS: 2 of 6 {COUNTED} {OUT}",
    ]
    assert proc.stderr.splitlines() == expected
    assert (tmp_path / LOG).read_text().splitlines() == expected


def test_rule_is_silent_if_every_sample_was_called_as_planned(tmp_path):
    reads = dict(READS)
    reads[("B/in1", "sorted")] = reads[("B/in1", "sorted_unique")] = 2
    reads[("A/ip2", "sorted_unique")] = 1000
    proc, _ = _run(tmp_path, IPS, CONTROLS, reads, PEAKS)
    assert proc.returncode == 0 and proc.stderr == "" and (tmp_path / LOG).read_text() == ""
    assert {x[-1] for x in read_table(tmp_path / OUT)[2]} == {WITH_CONTROL, NO_CONTROL}


def test_rule_overwrites_the_table_of_an_earlier_run(tmp_path):
    (tmp_path / OUT).parent.mkdir(parents=True)
    (tmp_path / OUT).write_text("\t".join(COLUMNS) + "\nold/ip\tsorted\tNA\t1\tNA\t1\t" + NO_CONTROL + "\n")
    proc, _ = _run(tmp_path, IPS, CONTROLS, READS, PEAKS)
    assert proc.returncode == 0, proc.stderr
    assert "old/ip" not in (tmp_path / OUT).read_text()


@pytest.mark.parametrize("bam", ["A/ip1_mapped_sorted_unique.bam", "A/in1_mapped_sorted.bam"])
def test_rule_fails_if_the_reads_cannot_be_counted(tmp_path, bam):
    """A BAM samtools cannot read must not become a sample without reads."""
    proc, _ = _run(tmp_path, IPS, CONTROLS, READS, PEAKS, env={"FAKE_FAIL": f"PEAKS/{COMBO}/FILTERED/{bam}"})
    assert proc.returncode != 0
    assert not (tmp_path / OUT).exists()
    assert "failed to open" in (tmp_path / LOG).read_text()
    assert sorted(x.name for x in (tmp_path / "TMP").iterdir()) == []


def test_rule_fails_if_the_table_cannot_be_written(tmp_path):
    proc, _ = _run(tmp_path, IPS, CONTROLS, READS, PEAKS, damaged=("A/ip1", "sorted"))
    assert proc.returncode != 0 and not (tmp_path / OUT).exists()
    assert "ERROR: " in proc.stderr and "ERROR: " in (tmp_path / LOG).read_text()
    assert sorted(x.name for x in (tmp_path / "TMP").iterdir()) == []


# --------------------------------------------------------------------------- #
# the templates
# --------------------------------------------------------------------------- #

def _rule(text, name):
    rest = text.split(f"rule {name}:")[1]
    return re.split(r"\n\s*rule \w+:|\nlocalrules:|\n\s*#", rest, maxsplit=1)[0]


def test_summary_rule_is_always_part_of_a_peaks_run():
    text = (WORKFLOWS / "peaksummary.smk").read_text()
    # not below a condition like the ChIP QC: the rule is at the top level of the include
    assert "\nrule PeakSummary:" in text and "PEAKCHIPQC" not in text
    rule = _rule(text, "PeakSummary")
    assert 'output: tab = "PEAKS/{combo}/peak_summary.tsv"' in rule
    assert 'log:    "LOGS/{combo}/PEAKS/"+PEAKENV+"/peaksummary.log"' in rule
    assert 'conda:  "base.yaml"' in rule and 'container: "oras://jfallmann/monsda:base"' in rule
    # computed from the filtered BAMs and the peak files, FindPeaks keeps its outputs
    assert 'bams = expand("PEAKS/{combo}/FILTERED/{file}_mapped_{type}.bam", combo=combo, file=PEAKIPS, type=PEAKSUMMARYTYPES)' in rule
    assert 'peaks = expand("PEAKS/{combo}/{file}_peak_{type}.bed.gz", combo=combo, file=PEAKIPS, type=PEAKSUMMARYTYPES)' in rule
    assert "controls = " in rule and "PEAKSUMMARYCONTROLS" in rule
    assert "PEAKSUMMARYCONTROLS = peak_summary_controls(PEAKIPS, config, PEAKCONTROLPOOL)" in text
    # the format MACS reads a call in is the one FindPeaks gives it, asked from MONSDA.Params
    assert ("PEAKSUMMARYFORMATS = peak_summary_formats(PEAKIPS, PEAKSUMMARYTYPES, config, PEAKENV, PEAKCONTROLPOOL)"
            in text)
    assert "formats = ' '.join(PEAKSUMMARYFORMATS)," in rule
    assert ("PEAKSUMMARYTYPES = ['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup'] if rundedup "
            "else ['sorted', 'sorted_unique']") in text


def test_summary_rule_runs_where_snakemake_runs():
    """On a cluster the error stream of a job is a file of the scheduler. The rule runs in
    the process of Snakemake, so its warnings are in the output of the run. Reads come from
    the index, fragments from one pass of samtools over the BAM, the rest is one small script."""
    text = (WORKFLOWS / "peaksummary.smk").read_text()
    assert re.search(r"^localrules: PeakSummary$", text, flags=re.M)
    shell = _shell()
    assert "nreads() {{ samtools idxstats " in shell
    # the one other samtools call: what MACS counts as a fragment of a BAMPE file
    assert 'nfragments() {{ samtools view -c -f 3 -F 2956 "$1" 2>> {log}; }}; ' in shell
    assert shell.count("samtools ") == 2
    assert 'count=nreads; if [[ "${{formats[$k]}}" == BAMPE ]]; then count=nfragments; fi; ' in shell
    assert shell.rstrip().endswith("2>&1 | tee -a {log} >&2")


# macs2.smk is macs3.smk up to the name of the tool and MACS3_NUM_THREADS, compared as whole
# files in test_peaks_nf_parity.py (test_macs2_template_is_the_macs3_template)
@pytest.mark.parametrize("name", ["macs3.smk"])
def test_macs_templates_ask_for_the_summary(name):
    text = (WORKFLOWS / name).read_text()
    assert text.count('include: "peaksummary.smk"') == 1
    # the include reads PEAKIPS of peakconsensus.smk and PEAKFILTERDIR of peakfilter.smk
    assert (text.index('include: "peakfilter.smk"') < text.index('include: "peakconsensus.smk"')
            < text.index('include: "peaksummary.smk"'))
    assert "rule PeakSummary" not in text
    targets = re.split(r"^\s*rule themall:", text, flags=re.M)[1:]
    assert len(targets) == 4
    for target in targets:
        target = target.split("\ninclude:")[0]
        assert target.count('expand("PEAKS/{combo}/peak_summary.tsv", combo=combo),') == 1


@pytest.mark.parametrize("name", ["macs3.smk"])
def test_findpeaks_warning_goes_to_the_log_and_the_error_stream(name):
    text = (WORKFLOWS / name).read_text()
    rule = text.split("rule FindPeaks:")[1].split("\nrule ")[0]
    assert ('echo \\"WARNING: control {input.control} has no $what, calling {input.bam} WITHOUT control\\" '
            "| tee -a {log} >&2; control=\\\"\\\"; fi; ") in rule


def test_chipqc_shows_the_summary_in_multiqc():
    text = (WORKFLOWS / "peakqc.smk").read_text()
    tables = text.split("rule PeakQC_tables:")[1].split("PEAKQCFILES = (")[0]
    assert 'summary = "PEAKS/{combo}/peak_summary.tsv"' in tables.split("output:")[0]
    assert 'summary = "QC/PEAKS/{combo}/peak_summary_mqc.tsv"' in tables.split("output:")[1].split("log:")[0]
    assert ("python3 {params.bins}/Analysis/PeakSummary.py mqc --summary {input.summary} --type {params.qctype} "
            "--out {output.summary} 2>> {log}") in tables
    assert "qctype = PEAKQCTYPE" in tables
    files = text.split("PEAKQCFILES = (")[1].split("\n    )")[0]
    assert "table=['frip', 'peakcount', 'peak_summary']" in files
    multiqc = text.split("rule PeakQC_multiqc:")[1]
    assert "'frip_mqc.tsv', 'peakcount_mqc.tsv', 'peak_summary_mqc.tsv']" in multiqc.split("output:")[0]


def test_summary_script_is_shipped():
    assert SCRIPT.is_file() and os.access(SCRIPT, os.X_OK)


# --------------------------------------------------------------------------- #
# MONSDA.Params
# --------------------------------------------------------------------------- #

def test_peak_summary_controls():
    mp = pytest.importorskip("MONSDA.Params")
    config = {
        "SETTINGS": {
            "A": {"SAMPLES": ["ip1", "ip2", "in1"], "SEQUENCING": "single"},
            "B": {"SAMPLES": ["ip1", "in1"], "SEQUENCING": "single"},
        },
        "PEAKS": {
            "COMPARABLE": {"A/ip1": "A/in1", "B/ip1": "A/in1"},
            "A": {"macs3": {"OPTIONS": {}}}, "B": {"macs3": {"OPTIONS": {}}},
        },
    }
    pool = ["A/ip1", "A/ip2", "A/in1", "B/ip1", "B/in1"]
    ips = ["A/ip1", "A/ip2", "B/ip1"]
    assert mp.peak_summary_controls(ips, config, pool) == ["A/in1", "-", "A/in1"]
    # the control is looked for in the samples that are given
    assert mp.peak_summary_controls(["A/ip1", "A/ip2"], config, ["A/ip1", "A/ip2", "A/in1"]) == ["A/in1", "-"]


def test_peak_summary_formats():
    """One format per peak call, sample by sample and BAM type by BAM type: the answer of
    peak_bam_format, the function FindPeaks asks."""
    mp = pytest.importorskip("MONSDA.Params")
    config = {
        "SETTINGS": {
            "A": {"SAMPLES": ["ip1", "in1"], "SEQUENCING": "paired"},
            "B": {"SAMPLES": ["ip1", "ip2", "in1"], "SEQUENCING": "single"},
            "C": {"SAMPLES": ["ip1"], "SEQUENCING": "paired"},
        },
        "PEAKS": {
            "COMPARABLE": {"A/ip1": "A/in1", "B/ip1": "B/in1", "C/ip1": "B/in1"},
            "A": {"macs3": {"OPTIONS": {}}}, "B": {"macs3": {"OPTIONS": {}}}, "C": {"macs3": {"OPTIONS": {}}},
        },
    }
    pool = ["A/ip1", "A/in1", "B/ip1", "B/ip2", "B/in1", "C/ip1"]
    ips = ["A/ip1", "B/ip1", "B/ip2", "C/ip1"]
    types = ["sorted", "sorted_unique"]
    formats = mp.peak_summary_formats(ips, types, config, "macs3", pool)
    # paired-end with a paired-end control, single-end, single-end without control, and a
    # paired-end IP with a single-end control, which MACS reads as BAM
    assert formats == ["BAMPE", "BAMPE", "BAM", "BAM", "BAM", "BAM", "BAM", "BAM"]
    assert formats == [mp.peak_bam_format(x, t, config, "macs3", pool) for x in ips for t in types]


# --------------------------------------------------------------------------- #
# MONSDA.RunMONSDA: the warnings of a PEAKS run that MONSDA started itself
# --------------------------------------------------------------------------- #

def _peaks_job(tmp_path, engine, combo, tool="macs3"):
    """What make_post (Snakemake) or nf_make_post (Nextflow) returns for a PEAKS run, with
    the two generated files RunMONSDA reads the directory of the run from."""
    import json

    conf = tmp_path / "sub.json"
    conf.write_text(json.dumps({"PEAKSENV": tool, "PEAKSBIN": tool}))
    if engine == "nextflow":
        return (str(tmp_path / "sub.nf"), str(conf), ["--FINDPEAKS x"], {"COMBO": "bwa", "SCOMBO": combo})
    smk = tmp_path / "sub.smk"
    smk.write_text(f"combo = ''\nif True:\n    pass\n\ncombo = '{combo}'\n\nscombo = 'bwa'\n")
    return (str(smk), str(conf))


@pytest.mark.parametrize("engine", ["snakemake", "nextflow"])
def test_monsda_logs_every_call_without_its_control_as_a_warning_of_its_own(tmp_path, monkeypatch, caplog, engine):
    """MONSDA logs the output of a sub-workflow as one INFO record when it has ended, the
    lines of the rule are a few among thousands there. After a PEAKS run of a MACS tool it
    reads the table of that run (the same file for both engines) and logs every such peak
    call as a record at WARNING level, and all of them once more when MONSDA ends."""
    mr = pytest.importorskip("MONSDA.RunMONSDA")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(mr, "_PEAK_WARNINGS", [])
    table = Path("PEAKS/bwa/macs3-setA/peak_summary.tsv")
    table.parent.mkdir(parents=True)
    proc = run_cli("table", "--rows", _rows(tmp_path, few=True), "--out", table)
    assert proc.returncode == 0, proc.stderr
    # the lines of the rule, the level is the one of the record: a call without its control,
    # one that was not made, three on a few hundred fragments, and the line that counts them
    expected = [x.removeprefix("WARNING: ") for x in proc.stdout.splitlines()]
    assert len(expected) == 6 and len([x for x in expected if "fragments only, fewer than 1000" in x]) == 3

    def warnings():
        return [r.getMessage() for r in caplog.records if r.levelname == "WARNING"]

    with caplog.at_level("WARNING"):
        mr._report_peak_calls(_peaks_job(tmp_path, engine, "bwa/macs3-setA"), "MONSDA.run: ")
        assert warnings() == ["MONSDA.run: " + x for x in expected]
        # another peak caller writes no such table, a run that wrote none says nothing
        mr._report_peak_calls(_peaks_job(tmp_path, engine, "bwa/macs3-setA", tool="scyphy"), "MONSDA.run: ")
        mr._report_peak_calls(_peaks_job(tmp_path, engine, "bwa/macs3-setB"), "MONSDA.run: ")
        assert len(warnings()) == 6
        caplog.clear()
        mr._peak_warning_block("MONSDA.main: ")
        block = warnings()
    assert len(block) == 7 and "without their control, on few fragments or not at all" in block[0]
    assert block[1:] == ["MONSDA.main: " + x for x in expected]


def test_monsda_reads_the_limit_of_a_few_fragments_from_the_status(tmp_path):
    """The limit is set in PeakSummary.py only: MONSDA names the number the status of a
    table holds, here a table that was written with a limit of 50."""
    mr = pytest.importorskip("MONSDA.RunMONSDA")
    few = "the IP has fewer than 50 fragments"
    table = tmp_path / "peak_summary.tsv"
    table.write_text("".join("\t".join(x) + "\n" for x in [
        COLUMNS,
        ["A/ip1", "sorted", "A/in1", "40", "80", "3", f"WARNING: called with control: {few}"],
        ["A/ip2", "sorted", "B/in1", "49", "0", "2", f"{EMPTY_CONTROL} and {few}"],
        ["B/ip1", "sorted", "NA", "7", "NA", "1", f"WARNING: {NO_CONTROL} and {few}"],
        ["B/ip2", "sorted", "NA", "50", "NA", "1", NO_CONTROL],
    ]))
    assert mr._peak_call_warnings(str(table)) == [
        "PEAKS: A/ip1 (sorted) was called on 40 fragments only, fewer than 50",
        "PEAKS: A/ip2 (sorted) was called WITHOUT control, its control B/in1 has no fragments "
        "and it was called on 49 fragments only, fewer than 50",
        "PEAKS: B/ip1 (sorted) was called on 7 fragments only, fewer than 50",
        f"PEAKS: 3 of 4 {COUNTED} {table}",
    ]


def test_monsda_says_nothing_about_a_run_that_was_called_as_planned(tmp_path, monkeypatch, caplog):
    mr = pytest.importorskip("MONSDA.RunMONSDA")
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(mr, "_PEAK_WARNINGS", [])
    pk = peakfile(tmp_path / "p.bed.gz", 2)
    (tmp_path / "rows.tsv").write_text(f"A/ip1\tsorted\tA/in1\t1000\t5\t{pk}\nA/ip2\tsorted\t-\t1000\t-\t{pk}\n")
    table = Path("PEAKS/macs2/peak_summary.tsv")
    table.parent.mkdir(parents=True)
    assert run_cli("table", "--rows", tmp_path / "rows.tsv", "--out", table).returncode == 0
    assert mr._peak_call_warnings(str(table)) == []
    # no table, or a file that is none: not known, which is not "no warning"
    table.write_text("sample\tstatus\nA/ip1\tWARNING: x\n")
    assert mr._peak_call_warnings(str(table)) is None
    assert mr._peak_call_warnings("PEAKS/nosuch/peak_summary.tsv") is None
    with caplog.at_level("WARNING"):
        mr._report_peak_calls(_peaks_job(tmp_path, "snakemake", "macs2", tool="macs2"), "x: ")
        mr._peak_warning_block("x: ")
    assert not [r for r in caplog.records if r.levelname == "WARNING"]


@pytest.mark.parametrize("engine", ["snakemake", "nextflow"])
def test_monsda_reads_the_summary_after_each_peaks_run_of_both_engines(tmp_path, monkeypatch, engine):
    """A run of MAPPING and PEAKS with a job runner that only records: the table is read
    once, for the PEAKS sub-workflow, right after its job has ended, and for no other step.
    With --save no job runs and nothing is read."""
    import json

    mr = pytest.importorskip("MONSDA.RunMONSDA")
    import test_peaks_pairing as pairing

    assert tuple(mr.PEAK_SUMMARY_COLUMNS) == ps.COLUMNS
    cfg = pairing._skip_cfg(tmp_path, monkeypatch, {"ip1": "in1"}, drop=None)
    (tmp_path / "config.json").write_text(json.dumps(cfg))
    events = []
    monkeypatch.setattr(mr, "runjob", lambda job: events.append(("job", str(job))) or 0)
    monkeypatch.setattr(mr, "_report_peak_calls", lambda made, logid: events.append(("table", made)))
    run = mr.run_snakemake if engine == "snakemake" else mr.run_nextflow
    run(str(tmp_path / "config.json"), ".", True, 2, None, "INFO", optionalargs=[])
    assert [x[0] for x in events].count("table") == 1 and events[-1][0] == "table"
    made, (kind, job) = events[-1][1], events[-2]
    assert kind == "job" and str(made[0]) in job and "_PEAKS_macs3_" in os.path.basename(made[0])
    assert len([x for x in events if x[0] == "job"]) > 1
    events.clear()
    run(str(tmp_path / "config.json"), ".", True, 2, None, "INFO", save=True, optionalargs=[])
    assert events == []


@pytest.mark.parametrize("end", [None, RuntimeError("stop"), SystemExit(1)], ids=["ends", "raises", "exits"])
def test_monsda_repeats_the_peak_warnings_when_it_ends(tmp_path, monkeypatch, end):
    """main() prints the block of the peak warnings after the run of the engine: when the run
    ended, when it raised, and when a failed job ended MONSDA (runjob calls sys.exit)."""
    import json

    import MONSDA
    mr = pytest.importorskip("MONSDA.RunMONSDA")
    import test_peaks_pairing as pairing

    cfg = pairing._skip_cfg(tmp_path, monkeypatch, {"ip1": "in1"}, drop=None)
    cfg["VERSION"] = MONSDA.__version__
    (tmp_path / "config.json").write_text(json.dumps(cfg))
    # a run stops at startup for a REFERENCE or ANNOTATION file that does not exist
    for settings in cfg["SETTINGS"].values():
        named = [settings.get("REFERENCE")] + list((settings.get("ANNOTATION") or {}).values())
        for name in filter(None, named):
            (tmp_path / name).parent.mkdir(parents=True, exist_ok=True)
            (tmp_path / name).touch()
    events = []

    def run(*args, **kwargs):
        events.append("run")
        if end is not None:
            raise end

    monkeypatch.setattr(mr, "run_snakemake", run)
    monkeypatch.setattr(mr, "_peak_warning_block", lambda logid: events.append("block"))
    # main() starts 'snakemake -v' for a debug line, sets this variable and the log level
    monkeypatch.setattr(mr.mw, "sm_check_version", lambda version: True)
    monkeypatch.setenv("MONSDA_SHELL_EXECUTABLE", "/bin/bash")
    monkeypatch.setattr(sys, "argv", ["monsda", "-c", "config.json", "-d", ".", "-j", "2"])
    level = mr.log.level
    try:
        if isinstance(end, SystemExit):
            with pytest.raises(SystemExit):
                mr.main()
        else:
            mr.main()
    finally:
        mr.log.setLevel(level)
    assert events == ["run", "block"]
