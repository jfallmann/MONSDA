"""PeakConsensus.py: merging of per-sample peaks into a consensus set and its four output files.

The last tests run the shell of the rule PeakConsensus of ``workflows/peakconsensus.smk``,
formatted with the formatter of Snakemake, with the script itself.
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
SCRIPT = ROOT / "scripts/Analysis/PeakConsensus.py"


@pytest.fixture(scope="module")
def pc():
    spec = importlib.util.spec_from_file_location("PeakConsensus", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


NARROW = "{c}\t{s}\t{e}\tpeak_{n}\t250\t.\t8.1\t30.2\t27.5\t42\n"
BROAD = "{c}\t{s}\t{e}\tpeak_{n}\t250\t.\t8.1\t30.2\t27.5\n"


def write_peaks(path, intervals, template=NARROW):
    with gzip.open(path, "wt") as fh:
        for n, (c, s, e) in enumerate(intervals, 1):
            fh.write(template.format(c=c, s=s, e=e, n=n))
    return str(path)


def run_cli(prefix, peaks, samples, groups, minreps=2):
    return subprocess.run(
        [sys.executable, str(SCRIPT), "--peaks", ",".join(peaks), "--samples", ",".join(samples),
         "--groups", ",".join(groups), "--minreps", str(minreps), "--prefix", str(prefix)],
        capture_output=True, text=True, timeout=60)


def gz_lines(path):
    with gzip.open(path, "rt") as fh:
        return fh.read().splitlines()


def test_overlapping_and_bookended_peaks_merge(pc):
    peaks = {"a": [("chr1", 100, 200)], "b": [("chr1", 150, 300)], "c": [("chr1", 300, 400)]}
    res = pc.build_consensus(peaks, {"a": "g", "b": "g", "c": "g"}, minreps=2)
    assert [(p.chrom, p.start, p.end) for p in res] == [("chr1", 100, 400)]
    assert res[0].samples == frozenset("abc")


def test_separated_peaks_do_not_merge(pc):
    peaks = {"a": [("chr1", 100, 200), ("chr2", 150, 300)], "b": [("chr1", 201, 300), ("chr2", 100, 160)]}
    res = pc.build_consensus(peaks, {"a": "g1", "b": "g2"}, minreps=2)
    assert [(p.chrom, p.start, p.end) for p in res] == [
        ("chr1", 100, 200), ("chr1", 201, 300), ("chr2", 100, 300)]


def test_minreps_counts_within_one_group(pc):
    # a and c overlap but sit in different groups of two: no group reaches 2
    peaks = {"a": [("chr1", 0, 10)], "b": [], "c": [("chr1", 5, 15)], "d": []}
    assert pc.build_consensus(peaks, {"a": "g1", "b": "g1", "c": "g2", "d": "g2"}, minreps=2) == []


def test_single_replicate_groups_keep_their_peaks(pc):
    peaks = {"a": [("chr1", 0, 10)], "b": [("chr2", 5, 15)]}
    assert len(pc.build_consensus(peaks, {"a": "g1", "b": "g2"}, minreps=2)) == 2


def test_unsupported_peak_is_dropped(pc):
    peaks = {"a": [("chr1", 0, 10)], "b": [], "c": []}
    assert pc.build_consensus(peaks, {"a": "g", "b": "g", "c": "g"}, minreps=2) == []


def test_threshold_is_minreps_capped_by_group_size(pc):
    # g1 has two samples, minreps 3 is capped to 2; a peak of one sample of g1 stays out
    peaks = {"a": [("chr1", 0, 10), ("chr1", 50, 60)], "b": [("chr1", 5, 15)], "c": [("chr1", 100, 110)]}
    res = pc.build_consensus(peaks, {"a": "g1", "b": "g1", "c": "g2"}, minreps=3)
    assert [(p.start, p.end, p.samples) for p in res] == [
        (0, 15, frozenset("ab")), (100, 110, frozenset("c"))]


def test_two_peaks_of_one_sample_count_once(pc):
    peaks = {"a": [("chr1", 0, 10), ("chr1", 5, 20)], "b": []}
    assert pc.build_consensus(peaks, {"a": "g", "b": "g"}, minreps=2) == []


def test_samples_without_group_form_one_group(pc):
    # neither sample is in the group lookup: together they are one group of two
    peaks = {"a": [("chr1", 0, 10), ("chr1", 100, 110)], "b": [("chr1", 5, 15)]}
    res = pc.build_consensus(peaks, {}, minreps=2)
    assert [(p.start, p.end) for p in res] == [(0, 15)]


def test_ids_follow_chromosome_and_start_order(pc):
    peaks = {"a": [("chr2", 5, 9), ("chr1", 500, 600), ("chr1", 10, 20), ("chr10", 1, 2)]}
    res = pc.build_consensus(peaks, {"a": "g"}, minreps=2)
    assert [(p.peak_id, p.chrom, p.start) for p in res] == [
        ("consensus_000001", "chr1", 10), ("consensus_000002", "chr1", 500),
        ("consensus_000003", "chr10", 1), ("consensus_000004", "chr2", 5)]


def test_invalid_arguments_are_rejected(pc):
    with pytest.raises(ValueError):
        pc.build_consensus({"a": [("chr1", 0, 10)]}, {"a": "g"}, minreps=0)
    with pytest.raises(ValueError):
        pc.build_consensus({"a": [("chr1", 10, 10)]}, {"a": "g"}, minreps=2)


def test_empty_inputs_write_valid_empty_files(tmp_path):
    zero = tmp_path / "zero.bed.gz"
    zero.write_bytes(b"")
    empty = write_peaks(tmp_path / "empty.bed.gz", [])
    prefix = tmp_path / "out" / "consensus"
    res = run_cli(prefix, [str(zero), empty], ["a", "b"], ["g", "g"])
    assert res.returncode == 0, res.stderr
    assert gz_lines(f"{prefix}.bed.gz") == []
    assert gz_lines(f"{prefix}.gtf.gz") == []
    assert Path(f"{prefix}.saf").read_text() == "GeneID\tChr\tStart\tEnd\tStrand\n"
    assert gz_lines(f"{prefix}.boolean.tsv.gz") == ["peak_id\ta\tb"]


def test_reads_narrow_and_broad_files(pc, tmp_path):
    intervals = [("chr1", 100, 200), ("chr2", 5, 50)]
    narrow = write_peaks(tmp_path / "narrow.bed.gz", intervals, NARROW)
    broad = write_peaks(tmp_path / "broad.bed.gz", intervals, BROAD)
    assert pc.read_peaks(narrow) == pc.read_peaks(broad) == intervals
    res = run_cli(tmp_path / "mixed", [narrow, broad], ["n", "b"], ["g", "g"])
    assert res.returncode == 0, res.stderr
    assert [line.split("\t")[:3] for line in gz_lines(tmp_path / "mixed.bed.gz")] == [
        ["chr1", "100", "200"], ["chr2", "5", "50"]]


def test_reads_plain_text_and_skips_track_lines(pc, tmp_path):
    plain = tmp_path / "plain.bed"
    plain.write_text("track name=x\n# comment\n\nchr1\t1\t9\tp\n")
    assert pc.read_peaks(str(plain)) == [("chr1", 1, 9)]


def test_saf_is_one_based(tmp_path):
    a = write_peaks(tmp_path / "a.bed.gz", [("chr1", 100, 200)])
    res = run_cli(tmp_path / "out", [a], ["a"], ["g"])
    assert res.returncode == 0, res.stderr
    assert (tmp_path / "out.saf").read_text().splitlines() == [
        "GeneID\tChr\tStart\tEnd\tStrand", "consensus_000001\tchr1\t101\t200\t+"]


def test_output_files(tmp_path):
    a = write_peaks(tmp_path / "a.bed.gz", [("chr1", 100, 200), ("chr2", 0, 30)])
    b = write_peaks(tmp_path / "b.bed.gz", [("chr1", 150, 300)], BROAD)
    c = write_peaks(tmp_path / "c.bed.gz", [("chr2", 10, 40), ("chr3", 7, 8)])
    prefix = tmp_path / "consensus_sorted"
    res = run_cli(prefix, [a, b, c], ["A_x", "B_x", "C_y"], ["g1", "g1", "g2"])
    assert res.returncode == 0, res.stderr
    # chr2 0-40 is supported by one sample of g1 (size 2) but by the only sample of g2
    assert gz_lines(f"{prefix}.bed.gz") == [
        "chr1\t100\t300\tconsensus_000001\t2\t.",
        "chr2\t0\t40\tconsensus_000002\t2\t.",
        "chr3\t7\t8\tconsensus_000003\t1\t."]
    assert gz_lines(f"{prefix}.boolean.tsv.gz") == [
        "peak_id\tA_x\tB_x\tC_y",
        "consensus_000001\t1\t1\t0",
        "consensus_000002\t1\t0\t1",
        "consensus_000003\t0\t0\t1"]
    gtf = [line.split("\t") for line in gz_lines(f"{prefix}.gtf.gz")]
    assert [(f[0], f[2], f[3], f[4], f[6]) for f in gtf] == [
        ("chr1", "gene", "101", "300", "."), ("chr1", "exon", "101", "300", "."),
        ("chr2", "gene", "1", "40", "."), ("chr2", "exon", "1", "40", "."),
        ("chr3", "gene", "8", "8", "."), ("chr3", "exon", "8", "8", ".")]
    assert all(len(f) == 9 for f in gtf)
    assert gtf[0][8] == 'gene_id "consensus_000001"; gene_name "consensus_000001";'
    assert gtf[5][8] == 'gene_id "consensus_000003"; gene_name "consensus_000003";'


def test_cli_rejects_inconsistent_arguments(tmp_path):
    a = write_peaks(tmp_path / "a.bed.gz", [("chr1", 100, 200)])
    for peaks, samples, groups in (
            ([a, a], ["a"], ["g", "g"]),
            ([a], ["a"], ["g", "g"]),
            ([a, a], ["a", "a"], ["g", "g"]),
            ([a, a], ["a", "b"], [""])):
        res = run_cli(tmp_path / "bad", peaks, samples, groups)
        assert res.returncode != 0
        assert "ERROR" in res.stderr
    assert not list(tmp_path.glob("bad*"))


def test_cli_empty_group_labels_form_one_group(tmp_path):
    a = write_peaks(tmp_path / "a.bed.gz", [("chr1", 0, 10), ("chr1", 100, 110)])
    b = write_peaks(tmp_path / "b.bed.gz", [("chr1", 5, 15)])
    # one sample, no group: a group of one keeps its peaks
    res = run_cli(tmp_path / "one", [a], ["a"], [""])
    assert res.returncode == 0, res.stderr
    assert len(gz_lines(tmp_path / "one.bed.gz")) == 2
    # two samples, no group: one group of two, only the shared interval stays
    res = run_cli(tmp_path / "two", [a, b], ["a", "b"], ["", ""])
    assert res.returncode == 0, res.stderr
    assert gz_lines(tmp_path / "two.bed.gz") == ["chr1\t0\t15\tconsensus_000001\t2\t."]


def test_gzip_output_is_reproducible(tmp_path):
    a = write_peaks(tmp_path / "a.bed.gz", [("chr1", 0, 10)])
    for prefix in ("r1", "r2"):
        assert run_cli(tmp_path / prefix, [a], ["a"], ["g"]).returncode == 0
    for suffix in ("bed.gz", "gtf.gz", "boolean.tsv.gz"):
        assert (tmp_path / f"r1.{suffix}").read_bytes() == (tmp_path / f"r2.{suffix}").read_bytes()


def test_cli_reports_malformed_line_and_missing_file(tmp_path):
    bad = tmp_path / "bad.bed.gz"
    with gzip.open(bad, "wt") as fh:
        fh.write("chr1\t10\t20\nchr1\tx\t30\n")
    res = run_cli(tmp_path / "o1", [str(bad)], ["a"], ["g"])
    assert res.returncode != 0 and "bad.bed.gz:2" in res.stderr
    res = run_cli(tmp_path / "o2", [str(tmp_path / "missing.bed.gz")], ["a"], ["g"])
    assert res.returncode != 0 and "ERROR" in res.stderr


def test_peak_inside_a_longer_peak_does_not_shorten_it(pc):
    # b ends before a does: the end of the merged interval stays 100, so c still overlaps
    peaks = {"a": [("chr1", 0, 100)], "b": [("chr1", 10, 20)], "c": [("chr1", 50, 60)]}
    res = pc.build_consensus(peaks, {"a": "g", "b": "g", "c": "g"}, minreps=2)
    assert [(p.chrom, p.start, p.end, p.samples) for p in res] == [("chr1", 0, 100, frozenset("abc"))]


def test_group_none_is_no_group(pc):
    # a lookup that returns None for a sample without group: one group with the missing ones
    peaks = {"a": [("chr1", 0, 10)], "b": [("chr1", 100, 110)], "c": [("chr1", 5, 15)]}
    assert pc.build_consensus(peaks, {"a": None}, minreps=2) == pc.build_consensus(peaks, {}, minreps=2)
    res = pc.build_consensus(peaks, {"a": None, "b": "", "c": None}, minreps=2)
    assert [(p.start, p.end) for p in res] == [(0, 15)]


def _unreadable(tmp_path):
    """Files that cannot be read, name -> path."""
    good = Path(write_peaks(tmp_path / "good.bed.gz", [("chr1", 100 * n, 100 * n + 50) for n in range(200)]))
    data = good.read_bytes()
    files = {
        # deflate stream damaged: zlib.error
        "garbage.bed.gz": b"\x1f\x8b\x08\x00garbagegarbagegarbage",
        "flipped.bed.gz": data[:12] + bytes(b ^ 0xFF for b in data[12:22]) + data[22:],
        # EOFError
        "truncated.bed.gz": data[:20],
        # CRC of the trailer wrong: gzip.BadGzipFile
        "crc.bed.gz": data[:-8] + bytes(b ^ 0xFF for b in data[-8:-4]) + data[-4:],
        # latin-1 byte in the name column: UnicodeDecodeError
        "latin1.bed": "chr1\t10\t20\tpeak_\u00e4\n".encode("latin-1"),
    }
    for name, content in files.items():
        (tmp_path / name).write_bytes(content)
    (tmp_path / "directory.bed").mkdir()
    return [str(good)] + [str(tmp_path / name) for name in list(files) + ["directory.bed", "missing.bed.gz"]]


def test_cli_names_the_file_that_cannot_be_read(tmp_path):
    good, *broken = _unreadable(tmp_path)
    assert len(broken) == 7
    for path in broken:
        # the broken file is one of several, the message has to say which
        res = run_cli(tmp_path / "out", [good, path, good], ["a", "b", "c"], ["g", "g", "g"])
        assert res.returncode == 1, (path, res.stderr)
        assert "Traceback" not in res.stderr, res.stderr
        lines = res.stderr.splitlines()
        assert len(lines) == 1 and lines[0].startswith(f"ERROR: {path}: "), (path, res.stderr)
        # the reason, not only the name
        assert len(lines[0]) > len(f"ERROR: {path}: ") + 5, lines[0]
        assert lines[0].count(path) == 1, lines[0]
        assert not list(tmp_path.glob("out*"))


@pytest.mark.parametrize("gzipped", [True, False])
def test_reads_a_pipe(tmp_path, gzipped):
    """A pipe cannot be opened a second time after the test for the gzip format."""
    text = "".join(NARROW.format(c="chr1", s=100 * n, e=100 * n + 50, n=n) for n in range(3))
    data = gzip.compress(text.encode()) if gzipped else text.encode()
    res = subprocess.run(
        [sys.executable, str(SCRIPT), "--peaks", "/dev/stdin", "--samples", "a", "--groups", "g",
         "--prefix", str(tmp_path / "piped")],
        input=data, capture_output=True, timeout=60)
    assert res.returncode == 0, res.stderr
    assert b"3 peaks read, 3 consensus peaks" in res.stderr
    assert [line.split("\t")[:3] for line in gz_lines(tmp_path / "piped.bed.gz")] == [
        ["chr1", "0", "50"], ["chr1", "100", "150"], ["chr1", "200", "250"]]


MALFORMED = [
    ("\ufeffchr1\t100\t200", "byte order mark"),
    ("\t100\t200", "empty chromosome"),
    (" chr1\t100\t200", "blank before the chromosome"),
    ("chr1 \t100\t200", "blank after the chromosome"),
    ("chr 1\t100\t200", "blank in the chromosome"),
    ("chr1\t1_000\t2_000", "python number syntax"),
    ("chr1\t 100\t200", "blank before the start"),
    ("chr1\t100\t200 ", "blank after the end"),
    ("chr1\t+100\t200", "sign"),
    ("chr1\t-5\t200", "negative start"),
    ("chr1\t100.0\t200", "float"),
    ("chr1\t1e2\t200", "exponent"),
    ("chr1\t\u0661\u0660\u0660\t200", "digits that are not ASCII"),
    ("chr1\t100", "two columns"),
    ("chr1 100 200", "blanks instead of tabs"),
    ("chr1\t200\t200", "empty interval"),
    ("chr1\t200\t100", "end before start"),
]


# read_peaks unpacks the file before it looks at a line: every line in a plain file, one of
# them in a gzipped file as well
@pytest.mark.parametrize(
    "line,what,gzipped", [x + (False,) for x in MALFORMED] + [("chr1\t200\t100", "end before start", True)])
def test_cli_rejects_malformed_lines(tmp_path, line, what, gzipped):
    bad = tmp_path / ("bad.bed.gz" if gzipped else "bad.bed")
    content = ("chr1\t10\t20\n# comment\n" + line + "\n").encode("utf-8")
    bad.write_bytes(gzip.compress(content) if gzipped else content)
    res = run_cli(tmp_path / "out", [str(bad)], ["a"], ["g"])
    assert res.returncode == 1, (what, res.stderr)
    lines = res.stderr.splitlines()
    # file and line; a BOM at the start of the file is on line 1 there, tested below
    assert len(lines) == 1 and lines[0].startswith(f"ERROR: {bad}:3: "), (what, res.stderr)
    assert not list(tmp_path.glob("out*")), what


def test_cli_rejects_a_byte_order_mark_at_the_start_of_the_file(tmp_path):
    bad = tmp_path / "bom.bed"
    bad.write_bytes(b"\xef\xbb\xbfchr1\t100\t200\n")
    res = run_cli(tmp_path / "out", [str(bad)], ["a"], ["g"])
    assert res.returncode == 1 and res.stderr.startswith(f"ERROR: {bad}:1: "), res.stderr
    assert not list(tmp_path.glob("out*"))


def test_valid_lines_are_still_read(pc, tmp_path):
    plain = tmp_path / "ok.bed"
    plain.write_bytes(b"chr1\t0\t1\r\nNC_000913.3\t007\t9\tname with blank\nchr|x:y-z\t5\t6\n")
    assert pc.read_peaks(str(plain)) == [("chr1", 0, 1), ("NC_000913.3", 7, 9), ("chr|x:y-z", 5, 6)]


@pytest.mark.parametrize("label", ["c\td", "c\nd", "c\rd"])
def test_cli_rejects_labels_that_break_the_table(tmp_path, label):
    a = write_peaks(tmp_path / "a.bed.gz", [("chr1", 100, 200)])
    res = run_cli(tmp_path / "out", [a, a], [label, "e"], ["g", "g"])
    assert res.returncode == 1 and res.stderr.startswith("ERROR: "), res.stderr
    assert "Traceback" not in res.stderr
    assert not list(tmp_path.glob("out*"))


@pytest.mark.parametrize("label", [" ", " c", "c ", "peak_id"])
def test_cli_rejects_labels_that_are_no_column_name(tmp_path, label):
    """A blank label or one around blanks, and the name of the first column, make the header
    of the boolean table ambiguous. Same check as PeakQCSummary.py makes for its tables."""
    a = write_peaks(tmp_path / "a.bed.gz", [("chr1", 100, 200)])
    res = subprocess.run(
        [sys.executable, str(SCRIPT), f"--peaks={a},{a}", f"--samples={label},e", "--groups=g,g",
         "--prefix", str(tmp_path / "out")], capture_output=True, text=True, timeout=60)
    assert res.returncode == 1 and res.stderr.startswith("ERROR: "), res.stderr
    assert "Traceback" not in res.stderr
    assert not list(tmp_path.glob("out*"))


def test_saf_is_utf8_in_any_locale(tmp_path):
    """The SAF is written like the gzipped files, not in the encoding of the locale."""
    a = tmp_path / "a.bed"
    a.write_text("chr\u00e4\t100\t200\n", encoding="utf-8")
    # the C locale without the UTF-8 mode of Python: text files are ASCII by default
    env = dict(os.environ, LC_ALL="C", LANG="C", PYTHONUTF8="0", PYTHONCOERCECLOCALE="0")
    env.pop("PYTHONIOENCODING", None)
    res = subprocess.run(
        [sys.executable, str(SCRIPT), f"--peaks={a}", "--samples=a", "--groups=g", "--prefix", str(tmp_path / "out")],
        capture_output=True, timeout=60, env=env)
    assert res.returncode == 0, res.stderr
    name = "chr\u00e4".encode("utf-8")
    assert name in (tmp_path / "out.saf").read_bytes()
    assert name in gzip.decompress((tmp_path / "out.bed.gz").read_bytes())


# --------------------------------------------------------------------------- #
# The rule PeakConsensus of workflows/peakconsensus.smk
# --------------------------------------------------------------------------- #

RULE_PREFIX = "PEAKS/map/macs3/CONSENSUS/consensus_sorted"
RULE_LOG = "LOGS/map/macs3/PEAKS/macs3/peakconsensus_sorted.log"


def _rule_shell():
    text = (ROOT / "workflows" / "peakconsensus.smk").read_text()
    rule = re.split(r"\n(?=\S)", text.split("rule PeakConsensus:")[1], maxsplit=1)[0]
    return ast.literal_eval("(" + rule.split("shell:")[1] + ")")


def _run_rule(tmp_path, intervals, groups, minreps=2):
    """Run the shell of the rule in tmp_path for {sample key: intervals or None for a missing file}."""
    smk_utils = pytest.importorskip("snakemake.utils")
    files = []
    for sample, peaks in intervals.items():
        path = tmp_path / f"PEAKS/map/macs3/{sample}_peak_sorted.bed.gz"
        path.parent.mkdir(parents=True, exist_ok=True)
        if peaks is not None:
            write_peaks(path, peaks)
        files.append(str(path.relative_to(tmp_path)))
    (tmp_path / RULE_LOG).parent.mkdir(parents=True, exist_ok=True)
    cmd = smk_utils.format(
        _rule_shell(),
        params=SimpleNamespace(
            bins=str(ROOT / "scripts"), peaks=",".join(files),
            samples=",".join(x.replace("/", "_") for x in intervals), groups=",".join(groups),
            minreps=minreps, prefix=RULE_PREFIX),
        log=RULE_LOG, threads=1)
    env = dict(os.environ)
    env["PATH"] = os.path.dirname(sys.executable) + os.pathsep + env["PATH"]
    # Snakemake runs the shell of a rule in bash strict mode
    return subprocess.run(["bash", "-c", "set -euo pipefail; " + cmd], cwd=tmp_path, env=env,
                          capture_output=True, text=True, timeout=60)


def test_rule_writes_the_four_files(tmp_path):
    # B/ip1 has no peak: FindPeaks writes an empty gzip file for a BAM without reads
    proc = _run_rule(
        tmp_path,
        {"A/ip1": [("chr1", 100, 200), ("chr2", 0, 30)], "A/ip2": [("chr1", 150, 300)], "B/ip1": []},
        ["g", "g", "h"])
    assert proc.returncode == 0, proc.stderr
    prefix = tmp_path / RULE_PREFIX
    assert gz_lines(f"{prefix}.bed.gz") == ["chr1\t100\t300\tconsensus_000001\t2\t."]
    assert gz_lines(f"{prefix}.boolean.tsv.gz") == ["peak_id\tA_ip1\tA_ip2\tB_ip1", "consensus_000001\t1\t1\t0"]
    assert Path(f"{prefix}.saf").read_text().splitlines() == [
        "GeneID\tChr\tStart\tEnd\tStrand", "consensus_000001\tchr1\t101\t300\t+"]
    assert [x.split("\t")[2] for x in gz_lines(f"{prefix}.gtf.gz")] == ["gene", "exon"]
    assert sorted(x.name for x in prefix.parent.iterdir()) == [
        "consensus_sorted.bed.gz", "consensus_sorted.boolean.tsv.gz", "consensus_sorted.gtf.gz",
        "consensus_sorted.saf"]
    assert (tmp_path / RULE_LOG).read_text() == (
        "PeakConsensus: 3 samples, 3 peaks read, 1 consensus peaks (minreps 2)\n")


def test_rule_passes_minreps(tmp_path):
    proc = _run_rule(tmp_path, {"A/ip1": [("chr1", 100, 200)], "A/ip2": [("chr2", 5, 9)]}, ["g", "g"], minreps=1)
    assert proc.returncode == 0, proc.stderr
    assert len(gz_lines(tmp_path / f"{RULE_PREFIX}.bed.gz")) == 2
    assert "(minreps 1)" in (tmp_path / RULE_LOG).read_text()


@pytest.mark.parametrize("groups,kept", [
    (["-dox", "-dox", "+dox"], [(0, 15), (300, 310)]),   # a list that starts with a dash
    (["", "", ""], [(0, 15)]),                           # no group at all: one group of three
    (["", "", "-/-"], [(0, 15), (300, 310)]),
    (["g h", "g h", "$x"], [(0, 15), (300, 310)]),       # quoted for the shell
])
def test_rule_passes_groups_that_are_empty_or_start_with_a_dash(tmp_path, groups, kept):
    proc = _run_rule(
        tmp_path,
        {"A/ip1": [("chr1", 0, 10), ("chr1", 100, 110)], "A/ip2": [("chr1", 5, 15)], "B/ip1": [("chr1", 300, 310)]},
        groups)
    assert proc.returncode == 0, proc.stderr + (tmp_path / RULE_LOG).read_text()
    assert [tuple(map(int, x.split("\t")[1:3])) for x in gz_lines(tmp_path / f"{RULE_PREFIX}.bed.gz")] == kept


def test_rule_with_one_sample_without_group(tmp_path):
    proc = _run_rule(tmp_path, {"A/ip1": [("chr1", 0, 10)]}, [""])
    assert proc.returncode == 0, proc.stderr + (tmp_path / RULE_LOG).read_text()
    assert len(gz_lines(tmp_path / f"{RULE_PREFIX}.bed.gz")) == 1


def test_rule_fails_with_the_error_of_the_script_in_the_log(tmp_path):
    proc = _run_rule(tmp_path, {"A/ip1": [("chr1", 0, 10)], "A/ip2": None}, ["g", "g"])
    assert proc.returncode == 1
    log = (tmp_path / RULE_LOG).read_text()
    assert log.startswith("ERROR: PEAKS/map/macs3/A/ip2_peak_sorted.bed.gz: "), log
    assert not (tmp_path / RULE_PREFIX).parent.exists()
