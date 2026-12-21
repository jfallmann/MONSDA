"""PeakConsensus.py: merging of per-sample peaks into a consensus set and its four output files."""
import gzip
import importlib.util
import subprocess
import sys
from pathlib import Path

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
