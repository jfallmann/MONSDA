"""PeakSequence.py: sequences for peaks whose names differ from the fasta by 'chr'.

AddSequenceToPeak prefixed 'chr' to every sequence name before bedtools getfasta.
The genome fasta keeps its own names, so for Ensembl ('1') or RefSeq
('NC_000913.3') genomes no interval was found and every peak got an empty
sequence, without an error.
"""

import gzip
import importlib.util
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[1]
SCRIPT = ROOT / "scripts" / "Universal" / "PeakSequence.py"
WORKFLOWS = ROOT / "workflows"


def _module():
    spec = importlib.util.spec_from_file_location("PeakSequence", SCRIPT)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize(
    "name,known,expected",
    [
        ("NC_000913.3", {"NC_000913.3"}, "NC_000913.3"),  # as it is
        ("1", {"1", "chr1"}, "1"),  # the own name wins
        ("1", {"chr1"}, "chr1"),  # chr added
        ("chr1", {"1"}, "1"),  # chr removed
        ("chrM", {"chrM"}, "chrM"),
        ("MT", {"chrM"}, None),  # no match
        ("chr1", {"chr2", "2"}, None),
        ("chromosome1", {"omosome1"}, "omosome1"),  # only the literal prefix counts
    ],
)
def test_fasta_name(name, known, expected):
    assert _module().fasta_name(name, known) == expected


def test_prepare_keeps_row_numbers_and_reports_missing_names():
    mod = _module()
    rows = [
        ["1", "10", "20", "peak_a", "5", "+"],
        ["GL1", "1", "5", "peak_b", "7", "-"],
        ["chr2", "3", "9", "peak_c", "1", "."],
        ["GL1", "7", "9", "peak_d", "7", "-"],
        ["2", "0", "4"],
        [""],
    ]
    intervals, missing = mod.prepare(rows, {"chr1", "2"})
    assert intervals == [
        ["chr1", "10", "20", "row0", "5", "+"],
        ["2", "3", "9", "row2", "1", "."],
        ["2", "0", "4", "row4", "0", "."],
    ]
    assert dict(missing) == {"GL1": 2}


@pytest.mark.parametrize(
    "header", ["row{}", "row{}(+)", "row{}::chr1:10-20(+)", "row{}::chr1:10-20"]
)
def test_merge_assigns_sequences_by_row(tmp_path, header):
    """bedtools skips intervals it does not find, the rows must not shift."""
    mod = _module()
    rows = [
        ["1", "10", "20", "peak_a", "5", "+"],
        ["GL1", "1", "5", "peak_b", "7", "-"],
        ["chr2", "3", "9", "peak_c", "1", "."],
    ]
    seqs = tmp_path / "seqs.tab"
    seqs.write_text(f"{header.format(2)}\tGATTACA\n{header.format(0)}\tACGT\n")
    merged = mod.merge(rows, mod.read_sequences(str(seqs)))
    assert merged == [rows[0] + ["ACGT"], rows[1] + [""], rows[2] + ["GATTACA"]]
    # the sequence names of the BED file are kept
    assert [x[0] for x in merged] == ["1", "GL1", "chr2"]
    assert mod.merge(rows, mod.read_sequences(str(seqs)), rna=True)[2][-1] == "GAuuACA"
    # no sequence file at all: every row gets an empty sequence
    assert mod.merge(rows, mod.read_sequences(str(tmp_path / "missing")))[0][-1] == ""


def _fasta(path, name):
    path.write_text(f">{name}\nACGTACGTAAGGCCTT\n")
    (tmp := Path(str(path) + ".fai")).write_text(f"{name}\t16\t{len(name) + 2}\t16\t17\n")
    return tmp


@pytest.mark.parametrize(
    "peakname,faname,found",
    [("NC_000913.3", "NC_000913.3", True), ("1", "chr1", True), ("chr1", "1", True), ("1", "2", False)],
)
def test_command_line_with_bedtools(tmp_path, peakname, faname, found):
    """The three commands of the templates, with the real bedtools if there is one."""
    if shutil.which("bedtools") is None:
        pytest.skip("missing bedtools")
    fa = tmp_path / "genome.fa"
    fai = _fasta(fa, faname)
    bed = tmp_path / "peaks.bed.gz"
    with gzip.open(bed, "wt") as fh:
        fh.write(f"{peakname}\t0\t4\tpeak_1\t10\t+\textra\n")
        fh.write(f"{peakname}\t0\t4\tpeak_2\t10\t-\textra\n")
        fh.write(f"{peakname}\t12\t16\tpeak_3\t10\t.\textra\n")
    pre = subprocess.run(
        [sys.executable, str(SCRIPT), "prepare", "-b", str(bed), "-f", str(fai)],
        capture_output=True, text=True,
    )
    assert pre.returncode == 0, pre.stderr
    intervals = tmp_path / "intervals.bed"
    intervals.write_text(pre.stdout)
    seqs = tmp_path / "seqs.tab"
    subprocess.run(
        ["bedtools", "getfasta", "-fi", str(fa), "-bed", str(intervals), "-name", "-tab", "-s", "-fo", str(seqs)],
        check=True, capture_output=True,
    )
    mer = subprocess.run(
        [sys.executable, str(SCRIPT), "merge", "-b", str(bed), "-s", str(seqs)],
        capture_output=True, text=True,
    )
    assert mer.returncode == 0, mer.stderr
    lines = [x.split("\t") for x in mer.stdout.splitlines()]
    assert [x[:7] for x in lines] == [
        [peakname, "0", "4", "peak_1", "10", "+", "extra"],
        [peakname, "0", "4", "peak_2", "10", "-", "extra"],
        [peakname, "12", "16", "peak_3", "10", ".", "extra"],
    ]
    if found:
        assert [x[7] for x in lines] == ["ACGT", "ACGT", "CCTT"]
        assert pre.stderr == ""
    else:
        assert [x[7] for x in lines] == ["", "", ""]
        assert f"sequence {peakname} of 3 interval(s) is not in" in pre.stderr


def test_command_line_reports_missing_names_without_failing(tmp_path):
    fai = tmp_path / "genome.fa.fai"
    fai.write_text("chr1\t16\t6\t16\t17\n")
    bed = tmp_path / "peaks.bed"
    bed.write_text("1\t0\t4\tp1\t1\t+\nKI270728.1\t0\t4\tp2\t1\t+\n")
    pre = subprocess.run(
        [sys.executable, str(SCRIPT), "prepare", "-b", str(bed), "-f", str(fai)],
        capture_output=True, text=True,
    )
    assert pre.returncode == 0
    assert pre.stdout == "chr1\t0\t4\trow0\t1\t+\n"
    assert "sequence KI270728.1 of 1 interval(s) is not in" in pre.stderr
    seqs = tmp_path / "seqs.tab"
    seqs.write_text("row0::chr1:0-4(+)\tACGT\n")
    mer = subprocess.run(
        [sys.executable, str(SCRIPT), "merge", "-b", str(bed), "-s", str(seqs), "--rna"],
        capture_output=True, text=True,
    )
    assert mer.stdout == "1\t0\t4\tp1\t1\t+\tACGu\nKI270728.1\t0\t4\tp2\t1\t+\t\n"


SMK = ["macs2.smk", "macs3.smk", "peaks.smk", "piranha.smk", "scyphy.smk"]
NF = ["macs2.nf", "macs3.nf"]
# the processes of these are in clippeaks.nf
CLIP = ["peaks.nf", "piranha.nf", "scyphy.nf"]


@pytest.mark.parametrize("name", SMK + NF + CLIP)
def test_templates_take_the_sequence_names_from_the_fasta_index(name):
    text = (WORKFLOWS / name).read_text()
    if name in CLIP:
        options = text.split("\nSEQPARAMS = '")[1].split("'")[0]
        text = (WORKFLOWS / "clippeaks.nf").read_text().replace("$SEQPARAMS", options)
    marker = "rule AddSequenceToPeak:" if name.endswith(".smk") else "process AddSequenceToPeak{"
    body = text.split(marker)[1]
    body = re_split_next(body, name)
    # no unconditional chr prefix
    assert '"chr\\".' not in body and "chr" not in body.replace("_peak_chr_", ""), name
    assert body.count("Universal/PeakSequence.py prepare") == 1, name
    assert body.count("Universal/PeakSequence.py merge") == 1, name
    assert "bedtools getfasta" in body, name
    # RNA templates wrote u for t
    assert ("--rna" in body) == (name.split(".")[0] in ("piranha", "scyphy")), name


def re_split_next(body, name):
    import re

    pattern = r"^(?:rule |if |else)" if name.endswith(".smk") else r"^process "
    return re.split(pattern, body, flags=re.M)[0]


def test_only_the_known_templates_carry_the_step():
    carrying = sorted(
        p.name for p in WORKFLOWS.glob("*") if p.suffix in (".smk", ".nf") and "AddSequenceToPeak" in p.read_text()
    )
    assert carrying == sorted(SMK + NF + ["clippeaks.nf"])
