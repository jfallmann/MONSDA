"""Runs the shell of the rule FilterPeakBam of ``workflows/peakfilter.smk``.

The command is read from the template and formatted with the formatter of Snakemake.
``samtools`` and ``bedtools`` are replaced by small scripts that take a text file for a
BAM (lines starting with ``@`` are the header). So this checks the logic of the shell:
which branch runs, the chromosome check of the blacklist, the calls and the files that
are written. It does not check the real tools.
"""

import ast
import gzip
import os
import re
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

smk_utils = pytest.importorskip("snakemake.utils")

REPO = Path(__file__).resolve().parents[1]
ERROR = "ERROR: no blacklist chromosome found in BAM header"

HEADER = "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:1000\n@SQ\tLN:1000\tSN:chr2\n"
# name, flag, chromosome, mark: r2 fails the read filter of the fake samtools (-q), r3 is
# removed by the fake bedtools
BAM = HEADER + "r1\t0\tchr1\tkeep\nr2\t0\tchr1\tlowq\nr3\t0\tchr2\tblack\n"


def _aln(name, flag, pos, pnext, tlen=0, mark="keep", chrom="chr1", rnext="="):
    """One alignment of a paired-end text BAM: the eleven columns of SAM, then the mark
    that the fake tools read (lowq: removed by -q, black: removed by the fake bedtools)."""
    return f"{name}\t{flag}\t{chrom}\t{pos}\t60\t30M\t{rnext}\t{pnext}\t{tlen}\tACGT\tIIII\t{mark}\n"


# paired-end: p1 is a whole pair, p2 loses a mate to the read filter, p3 one to the
# blacklist, p4 is a pair with a supplementary alignment (2048, it has the mate position of
# the primary alignment), of p5 only a secondary alignment (256) passes the read filter
PAIRED = HEADER + "".join(
    (
        _aln("p1", 99, 100, 300, 230),
        _aln("p1", 147, 300, 100, -230),
        _aln("p2", 99, 120, 320, 230),
        _aln("p2", 147, 320, 120, -230, "lowq"),
        _aln("p3", 99, 140, 340, 230, "black"),
        _aln("p3", 147, 340, 140, -230),
        _aln("p4", 99, 160, 360, 230),
        _aln("p4", 147, 360, 160, -230),
        _aln("p4", 2147, 700, 360),
        _aln("p5", 99, 180, 380, 230, "lowq"),
        _aln("p5", 147, 380, 180, -230, "lowq"),
        _aln("p5", 355, 800, 380),
    )
)

FAKE_SAMTOOLS = r"""#!/usr/bin/env bash
echo "samtools $*" >> "$FAKE_CALLS"
cmd=$1; shift
file="${@: -1}"
case "$cmd" in
    view)
        if [[ " $* " == *" -H "* ]]; then grep '^@' "$file"; exit 0; fi
        if [[ "${FAKE_FAIL:-}" == samtools ]]; then exit 3; fi
        # an argument that changes what samtools writes: a number, no BAM
        if [[ " $* " == *" -c "* ]]; then grep -vc '^@' "$file"; exit 0; fi
        header=""; lowq=""
        while [[ $# -gt 1 ]]; do
            case "$1" in
                -b|-h) header=1; shift ;;
                -q) lowq=1; shift 2 ;;
                *) shift ;;
            esac
        done
        # as samtools: the header only with -b or -h, -q selects reads, "-" is stdin
        awk -F '\t' -v header="$header" -v lowq="$lowq" '
            /^@/ {if (header) print; next}
            lowq && /lowq$/ {next}
            {print}' "$file" ;;
    index) touch "$file.bai" ;;
    quickcheck) grep -q '^@' "$file" ;;
    *) exit 2 ;;
esac
"""

FAKE_BEDTOOLS = r"""#!/usr/bin/env bash
echo "bedtools $*" >> "$FAKE_CALLS"
[[ "$1 $2 $3 $4 $5" == "intersect -v -abam stdin -b" && -s "$6" ]] || exit 2
if [[ -n "${FAKE_SEEN:-}" ]]; then cat "$6" > "$FAKE_SEEN"; fi
if [[ "${FAKE_FAIL:-}" == bedtools ]]; then cat > /dev/null; exit 3; fi
if [[ -n "${FAKE_NOTHING:-}" ]]; then cat > /dev/null; else grep -v 'black$'; fi
"""

# bedtools reads the intervals of the blacklist, a file in the temporary directory of the job
INTERSECT = r"bedtools intersect -v -abam stdin -b TMP/filterpeakbam\.\w+/blacklist\.bed"
MAPPED = "MAPPED/map/A/s1_mapped_sorted.bam"
OUT = "PEAKS/map/macs3/FILTERED/A/s1_mapped_sorted.bam"
LOG = "LOGS/map/macs3/A/s1/PEAKS/macs3/filterpeakbam_sorted.log"


def _shell():
    text = (REPO / "workflows" / "peakfilter.smk").read_text()
    rule = re.split(r"\n(?=\S)", text.split("rule FilterPeakBam:")[1], maxsplit=1)[0]
    return ast.literal_eval("(" + rule.split("shell:")[1] + ")")


def _run(tmp_path, pfilter="", blacklist="", index=True, env=None, layout="single", bam=BAM):
    """Run the rule in tmp_path, returns (process, list of the tool calls)."""
    bindir = tmp_path / "bin"
    bindir.mkdir()
    for name, script in (("samtools", FAKE_SAMTOOLS), ("bedtools", FAKE_BEDTOOLS)):
        (bindir / name).write_text(script)
        (bindir / name).chmod(0o755)
    for path in (MAPPED, OUT, LOG):
        (tmp_path / path).parent.mkdir(parents=True, exist_ok=True)
    # the header of every workflow makes TMP
    (tmp_path / "TMP").mkdir()
    (tmp_path / MAPPED).write_text(bam)
    if index:
        (tmp_path / (MAPPED + ".bai")).write_text("index")
    cmd = smk_utils.format(
        _shell(),
        input=SimpleNamespace(bam=MAPPED, blacklist=blacklist),
        output=SimpleNamespace(bam=OUT, bai=OUT + ".bai"),
        params=SimpleNamespace(
            filter=pfilter,
            layout=layout,
            link=os.path.relpath(MAPPED, os.path.dirname(OUT)),
            bins=str(REPO / "scripts"),
        ),
        log=LOG,
        threads=1,
    )
    calls = tmp_path / "calls.txt"
    runenv = dict(os.environ, FAKE_CALLS=str(calls), **(env or {}))
    runenv["PATH"] = str(bindir) + os.pathsep + runenv["PATH"]
    # Snakemake runs the shell of a rule in bash strict mode
    proc = subprocess.run(
        ["bash", "-c", "set -euo pipefail; " + cmd], cwd=tmp_path, env=runenv, capture_output=True, text=True
    )
    return proc, (calls.read_text().splitlines() if calls.exists() else [])


def _blacklist(tmp_path, chrom, name="GENOMES/bl.bed"):
    path = tmp_path / name
    path.parent.mkdir(parents=True, exist_ok=True)
    line = f"{chrom}\t0\t100\n"
    if name.endswith(".gz"):
        with gzip.open(path, "wt") as fh:
            fh.write(line)
    else:
        path.write_text(line)
    return name


def _records(tmp_path):
    return [x.split("\t")[0] for x in (tmp_path / OUT).read_text().splitlines() if not x.startswith("@")]


def test_peak_filter_shell_links_without_filter_and_blacklist(tmp_path):
    proc, calls = _run(tmp_path)
    assert proc.returncode == 0, proc.stderr
    out, bai = tmp_path / OUT, tmp_path / (OUT + ".bai")
    assert out.is_symlink() and bai.is_symlink()
    # relative links, the run directory can be moved
    assert not os.path.isabs(os.readlink(out)) and not os.path.isabs(os.readlink(bai))
    assert out.resolve() == (tmp_path / MAPPED).resolve()
    assert bai.resolve() == (tmp_path / (MAPPED + ".bai")).resolve()
    assert calls == []
    assert (tmp_path / LOG).read_text().startswith("no FILTER and no BLACKLIST")


def test_peak_filter_shell_indexes_a_linked_bam_without_index(tmp_path):
    proc, calls = _run(tmp_path, index=False)
    assert proc.returncode == 0, proc.stderr
    assert (tmp_path / OUT).is_symlink()
    assert calls == [f"samtools index {OUT}"]
    assert (tmp_path / (OUT + ".bai")).is_file() and not (tmp_path / (OUT + ".bai")).is_symlink()


def test_peak_filter_shell_filters_reads(tmp_path):
    proc, calls = _run(tmp_path, pfilter="-q 30 -F 1804")
    assert proc.returncode == 0, proc.stderr
    assert not (tmp_path / OUT).is_symlink()
    assert _records(tmp_path) == ["r1", "r3"]
    assert calls == [
        f"samtools view -b -q 30 -F 1804 {MAPPED}",
        f"samtools quickcheck {OUT}",
        f"samtools index {OUT}",
    ]
    assert (tmp_path / (OUT + ".bai")).is_file()
    assert "FILTER: -q 30 -F 1804" in (tmp_path / LOG).read_text()


def test_peak_filter_shell_keeps_the_quoting_of_the_filter(tmp_path):
    proc, calls = _run(tmp_path, pfilter="-e 'mapq >= 30 && !flag.dup'")
    assert proc.returncode == 0, proc.stderr
    # one argument for samtools, the fake prints its arguments joined by blanks
    assert calls[0] == f"samtools view -b -e mapq >= 30 && !flag.dup {MAPPED}"
    assert not (tmp_path / OUT).is_symlink()


@pytest.mark.parametrize("name", ["GENOMES/bl.bed", "GENOMES/bl.bed.gz"])
@pytest.mark.parametrize("pfilter,kept", [("-q 30", ["r1"]), ("", ["r1", "r2"])])
def test_peak_filter_shell_removes_the_blacklist(tmp_path, name, pfilter, kept):
    blacklist = _blacklist(tmp_path, "chr2", name)
    proc, calls = _run(tmp_path, pfilter=pfilter, blacklist=blacklist)
    assert proc.returncode == 0, proc.stderr
    assert _records(tmp_path) == kept
    assert len(calls) == 5, calls
    # the chromosome names are compared first
    assert calls[0] == f"samtools view -H {MAPPED}"
    # the two ends of the pipe start in any order
    view = " ".join(f"samtools view -b {pfilter} {MAPPED}".split())
    assert view in calls[1:3] and any(re.fullmatch(INTERSECT, x) for x in calls[1:3])
    assert calls[3:] == [f"samtools quickcheck {OUT}", f"samtools index {OUT}"]
    assert (tmp_path / (OUT + ".bai")).is_file()


@pytest.mark.parametrize("chrom", ["2", "chr", "chr22", "CHR2"])
def test_peak_filter_shell_blacklist_without_a_chromosome_of_the_bam_stops(tmp_path, chrom):
    blacklist = _blacklist(tmp_path, chrom)
    proc, calls = _run(tmp_path, pfilter="-q 30", blacklist=blacklist)
    assert proc.returncode == 1
    assert ERROR in proc.stderr
    assert ERROR in (tmp_path / LOG).read_text()
    # stopped before anything was filtered
    assert calls == [f"samtools view -H {MAPPED}"]
    assert not (tmp_path / OUT).exists()


def test_peak_filter_shell_blacklist_needs_one_common_chromosome_only(tmp_path):
    blacklist = _blacklist(tmp_path, "chrUn_other")
    with open(tmp_path / blacklist, "a") as fh:
        fh.write("chr2\t5\t10\n")
    proc, _ = _run(tmp_path, blacklist=blacklist)
    assert proc.returncode == 0, proc.stderr
    assert _records(tmp_path) == ["r1", "r2"]


def test_peak_filter_shell_no_read_left_gives_a_bam_with_the_header_only(tmp_path):
    """No read left: samtools and bedtools write the header themselves, nothing is repaired."""
    blacklist = _blacklist(tmp_path, "chr2")
    bam = HEADER + "r3\t0\tchr2\tblack\n"
    proc, calls = _run(tmp_path, blacklist=blacklist, bam=bam)
    assert proc.returncode == 0, proc.stderr
    assert (tmp_path / OUT).read_text() == HEADER
    assert calls[-2:] == [f"samtools quickcheck {OUT}", f"samtools index {OUT}"]
    assert (tmp_path / (OUT + ".bai")).is_file()


@pytest.mark.parametrize("blacklist", [False, True])
def test_peak_filter_shell_no_valid_bam_after_filtering_is_an_error(tmp_path, blacklist):
    """FILTER "-c" makes samtools view print a number. That was taken for
    "no read left" and replaced by a header-only BAM, so the sample went on without reads."""
    bl = _blacklist(tmp_path, "chr2") if blacklist else ""
    env = {"FAKE_NOTHING": "1"} if blacklist else None
    proc, calls = _run(tmp_path, pfilter="-c", blacklist=bl, env=env)
    assert proc.returncode == 1
    error = f"ERROR: no valid BAM after filtering {MAPPED}"
    assert error in proc.stderr and "FILTER has to select reads" in proc.stderr
    assert error in (tmp_path / LOG).read_text()
    assert calls[-1] == f"samtools quickcheck {OUT}"
    # neither repaired with the header of the mapped BAM nor indexed
    assert not [x for x in calls if x.startswith("samtools index") or "view -b -H" in x], calls
    assert not (tmp_path / (OUT + ".bai")).exists()


def test_peak_filter_shell_names_blacklist_chromosomes_the_bam_does_not_have(tmp_path):
    """A blacklist that fits for some chromosomes only removed nothing for
    the others, without a word."""
    blacklist = _blacklist(tmp_path, "chrUn_other")
    with open(tmp_path / blacklist, "a") as fh:
        fh.write("chr2\t5\t10\n2\t5\t10\n")
    proc, _ = _run(tmp_path, blacklist=blacklist)
    assert proc.returncode == 0, proc.stderr
    log = (tmp_path / LOG).read_text()
    start = "WARNING: blacklist chromosomes that are not in the BAM header"
    warning = [x for x in log.splitlines() if x.startswith(start)]
    assert len(warning) == 1, log
    assert warning[0].split(": ")[-1].split() == ["2", "chrUn_other"]
    # and where the user sees it without opening the log of one job of many
    assert warning[0] in proc.stderr.splitlines()


def test_peak_filter_shell_no_warning_if_all_blacklist_chromosomes_are_known(tmp_path):
    blacklist = _blacklist(tmp_path, "chr2")
    proc, _ = _run(tmp_path, blacklist=blacklist)
    assert proc.returncode == 0, proc.stderr
    assert "WARNING" not in (tmp_path / LOG).read_text()


# what bedtools 2.31.1 skips as a header line: track, browser, comment, a line of column names
BED_HEADER = ('track name=blacklist description="x y"\nbrowser position chr2:1-1000\n#comment line\n'
              'chrom\tchromStart\tchromEnd\tname\n')


def _blacklist_text(tmp_path, text, name="GENOMES/bl.bed"):
    path = tmp_path / name
    path.parent.mkdir(parents=True, exist_ok=True)
    if name.endswith(".gz"):
        with gzip.open(path, "wt") as fh:
            fh.write(text)
    else:
        path.write_text(text)
    return name


@pytest.mark.parametrize("name", ["GENOMES/bl.bed", "GENOMES/bl.bed.gz"])
def test_peak_filter_shell_header_lines_of_the_blacklist_are_no_chromosomes(tmp_path, name):
    """track, browser and comment lines, a line of column names and empty lines of a BED
    file were named in the warning as chromosomes that the BAM does not have."""
    blacklist = _blacklist_text(tmp_path, BED_HEADER + "chr2\t0\t100\n\n# more\nchr2\t200\t300\n", name)
    proc, calls = _run(tmp_path, blacklist=blacklist)
    assert proc.returncode == 0, proc.stderr
    assert "WARNING" not in (tmp_path / LOG).read_text()
    assert _records(tmp_path) == ["r1", "r2"]
    assert any(re.fullmatch(INTERSECT, x) for x in calls)


@pytest.mark.parametrize("name", ["GENOMES/bl.bed", "GENOMES/bl.bed.gz"])
@pytest.mark.parametrize("last", ["#comment at the end\n", "track name=late\n", "browser hide all\n", "  \t\n", "\n\n"])
def test_peak_filter_shell_gives_bedtools_the_intervals_only(tmp_path, name, last):
    """bedtools 2.31.1 crashes on a comment or header line at the end of the blacklist and
    stops on a line of blanks (seen with the real tool): it reads a copy without them, which
    is gone when the rule ends."""
    blacklist = _blacklist_text(tmp_path, BED_HEADER + "chr2\t0\t100\tx y\n\n# more\nchr2\t200\t300\n" + last, name)
    proc, calls = _run(tmp_path, blacklist=blacklist, env={"FAKE_SEEN": str(tmp_path / "seen.bed")})
    assert proc.returncode == 0, proc.stderr
    assert (tmp_path / "seen.bed").read_text() == "chr2\t0\t100\tx y\nchr2\t200\t300\n"
    assert _records(tmp_path) == ["r1", "r2"]
    assert list((tmp_path / "TMP").iterdir()) == []


def test_peak_filter_shell_warning_names_chromosomes_only(tmp_path):
    """The lines bedtools 2.31.1 takes for a header, wherever they stand, are no intervals
    for the rule either (seen with the real tool: a read on a chromosome called tracky or
    Chrom is not removed by such a line): a line that starts with #, > or !, with track,
    browser or visibility in any case, or with the word chrom and a blank or tab."""
    text = (BED_HEADER + "chr2\t0\t100\nTrack name=second\n\nchrUn_other\t0\t100\ntrackless\t0\t5\n"
            "CHROM start end\n>x\n!x\nVisibility=2\nBrowserZ\t0\t5\nchromosome_3\t0\t5\nchr\t0\t5\n")
    blacklist = _blacklist_text(tmp_path, text)
    proc, _ = _run(tmp_path, blacklist=blacklist)
    assert proc.returncode == 0, proc.stderr
    start = "WARNING: blacklist chromosomes that are not in the BAM header"
    warning = [x for x in (tmp_path / LOG).read_text().splitlines() if x.startswith(start)]
    assert len(warning) == 1
    # chrom without a blank after it is the start of a name, chr is no header word
    assert warning[0].split(": ")[-1].split() == ["chr", "chrUn_other", "chromosome_3"]


def test_peak_filter_shell_header_lines_are_no_common_chromosome(tmp_path):
    """Header lines do not count as an interval: a blacklist with other chromosome names only
    stops as before."""
    blacklist = _blacklist_text(tmp_path, BED_HEADER + "2\t0\t100\n")
    proc, calls = _run(tmp_path, blacklist=blacklist)
    assert proc.returncode == 1
    assert ERROR in proc.stderr and ERROR in (tmp_path / LOG).read_text()
    assert calls == [f"samtools view -H {MAPPED}"]


@pytest.mark.parametrize("content", [
    "", "\n\n",
    # header and comment lines only, blank lines only
    "#comment only\n", "track name=x\n", BED_HEADER + "\n", "browser hide all\n\n# c\n", "  \n\t\n", "\r\n",
])
def test_peak_filter_shell_blacklist_without_interval_stops(tmp_path, content):
    """The message named the chromosomes, the file has none."""
    (tmp_path / "GENOMES").mkdir()
    (tmp_path / "GENOMES/bl.bed").write_text(content)
    proc, calls = _run(tmp_path, blacklist="GENOMES/bl.bed")
    assert proc.returncode == 1
    error = "ERROR: blacklist GENOMES/bl.bed holds no interval"
    assert error in proc.stderr and error in (tmp_path / LOG).read_text()
    assert ERROR not in proc.stderr
    assert not (tmp_path / OUT).exists()


def _flags(tmp_path):
    return [
        tuple(x.split("\t")[:2]) for x in (tmp_path / OUT).read_text().splitlines() if not x.startswith("@")
    ]


PAIRLOG = "paired-end: alignments removed because their mate alignment is not in the filtered BAM: {}"


def _pair_step(calls):
    """The calls that follow the check of the filtered BAM."""
    return calls[calls.index(f"samtools quickcheck {OUT}") + 1 :]


def test_peak_filter_shell_paired_keeps_whole_pairs_only(tmp_path):
    """FILTER and the blacklist remove single reads. A paired-end BAM must not
    keep a read whose mate is gone, preseq -P and MACS BAMPE read pairs."""
    blacklist = _blacklist(tmp_path, "chr1")
    proc, calls = _run(tmp_path, pfilter="-q 30", blacklist=blacklist, layout="paired", bam=PAIRED)
    assert proc.returncode == 0, proc.stderr
    assert _flags(tmp_path) == [("p1", "99"), ("p1", "147"), ("p4", "99"), ("p4", "147"), ("p4", "2147")]
    assert (tmp_path / OUT).read_text().startswith(HEADER)
    # the alignments are listed, then the BAM is written again without the ones to remove;
    # the two ends of a pipe start in any order
    step = _pair_step(calls)
    assert step[0] == f"samtools view {OUT}"
    assert sorted(step[1:3]) == sorted([f"samtools view -h {OUT}", "samtools view -b -"])
    assert step[3:] == [f"samtools index {OUT}"]
    assert PAIRLOG.format(3) in (tmp_path / LOG).read_text().splitlines()
    # the scratch directory is gone
    assert list((tmp_path / "TMP").iterdir()) == []


def test_peak_filter_shell_paired_without_orphans_is_not_rewritten(tmp_path):
    bam = HEADER + _aln("p1", 99, 100, 300, 230) + _aln("p1", 147, 300, 100, -230)
    proc, calls = _run(tmp_path, pfilter="-q 30", layout="paired", bam=bam)
    assert proc.returncode == 0, proc.stderr
    assert _flags(tmp_path) == [("p1", "99"), ("p1", "147")]
    assert _pair_step(calls) == [f"samtools view {OUT}", f"samtools index {OUT}"]
    assert PAIRLOG.format(0) in (tmp_path / LOG).read_text().splitlines()
    assert list((tmp_path / "TMP").iterdir()) == []


# Alignments of one paired-end BAM and whether they are in the filtered BAM. A mate that
# FILTER removes has the mark lowq. Flags: 99/147 and 83/163 are the two reads of a proper
# pair, 65/129 the two reads without further bits, +256 secondary, +2048 supplementary.
PAIRCASES = {
    # STAR with --outSAMprimaryFlag AllBestScore: every locus of a multi-mapped pair is a
    # pair of primary alignments. These were removed as "left without both mates".
    "multi-mapped pair, all alignments primary": [
        (_aln("m1", 99, 100, 300, 230), True),
        (_aln("m1", 147, 300, 100, -230), True),
        (_aln("m1", 99, 5000, 5200, 230), True),
        (_aln("m1", 147, 5200, 5000, -230), True),
        (_aln("m2", 99, 100, 300, 230), True),
        (_aln("m2", 147, 300, 100, -230), True),
        (_aln("m2", 99, 5000, 5200, 230), True),
        (_aln("m2", 147, 5200, 5000, -230), True),
        (_aln("m2", 99, 9000, 9200, 230), True),
        (_aln("m2", 147, 9200, 9000, -230), True),
    ],
    "multi-mapped pair that loses one alignment keeps its other loci": [
        (_aln("m1", 99, 100, 300, 230), False),
        (_aln("m1", 147, 300, 100, -230, "lowq"), None),
        (_aln("m1", 99, 5000, 5200, 230), True),
        (_aln("m1", 147, 5200, 5000, -230), True),
    ],
    "multi-mapped pair, further loci as pairs of secondary alignments": [
        (_aln("s1", 99, 100, 300, 230), True),
        (_aln("s1", 147, 300, 100, -230), True),
        (_aln("s1", 355, 5000, 5200, 230), True),
        (_aln("s1", 403, 5200, 5000, -230), True),
        (_aln("s2", 99, 100, 300, 230), True),
        (_aln("s2", 147, 300, 100, -230), True),
        (_aln("s2", 355, 5000, 5200, 230), False),
        (_aln("s2", 403, 5200, 5000, -230, "lowq"), None),
    ],
    # seen in STAR BAMs: one read aligned several times at one position, its mate at one
    # position with different ends. The template length tells the pairs apart.
    "alignments at one position, the mate of one is gone": [
        (_aln("t1", 163, 100, 200, 150), True),
        (_aln("t1", 163, 100, 200, 9000), True),
        (_aln("t1", 419, 100, 200, 50000), False),
        (_aln("t1", 83, 200, 100, -150), True),
        (_aln("t1", 83, 200, 100, -9000), True),
        (_aln("t1", 339, 200, 100, -50000, "lowq"), None),
    ],
    "alignments at one position, all mates there": [
        (_aln("t1", 163, 100, 200, 150), True),
        (_aln("t1", 163, 100, 200, 9000), True),
        (_aln("t1", 83, 200, 100, -150), True),
        (_aln("t1", 83, 200, 100, -9000), True),
    ],
    # seen in STAR BAMs as well: the pairs of a locus have one template length. Two primary
    # alignments of the first read lose their mates, the pair of secondary alignments is whole.
    "alignments at one position with one template length, the flags tell the pair": [
        (_aln("f1", 419, 100, 200, 9000), True),
        (_aln("f1", 339, 200, 100, -9000), True),
        (_aln("f1", 83, 200, 100, -9000), False),
        (_aln("f1", 83, 200, 100, -9000), False),
        (_aln("f1", 163, 100, 200, 9000, "lowq"), None),
        (_aln("f1", 163, 100, 200, 9000, "lowq"), None),
    ],
    # nothing tells the two alignments of the first read apart: one of them stays with the mate
    "one alignment more of one read than of the other": [
        (_aln("d1", 163, 100, 200, 150), True),
        (_aln("d1", 83, 200, 100, -150), True),
        (_aln("d1", 83, 200, 100, -150), False),
        (_aln("d1", 163, 100, 200, 150, "lowq"), None),
    ],
    # mates by position: the template length decides only where one read has more alignments
    "mates with different template lengths": [
        (_aln("l1", 99, 100, 300, 230), True),
        (_aln("l1", 147, 300, 100, -9000), True),
    ],
    "mates on two chromosomes": [
        (_aln("c1", 65, 100, 500, chrom="chr1", rnext="chr2"), True),
        (_aln("c2", 65, 100, 500, chrom="chr1", rnext="chr2"), False),
        (_aln("c3", 65, 100, 500, chrom="chr1", rnext="chr2"), False),
        (_aln("c1", 129, 500, 100, chrom="chr2", rnext="chr1"), True),
        (_aln("c2", 129, 500, 100, chrom="chr2", rnext="chr1", mark="lowq"), None),
        # the position fits, the chromosome does not
        (_aln("c3", 129, 500, 100, chrom="chr2", rnext="chr2"), False),
    ],
    "secondary alignment with the mate position of the primary alignment (bwa)": [
        (_aln("b1", 99, 100, 300, 230), True),
        (_aln("b1", 147, 300, 100, -230), True),
        (_aln("b1", 355, 800, 300), True),
    ],
    "supplementary alignment of a pair that is removed": [
        (_aln("x1", 99, 100, 300, 230), False),
        (_aln("x1", 147, 300, 100, -230, "lowq"), None),
        (_aln("x1", 2195, 800, 100), False),
    ],
    "unmapped mate in the BAM": [
        (_aln("u1", 73, 100, 100), True),
        (_aln("u1", 133, 100, 100), True),
        (_aln("u2", 73, 400, 400), False),
        (_aln("u2", 133, 400, 400, mark="lowq"), None),
    ],
    "read without the paired flag": [
        (_aln("p1", 99, 100, 300, 230), True),
        (_aln("p1", 147, 300, 100, -230), True),
        (_aln("n1", 0, 400, 0, rnext="*"), False),
    ],
    # awk would compare these names as numbers
    "read names that look like equal numbers": [
        (_aln("1", 99, 100, 300, 230), False),
        (_aln("1", 147, 300, 100, -230, "lowq"), None),
        (_aln("1.0", 99, 100, 300, 230, "lowq"), None),
        (_aln("1.0", 147, 300, 100, -230), False),
    ],
}


@pytest.mark.parametrize("case", PAIRCASES)
def test_peak_filter_shell_paired_decides_per_pair_of_alignments(tmp_path, case):
    """An alignment stays if its mate alignment is in the filtered BAM. The number of
    alignments of a read name says nothing: a multi-mapped pair has many."""
    alns = PAIRCASES[case]
    proc, calls = _run(tmp_path, pfilter="-q 30", layout="paired", bam=HEADER + "".join(x for x, _ in alns))
    assert proc.returncode == 0, proc.stderr
    # header and order of the BAM are kept
    assert (tmp_path / OUT).read_text() == HEADER + "".join(x for x, keep in alns if keep)
    removed = len([x for x, keep in alns if keep is False])
    assert PAIRLOG.format(removed) in (tmp_path / LOG).read_text().splitlines()
    assert list((tmp_path / "TMP").iterdir()) == []


def test_peak_filter_shell_paired_with_no_read_left(tmp_path):
    bam = HEADER + _aln("p1", 99, 100, 300, 230, "lowq") + _aln("p1", 147, 300, 100, -230, "lowq")
    proc, calls = _run(tmp_path, pfilter="-q 30", layout="paired", bam=bam)
    assert proc.returncode == 0, proc.stderr
    assert (tmp_path / OUT).read_text() == HEADER
    assert (tmp_path / (OUT + ".bai")).is_file()


def test_peak_filter_shell_single_end_keeps_every_read(tmp_path):
    """The same reads as single-end data: no alignment is removed for its mate."""
    proc, calls = _run(tmp_path, pfilter="-q 30", layout="single", bam=PAIRED)
    assert proc.returncode == 0, proc.stderr
    assert len(_flags(tmp_path)) == 9
    assert _pair_step(calls) == [f"samtools index {OUT}"]
    assert "paired-end" not in (tmp_path / LOG).read_text()


def test_peak_filter_shell_linked_bam_of_paired_data_is_not_touched(tmp_path):
    proc, calls = _run(tmp_path, layout="paired", bam=PAIRED)
    assert proc.returncode == 0, proc.stderr
    assert (tmp_path / OUT).is_symlink()
    assert calls == []


@pytest.mark.parametrize("tool", ["samtools", "bedtools"])
def test_peak_filter_shell_fails_if_one_end_of_the_pipe_fails(tmp_path, tool):
    blacklist = _blacklist(tmp_path, "chr2")
    proc, calls = _run(tmp_path, blacklist=blacklist, env={"FAKE_FAIL": tool})
    assert proc.returncode != 0
    # neither repaired as "no read left" nor indexed
    assert not [x for x in calls if x.startswith(("samtools quickcheck", "samtools index"))], calls
