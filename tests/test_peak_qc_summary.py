"""PeakQCSummary.py: the MultiQC tables of the ChIP QC of a PEAKS run.

The second half runs the shells of the rules of ``workflows/peakqc.smk``, read from the
template and formatted with the formatter of Snakemake. The QC tools are replaced by small
scripts that record their arguments, ``PeakQCSummary.py`` is run for real. So this checks
the logic of the shells: what a tool is called with, what happens to a BAM without reads
and to a sample without peaks, and the files that are written. It does not check the real
tools.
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
SCRIPT = ROOT / "scripts/Analysis/PeakQCSummary.py"

spec = importlib.util.spec_from_file_location("PeakQCSummary", SCRIPT)
pqs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pqs)
frip = pqs.frip

HOMER_HEADER = ("PeakID (cmd=annotatePeaks.pl peaks.bed genome.fa -gtf anno.gtf)\tChr\tStart\tEnd\tStrand\t"
                "Peak Score\tFocus Ratio/Region Size\tAnnotation\tDetailed Annotation\tDistance to TSS\t"
                "Nearest PromoterID")


def run_cli(*args):
    return subprocess.run([sys.executable, str(SCRIPT), *map(str, args)], capture_output=True, text=True, timeout=60)


def table(path):
    """(header lines, column names, rows) of a table."""
    lines = Path(path).read_text().splitlines()
    header = [x for x in lines if x.startswith("#")]
    body = [x.split("\t") for x in lines[len(header):]]
    return header, body[0], body[1:]


def write_gz(path, text):
    path.parent.mkdir(parents=True, exist_ok=True)
    with gzip.open(path, "wt") as fh:
        fh.write(text)
    return path


def write_homer(path, annotations):
    path.parent.mkdir(parents=True, exist_ok=True)
    rows = [f"peak{i}\tchr1\t{i * 100}\t{i * 100 + 50}\t+\t10\tNA\t{a}\t{a}\t5\tNM_{i}" for i, a in enumerate(annotations)]
    path.write_text("\n".join([HOMER_HEADER] + rows) + "\n")
    return path


def test_frip_value():
    assert frip(250, 1000) == 0.25


def test_frip_zero_reads():
    assert frip(0, 0) == 0.0


def test_frip_rejects_impossible_counts():
    with pytest.raises(ValueError):
        frip(11, 10)
    with pytest.raises(ValueError):
        frip(-1, 10)


def test_peakcount_empty_file(tmp_path):
    out = tmp_path / "peakcount_mqc.tsv"
    proc = run_cli("peakcount", "--sample", "S", "--peaks", write_gz(tmp_path / "empty.bed.gz", ""), "--out", out)
    assert proc.returncode == 0, proc.stderr
    assert out.read_text().splitlines()[-1] == "S\t0"
    # a file of zero bytes is a sample without peaks as well
    (tmp_path / "zero.bed.gz").touch()
    proc = run_cli("peakcount", "--sample", "T", "--peaks", tmp_path / "zero.bed.gz", "--out", out)
    assert proc.returncode == 0, proc.stderr
    assert table(out)[2] == [["S", "0"], ["T", "0"]]


def test_peakcount_counts_narrow_and_broad_peaks(tmp_path):
    out = tmp_path / "peakcount_mqc.tsv"
    narrow = write_gz(tmp_path / "n.bed.gz", "".join(
        f"chr1\t{i}\t{i + 9}\tp{i}\t250\t.\t8.1\t30.2\t27.5\t4\n" for i in range(7)))
    broad = tmp_path / "b.bed"
    broad.write_text("".join(f"track1\t{i}\t{i + 9}\tp{i}\t250\t.\t8.1\t30.2\t27.5\n" for i in range(3)))
    assert run_cli("peakcount", "--sample", "N", "--peaks", narrow, "--out", out).returncode == 0
    assert run_cli("peakcount", "--sample", "B", "--peaks", broad, "--out", out).returncode == 0
    assert table(out)[1:] == (["sample", "peaks"], [["N", "7"], ["B", "3"]])


def test_tables_have_mqc_header(tmp_path):
    peaks = write_gz(tmp_path / "p.bed.gz", "chr1\t1\t9\n")
    homer = write_homer(tmp_path / "h.txt", ["Intergenic"])
    idr = write_gz(tmp_path / "i.idr.txt.gz", "chr1\t1\t9\t.\t1000\t.\n")
    calls = {
        "frip": ["--sample", "S", "--reads-in-peaks", 1, "--reads-total", 2],
        "peakcount": ["--sample", "S", "--peaks", peaks],
        "annotation": ["--sample", "S", "--homer", homer],
        "idr": ["--type", "sorted", "--pair", "a_vs_b", "--idr", idr],
    }
    ids = set()
    for command, args in calls.items():
        out = tmp_path / f"{command}_mqc.tsv"
        proc = run_cli(command, *args, "--out", out)
        assert proc.returncode == 0, proc.stderr
        assert proc.stderr == ""
        lines = out.read_text().splitlines()
        assert lines[0].startswith("# id: "), command
        header, columns, rows = table(out)
        assert [x.split(":")[0] for x in header] == ["# id", "# section_name", "# description", "# plot_type"]
        assert len(rows) == 1 and len(rows[0]) == len(columns) and columns[0] in ("sample", "pair")
        ids.add(header[0])
    # MultiQC keeps one section per id
    assert len(ids) == 4


def test_annotation_summary_counts_categories(tmp_path):
    out = tmp_path / "annotation_mqc.tsv"
    homer = write_homer(tmp_path / "h.txt", ["promoter-TSS (NM_1)", "intron (NM_2, intron 1 of 3)", "Intergenic"])
    proc = run_cli("annotation", "--sample", "S", "--homer", homer, "--out", out)
    assert proc.returncode == 0, proc.stderr
    header, columns, rows = table(out)
    assert header[3] == "# plot_type: 'bargraph'"
    row = dict(zip(columns, rows[0]))
    assert row["sample"] == "S"
    assert (row["promoter-TSS"], row["intron"], row["Intergenic"]) == ("1", "1", "1")
    assert sum(int(v) for k, v in row.items() if k != "sample") == 3


def test_annotation_rows_add_up_to_the_peaks_and_share_the_columns(tmp_path):
    """Samples are added one by one: a category that a later sample brings becomes a column of
    all rows, a peak without annotation is counted as unassigned."""
    out = tmp_path / "annotation_mqc.tsv"
    first = write_homer(tmp_path / "a.txt", ["exon (NM_1, exon 2 of 5)", "exon (NM_2, exon 1 of 2)", "NA", ""])
    second = write_homer(tmp_path / "b.txt", ["5' UTR (NM_3, exon 1 of 4)", "TTS (NM_4)", "non-coding (NR_1, exon 1 of 1)"])
    (tmp_path / "c.txt").touch()
    for sample, path in (("A", first), ("B", second), ("C", tmp_path / "c.txt")):
        proc = run_cli("annotation", "--sample", sample, "--homer", path, "--out", out)
        assert proc.returncode == 0, proc.stderr
    _, columns, rows = table(out)
    assert columns == ["sample", "promoter-TSS", "exon", "intron", "TTS", "Intergenic", "5' UTR", "non-coding",
                       "unassigned"]
    assert rows == [["A", "0", "2", "0", "0", "0", "0", "0", "2"], ["B", "0", "0", "0", "1", "0", "1", "1", "0"],
                    ["C", "0", "0", "0", "0", "0", "0", "0", "0"]]


def test_annotation_category_named_like_the_sample_column_is_counted(tmp_path):
    """A category with the name of the first column must not be overwritten by the label."""
    out = tmp_path / "annotation_mqc.tsv"
    homer = write_homer(tmp_path / "h.txt", ["sample", "sample (x)", "exon (NM_1, exon 1 of 2)", "Intergenic"])
    proc = run_cli("annotation", "--sample", "S", "--homer", homer, "--out", out)
    assert proc.returncode == 0, proc.stderr
    _, columns, rows = table(out)
    row = dict(zip(columns, rows[0]))
    assert len(columns) == len(set(columns)) and row["sample"] == "S"
    assert sum(int(v) for k, v in row.items() if k != "sample") == 4
    assert row["sample (category)"] == "2"
    # a second sample keeps the column
    proc = run_cli("annotation", "--sample", "T", "--homer", homer, "--out", out)
    assert proc.returncode == 0, proc.stderr
    assert [x[0] for x in table(out)[2]] == ["S", "T"]


def test_peakcount_description_says_what_is_counted(tmp_path):
    """With --call-summits MACS writes one line per summit, the table counts lines."""
    out = tmp_path / "peakcount_mqc.tsv"
    peaks = write_gz(tmp_path / "p.bed.gz", "chr1\t1\t9\tp1a\nchr1\t1\t9\tp1b\nchr1\t20\t30\tp2\n")
    assert run_cli("peakcount", "--sample", "S", "--peaks", peaks, "--out", out).returncode == 0
    header, _, rows = table(out)
    assert rows == [["S", "3"]]
    description = [x for x in header if x.startswith("# description:")][0]
    assert "lines of the peak file" in description and "summit" in description
    # MultiQC reads the value as a quoted string
    assert description.count("'") == 2


def test_annotation_needs_a_table_of_homer(tmp_path):
    out = tmp_path / "annotation_mqc.tsv"
    (tmp_path / "x.txt").write_text("chr1\t1\t9\n")
    proc = run_cli("annotation", "--sample", "S", "--homer", tmp_path / "x.txt", "--out", out)
    assert proc.returncode == 1 and proc.stderr.startswith("ERROR: ") and "Annotation" in proc.stderr
    assert not out.exists()
    proc = run_cli("annotation", "--sample", "S", "--homer", tmp_path / "missing.txt", "--out", out)
    assert proc.returncode == 1 and proc.stderr.startswith("ERROR: ") and "missing.txt" in proc.stderr


def test_frip_rows_are_appended_and_replaced(tmp_path):
    out = tmp_path / "frip_mqc.tsv"
    for sample, inpeaks, total in (("A", 250, 1000), ("B", 0, 0), ("A", 1, 3)):
        proc = run_cli("frip", "--sample", sample, "--reads-in-peaks", inpeaks, "--reads-total", total, "--out", out)
        assert proc.returncode == 0, proc.stderr
    header, columns, rows = table(out)
    assert header[0] == "# id: 'peak_frip'" and header[3] == "# plot_type: 'table'"
    assert columns == ["sample", "reads_in_peaks", "reads_total", "frip"]
    # a second call for a sample replaces its row, the order of the samples stays
    assert rows == [["A", "1", "3", "0.333333"], ["B", "0", "0", "0.000000"]]
    proc = run_cli("frip", "--sample", "C", "--reads-in-peaks", 5, "--reads-total", 4, "--out", out)
    assert proc.returncode == 1 and proc.stderr.startswith("ERROR: ")
    assert table(out)[2] == rows
    assert sorted(x.name for x in tmp_path.iterdir()) == ["frip_mqc.tsv"]


@pytest.mark.parametrize("sample", ["", " S", "a\tb", "#S"])
def test_sample_label_is_one_cell(tmp_path, sample):
    out = tmp_path / "frip_mqc.tsv"
    proc = run_cli("frip", "--sample=" + sample, "--reads-in-peaks", 1, "--reads-total", 2, "--out", out)
    assert proc.returncode == 1 and proc.stderr.startswith("ERROR: ")
    assert not out.exists()


def test_table_of_another_kind_is_not_overwritten(tmp_path):
    out = tmp_path / "x_mqc.tsv"
    assert run_cli("frip", "--sample", "S", "--reads-in-peaks", 1, "--reads-total", 2, "--out", out).returncode == 0
    before = out.read_text()
    proc = run_cli("peakcount", "--sample", "S", "--peaks", write_gz(tmp_path / "p.bed.gz", ""), "--out", out)
    assert proc.returncode == 1 and "another table" in proc.stderr
    assert out.read_text() == before


def test_idr_table(tmp_path):
    out = tmp_path / "idr_sorted_mqc.tsv"
    # without a pair the header only: a run without replicate pairs
    proc = run_cli("idr", "--type", "sorted", "--out", out)
    assert proc.returncode == 0, proc.stderr
    header, columns, rows = table(out)
    assert header == [
        "# id: 'peak_idr_sorted'", "# section_name: 'IDR between replicates (sorted)'",
        "# description: 'Peaks of two replicates of one group that overlap (peaks tested) and those of them with "
        "an IDR of at most 0.05, peaks ranked by signal value.'", "# plot_type: 'table'"]
    assert columns == ["pair", "peaks_tested", "peaks_passing_idr_0.05"] and rows == []
    result = write_gz(tmp_path / "r.idr.txt.gz", "".join(
        f"chr1\t{i}\t{i + 1}\t.\t{score}\t.\t1.0\t-1\t-1\t0\t0.5\t0.5\n" for i, score in enumerate([1000, 540, 539, 0])))
    skipped = write_gz(tmp_path / "s.idr.txt.gz", "")
    assert run_cli("idr", "--type", "sorted", "--pair", "a_vs_b", "--idr", result, "--out", out).returncode == 0
    assert run_cli("idr", "--type", "sorted", "--pair", "a_vs_c", "--idr", skipped, "--out", out).returncode == 0
    assert table(out)[2] == [["a_vs_b", "4", "2"], ["a_vs_c", "0", "0"]]
    # the table of another BAM type is another table
    proc = run_cli("idr", "--type", "sorted_unique", "--pair", "a_vs_b", "--idr", result, "--out", out)
    assert proc.returncode == 1 and "another table" in proc.stderr
    broken = write_gz(tmp_path / "b.idr.txt.gz", "chr1\t1\t2\t.\tx\t.\n")
    proc = run_cli("idr", "--type", "sorted", "--pair", "a_vs_d", "--idr", broken, "--out", out)
    assert proc.returncode == 1 and "b.idr.txt.gz:1: no scaled IDR in column 5" in proc.stderr
    proc = run_cli("idr", "--type", "sorted", "--pair", "a_vs_d", "--out", out)
    assert proc.returncode == 1 and "--pair and --idr" in proc.stderr
    assert table(out)[2] == [["a_vs_b", "4", "2"], ["a_vs_c", "0", "0"]]


# --------------------------------------------------------------------------- #
# the shells of the rules of peakqc.smk
# --------------------------------------------------------------------------- #

smk_utils = pytest.importorskip("snakemake.utils")

# a BAM of the fake samtools is a text file with one read per line: chromosome and position
FAKE_SAMTOOLS = r"""#!/usr/bin/env bash
echo "samtools $*" >> "$FAKE_CALLS"
cmd=$1; shift
case "$cmd" in
    view)
        count=""; bed=""
        while [[ $# -gt 1 ]]; do
            case "$1" in -c) count=1; shift ;; -L) bed=$2; shift 2 ;; *) shift ;; esac
        done
        if [[ -n "$bed" ]]; then
            awk -F'\t' 'NR==FNR{c[NR]=$1; s[NR]=$2; e[NR]=$3; n=NR; next}
                {for (i=1; i<=n; i++) if ($1==c[i] && $2>=s[i] && $2<e[i]) {k++; break}} END{print k+0}' "$bed" "$1"
        elif [[ -n "$count" ]]; then wc -l < "$1"
        else cat "$1"; fi ;;
    flagstat) echo "$(wc -l < "$1") + 0 in total (QC-passed reads + QC-failed reads)" ;;
    idxstats) printf 'chr1\t1000\t%s\t0\n' "$(wc -l < "$1")" ;;
    stats) echo "# This file was produced by samtools stats" ;;
    *) exit 2 ;;
esac
"""

# records its arguments; FAKE_FAIL=<tool> lets that tool fail, with the message FAKE_FAIL_MSG;
# FAKE_SILENT=<tool> lets it end with a message, no output and exit status 0
FAKE_TOOL = r"""#!/usr/bin/env bash
tool=$(basename "$0")
echo "$tool $*" >> "$FAKE_CALLS"
if [[ "${FAKE_FAIL:-}" == "$tool" ]]; then echo "$tool: ${FAKE_FAIL_MSG:-boom}" >&2; exit 1; fi
if [[ "${FAKE_SILENT:-}" == "$tool" ]]; then echo "$tool: -sizes not recognized" >&2; exit 0; fi
case "$tool" in
    preseq)
        while [[ $# -gt 0 ]]; do case "$1" in -o) out=$2; shift 2 ;; *) shift ;; esac; done
        printf 'TOTAL_READS\tEXPECTED_DISTINCT\tLOWER_0.95CI\tUPPER_0.95CI\n0\t0\t0\t0\n' > "$out" ;;
    run_spp.R)
        for a in "$@"; do case "$a" in -savp=*) : > "${a#-savp=}" ;; -out=*) out=${a#-out=} ;; -c=*) bam=${a#-c=} ;; esac; done
        printf '%s\t10\t150\t0.5\t35\t0.4\t1500\t0.1\t1.2\t1.1\t1\n' "$(basename "$bam")" >> "$out" ;;
    bamCoverage)
        while [[ $# -gt 0 ]]; do case "$1" in -o) out=$2; shift 2 ;; *) shift ;; esac; done
        echo bigwig > "$out" ;;
    plotFingerprint)
        while [[ $# -gt 0 ]]; do
            case "$1" in --outRawCounts) raw=$2; shift 2 ;; --outQualityMetrics) met=$2; shift 2 ;;
                --plotFile) pdf=$2; shift 2 ;; *) shift ;; esac
        done
        echo "#plotFingerprint --outRawCounts" > "$raw"; echo "Sample" > "$met"; echo pdf > "$pdf" ;;
    multiBamSummary)
        while [[ $# -gt 0 ]]; do case "$1" in --outFileName) out=$2; shift 2 ;; *) shift ;; esac; done
        echo npz > "$out" ;;
    plotCorrelation)
        while [[ $# -gt 0 ]]; do
            case "$1" in --plotFile) pdf=$2; shift 2 ;; --outFileCorMatrix) tab=$2; shift 2 ;; *) shift ;; esac
        done
        # deepTools 4 writes the matrix without the comment line that deepTools 3 put first
        if [[ -n "${FAKE_CORR_HEADER:-}" ]]; then echo "#plotCorrelation --outFileCorMatrix" > "$tab"; else : > "$tab"; fi
        printf "\t'A_ip1'\t'A_in1'\n'A_ip1'\t1.0000\t0.5000\n'A_in1'\t0.5000\t1.0000\n" >> "$tab"; echo pdf > "$pdf" ;;
    computeMatrix)
        while [[ $# -gt 0 ]]; do case "$1" in -R) cp "$2" "$FAKE_GENES"; shift 2 ;; -o) out=$2; shift 2 ;; *) shift ;; esac; done
        echo matrix > "$out" ;;
    plotProfile)
        while [[ $# -gt 0 ]]; do case "$1" in -o) pdf=$2; shift 2 ;; --outFileNameData) tab=$2; shift 2 ;; *) shift ;; esac; done
        echo "bin labels" > "$tab"; echo pdf > "$pdf" ;;
    annotatePeaks.pl)
        echo "cwd $(basename "$PWD") $(ls | sort | tr '\n' ' ')" >> "$FAKE_CALLS"
        : > 0.123.tmp
        printf 'PeakID (cmd=annotatePeaks.pl)\tChr\tStart\tEnd\tStrand\tPeak Score\tFocus Ratio/Region Size\tAnnotation\n'
        awk -F'\t' 'BEGIN{OFS="\t"} {print $4, $1, $2, $3, "+", $5, "NA", "Intergenic"}' "$1" ;;
    multiqc)
        echo "cwd $PWD" >> "$FAKE_CALLS"
        # what MultiQC would read: name, the file a link points to, number of lines and the
        # line MultiQC takes the name of a MACS run from (the first line of any other file)
        for f in $(find . -mindepth 1 | sort); do
            if [[ ! -e "$f" ]]; then echo "broken ${f#./}" >> "$FAKE_CALLS"; continue; fi
            if [[ -d "$f" ]]; then echo "directory ${f#./}" >> "$FAKE_CALLS"; continue; fi
            if [[ -L "$f" ]]; then to=$(readlink -f "$f"); else to=copy; fi
            printf 'found %s\t%s\t%s\t%s\n' "${f#./}" "$to" "$(wc -l < "$f")" "$(grep -m 1 '^# name = ' "$f" || head -n 1 "$f")" >> "$FAKE_CALLS"
        done
        # as MultiQC 1.35 names its files: a title is put in front of the name of the report
        # unless a name is given, the last name wins; the data is multiqc_data without title
        # and name, otherwise it is named after the report unless data_dir_name is set
        title=""; name=""; data=""
        while [[ $# -gt 0 ]]; do
            case "$1" in -o) out=$2; shift 2 ;; -i|--title) title=$2; shift 2 ;; -n|--filename) name=$2; shift 2 ;;
                --cl-config) case "$2" in data_dir_name:*) data=${2#data_dir_name: } ;; esac; shift 2 ;; *) shift ;; esac
        done
        if [[ -z "$data" ]]; then if [[ -z "$name$title" ]]; then data=multiqc_data; else data=x; fi; fi
        if [[ -z "$name" ]]; then name=${title:+${title}_}multiqc_report.html; fi
        if [[ "$data" == x ]]; then data=${name%.html}_data; fi
        echo "fake multiqc" >&2; echo report > "$out/$name"; echo data > "$out/$data.zip" ;;
esac
"""

QCTYPE = "sorted_unique_dedup"
COMBO = "map/macs3"


class Files(SimpleNamespace):
    """The named files of a rule; formatted as a whole they are the list of all of them."""

    def __str__(self):
        return " ".join(str(v) for v in vars(self).values() if v)


def _shell(rule):
    """The shell of a rule: the string literals that follow its 'shell:'."""
    text = (ROOT / "workflows" / "peakqc.smk").read_text()
    lines = []
    for line in text.split(f"rule {rule}:")[1].split("shell:")[1].splitlines():
        if not line.strip().startswith('"'):
            break
        lines.append(line.strip())
    return ast.literal_eval("(" + " ".join(lines) + ")")


def _run(tmp_path, rule, env=None, **fmt):
    """Run the shell of a rule in tmp_path, returns (process, list of the tool calls)."""
    bindir = tmp_path / "bin"
    bindir.mkdir(exist_ok=True)
    for tool in ("samtools", "preseq", "run_spp.R", "bamCoverage", "plotFingerprint", "multiBamSummary",
                 "plotCorrelation", "computeMatrix", "plotProfile", "annotatePeaks.pl", "multiqc"):
        (bindir / tool).write_text(FAKE_SAMTOOLS if tool == "samtools" else FAKE_TOOL)
        (bindir / tool).chmod(0o755)
    # the header of the workflow creates TMP, Snakemake the directories of outputs and log
    (tmp_path / "TMP").mkdir(exist_ok=True)
    for files in (fmt.get("output"), fmt.get("log")):
        for path in (vars(files).values() if isinstance(files, SimpleNamespace) else [files]):
            if path:
                (tmp_path / path).parent.mkdir(parents=True, exist_ok=True)
    fmt.setdefault("threads", 2)
    cmd = smk_utils.format(_shell(rule), **fmt)
    calls = tmp_path / "calls.txt"
    runenv = dict(os.environ, FAKE_CALLS=str(calls), FAKE_GENES=str(tmp_path / "genes_seen.bed"), **(env or {}))
    runenv["PATH"] = str(bindir) + os.pathsep + os.path.dirname(sys.executable) + os.pathsep + runenv["PATH"]
    # Snakemake runs the shell of a rule in bash strict mode
    proc = subprocess.run(["bash", "-c", "set -euo pipefail; " + cmd], cwd=tmp_path, env=runenv,
                          capture_output=True, text=True, timeout=120)
    return proc, (calls.read_text().splitlines() if calls.exists() else [])


def _bam(tmp_path, sample, reads, stype=QCTYPE):
    """A BAM of the fake samtools with the given (chromosome, position) reads."""
    path = tmp_path / f"PEAKS/{COMBO}/FILTERED/{sample}_mapped_{stype}.bam"
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("".join(f"{c}\t{p}\n" for c, p in reads))
    return str(path.relative_to(tmp_path))


def _peaks(tmp_path, sample, intervals):
    path = tmp_path / f"PEAKS/{COMBO}/{sample}_peak_{QCTYPE}.bed.gz"
    write_gz(path, "".join(f"{c}\t{s}\t{e}\tp{i}\t250\t.\t8.1\t30.2\t27.5\t4\n" for i, (c, s, e) in enumerate(intervals)))
    return str(path.relative_to(tmp_path))


def _leftovers(tmp_path):
    return sorted(x.name for x in (tmp_path / "TMP").iterdir())


def test_rule_samtools_writes_the_three_files(tmp_path):
    bam = _bam(tmp_path, "A/ip1", [("chr1", 5)] * 3)
    out = Files(flagstat=f"QC/PEAKS/{COMBO}/A/ip1_{QCTYPE}.flagstat", idxstats=f"QC/PEAKS/{COMBO}/A/ip1_{QCTYPE}.idxstats",
                stats=f"QC/PEAKS/{COMBO}/A/ip1_{QCTYPE}.stats")
    proc, calls = _run(tmp_path, "PeakQC_samtools", input=Files(bam=bam, bai=bam + ".bai"), output=out,
                       log=f"LOGS/{COMBO}/A/ip1/PEAKS/macs3/peakqc_samtools.log")
    assert proc.returncode == 0, proc.stderr
    assert calls == [f"samtools flagstat {bam}", f"samtools idxstats {bam}", f"samtools stats {bam}"]
    assert (tmp_path / out.flagstat).read_text().startswith("3 + 0 in total")
    assert (tmp_path / out.idxstats).read_text() == "chr1\t1000\t3\t0\n"
    assert "samtools stats" in (tmp_path / out.stats).read_text()


@pytest.mark.parametrize("paired,ppara", [("", ""), ("-P", ""), ("-P", "-seg_len 1000000000")])
def test_rule_preseq(tmp_path, paired, ppara):
    """The tool option PRESEQ is part of the call: preseq -P counts a pair only if its mates
    are within -seg_len (5000) of each other, spliced or long-range pairs need more."""
    bam = _bam(tmp_path, "A/ip1", [("chr1", 5)] * 3, stype="sorted_unique")
    out = Files(lc=f"QC/PEAKS/{COMBO}/A/ip1.lc_extrap.txt")
    log = f"LOGS/{COMBO}/A/ip1/PEAKS/macs3/peakqc_preseq.log"
    proc, calls = _run(tmp_path, "PeakQC_preseq", input=Files(bam=bam), output=out,
                       params=Files(paired=paired, ppara=ppara), log=log)
    assert proc.returncode == 0, proc.stderr
    assert calls == [" ".join(f"preseq lc_extrap -B {paired} -o {out.lc} {ppara} {bam}".split())]
    assert (tmp_path / out.lc).read_text().startswith("TOTAL_READS\tEXPECTED_DISTINCT")


# what preseq 3.2.0 prints when it has read the library and cannot extrapolate from its duplicate
# counts: a library of 0 to 5000 reads, one whose approximation has defects, one in which most
# positions are seen twice
PRESEQ_DATA_MESSAGES = [
    "ERROR:\tmax count before zero is less than min required count (4) duplicates removed",
    "ERROR:\ttoo many defects in the approximation, consider running in defect mode",
    "ERROR:\tSaturation expected at double initial sample size. Unable to extrapolate",
]
# and when it does not get that far: arguments it cannot read, mates of a pair further apart
# than -seg_len
PRESEQ_OTHER_MESSAGES = [
    "boom",
    "ERROR:\tcannot open file: -bogus",
    "ERROR:\tInvalid argument [x] to option [-l, -seg_len]",
    "ERROR:\treads unsorted in: x.bam\nprev = \tchr1\t288916\t289029\tFRAG:r1\t0\t+\nIncrease seg_len if in paired end mode",
]


def _preseq_failure(tmp_path, message):
    bam = _bam(tmp_path, "A/ip1", [("chr1", 5)] * 3, stype="sorted_unique")
    out = Files(lc=f"QC/PEAKS/{COMBO}/A/ip1.lc_extrap.txt")
    log = f"LOGS/{COMBO}/A/ip1/PEAKS/macs3/peakqc_preseq.log"
    proc, calls = _run(tmp_path, "PeakQC_preseq", env={"FAKE_FAIL": "preseq", "FAKE_FAIL_MSG": message},
                       input=Files(bam=bam), output=out, params=Files(paired="", ppara=""), log=log)
    assert len(calls) == 1
    return proc, bam, tmp_path / out.lc, (tmp_path / log).read_text()


@pytest.mark.parametrize("message", PRESEQ_DATA_MESSAGES)
def test_rule_preseq_failure_for_the_data_gives_an_empty_file(tmp_path, message):
    """preseq stops on a library it cannot extrapolate from. That says something about the
    library, not about the run: an empty file and a line in the log."""
    proc, bam, lc, text = _preseq_failure(tmp_path, message)
    assert proc.returncode == 0, proc.stderr
    assert lc.read_text() == ""
    assert message in text and f"preseq lc_extrap failed for {bam}, writing an empty file" in text


@pytest.mark.parametrize("message", PRESEQ_OTHER_MESSAGES)
def test_rule_preseq_other_failure_fails_the_rule(tmp_path, message):
    """Any other failure, e.g. a wrong argument in the tool option PRESEQ, gave an empty file
    for every sample and a run without error."""
    proc, bam, lc, text = _preseq_failure(tmp_path, message)
    assert proc.returncode == 1
    error = f"ERROR: preseq lc_extrap failed for {bam}"
    assert error in proc.stderr and "tool option PRESEQ" in proc.stderr
    # the message of the tool and the error are in the log
    assert message in text and error in text and "writing an empty file" not in text
    assert not lc.exists() or lc.read_text() != ""


def test_rule_crosscorr(tmp_path):
    bam = _bam(tmp_path, "A/ip1", [("chr1", 5)] * 3)
    out = Files(spp=f"QC/PEAKS/{COMBO}/A/ip1_{QCTYPE}.spp.out", pdf=f"QC/PEAKS/{COMBO}/A/ip1_{QCTYPE}.spp.pdf")
    log = f"LOGS/{COMBO}/A/ip1/PEAKS/macs3/peakqc_crosscorr.log"
    proc, calls = _run(tmp_path, "PeakQC_crosscorr", input=Files(bam=bam), output=out,
                       params=Files(cpara="-s=-100:5:600"), log=log)
    assert proc.returncode == 0, proc.stderr
    assert calls[-1] == f"run_spp.R -c={bam} -savp={out.pdf} -out={out.spp} -tmpdir=TMP -s=-100:5:600"
    # one line of 11 fields per sample
    lines = (tmp_path / out.spp).read_text().splitlines()
    assert len(lines) == 1 and len(lines[0].split("\t")) == 11


# what run_spp.R of phantompeakqualtools 1.2.2 ends with on a library it cannot work with: 17 to
# 500 reads, one or two reads or reads of one strand only, no read it accepts
SPP_DATA_MESSAGES = [
    "Error in if ((crosscorr$rel.phantom.coeff >= 0) & (crosscorr$rel.phantom.coeff <  : \n"
    "  missing value where TRUE/FALSE needed\nExecution halted",
    "Error in if ((crosscorr$rel.phantom.coeff >= 0) & (crosscorr$rel.phantom.coeff <  : \n"
    "  argument is of length zero\nExecution halted",
    "Error in read.table(bam2align.filename, nrows = 500) : \n  no lines available in input\n"
    "Calls: read.align -> read.table\nExecution halted",
]
# and on arguments it cannot read
SPP_OTHER_MESSAGES = [
    "boom",
    "Error in parse.arguments(args) : Illegal argument -bogus=1\nExecution halted",
    "Error in parse.arguments(args) : \n  Strand shift limits must be specified as -s=sepmin:sepbin:sepmax\n"
    "Execution halted",
]


def _crosscorr_failure(tmp_path, message):
    bam = _bam(tmp_path, "A/ip1", [("chr1", 5)] * 3)
    out = Files(spp=f"QC/PEAKS/{COMBO}/A/ip1_{QCTYPE}.spp.out", pdf=f"QC/PEAKS/{COMBO}/A/ip1_{QCTYPE}.spp.pdf")
    log = f"LOGS/{COMBO}/A/ip1/PEAKS/macs3/peakqc_crosscorr.log"
    # what a run that stopped half way left behind
    for path in vars(out).values():
        (tmp_path / path).parent.mkdir(parents=True, exist_ok=True)
        (tmp_path / path).write_text("half written")
    proc, calls = _run(tmp_path, "PeakQC_crosscorr", env={"FAKE_FAIL": "run_spp.R", "FAKE_FAIL_MSG": message},
                       input=Files(bam=bam), output=out, params=Files(cpara=""), log=log)
    assert len([x for x in calls if x.startswith("run_spp.R")]) == 1
    return proc, bam, [tmp_path / x for x in vars(out).values()], (tmp_path / log).read_text()


@pytest.mark.parametrize("message", SPP_DATA_MESSAGES)
def test_rule_crosscorr_failure_for_the_data_gives_empty_files(tmp_path, message):
    """Run_spp.R stops on a library it cannot work with (a handful of reads, reads of one
    strand only). As for preseq the files are written empty and the log says so, the run
    goes on to the report."""
    proc, bam, outputs, text = _crosscorr_failure(tmp_path, message)
    assert proc.returncode == 0, proc.stderr
    assert [x.read_text() for x in outputs] == ["", ""]
    assert message in text and f"run_spp.R failed for {bam}, writing empty files" in text


@pytest.mark.parametrize("message", SPP_OTHER_MESSAGES)
def test_rule_crosscorr_other_failure_fails_the_rule(tmp_path, message):
    """A wrong argument in the tool option CROSSCORR gave empty files for every sample, a run
    without error and a report without cross-correlation."""
    proc, bam, outputs, text = _crosscorr_failure(tmp_path, message)
    assert proc.returncode == 1
    error = f"ERROR: run_spp.R failed for {bam}"
    assert error in proc.stderr and "tool option CROSSCORR" in proc.stderr
    assert message in text and error in text and "writing empty files" not in text
    assert "" not in [x.read_text() for x in outputs]


@pytest.mark.parametrize("rule,outputs,tool", [
    ("PeakQC_crosscorr", {"spp": "spp.out", "pdf": "spp.pdf"}, "run_spp.R"),
    ("PeakQC_bigwig", {"bw": "bw"}, "bamCoverage"),
])
def test_rules_per_sample_skip_a_bam_without_reads(tmp_path, rule, outputs, tool):
    bam = _bam(tmp_path, "A/ip1", [])
    out = Files(**{k: f"QC/PEAKS/{COMBO}/A/ip1_{QCTYPE}.{v}" for k, v in outputs.items()})
    log = f"LOGS/{COMBO}/A/ip1/PEAKS/macs3/peakqc.log"
    proc, calls = _run(tmp_path, rule, input=Files(bam=bam, bai=bam + ".bai"), output=out,
                       params=Files(cpara="", pext=""), log=log)
    assert proc.returncode == 0, proc.stderr
    assert not [x for x in calls if x.startswith(tool)]
    for path in vars(out).values():
        assert (tmp_path / path).read_text() == ""
    assert (tmp_path / log).read_text() == f"File {bam} empty\n"


@pytest.mark.parametrize("extend", ["", "--extendReads"])
def test_rule_bigwig(tmp_path, extend):
    bam = _bam(tmp_path, "A/ip1", [("chr1", 5)])
    out = Files(bw=f"QC/PEAKS/{COMBO}/A/ip1_{QCTYPE}.bw")
    proc, calls = _run(tmp_path, "PeakQC_bigwig", input=Files(bam=bam, bai=bam + ".bai"), output=out,
                       params=Files(pext=extend), log=f"LOGS/{COMBO}/A/ip1/PEAKS/macs3/peakqc_bigwig.log", threads=3)
    assert proc.returncode == 0, proc.stderr
    assert calls[-1] == " ".join(f"bamCoverage -b {bam} -o {out.bw} --normalizeUsing CPM {extend} -p 3".split())
    assert (tmp_path / out.bw).read_text() == "bigwig\n"


def _fingerprint(tmp_path, reads, **kwargs):
    samples = ["A/ip1", "A/in1", "B/ip1"]
    bams = [_bam(tmp_path, s, r) for s, r in zip(samples, reads)]
    out = Files(raw=f"QC/PEAKS/{COMBO}/fingerprint_{QCTYPE}.raw.txt", metrics=f"QC/PEAKS/{COMBO}/fingerprint_{QCTYPE}.qcmetrics.txt",
                pdf=f"QC/PEAKS/{COMBO}/fingerprint_{QCTYPE}.pdf")
    log = f"LOGS/{COMBO}/PEAKS/macs3/peakqc_fingerprint.log"
    params = Files(labels="A_ip1 A_in1 B_ip1", pext=kwargs.get("extend", ""), fpara=kwargs.get("fpara", ""))
    proc, calls = _run(tmp_path, "PeakQC_fingerprint", input=Files(bams=" ".join(bams), bais=""), output=out,
                       params=params, log=log)
    return proc, [x for x in calls if not x.startswith("samtools")], bams, out, (tmp_path / log).read_text()


def test_rule_fingerprint_is_one_call_for_all_samples(tmp_path):
    proc, calls, bams, out, log = _fingerprint(tmp_path, [[("chr1", 1)]] * 3, extend="--extendReads", fpara="--skipZeros")
    assert proc.returncode == 0, proc.stderr
    assert calls == [
        f"plotFingerprint -b {' '.join(bams)} --labels A_ip1 A_in1 B_ip1 --outRawCounts {out.raw} "
        f"--outQualityMetrics {out.metrics} --plotFile {out.pdf} --extendReads -p 2 --skipZeros"]
    assert log == ""


def test_rule_fingerprint_leaves_out_a_bam_without_reads(tmp_path):
    """The label of a sample stays with its BAM when another one is left out."""
    proc, calls, bams, out, log = _fingerprint(tmp_path, [[("chr1", 1)], [], [("chr1", 1)]])
    assert proc.returncode == 0, proc.stderr
    assert calls == [
        f"plotFingerprint -b {bams[0]} {bams[2]} --labels A_ip1 B_ip1 --outRawCounts {out.raw} "
        f"--outQualityMetrics {out.metrics} --plotFile {out.pdf} -p 2"]
    assert log == f"File {bams[1]} empty, left out\n"


def test_rule_fingerprint_without_any_read(tmp_path):
    proc, calls, bams, out, log = _fingerprint(tmp_path, [[], [], []])
    assert proc.returncode == 0, proc.stderr
    assert calls == []
    assert [(tmp_path / x).read_text() for x in vars(out).values()] == ["", "", ""]
    assert log.endswith("no BAM with reads, nothing to plot\n")


def _correlation(tmp_path, reads, cpara="", ppara="", env=None):
    samples = ["A/ip1", "A/in1", "B/ip1"]
    bams = [_bam(tmp_path, s, r) for s, r in zip(samples, reads)]
    out = Files(npz=f"QC/PEAKS/{COMBO}/correlation_{QCTYPE}.npz", tab=f"QC/PEAKS/{COMBO}/correlation_{QCTYPE}.tab",
                pdf=f"QC/PEAKS/{COMBO}/correlation_{QCTYPE}.pdf")
    log = f"LOGS/{COMBO}/PEAKS/macs3/peakqc_correlation.log"
    proc, calls = _run(tmp_path, "PeakQC_correlation", env=env, input=Files(bams=" ".join(bams), bais=""), output=out,
                       params=Files(labels="A_ip1 A_in1 B_ip1", cpara=cpara, ppara=ppara), log=log)
    return proc, [x for x in calls if not x.startswith("samtools")], bams, out, (tmp_path / log).read_text()


def test_rule_correlation_counts_once_and_plots_the_heatmap(tmp_path):
    proc, calls, bams, out, log = _correlation(tmp_path, [[("chr1", 1)]] * 3, cpara="--binSize 500",
                                               ppara="--corMethod pearson")
    assert proc.returncode == 0, proc.stderr
    # the tool option of the plot follows the defaults, the later --corMethod wins
    assert calls == [
        f"multiBamSummary bins --bamfiles {' '.join(bams)} --labels A_ip1 A_in1 B_ip1 --outFileName {out.npz} "
        "-p 2 --binSize 500",
        f"plotCorrelation --corData {out.npz} --corMethod spearman --whatToPlot heatmap --plotNumbers --skipZeros "
        f"--plotFile {out.pdf} --outFileCorMatrix {out.tab} --corMethod pearson"]
    assert (tmp_path / out.tab).read_text() == CORRMATRIX
    assert not (tmp_path / (out.tab + ".tmp")).exists()
    assert log == ""


CORRMATRIX = "#plotCorrelation --outFileCorMatrix\n\t'A_ip1'\t'A_in1'\n'A_ip1'\t1.0000\t0.5000\n'A_in1'\t0.5000\t1.0000\n"


def test_rule_correlation_matrix_starts_with_the_line_multiqc_looks_for(tmp_path):
    """MultiQC finds the matrix by its first line, '#plotCorrelation --outFileCorMatrix'.
    deepTools 4 no longer writes it, so the rule adds it, and only if it is missing."""
    proc, calls, bams, out, log = _correlation(tmp_path, [[("chr1", 1)]] * 3, env={"FAKE_CORR_HEADER": "1"})
    assert proc.returncode == 0, proc.stderr
    assert (tmp_path / out.tab).read_text() == CORRMATRIX
    assert log == ""


def test_rule_correlation_without_a_defined_correlation(tmp_path):
    """BAMs with a handful of reads share no bin with a count, the correlation is not a number
    and plotCorrelation stops while clustering: no heatmap, but no failing rule."""
    msg = "ValueError: The condensed distance matrix must contain only finite values."
    proc, calls, bams, out, log = _correlation(tmp_path, [[("chr1", 1)]] * 3,
                                               env={"FAKE_FAIL": "plotCorrelation", "FAKE_FAIL_MSG": msg})
    assert proc.returncode == 0, proc.stderr
    assert len(calls) == 2
    assert (tmp_path / out.npz).read_text() == "npz\n"
    assert (tmp_path / out.tab).read_text() == "" and (tmp_path / out.pdf).read_text() == ""
    assert msg in log and log.endswith("correlation is not defined for these BAMs (too few reads), no heatmap\n")


def test_rule_correlation_leaves_out_a_bam_without_reads(tmp_path):
    """The label of a sample stays with its BAM when another one is left out."""
    proc, calls, bams, out, log = _correlation(tmp_path, [[("chr1", 1)], [], [("chr1", 1)]])
    assert proc.returncode == 0, proc.stderr
    assert calls[0] == (f"multiBamSummary bins --bamfiles {bams[0]} {bams[2]} --labels A_ip1 B_ip1 "
                        f"--outFileName {out.npz} -p 2")
    assert len(calls) == 2 and calls[1].startswith(f"plotCorrelation --corData {out.npz} ")
    assert log == f"File {bams[1]} empty, left out\n"


@pytest.mark.parametrize("reads", [[[], [], []], [[], [("chr1", 1)], []]])
def test_rule_correlation_needs_two_bams_with_reads(tmp_path, reads):
    """Nothing to correlate is no error: empty files and one line in the log."""
    proc, calls, bams, out, log = _correlation(tmp_path, reads)
    assert proc.returncode == 0, proc.stderr
    assert calls == []
    assert [(tmp_path / x).read_text() for x in vars(out).values()] == ["", "", ""]
    assert log.endswith("fewer than two BAMs with reads, no correlation\n")
    assert log.count("\n") == 1 + sum(1 for x in reads if not x)


@pytest.mark.parametrize("tool", ["multiBamSummary", "plotCorrelation"])
def test_rule_correlation_tool_failure_fails_the_rule(tmp_path, tool):
    """A tool that stops on BAMs with reads is an error (e.g. a wrong argument in the tool option)."""
    proc, calls, bams, out, log = _correlation(tmp_path, [[("chr1", 1)]] * 3, env={"FAKE_FAIL": tool})
    assert proc.returncode != 0 and f"{tool}: boom" in log


GTF = (
    "#!genome-build test\n"
    'chr1\tsrc\tgene\t101\t200\t.\t+\t.\tgene_id "g1";\n'
    'chr1\tsrc\texon\t101\t200\t.\t+\t.\tgene_id "g1"; transcript_id "t1";\n'
    'chr2\tsrc\tgene\t11\t50\t.\t-\t.\tgene_id "g2";\n'
    'chr2\tsrc\tgene\t500\t900\t.\t.\t.\tgene_id "g3";\n'
)


def _profile(tmp_path, bigwigs, annotation, ppara=""):
    samples = ["A/ip1", "A/in1", "B/ip1"]
    files = []
    for sample, content in zip(samples, bigwigs):
        path = tmp_path / f"QC/PEAKS/{COMBO}/{sample}_{QCTYPE}.bw"
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(content)
        files.append(str(path.relative_to(tmp_path)))
    out = Files(mat=f"QC/PEAKS/{COMBO}/profile_{QCTYPE}.mat.gz", tab=f"QC/PEAKS/{COMBO}/profile_{QCTYPE}.tab",
                pdf=f"QC/PEAKS/{COMBO}/profile_{QCTYPE}.pdf")
    log = f"LOGS/{COMBO}/PEAKS/macs3/peakqc_profile.log"
    proc, calls = _run(tmp_path, "PeakQC_profile", input=Files(bw=" ".join(files)), output=out,
                       params=Files(anno=str(annotation), labels="A_ip1 A_in1 B_ip1", ppara=ppara), log=log)
    return proc, calls, files, out, (tmp_path / log).read_text()


@pytest.mark.parametrize("gz", [True, False])
def test_rule_profile_runs_over_the_genes_of_the_annotation(tmp_path, gz):
    """The regions are the gene lines of the annotation, GTF or GFF, gzipped or not; a signal
    track of a BAM without reads is an empty file and is left out."""
    annotation = write_gz(tmp_path / "anno.gtf.gz", GTF) if gz else tmp_path / "anno.gff"
    if not gz:
        annotation.write_text(GTF.replace('gene_id "g', "ID=g").replace('";', ";"))
    proc, calls, files, out, log = _profile(tmp_path, ["bw", "", "bw"], annotation, ppara="-b 500 -a 500")
    assert proc.returncode == 0, proc.stderr + log
    assert len(calls) == 2
    matrix = calls[0].split(" ")
    regions = matrix[matrix.index("-R") + 1]
    assert calls[0] == (f"computeMatrix scale-regions -S {files[0]} {files[2]} -R {regions} --samplesLabel A_ip1 B_ip1 "
                        f"-o {out.mat} -p 2 -b 500 -a 500")
    assert calls[1] == f"plotProfile -m {out.mat} -o {out.pdf} --outFileNameData {out.tab} --regionsLabel genes"
    # BED of the genes: 0-based start, the strand of the gene
    genes = (tmp_path / "genes_seen.bed").read_text().splitlines()
    assert [x.split("\t") for x in genes] == [
        ["chr1", "100", "200", "gene_2", "0", "+"], ["chr2", "10", "50", "gene_4", "0", "-"],
        ["chr2", "499", "900", "gene_5", "0", "."]]
    assert (tmp_path / out.tab).read_text() == "bin labels\n"
    assert log == f"File {files[1]} empty, left out\n"
    # the regions were a temporary file
    assert regions.startswith("TMP/peakqc_profile.") and _leftovers(tmp_path) == []


@pytest.mark.parametrize("bigwigs,annotation", [(["", "", ""], GTF), (["bw", "bw", "bw"], GTF.replace("\tgene\t", "\tCDS\t"))])
def test_rule_profile_without_signal_or_genes_writes_empty_files(tmp_path, bigwigs, annotation):
    proc, calls, files, out, log = _profile(tmp_path, bigwigs, write_gz(tmp_path / "anno.gtf.gz", annotation))
    assert proc.returncode == 0, proc.stderr + log
    assert calls == []
    assert [(tmp_path / x).read_text() for x in vars(out).values()] == ["", "", ""]
    assert "nothing to plot" in log and _leftovers(tmp_path) == []


def _annotate(tmp_path, rule, pk, fmt="-gtf", apara="", env=None):
    annotation = write_gz(tmp_path / "GENOMES/anno.gtf.gz", GTF)
    (tmp_path / "GENOMES/genome.fa").write_text(">chr1\nACGT\n")
    name = "annotate" if rule == "PeakQC_annotate" else "annotate_consensus"
    out = Files(anno=f"QC/PEAKS/{COMBO}/{name}.annotatePeaks.txt")
    log = f"LOGS/{COMBO}/PEAKS/macs3/peakqc_{name}.log"
    fa = str(tmp_path / "GENOMES/genome.fa")
    proc, calls = _run(tmp_path, rule, env=env, input=Files(pk=pk, fa="GENOMES/genome.fa"), output=out,
                       params=Files(anno=str(annotation), fmt=fmt, fa=fa, apara=apara), log=log)
    return proc, calls, out, fa, (tmp_path / log).read_text()


@pytest.mark.parametrize("rule", ["PeakQC_annotate", "PeakQC_annotate_consensus"])
def test_rules_annotate_run_homer_on_unpacked_files(tmp_path, rule):
    """HOMER reads plain files and writes its temporary files into the working directory, so
    it runs in a directory of its own below TMP that is removed afterwards."""
    pk = _peaks(tmp_path, "A/ip1", [("chr1", 100, 200), ("chr2", 5, 9)])
    proc, calls, out, fa, log = _annotate(tmp_path, rule, pk, fmt="-gff3", apara="-gid")
    assert proc.returncode == 0, proc.stderr + log
    assert calls[0] == f"annotatePeaks.pl peaks.bed {fa} -gff3 annotation -gid"
    cwd = calls[1].split()
    assert cwd[1].startswith("peakqc_annotate.") and cwd[2:] == ["annotation", "peaks.bed"]
    lines = (tmp_path / out.anno).read_text().splitlines()
    assert lines[0].startswith("PeakID (cmd=") and [x.split("\t")[0] for x in lines[1:]] == ["p0", "p1"]
    assert _leftovers(tmp_path) == []
    # the table is what the tables of MultiQC read
    assert pqs.annotation_counts(tmp_path / out.anno) == {"Intergenic": 2}


@pytest.mark.parametrize("rule", ["PeakQC_annotate", "PeakQC_annotate_consensus"])
def test_rules_annotate_skip_a_sample_without_peaks(tmp_path, rule):
    pk = _peaks(tmp_path, "A/ip1", [])
    proc, calls, out, _, log = _annotate(tmp_path, rule, pk)
    assert proc.returncode == 0, proc.stderr + log
    assert calls == [] and (tmp_path / out.anno).read_text() == ""
    assert log == f"File {pk} empty\n"


@pytest.mark.parametrize("rule", ["PeakQC_annotate", "PeakQC_annotate_consensus"])
def test_rules_annotate_fail_with_homer(tmp_path, rule):
    pk = _peaks(tmp_path, "A/ip1", [("chr1", 100, 200)])
    proc, calls, out, _, log = _annotate(tmp_path, rule, pk, env={"FAKE_FAIL": "annotatePeaks.pl"})
    assert proc.returncode != 0
    assert "annotatePeaks.pl: boom" in log and _leftovers(tmp_path) == []


@pytest.mark.parametrize("rule", ["PeakQC_annotate", "PeakQC_annotate_consensus"])
def test_rules_annotate_fail_if_homer_writes_nothing(tmp_path, rule):
    """AnnotatePeaks.pl of HOMER 5.1 leaves an argument it does not know with a
    message, no output and exit status 0. The empty file was read as a sample without
    peaks: a row of zeros in the table next to a peak count above zero."""
    pk = _peaks(tmp_path, "A/ip1", [("chr1", 100, 200)])
    proc, calls, out, _, log = _annotate(tmp_path, rule, pk, apara="-sizes 200", env={"FAKE_SILENT": "annotatePeaks.pl"})
    assert proc.returncode == 1
    error = f"ERROR: annotatePeaks.pl wrote no annotation for {pk}"
    assert error in proc.stderr and error in log
    # the message of HOMER comes first
    assert log.index("-sizes not recognized") < log.index(error)
    assert _leftovers(tmp_path) == []


def _tables(tmp_path, with_annotation=True):
    """ip1 with reads and peaks, ip2 with reads and without peaks, B/ip1 of a BAM without reads."""
    samples = ["A/ip1", "A/ip2", "B/ip1"]
    bams = [
        _bam(tmp_path, "A/ip1", [("chr1", 100), ("chr1", 150), ("chr1", 200), ("chr2", 150)]),
        _bam(tmp_path, "A/ip2", [("chr1", 100)] * 3),
        _bam(tmp_path, "B/ip1", []),
    ]
    peaks = [_peaks(tmp_path, "A/ip1", [("chr1", 90, 200), ("chr3", 1, 5)]), _peaks(tmp_path, "A/ip2", []),
             _peaks(tmp_path, "B/ip1", [])]
    homer = []
    for sample, annotations in zip(samples, (["promoter-TSS (NM_1)", "Intergenic"], None, None)):
        path = tmp_path / f"QC/PEAKS/{COMBO}/{sample}_peak_{QCTYPE}.annotatePeaks.txt"
        path.parent.mkdir(parents=True, exist_ok=True)
        if annotations:
            write_homer(path, annotations)
        else:
            path.touch()
        homer.append(str(path.relative_to(tmp_path)))
    # the summary of the peak calls of the run (rule PeakSummary), all BAM types in one table
    summary = tmp_path / f"PEAKS/{COMBO}/peak_summary.tsv"
    summary.write_text(
        "sample\tbam_type\tcontrol\tfragments_ip\tfragments_control\tpeaks\tstatus\n"
        f"A/ip1\tsorted\tA/in1\t9\t5\t4\tcalled with control\n"
        f"A/ip1\t{QCTYPE}\tA/in1\t4\t3\t2\tcalled with control\n"
        f"A/ip2\t{QCTYPE}\tA/in.2\t3\t0\t0\tWARNING: called without control: the control has no fragments\n"
        f"B/ip1\t{QCTYPE}\tNA\t0\tNA\t0\tWARNING: not called: the IP has no fragments\n")
    out = Files(frip=f"QC/PEAKS/{COMBO}/frip_mqc.tsv", peakcount=f"QC/PEAKS/{COMBO}/peakcount_mqc.tsv",
                summary=f"QC/PEAKS/{COMBO}/peak_summary_mqc.tsv",
                anno=f"QC/PEAKS/{COMBO}/annotation_mqc.tsv" if with_annotation else "")
    log = f"LOGS/{COMBO}/PEAKS/macs3/peakqc_tables.log"
    proc, calls = _run(
        tmp_path, "PeakQC_tables",
        input=Files(bams=" ".join(bams), peaks=" ".join(peaks), homer=" ".join(homer) if with_annotation else "",
                    summary=str(summary.relative_to(tmp_path))),
        output=out, params=Files(bins=str(ROOT / "scripts"), labels="A_ip1 A_ip2 B_ip1", qctype=QCTYPE), log=log)
    return proc, calls, bams, out, (tmp_path / log).read_text()


def test_rule_tables(tmp_path):
    proc, calls, bams, out, log = _tables(tmp_path)
    assert proc.returncode == 0, proc.stderr + log
    assert log == ""
    # reads in peaks are counted with the peaks as regions, only for a sample with peaks
    counted = [x.split(" ") for x in calls if " -L " in x]
    assert len(counted) == 1 and counted[0][:4] == ["samtools", "view", "-c", "-L"] and counted[0][-1] == bams[0]
    assert [x for x in calls if " -L " not in x] == [f"samtools view -c {x}" for x in bams]
    header, columns, rows = table(tmp_path / out.frip)
    assert header[0] == "# id: 'peak_frip'"
    assert rows == [["A_ip1", "2", "4", "0.500000"], ["A_ip2", "0", "3", "0.000000"], ["B_ip1", "0", "0", "0.000000"]]
    assert table(tmp_path / out.peakcount)[2] == [["A_ip1", "2"], ["A_ip2", "0"], ["B_ip1", "0"]]
    _, columns, rows = table(tmp_path / out.anno)
    counts = [dict(zip(columns, x)) for x in rows]
    assert [x["sample"] for x in counts] == ["A_ip1", "A_ip2", "B_ip1"]
    # the rows of the annotation add up to the number of peaks
    assert [sum(int(v) for k, v in x.items() if k != "sample") for x in counts] == [2, 0, 0]
    assert counts[0]["promoter-TSS"] == "1" and counts[0]["Intergenic"] == "1"
    # the summary of the peak calls: the lines of the BAM type of the QC, samples by their label
    header, columns, rows = table(tmp_path / out.summary)
    assert header[0] == "# id: 'peak_summary'" and columns == ["sample", "control", "fragments_ip", "fragments_control", "peaks", "status"]
    assert rows == [["A_ip1", "A_in1", "4", "3", "2", "called with control"],
                    ["A_ip2", "A_in_2", "3", "0", "0", "WARNING: called without control: the control has no fragments"],
                    ["B_ip1", "NA", "0", "NA", "0", "WARNING: not called: the IP has no fragments"]]
    assert _leftovers(tmp_path) == []


def test_rule_tables_without_annotation(tmp_path):
    proc, calls, bams, out, log = _tables(tmp_path, with_annotation=False)
    assert proc.returncode == 0, proc.stderr + log
    assert len(table(tmp_path / out.frip)[2]) == 3 and len(table(tmp_path / out.peakcount)[2]) == 3
    assert sorted(x.name for x in (tmp_path / f"QC/PEAKS/{COMBO}").iterdir() if x.is_file()) == [
        "frip_mqc.tsv", "peak_summary_mqc.tsv", "peakcount_mqc.tsv"]


def test_rule_tables_start_from_scratch(tmp_path):
    """The rows of a run are added to the table, an older table must not survive."""
    stale = tmp_path / f"QC/PEAKS/{COMBO}/frip_mqc.tsv"
    stale.parent.mkdir(parents=True)
    stale.write_text("# id: 'peak_frip'\nsample\treads_in_peaks\treads_total\tfrip\nold\t1\t2\t0.500000\n")
    proc, calls, bams, out, log = _tables(tmp_path)
    assert proc.returncode == 0, proc.stderr + log
    assert [x[0] for x in table(tmp_path / out.frip)[2]] == ["A_ip1", "A_ip2", "B_ip1"]


MACS_XLS = ("# This file is generated by MACS version 3.1.0\n# Command line: callpeak -t ip.bam -n {name}\n"
            "# ARGUMENTS LIST:\n# name = {name}\n# format = BAM\n# total tags in treatment: 3\n\n"
            "chr\tstart\tend\tlength\tabs_summit\tpileup\t-log10(pvalue)\tfold_enrichment\t-log10(qvalue)\tname\n"
            "chr1\t1\t10\t10\t5\t3.0\t8.1\t4.2\t6.0\t{name}_peak_1\n")
# the files MultiQC reads for one sample: name of the input of the rule, what follows the path
# of the sample in the file name, and what follows the label in the directory MultiQC scans
MQC_SAMPLE_FILES = [("flagstat", f"_{QCTYPE}.flagstat", ".flagstat"), ("idxstats", f"_{QCTYPE}.idxstats", ".idxstats"),
                    ("stats", f"_{QCTYPE}.stats", ".stats"), ("spp", f"_{QCTYPE}.spp.out", ".spp.out"),
                    ("lc", ".lc_extrap.txt", ".lc_extrap.txt")]
MQC_RUN_FILES = ["frip_mqc.tsv", "peakcount_mqc.tsv", "peak_summary_mqc.tsv", f"fingerprint_{QCTYPE}.raw.txt", f"fingerprint_{QCTYPE}.qcmetrics.txt",
                 f"correlation_{QCTYPE}.tab"]


def _multiqc(tmp_path, samples=("A/ip1", "A/ip2", "A/in1"), ips=("A/ip1", "A/ip2"), idr_rows=("a_vs_b\t10\t4",),
             with_idr=True, xls=("A/ip1",), mpara="", env=None):
    """Run PeakQC_multiqc for the QC files of samples, of which ips are IP samples; MACS left a
    report for those of xls. Returns the process, the tool calls, what MultiQC found in its
    working directory ({name: (file a link points to or 'copy', lines, name line or first
    line)}), the outputs and the log."""
    from MONSDA.Params import peak_labels

    qcdir = tmp_path / f"QC/PEAKS/{COMBO}"
    files = {key: [] for key, _, _ in MQC_SAMPLE_FILES}
    for sample in samples:
        for key, suffix, _ in MQC_SAMPLE_FILES:
            path = qcdir / (sample + suffix)
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_text(f"{key} of {sample}\n")
            files[key].append(str(path.relative_to(tmp_path)))
    runqc = []
    for name in MQC_RUN_FILES:
        (qcdir / name).write_text(f"{name}\n")
        runqc.append(f"QC/PEAKS/{COMBO}/{name}")
    # files of the run that MultiQC has no use for are inputs of the rule as well
    other = []
    for name in [f"fingerprint_{QCTYPE}.pdf"] + [f"{x}_{QCTYPE}.bw" for x in samples]:
        (qcdir / name).write_text("binary\n")
        other.append(f"QC/PEAKS/{COMBO}/{name}")
    peaks = [_peaks(tmp_path, s, [("chr1", 0, 10)]) for s in ips]
    for sample in xls:
        (tmp_path / f"PEAKS/{COMBO}/{sample}_peak_{QCTYPE}_peaks.xls").write_text(
            MACS_XLS.format(name=f"{os.path.basename(sample)}_peak_{QCTYPE}"))
    idr = ""
    if with_idr:
        table = tmp_path / f"PEAKS/{COMBO}/IDR/idr_{QCTYPE}_mqc.tsv"
        table.parent.mkdir(parents=True, exist_ok=True)
        table.write_text(f"# id: 'peak_idr_{QCTYPE}'\npair\tpeaks_tested\tpeaks_passing_idr_0.05\n"
                         + "".join(x + "\n" for x in idr_rows))
        idr = str(table.relative_to(tmp_path))
    out = Files(html=f"QC/Multi/PEAKS/{COMBO}/multiqc_report.html")
    log = f"LOGS/{COMBO}/PEAKS/macs3/peakqc_multiqc.log"
    allqc = [x for key in files for x in files[key]] + runqc + other
    proc, calls = _run(
        tmp_path, "PeakQC_multiqc", env=env, output=out, wildcards=Files(combo=COMBO), log=log,
        input=Files(qc=" ".join(allqc), runqc=" ".join(runqc), peaks=" ".join(peaks), idr=idr,
                    **{key: " ".join(val) for key, val in files.items()}),
        params=Files(mpara=mpara, labels=" ".join(peak_labels(list(samples))), iplabels=" ".join(peak_labels(list(ips)))))
    found = {}
    for line in calls:
        if line.startswith("found "):
            name, to, lines, first = line[len("found "):].split("\t")
            found[name] = (to if to == "copy" else os.path.relpath(to, tmp_path), int(lines), first)
    return proc, calls, found, out, (tmp_path / log).read_text()


def _expected_scan(samples, xls, with_idr=True):
    """What MultiQC gets for samples (path, label), the reports of MACS of xls (path, label)."""
    expected = {}
    for sample, label in samples:
        for key, suffix, scanned in MQC_SAMPLE_FILES:
            expected[label + scanned] = (f"QC/PEAKS/{COMBO}/{sample}{suffix}", 1, f"{key} of {sample}")
    for name in MQC_RUN_FILES:
        expected[name] = (f"QC/PEAKS/{COMBO}/{name}", 1, name)
    for sample, label in xls:
        expected[f"{label}.macs_peaks.xls"] = ("copy", 9, f"# name = {label}")
    if with_idr:
        expected[f"idr_{QCTYPE}_mqc.tsv"] = (f"PEAKS/{COMBO}/IDR/idr_{QCTYPE}_mqc.tsv", 3, f"# id: 'peak_idr_{QCTYPE}'")
    return expected


def test_rule_multiqc_reads_links_to_its_inputs_named_by_the_label(tmp_path):
    """MultiQC gets a directory of its own that holds a link per input it has a use for. A file
    of a sample is named by the label there, which is how samtools, preseq and
    phantompeakqualtools get the name of the tables and of deepTools. MultiQC takes the name
    of a MACS run from the line "# name" of its report, the copy has the label in that line."""
    proc, calls, found, out, log = _multiqc(tmp_path, mpara="--title ChIP")
    assert proc.returncode == 0, proc.stderr + log
    assert calls[0] == (
        "multiqc -f --title ChIP --cl-config fn_clean_exts: ['.'] --cl-config fn_clean_trim: [] -m samtools -m preseq "
        "-m phantompeakqualtools -m deeptools -m macs2 -m custom_content -n multiqc_report.html "
        f"--cl-config data_dir_name: multiqc_data -k json -z -o {tmp_path}/QC/Multi/PEAKS/{COMBO} .")
    cwd = Path(calls[1][len("cwd "):])
    assert calls[1].startswith("cwd ") and cwd.parent == tmp_path / "TMP" and cwd.name.startswith("peakqc_multiqc.")
    assert [x for x in calls if x.startswith(("broken ", "directory "))] == []
    assert found == _expected_scan([("A/ip1", "A_ip1"), ("A/ip2", "A_ip2"), ("A/in1", "A_in1")], [("A/ip1", "A_ip1")])
    # the report of MACS itself is as it was
    assert (tmp_path / f"PEAKS/{COMBO}/A/ip1_peak_{QCTYPE}_peaks.xls").read_text() == MACS_XLS.format(name=f"ip1_peak_{QCTYPE}")
    assert (tmp_path / out.html).read_text() == "report\n"
    assert log == f"no report of MACS for PEAKS/{COMBO}/A/ip2_peak_{QCTYPE}.bed.gz\nfake multiqc\n"
    assert _leftovers(tmp_path) == []


def test_rule_multiqc_names_a_sample_by_its_label_in_every_file(tmp_path):
    """A sample named with "-" or "." had two names in the report, the label of the tables and
    the path of the sample for the modules that read the name from the file name."""
    samples = [("A/fnr-ip.1", "A_fnr_ip_1"), ("B.x/in-1", "B_x_in_1")]
    proc, calls, found, out, log = _multiqc(tmp_path, samples=[x[0] for x in samples], ips=["A/fnr-ip.1"],
                                            xls=["A/fnr-ip.1"], with_idr=False)
    assert proc.returncode == 0, proc.stderr + log
    assert found == _expected_scan(samples, samples[:1], with_idr=False)
    # MultiQC is told to end a name at the first dot and to trim nothing else
    assert {x.split(".")[0] for x in found if x not in MQC_RUN_FILES} == {"A_fnr_ip_1", "B_x_in_1"}


def test_rule_multiqc_reads_nothing_of_an_earlier_run(tmp_path):
    """MultiQC read the whole directory of the QC files: a sample of an earlier run in the same
    directory, excluded now, was still in the report."""
    qcdir = tmp_path / f"QC/PEAKS/{COMBO}"
    (qcdir / "A").mkdir(parents=True)
    (tmp_path / f"PEAKS/{COMBO}/A").mkdir(parents=True)
    stale = [qcdir / f"idr_{QCTYPE}_mqc.tsv", qcdir / "annotation_mqc.tsv", qcdir / "A" / f"ip3_peak_{QCTYPE}_peaks.xls",
             tmp_path / f"PEAKS/{COMBO}/A/ip3_peak_{QCTYPE}_peaks.xls"]
    stale += [qcdir / "A" / f"ip3{suffix}" for _, suffix, _ in MQC_SAMPLE_FILES]
    for path in stale:
        path.write_text("old\n")
    proc, calls, found, out, log = _multiqc(tmp_path, with_idr=False, xls=("A/ip1", "A/ip2"))
    assert proc.returncode == 0, proc.stderr + log
    assert found == _expected_scan([("A/ip1", "A_ip1"), ("A/ip2", "A_ip2"), ("A/in1", "A_in1")],
                                   [("A/ip1", "A_ip1"), ("A/ip2", "A_ip2")], with_idr=False)
    # the next run in the same directory is without ip2, its files are still there
    (tmp_path / "calls.txt").unlink()
    proc, calls, found, out, log = _multiqc(tmp_path, samples=("A/ip1", "A/in1"), ips=("A/ip1",), with_idr=False,
                                            xls=("A/ip1", "A/ip2"))
    assert proc.returncode == 0, proc.stderr + log
    assert (qcdir / "A" / f"ip2_{QCTYPE}.flagstat").exists()
    assert found == _expected_scan([("A/ip1", "A_ip1"), ("A/in1", "A_in1")], [("A/ip1", "A_ip1")], with_idr=False)
    assert _leftovers(tmp_path) == []


@pytest.mark.parametrize("mpara", ["", "--title ChIP_QC", "-i ChIP -n my_report.html", "--filename other"])
def test_rule_multiqc_report_keeps_its_name(tmp_path, mpara):
    """MultiQC puts a title in front of the file name of the report (ChIP_QC_multiqc_report.html)
    and names the data after it. The report is an output of the rule and a target of the run,
    so the rule sets both names after the tool option MULTI."""
    proc, calls, found, out, log = _multiqc(tmp_path, mpara=mpara)
    assert proc.returncode == 0, proc.stderr + log
    assert sorted(x.name for x in (tmp_path / out.html).parent.iterdir()) == ["multiqc_data.zip", "multiqc_report.html"]


def test_rule_multiqc_leaves_out_an_idr_table_without_pairs(tmp_path):
    proc, calls, found, out, log = _multiqc(tmp_path, idr_rows=())
    assert proc.returncode == 0, proc.stderr + log
    assert [x for x in found if x.startswith("idr_")] == []
    assert f"no pair in PEAKS/{COMBO}/IDR/idr_{QCTYPE}_mqc.tsv, left out" in log


def test_rule_multiqc_failure_fails_the_rule(tmp_path):
    proc, calls, found, out, log = _multiqc(tmp_path, env={"FAKE_FAIL": "multiqc"})
    assert proc.returncode != 0 and "multiqc: boom" in log
    assert not (tmp_path / out.html).exists()
    assert _leftovers(tmp_path) == []


def test_multiqc_rule_takes_its_files_from_the_samples_of_the_run():
    """The inputs MultiQC gets a link for are built from the samples of the run, in the order
    of the labels, and nothing in the shell names a directory of QC files."""
    text = (ROOT / "workflows" / "peakqc.smk").read_text()
    rule = text.split("rule PeakQC_multiqc:")[1].split("# what the including template asks for")[0]
    for key, suffix in (("flagstat", "{file}_{type}.flagstat"), ("idxstats", "{file}_{type}.idxstats"),
                        ("stats", "{file}_{type}.stats"), ("spp", "{file}_{type}.spp.out"), ("lc", "{file}.lc_extrap.txt")):
        line = [x for x in rule.splitlines() if x.strip().startswith(f"{key} = ")]
        assert len(line) == 1 and f'expand("QC/PEAKS/{{combo}}/{suffix}"' in line[0] and "file=PEAKQCSAMPLES" in line[0], key
    assert "labels = ' '.join(PEAKQCLABELS)" in rule and "iplabels = ' '.join(PEAKLABELS)" in rule
    assert "file=PEAKIPS" in [x for x in rule.splitlines() if x.strip().startswith("peaks = ")][0]
    shell = _shell("PeakQC_multiqc")
    assert "QC/PEAKS" not in shell
    # MultiQC is not asked to put the directory in front of a name, there is none to add
    call = shell.split("multiqc -f")[1]
    assert " -d " not in call and "--dirs" not in call and "prepend_dirs" not in call


def test_rules_use_no_name_snakemake_keeps_for_itself():
    """Snakemake refuses a workflow with an input, output, params or log named e.g. extend or index."""
    containers = pytest.importorskip("snakemake.iocontainers")
    text = (ROOT / "workflows" / "peakqc.smk").read_text()
    names = set(re.findall(r"\{(?:input|output|params|log)\.(\w+)", text))
    names |= set(re.findall(r"^\s+(?:(?:input|output|params|log):\s+)?(\w+) = ", text, flags=re.M))
    assert {"bam", "pext", "labels", "bins"} <= names
    assert [x for x in sorted(names) if hasattr(containers.Namedlist, x)] == []
