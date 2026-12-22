#!/usr/bin/env python3
"""Tables of the ChIP QC of a PEAKS run for MultiQC (custom content).

Each call adds the row of one sample to the table ``--out``. The table is
created with its header on the first call; a second call for the same sample
replaces its row. The file starts with the header lines MultiQC reads
(``# id:``, ``# section_name:``, ``# description:``, ``# plot_type:``),
followed by one line with the column names and one tab separated row per
sample.

    frip        --sample S --reads-in-peaks N --reads-total M --out FILE
                fraction of reads in peaks, 0 for a sample without reads
    peakcount   --sample S --peaks FILE.bed.gz --out FILE
                number of peaks: the lines of the file, 0 for an empty file
    annotation  --sample S --homer FILE.txt --out FILE
                peaks per annotation category of HOMER annotatePeaks.pl,
                an empty file is a sample without peaks
    idr         --type T [--pair P --idr FILE.idr.txt.gz] --out FILE
                peaks of an idr result and those passing IDR 0.05, an empty
                file is a skipped pair. Without --pair only the header is
                written, that is the table of a run without replicate pairs

Peak files and idr results may be gzipped. Errors are reported as
``ERROR: <reason>`` with exit code 1, the table is not changed then.

Standard library only.
"""

import argparse
import gzip
import os
import sys
import zlib

# what reading a file raises: missing or not a file, damaged gzip, not UTF-8
READ_ERRORS = (OSError, EOFError, zlib.error, UnicodeDecodeError)

# categories of HOMER annotatePeaks.pl with a GTF, always columns of the table
ANNOTATION_CATEGORIES = ("promoter-TSS", "exon", "intron", "TTS", "Intergenic")
UNASSIGNED = "unassigned"

# scaled IDR of column 5 of an idr result, min(int(-125 log2 IDR), 1000): 540 is IDR 0.05
IDR_SCORE = 540

HEADERS = {
    "frip": (
        "# id: 'peak_frip'",
        "# section_name: 'FRiP'",
        "# description: 'Fraction of reads in peaks: the reads of a sample that overlap its own "
        "peaks, of all reads of the BAM the QC runs on.'",
        "# plot_type: 'table'",
    ),
    "peakcount": (
        "# id: 'peak_count'",
        "# section_name: 'Peak count'",
        "# description: 'Number of peaks called per sample: the lines of the peak file. With "
        "--call-summits MACS writes one line per summit, a region with several summits counts "
        "once for each of them.'",
        "# plot_type: 'table'",
    ),
    "annotation": (
        "# id: 'peak_annotation'",
        "# section_name: 'Peak annotation'",
        "# description: 'Peaks per feature of the annotation they were assigned to by HOMER "
        "annotatePeaks.pl.'",
        "# plot_type: 'bargraph'",
    ),
    "idr": (
        "# id: 'peak_idr_{type}'",
        "# section_name: 'IDR between replicates ({type})'",
        "# description: 'Peaks of two replicates of one group that overlap (peaks tested) and "
        "those of them with an IDR of at most 0.05, peaks ranked by signal value.'",
        "# plot_type: 'table'",
    ),
}
COLUMNS = {
    "frip": ("sample", "reads_in_peaks", "reads_total", "frip"),
    "peakcount": ("sample", "peaks"),
    "annotation": ("sample",) + ANNOTATION_CATEGORIES + (UNASSIGNED,),
    "idr": ("pair", "peaks_tested", "peaks_passing_idr_0.05"),
}


def frip(reads_in_peaks: int, reads_total: int) -> float:
    """Fraction of reads in peaks, 0.0 for a sample without reads."""
    if reads_in_peaks < 0 or reads_total < 0:
        raise ValueError("read counts must not be negative: %d, %d" % (reads_in_peaks, reads_total))
    if reads_in_peaks > reads_total:
        raise ValueError("more reads in peaks than reads in total: %d, %d" % (reads_in_peaks, reads_total))
    if reads_total == 0:
        return 0.0
    return reads_in_peaks / reads_total


def read_lines(path):
    """Lines of a text file that may be gzipped, without line ends. ValueError if it cannot be read."""
    try:
        with open(path, "rb") as fh:
            data = fh.read()
        if data[:2] == b"\x1f\x8b":
            data = gzip.decompress(data)
        return data.decode("utf-8").splitlines()
    except READ_ERRORS as err:
        reason = err.strerror if isinstance(err, OSError) and err.strerror else str(err)
        raise ValueError("%s: %s" % (path, reason)) from None


def count_peaks(path) -> int:
    """Number of peaks of a BED-like file: its lines that are not empty, comments or track lines."""
    return sum(
        1 for line in read_lines(path)
        if line.strip() and not line.startswith(("#", "track ", "browser "))
    )


def annotation_counts(path) -> dict:
    """Peaks per annotation category of a table of HOMER annotatePeaks.pl.

    The category is the text of the column ``Annotation`` up to the first `` (``:
    ``intron (NM_2, intron 1 of 3)`` is ``intron``. A peak without annotation (empty or
    ``NA``) is counted as unassigned, so the counts add up to the number of peaks. An empty
    file is a sample without peaks.
    """
    lines = [x for x in read_lines(path) if x.strip()]
    counts = dict()
    if not lines:
        return counts
    header = lines[0].split("\t")
    if "Annotation" not in header:
        raise ValueError("%s: no column 'Annotation' in the first line, not a table of annotatePeaks.pl" % path)
    idx = header.index("Annotation")
    for line in lines[1:]:
        fields = line.split("\t")
        value = fields[idx].strip() if idx < len(fields) else ""
        category = value.split(" (")[0].strip()
        if not category or category == "NA":
            category = UNASSIGNED
        counts[category] = counts.get(category, 0) + 1
    return counts


def idr_counts(path) -> tuple:
    """(peaks, peaks with a scaled IDR of at least IDR_SCORE) of an idr result."""
    tested = passing = 0
    for lineno, line in enumerate(read_lines(path), 1):
        if not line.strip():
            continue
        fields = line.split()
        try:
            score = float(fields[4])
        except (IndexError, ValueError):
            raise ValueError("%s:%d: no scaled IDR in column 5" % (path, lineno)) from None
        tested += 1
        if score >= IDR_SCORE:
            passing += 1
    return tested, passing


def read_table(path):
    """(header lines, column names, rows) of a table written by this script, None if there is none."""
    if not os.path.exists(path) or os.path.getsize(path) == 0:
        return None
    lines = read_lines(path)
    header = [x for x in lines if x.startswith("#")]
    body = [x.split("\t") for x in lines[len(header):] if x]
    if not body:
        raise ValueError("%s: no line with column names, not a table of this script" % path)
    return header, body[0], body[1:]


def add_row(path, header, columns, row=None):
    """Write the table with the row of one sample added.

    columns are the names of the table, row maps them to values, its first column is the
    sample. Columns of an existing table that the row does not have and columns of the row
    that the table does not have are filled with 0; new columns go before the last one if
    that is the column of unassigned peaks. Without row only the header is written.
    """
    columns = list(columns)
    rows = []
    existing = read_table(path)
    if existing is not None:
        old_header, old_columns, old_rows = existing
        if old_header != list(header) or old_columns[0] != columns[0]:
            raise ValueError("%s: is another table, not written" % path)
        merged = list(old_columns)
        for name in columns:
            if name not in merged:
                at = len(merged) - 1 if merged[-1] == UNASSIGNED else len(merged)
                merged.insert(at, name)
        rows = [dict(zip(old_columns, x)) for x in old_rows]
        columns = merged
    if row is not None:
        key = columns[0]
        for i, old in enumerate(rows):
            if old.get(key) == row[key]:
                rows[i] = row
                break
        else:
            rows.append(row)
    tmp = "%s.tmp%d" % (path, os.getpid())
    try:
        with open(tmp, "w", encoding="utf-8") as fh:
            for line in header:
                fh.write(line + "\n")
            fh.write("\t".join(columns) + "\n")
            for entry in rows:
                fh.write("\t".join(str(entry.get(name, 0)) for name in columns) + "\n")
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


def check_label(label, what):
    """A sample or pair label is one cell of the table."""
    if not label or label != label.strip():
        raise ValueError("empty %s label or blanks around it: %r" % (what, label))
    if any(c in label for c in "\t\n\r"):
        raise ValueError("tab or line break in %s label: %r" % (what, label))
    if label.startswith("#"):
        raise ValueError("%s label starts with '#': %r" % (what, label))
    return label


def parseargs(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)

    cmd = sub.add_parser("frip", help="fraction of reads in peaks of one sample")
    cmd.add_argument("--sample", required=True, help="label of the sample")
    cmd.add_argument("--reads-in-peaks", required=True, type=int, help="samtools view -c -L peaks.bed bam")
    cmd.add_argument("--reads-total", required=True, type=int, help="samtools view -c bam")

    cmd = sub.add_parser("peakcount", help="number of peaks of one sample")
    cmd.add_argument("--sample", required=True, help="label of the sample")
    cmd.add_argument("--peaks", required=True, help="peak file, BED-like, gzipped or not")

    cmd = sub.add_parser("annotation", help="peaks per annotation category of one sample")
    cmd.add_argument("--sample", required=True, help="label of the sample")
    cmd.add_argument("--homer", required=True, help="table of HOMER annotatePeaks.pl")

    cmd = sub.add_parser("idr", help="peaks tested and passing IDR 0.05 of one replicate pair")
    cmd.add_argument("--type", required=True, help="BAM type of the table, part of its header")
    cmd.add_argument("--pair", help="label of the pair, without it only the header is written")
    cmd.add_argument("--idr", help="result of idr for the pair, gzipped or not")

    for cmd in sub.choices.values():
        cmd.add_argument("--out", required=True, help="table to add the row to")
    return parser.parse_args(argv)


def main(argv=None):
    args = parseargs(argv)
    header = HEADERS[args.command]
    columns = COLUMNS[args.command]
    try:
        if args.command == "frip":
            value = frip(args.reads_in_peaks, args.reads_total)
            row = dict(zip(columns, (
                check_label(args.sample, "sample"), args.reads_in_peaks, args.reads_total, "%.6f" % value)))
        elif args.command == "peakcount":
            row = dict(zip(columns, (check_label(args.sample, "sample"), count_peaks(args.peaks))))
        elif args.command == "annotation":
            counts = annotation_counts(args.homer)
            # a category named like the column of the sample would be overwritten by the label
            if columns[0] in counts:
                renamed = columns[0] + " (category)"
                counts[renamed] = counts.get(renamed, 0) + counts.pop(columns[0])
            extra = sorted(x for x in counts if x not in columns)
            columns = columns[:-1] + tuple(extra) + columns[-1:]
            row = dict(counts)
            row[columns[0]] = check_label(args.sample, "sample")
        else:
            if any(c in args.type for c in "'\t\n\r") or not args.type:
                raise ValueError("--type is empty or holds a quote, tab or line break: %r" % args.type)
            header = tuple(x.format(type=args.type) for x in header)
            if (args.pair is None) != (args.idr is None):
                raise ValueError("--pair and --idr are given together or not at all")
            row = None
            if args.pair is not None:
                row = dict(zip(columns, (check_label(args.pair, "pair"),) + idr_counts(args.idr)))
        add_row(args.out, header, columns, row)
    except (ValueError, OSError) as err:
        print("ERROR: %s" % err, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
