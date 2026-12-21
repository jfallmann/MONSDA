#!/usr/bin/env python3
"""Add the genomic sequence of each interval to a BED file, in two steps around
``bedtools getfasta``.

Sequence names of a BED file and of the genome fasta can differ by the ``chr``
prefix (Ensembl ``1`` versus UCSC ``chr1``). ``prepare`` writes the intervals
with the name the fasta index knows, ``merge`` appends the extracted sequences
to the unchanged lines of the BED file:

    PeakSequence.py prepare -b peaks.bed.gz -f genome.fa.fai > intervals.bed
    bedtools getfasta -fi genome.fa -bed intervals.bed -name -tab -s -fo seqs.tab
    PeakSequence.py merge -b peaks.bed.gz -s seqs.tab > peaks_with_sequence.bed

The name used for the fasta is the one of the BED file if the index has it,
otherwise the one with ``chr`` added or with a leading ``chr`` removed. Lines
whose sequence is in the index under none of these get an empty sequence and
are reported on STDERR. The output keeps the sequence names of the BED file.
"""

import argparse
import gzip
import os
import re
import sys
from collections import OrderedDict

ROWID = re.compile(r"^row(\d+)(?:::|\(|$)")


def fasta_name(name, known):
    """Name of a sequence as the fasta has it, None if it has none of the variants."""
    if name in known:
        return name
    other = name[3:] if name.startswith("chr") else "chr" + name
    return other if other in known else None


def read_names(index):
    """Sequence names of a fasta index or chrom.sizes file (first column)."""
    with open(index) as fh:
        return {line.split("\t")[0].rstrip("\n") for line in fh if line.strip()}


def _open(path):
    if path in (None, "-"):
        return sys.stdin
    return gzip.open(path, "rt") if str(path).endswith("gz") else open(path)


def read_rows(path):
    with _open(path) as fh:
        return [line.rstrip("\n").split("\t") for line in fh]


def prepare(rows, known):
    """Six column intervals for bedtools getfasta and the names not in the fasta.

    The name column is replaced by the row number, so that merge finds the
    sequence of a row even if bedtools skips intervals.
    """
    intervals = list()
    missing = OrderedDict()
    for idx, row in enumerate(rows):
        if len(row) < 3:
            continue
        name = fasta_name(row[0], known)
        if name is None:
            missing[row[0]] = missing.get(row[0], 0) + 1
            continue
        score = row[4] if len(row) > 4 else "0"
        strand = row[5] if len(row) > 5 else "."
        intervals.append([name, row[1], row[2], f"row{idx}", score, strand])
    return intervals, missing


def read_sequences(path):
    """Row number -> sequence from the tab output of bedtools getfasta -name."""
    seqs = dict()
    if not path or not os.path.isfile(path):
        return seqs
    with open(path) as fh:
        for line in fh:
            fields = line.rstrip("\n").split("\t")
            match = ROWID.match(fields[0])
            if match and len(fields) > 1:
                seqs[int(match.group(1))] = fields[1]
    return seqs


def merge(rows, seqs, rna=False):
    """Rows of the BED file with the sequence as additional last column."""
    out = list()
    for idx, row in enumerate(rows):
        seq = seqs.get(idx, "")
        if rna:
            seq = re.sub("[tT]", "u", seq)
        out.append(row + [seq])
    return out


def parseargs(argv=None):
    parser = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    pre = sub.add_parser("prepare", help="intervals with the sequence names of the fasta")
    pre.add_argument("-b", "--bed", default="-", help="BED file, can be gzipped, default STDIN")
    pre.add_argument("-f", "--fai", required=True, help="fasta index or chrom.sizes of the genome")
    mer = sub.add_parser("merge", help="append the sequences to the BED file")
    mer.add_argument("-b", "--bed", required=True, help="BED file given to prepare")
    mer.add_argument("-s", "--seqs", required=True, help="output of bedtools getfasta -name -tab")
    mer.add_argument("--rna", action="store_true", help="write u instead of t")
    return parser.parse_args(argv)


def main(argv=None):
    args = parseargs(argv)
    rows = read_rows(args.bed)
    if args.command == "prepare":
        intervals, missing = prepare(rows, read_names(args.fai))
        for name, count in missing.items():
            print(
                f"PeakSequence: sequence {name} of {count} interval(s) is not in {args.fai}, "
                "with or without chr prefix, no sequence added",
                file=sys.stderr,
            )
        out = intervals
    else:
        out = merge(rows, read_sequences(args.seqs), args.rna)
    for row in out:
        print("\t".join(row))


if __name__ == "__main__":
    main()
