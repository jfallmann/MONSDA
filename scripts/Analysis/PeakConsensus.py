#!/usr/bin/env python3
"""Consensus peak set from the peak files of several samples.

The peaks of all samples are merged (overlapping and book-ended intervals
become one). A merged interval is kept if, in at least one group, it is
supported by at least ``min(minreps, group size)`` samples of that group, so
a group with a single replicate keeps its peaks. Samples without a group
label form one group together.

Input files are BED-like with chromosome, start and end in the first three
columns (MACS narrowPeak with 10 and broadPeak with 9 columns, plain BED),
gzipped or not. An empty or zero-byte file is a sample without peaks.

Written for ``--prefix OUT``:

    OUT.bed.gz           6 columns, score = number of supporting samples, strand "."
    OUT.saf              featureCounts SAF, 1-based start, strand "+"
    OUT.gtf.gz           one gene and one exon record per peak, 1-based, strand "."
    OUT.boolean.tsv.gz   one row per peak, one 0/1 column per sample

Peak IDs are ``consensus_000001`` upward in chromosome/start order
(chromosomes in byte order, as ``LC_ALL=C sort -k1,1 -k2,2n``).

Standard library only.
"""

import argparse
import contextlib
import gzip
import io
import os
import sys
from collections import defaultdict
from typing import NamedTuple

SAF_HEADER = ("GeneID", "Chr", "Start", "End", "Strand")
NOGROUP = ""


class ConsensusPeak(NamedTuple):
    chrom: str
    start: int
    end: int
    peak_id: str
    samples: frozenset


def read_peaks(path):
    """Return the intervals of a peak file as a list of (chrom, start, end)."""
    with open(path, "rb") as fh:
        gzipped = fh.read(2) == b"\x1f\x8b"
    intervals = []
    with (gzip.open if gzipped else open)(path, "rt") as fh:
        for lineno, line in enumerate(fh, 1):
            line = line.rstrip("\r\n")
            if not line.strip() or line.startswith(("#", "track ", "browser ")):
                continue
            fields = line.split("\t")
            try:
                chrom, start, end = fields[0], int(fields[1]), int(fields[2])
            except (IndexError, ValueError):
                raise ValueError(
                    "%s:%d: no chromosome, start and end in the first three columns: %r"
                    % (path, lineno, line)
                ) from None
            if start < 0 or end <= start:
                raise ValueError(
                    "%s:%d: invalid interval %s:%d-%d" % (path, lineno, chrom, start, end)
                )
            intervals.append((chrom, start, end))
    return intervals


def build_consensus(
    peaks: dict[str, list[tuple[str, int, int]]], groups: dict[str, str], minreps: int = 2
) -> list[ConsensusPeak]:
    """Merge the peaks of all samples and keep the intervals with enough support.

    peaks:   sample -> list of (chrom, start, end), 0-based half-open. Every
             sample that takes part is a key, a sample without peaks has an
             empty list.
    groups:  sample -> group. Samples missing here form one group together.
    minreps: samples of one group that have to support an interval. For a
             smaller group the size of the group is enough.

    Returns the list of ConsensusPeak in chromosome/start order.
    """
    if minreps < 1:
        raise ValueError("minreps has to be at least 1, got %s" % minreps)

    members = defaultdict(set)
    for sample in peaks:
        members[groups.get(sample, NOGROUP)].add(sample)
    needed = {group: min(minreps, len(samples)) for group, samples in members.items()}

    merged = []
    for chrom, start, end, sample in sorted(
        (chrom, start, end, sample)
        for sample, intervals in peaks.items()
        for chrom, start, end in intervals
    ):
        if start < 0 or end <= start:
            raise ValueError(
                "invalid interval %s:%d-%d of sample %s" % (chrom, start, end, sample)
            )
        last = merged[-1] if merged else None
        if last and last[0] == chrom and start <= last[2]:
            last[2] = max(last[2], end)
            last[3].add(sample)
        else:
            merged.append([chrom, start, end, {sample}])

    consensus = []
    for chrom, start, end, samples in merged:
        if any(len(samples & members[group]) >= needed[group] for group in members):
            consensus.append(
                ConsensusPeak(
                    chrom, start, end, "consensus_%06d" % (len(consensus) + 1), frozenset(samples)
                )
            )
    return consensus


@contextlib.contextmanager
def open_gz(path):
    """Text handle on a gzip file without name and time stamp, so a rerun gives the same bytes."""
    with open(path, "wb") as raw:
        with gzip.GzipFile(filename="", mode="wb", fileobj=raw, mtime=0) as gz:
            with io.TextIOWrapper(gz, encoding="utf-8", newline="\n") as fh:
                yield fh


def write_outputs(consensus, samples, prefix):
    """Write the BED, SAF, GTF and boolean table of a consensus set to prefix.*"""
    outdir = os.path.dirname(prefix)
    if outdir:
        os.makedirs(outdir, exist_ok=True)

    with open_gz(prefix + ".bed.gz") as bed:
        for p in consensus:
            print(p.chrom, p.start, p.end, p.peak_id, len(p.samples), ".", sep="\t", file=bed)

    with open(prefix + ".saf", "w") as saf:
        print(*SAF_HEADER, sep="\t", file=saf)
        for p in consensus:
            print(p.peak_id, p.chrom, p.start + 1, p.end, "+", sep="\t", file=saf)

    with open_gz(prefix + ".gtf.gz") as gtf:
        for p in consensus:
            attributes = 'gene_id "%s"; gene_name "%s";' % (p.peak_id, p.peak_id)
            for feature in ("gene", "exon"):
                print(
                    p.chrom, "PeakConsensus", feature, p.start + 1, p.end, ".", ".", ".", attributes,
                    sep="\t", file=gtf,
                )

    with open_gz(prefix + ".boolean.tsv.gz") as table:
        print("peak_id", *samples, sep="\t", file=table)
        for p in consensus:
            print(p.peak_id, *(int(s in p.samples) for s in samples), sep="\t", file=table)


def split_list(value):
    return value.split(",") if value else []


def parseargs(argv=None):
    parser = argparse.ArgumentParser(
        description="Merge the peaks of several samples into a consensus peak set"
    )
    parser.add_argument(
        "--peaks", required=True,
        help="comma separated peak files (narrowPeak, broadPeak or BED, gzipped or not)",
    )
    parser.add_argument(
        "--samples", required=True,
        help="comma separated sample labels, one per peak file, used as columns of the boolean table",
    )
    parser.add_argument(
        "--groups", required=True,
        help="comma separated group labels, one per peak file; samples with an empty label form one group",
    )
    parser.add_argument(
        "--minreps", type=int, default=2,
        help="samples of one group that have to support a peak, capped by the group size (default: 2)",
    )
    parser.add_argument(
        "--prefix", required=True,
        help="output prefix, writes PREFIX.bed.gz, PREFIX.saf, PREFIX.gtf.gz and PREFIX.boolean.tsv.gz",
    )
    return parser.parse_args(argv)


def main(argv=None):
    args = parseargs(argv)
    files = split_list(args.peaks)
    samples = split_list(args.samples)
    # an empty --groups is one empty label (no group) for one sample, no label without samples
    grouplist = args.groups.split(",") if samples else split_list(args.groups)

    try:
        if not (len(files) == len(samples) == len(grouplist)):
            raise ValueError(
                "--peaks, --samples and --groups differ in length: %d, %d, %d"
                % (len(files), len(samples), len(grouplist))
            )
        if any(not s for s in samples):
            raise ValueError("empty sample label in --samples")
        duplicates = sorted({s for s in samples if samples.count(s) > 1})
        if duplicates:
            raise ValueError("sample labels are not unique: %s" % ", ".join(duplicates))

        peaks = {sample: read_peaks(path) for sample, path in zip(samples, files)}
        consensus = build_consensus(peaks, dict(zip(samples, grouplist)), args.minreps)
        write_outputs(consensus, samples, args.prefix)
    except (ValueError, OSError, EOFError) as err:
        print("ERROR: %s" % err, file=sys.stderr)
        return 1

    print(
        "PeakConsensus: %d samples, %d peaks read, %d consensus peaks (minreps %d)"
        % (len(samples), sum(len(v) for v in peaks.values()), len(consensus), args.minreps),
        file=sys.stderr,
    )
    return 0


if __name__ == "__main__":
    sys.exit(main())
