#!/usr/bin/env python3
"""Summary of the peak calls of a PEAKS run: which control every IP sample was called with.

    table  --rows FILE --out FILE
           one line per IP sample and BAM type. FILE of --rows is tab separated without
           header: sample, BAM type, control ("-" without one), fragments of the filtered
           BAM of the IP, fragments of the filtered BAM of the control ("-" without one),
           peak file. The table has the columns

               sample  bam_type  control  fragments_ip  fragments_control  peaks  status

           and status says in words what the peak caller was given:

               called with control
               called without control: none assigned
               WARNING: called without control: the control has no fragments
               WARNING: not called: the IP has no fragments

           A control without fragments is like no control, the IP is called without it;
           an IP without fragments is not called and has an empty peak file. An IP with
           fewer than MIN_IP_FRAGMENTS fragments is called, but on so little that its
           peaks say nothing: its status is the one of its call, with WARNING in front
           and "the IP has fewer than <n> fragments" at its end, e.g.

               WARNING: called with control: the IP has fewer than 1000 fragments
               WARNING: called without control: none assigned and the IP has fewer than 1000 fragments

           All of these are easy to miss in the log of one job, so every such line is
           also printed (standard output), for the console and the log of the run.
    mqc    --summary FILE --type T --out FILE
           the lines of one BAM type of that table as a table for MultiQC (custom
           content). Samples and controls are named by their label there, as in the
           other tables of the ChIP QC: everything but letters, digits and '_' is '_'.

Fragments are what MACS counts for the call, the caller of this script counts them (the
rule PeakSummary): the reads of a single-end sample (MACS format BAM; alignment records,
samtools view -c) and the read pairs of a paired-end sample (MACS format BAMPE; first mates
of proper pairs, samtools view -c -f 3 -F 2956, the "total fragments" of the MACS log).
Peaks are the lines of the peak file that are not empty, comments or track lines. Peak
files may be gzipped. Errors are reported as ``ERROR: <reason>`` with exit code 1, no
table is written then.

Standard library only.
"""

import argparse
import gzip
import os
import re
import sys
import zlib

READ_ERRORS = (OSError, EOFError, zlib.error, UnicodeDecodeError)

COLUMNS = ("sample", "bam_type", "control", "fragments_ip", "fragments_control", "peaks", "status")
NONE = "NA"

WITH_CONTROL = "called with control"
NO_CONTROL = "called without control: none assigned"
EMPTY_CONTROL = "WARNING: called without control: the control has no fragments"
EMPTY_IP = "WARNING: not called: the IP has no fragments"
# An IP with fewer fragments than this is called, with a WARNING. The limit is far below any
# usable sample and holds for every genome: MACS called 303 peaks on an IP of 315 reads and
# 268 on one of 268 reads in test runs, about one peak per read and a FRiP of 1.0, while the
# smallest samples with sensible calls had more than a million fragments
MIN_IP_FRAGMENTS = 1000
FEW_IP = "the IP has fewer than %d fragments" % MIN_IP_FRAGMENTS

MQC_HEADER = (
    "# id: 'peak_summary'",
    "# section_name: 'Peak calling'",
    "# description: 'Control and fragments of every peak call on the BAMs the QC runs on ({type}). "
    "Fragments are those of the filtered BAMs as MACS counts them: the reads of a single-end "
    "sample and the read pairs of a paired-end sample. The status names the samples that were "
    "called without control because their control has no fragments, those that were not "
    "called because they have no fragments themselves, and those that were called on fewer "
    "than %d fragments.'" % MIN_IP_FRAGMENTS,
    "# plot_type: 'table'",
)
MQC_COLUMNS = ("sample", "control", "fragments_ip", "fragments_control", "peaks", "status")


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


def label(sample: str) -> str:
    """Label of a sample in the tables of the ChIP QC (peak_label of MONSDA.Params)."""
    return re.sub(r"[^A-Za-z0-9_]", "_", sample)


def status(control, fragments_ip: int, fragments_control) -> str:
    """What the peak caller was given, see the module docstring."""
    if fragments_ip == 0:
        return EMPTY_IP
    if control is None:
        called = NO_CONTROL
    elif fragments_control == 0:
        called = EMPTY_CONTROL
    else:
        called = WITH_CONTROL
    if fragments_ip >= MIN_IP_FRAGMENTS:
        return called
    # the status of the call, as a WARNING that also names the few fragments
    called = called[len("WARNING: "):] if called.startswith("WARNING: ") else called
    return "WARNING: %s%s%s" % (called, " and " if ": " in called else ": ", FEW_IP)


def _count(value, what, where):
    try:
        number = int(value)
    except ValueError:
        number = -1
    if number < 0:
        raise ValueError("%s: %s are not a count: %r" % (where, what, value))
    return number


def summary_rows(path) -> list:
    """The lines of the table from the rows of --rows, in their order."""
    rows = []
    seen = set()
    for lineno, line in enumerate(read_lines(path), 1):
        if not line.strip():
            continue
        where = "%s:%d" % (path, lineno)
        fields = line.split("\t")
        if len(fields) != 6 or not all(fields):
            raise ValueError("%s: six fields expected: sample, BAM type, control, fragments of the IP, "
                             "fragments of the control, peak file" % where)
        sample, bamtype, control, fragments_ip, fragments_control, peaks = fields
        if (sample, bamtype) in seen:
            raise ValueError("%s: second line for %s (%s)" % (where, sample, bamtype))
        seen.add((sample, bamtype))
        if (control == "-") != (fragments_control == "-"):
            raise ValueError("%s: control and its fragments are given together or not at all" % where)
        control = None if control == "-" else control
        fragments_ip = _count(fragments_ip, "fragments of the IP", where)
        fragments_control = None if control is None else _count(fragments_control, "fragments of the control", where)
        rows.append(dict(zip(COLUMNS, (
            sample, bamtype, NONE if control is None else control, fragments_ip,
            NONE if control is None else fragments_control, count_peaks(peaks),
            status(control, fragments_ip, fragments_control)))))
    if not rows:
        raise ValueError("%s: no line, a PEAKS run has at least one IP sample" % path)
    return rows


def write_table(path, header, columns, rows):
    tmp = "%s.tmp%d" % (path, os.getpid())
    try:
        with open(tmp, "w", encoding="utf-8") as fh:
            for line in header:
                fh.write(line + "\n")
            fh.write("\t".join(columns) + "\n")
            for row in rows:
                fh.write("\t".join(str(row[name]) for name in columns) + "\n")
        os.replace(tmp, path)
    finally:
        if os.path.exists(tmp):
            os.remove(tmp)


def console_lines(rows, path) -> list:
    """One line for every peak call that was made without control, on few fragments or not at all."""
    lines = []
    for row in rows:
        who = "WARNING: PEAKS: %s (%s)" % (row["sample"], row["bam_type"])
        few = "was called on %s fragments only, fewer than %d" % (row["fragments_ip"], MIN_IP_FRAGMENTS)
        if row["status"] == EMPTY_IP:
            lines.append("%s was not called, it has no fragments" % who)
        elif row["status"].startswith(EMPTY_CONTROL):
            lines.append("%s was called WITHOUT control, its control %s has no fragments%s"
                         % (who, row["control"], " and it %s" % few if row["status"].endswith(FEW_IP) else ""))
        elif row["status"].endswith(FEW_IP):
            lines.append("%s %s" % (who, few))
    if lines:
        lines.append("WARNING: PEAKS: %d of %d peak calls without their control, on few fragments or without "
                     "fragments, see %s" % (len(lines), len(rows), path))
    return lines


def read_summary(path) -> list:
    """The lines of a table written by this script."""
    lines = [x for x in read_lines(path) if x.strip()]
    if not lines or tuple(lines[0].split("\t")) != COLUMNS:
        raise ValueError("%s: not a summary table of this script" % path)
    rows = []
    for lineno, line in enumerate(lines[1:], 2):
        fields = line.split("\t")
        if len(fields) != len(COLUMNS):
            raise ValueError("%s:%d: %d columns expected" % (path, lineno, len(COLUMNS)))
        rows.append(dict(zip(COLUMNS, fields)))
    return rows


def mqc_rows(rows, bamtype) -> list:
    """The lines of one BAM type with labels for sample and control."""
    out = []
    for row in rows:
        if row["bam_type"] != bamtype:
            continue
        row = dict(row)
        row["sample"] = label(row["sample"])
        if row["control"] != NONE:
            row["control"] = label(row["control"])
        out.append(row)
    return out


def parseargs(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    cmd = sub.add_parser("table", help="summary table of all peak calls of a run")
    cmd.add_argument("--rows", required=True, help="one line per IP sample and BAM type, see above")
    cmd.add_argument("--out", required=True, help="table to write")
    cmd = sub.add_parser("mqc", help="the lines of one BAM type as a table for MultiQC")
    cmd.add_argument("--summary", required=True, help="table written by 'table'")
    cmd.add_argument("--type", required=True, help="BAM type to take the lines of")
    cmd.add_argument("--out", required=True, help="table to write")
    return parser.parse_args(argv)


def main(argv=None):
    args = parseargs(argv)
    try:
        if args.command == "table":
            rows = summary_rows(args.rows)
            write_table(args.out, (), COLUMNS, rows)
            for line in console_lines(rows, args.out):
                print(line)
        else:
            if any(c in args.type for c in "'\t\n\r") or not args.type:
                raise ValueError("--type is empty or holds a quote, tab or line break: %r" % args.type)
            rows = mqc_rows(read_summary(args.summary), args.type)
            if not rows:
                raise ValueError("%s: no line of BAM type %s" % (args.summary, args.type))
            write_table(args.out, tuple(x.format(type=args.type) for x in MQC_HEADER), MQC_COLUMNS, rows)
    except (ValueError, OSError) as err:
        print("ERROR: %s" % err, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
