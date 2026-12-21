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
# r2 fails the read filter of the fake samtools, r3 is removed by the fake bedtools
BAM = HEADER + "r1\tchr1\tkeep\nr2\tchr1\tlowq\nr3\tchr2\tblack\n"

FAKE_SAMTOOLS = r"""#!/usr/bin/env bash
echo "samtools $*" >> "$FAKE_CALLS"
cmd=$1; shift
file="${@: -1}"
case "$cmd" in
    view)
        if [[ " $* " == *" -H "* ]]; then grep '^@' "$file"
        elif [[ "${FAKE_FAIL:-}" == samtools ]]; then exit 3
        elif [[ " $* " == *" -q 30 "* ]]; then grep -v 'lowq$' "$file"
        else cat "$file"; fi ;;
    index) touch "$file.bai" ;;
    quickcheck) grep -q '^@' "$file" ;;
    *) exit 2 ;;
esac
"""

FAKE_BEDTOOLS = r"""#!/usr/bin/env bash
echo "bedtools $*" >> "$FAKE_CALLS"
[[ "$1 $2 $3 $4 $5" == "intersect -v -abam stdin -b" && -s "$6" ]] || exit 2
if [[ "${FAKE_FAIL:-}" == bedtools ]]; then cat > /dev/null; exit 3; fi
if [[ -n "${FAKE_NOTHING:-}" ]]; then cat > /dev/null; else grep -v 'black$'; fi
"""

MAPPED = "MAPPED/map/A/s1_mapped_sorted.bam"
OUT = "PEAKS/map/macs3/FILTERED/A/s1_mapped_sorted.bam"
LOG = "LOGS/map/macs3/A/s1/PEAKS/macs3/filterpeakbam_sorted.log"


def _shell():
    text = (REPO / "workflows" / "peakfilter.smk").read_text()
    rule = re.split(r"\n(?=\S)", text.split("rule FilterPeakBam:")[1], maxsplit=1)[0]
    return ast.literal_eval("(" + rule.split("shell:")[1] + ")")


def _run(tmp_path, pfilter="", blacklist="", index=True, env=None):
    """Run the rule in tmp_path, returns (process, list of the tool calls)."""
    bindir = tmp_path / "bin"
    bindir.mkdir()
    for name, script in (("samtools", FAKE_SAMTOOLS), ("bedtools", FAKE_BEDTOOLS)):
        (bindir / name).write_text(script)
        (bindir / name).chmod(0o755)
    for path in (MAPPED, OUT, LOG):
        (tmp_path / path).parent.mkdir(parents=True, exist_ok=True)
    (tmp_path / MAPPED).write_text(BAM)
    if index:
        (tmp_path / (MAPPED + ".bai")).write_text("index")
    cmd = smk_utils.format(
        _shell(),
        input=SimpleNamespace(bam=MAPPED, blacklist=blacklist),
        output=SimpleNamespace(bam=OUT, bai=OUT + ".bai"),
        params=SimpleNamespace(filter=pfilter, link=os.path.relpath(MAPPED, os.path.dirname(OUT))),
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
    assert sorted(calls[1:3]) == sorted([view, f"bedtools intersect -v -abam stdin -b {blacklist}"])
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


def test_peak_filter_shell_writes_a_header_only_bam_if_the_tools_write_nothing(tmp_path):
    """No read left: the filtered BAM is still a BAM, the rules after it handle empty BAMs."""
    blacklist = _blacklist(tmp_path, "chr1")
    proc, calls = _run(tmp_path, blacklist=blacklist, env={"FAKE_NOTHING": "1"})
    assert proc.returncode == 0, proc.stderr
    assert (tmp_path / OUT).read_text() == HEADER
    assert calls[-2:] == [f"samtools view -b -H {MAPPED}", f"samtools index {OUT}"]
    assert "writing the header only" in (tmp_path / LOG).read_text()
    assert (tmp_path / (OUT + ".bai")).is_file()


@pytest.mark.parametrize("tool", ["samtools", "bedtools"])
def test_peak_filter_shell_fails_if_one_end_of_the_pipe_fails(tmp_path, tool):
    blacklist = _blacklist(tmp_path, "chr2")
    proc, calls = _run(tmp_path, blacklist=blacklist, env={"FAKE_FAIL": tool})
    assert proc.returncode != 0
    # neither repaired as "no read left" nor indexed
    assert not [x for x in calls if x.startswith(("samtools quickcheck", "samtools index"))], calls
