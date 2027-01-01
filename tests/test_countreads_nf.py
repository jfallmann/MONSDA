"""The COUNTING step of Nextflow with featureCounts after a deduplication: which files are counted."""

import gzip
import re
import subprocess

import pytest

from MONSDA.Workflows import nf_paramize

pytest.importorskip("snakemake.utils")

import test_analysis_sets as tas  # noqa: E402
import test_de_on_peaks as dep  # noqa: E402
from test_analysis_sets_nf import _jobs  # noqa: E402
from test_de_peaks_nf_run import _nextflow, bindir  # noqa: E402,F401
from test_template_errors import WORKFLOWS  # noqa: E402

# the lines of the summary of the counts: file of a sample and number of reads
RAW = {"ip1_raw_fq.count": "2", "ip10_raw_fq.count": "2"}
BAMS = {"ip1_mapped_sorted.count": "7", "ip10_mapped_sorted.count": "7"}


@pytest.mark.engine
@pytest.mark.parametrize("tool,step,counted,missing", [
    # picard writes no FASTQ files, which is no reason to stop and none for a message
    ("picard", "TRIMMED", {"ip1_trimmed_fq.count": "1"}, "TRIMMED_FASTQ/star-picard/E/wt/ip10_trimmed.fastq.gz"),
    ("umitools", "DEDUP", {"ip1_dedup_fq.count": "1"}, "DEDUP_FASTQ/star-umitools/E/wt/ip10_dedup.fastq.gz"),
])
def test_counts_of_single_end_reads_after_a_deduplication(
        tmp_path, bindir, monkeypatch, tree_paths, tool, step, counted, missing):  # noqa: F811
    """A file that a step writes and that is gone is named, and the mapped reads are counted without it."""
    config = tas.cfg(conds=("wt",), workflows="MAPPING,DEDUP")
    config["SETTINGS"][tas.ID]["wt"].update(SAMPLES=["ip1", "ip10"], GROUPS=["wt", "wt"])
    config["BINS"] = str(dep.REPO / "scripts")
    config["DEDUP"] = {"TOOLS": {tool: tool}, tas.ID: {"wt": {tool: {"OPTIONS": {}}}}}
    tas.with_step(config, "COUNTING", tool="countreads", options={"QUANT": ""})
    config["COUNTING"].update(TOOLS={"countreads": "featureCounts"}, FEATURES={"gene": "gene_id"})
    (bindir / "featureCounts").write_text(dep.FAKE_FC.replace('echo "featureCounts $*" >> "$FAKE_CALLS"', "").replace(
        'tail -n +2 "$anno"', 'cat "$anno"'))
    # samtools view -F 260: seven reads
    (bindir / "samtools").write_text("#!/usr/bin/env bash\nseq 7\n")
    tas._fastq(tmp_path, monkeypatch, config)
    job, = _jobs(config, "COUNTING", "nf")
    combo = f"star-{tool}"
    files = {f"FASTQ/{tas.ID}/wt/{{}}.fastq.gz": 2, f"TRIMMED_FASTQ/{combo}/{tas.ID}/wt/{{}}_trimmed.fastq.gz": 1}
    if tool == "umitools":
        files[f"DEDUP_FASTQ/{combo}/{tas.ID}/wt/{{}}_dedup.fastq.gz"] = 1
        counted = dict(counted, **{"ip1_trimmed_fq.count": "1", "ip10_trimmed_fq.count": "1"})
    for path, reads in files.items():
        for sample in ("ip1", "ip10"):
            file = tmp_path / path.format(sample)
            file.parent.mkdir(parents=True, exist_ok=True)
            file.write_bytes(gzip.compress(b"@r\nA\n+\nI\n" * reads))
    (tmp_path / missing).unlink()
    for sample in ("ip1", "ip10"):
        bam = tmp_path / f"MAPPED/{combo}/{tas.ID}/wt/{sample}_mapped_sorted.bam"
        bam.parent.mkdir(parents=True, exist_ok=True)
        bam.touch()
    (tmp_path / "GENOMES").mkdir()
    (tmp_path / "GENOMES/ref.gtf.gz").write_bytes(gzip.compress(b"g1\tchr1\t11\t60\t+\n"))

    done = _nextflow(tmp_path, bindir, job)
    assert done.returncode == 0, done.stdout + done.stderr
    named = re.findall(r"WARN: (\S+) does not exist, its reads are missing in the summary", done.stdout + done.stderr)
    assert named == [str(tmp_path / missing)]
    summary = (tmp_path / f"COUNTS/{combo}/countreads/{tas.ID}/wt/summary").read_text()
    assert sorted(x.split("\t") for x in summary.splitlines()) == sorted(map(list, {**RAW, **BAMS, **counted}.items()))
    table = tmp_path / f"COUNTS/Featurecounts_genes/{combo}/countreads/{tas.ID}/wt/COUNTS_mapped.counts.gz"
    # gene, length and the count of both samples
    assert gzip.decompress(table.read_bytes()).decode().splitlines()[1].split() == ["g1", "50", "1", "1"]

    # a sample without a BAM file is an error, not a sample without counts
    bam.unlink()
    done = _nextflow(tmp_path, bindir, job)
    assert done.returncode != 0
    assert "no file found for sample 'E/wt/ip10'" in done.stdout + done.stderr


@pytest.mark.engine
def test_simulated_trimming_after_a_deduplication_gives_the_names_of_a_trimming_tool(tmp_path, bindir):  # noqa: F811
    """The mapping names its files after them."""
    header, trim = ((WORKFLOWS / x).read_text() for x in ("header.nf", "simulatetrim.nf"))
    (tmp_path / "trim.nf").write_text(nf_paramize(
        "THREADS = 1\nCOMBO = 'star-umitools'\nCONDITION = 'A'\nPAIRED = 'paired'\nPREDEDUP = 'enabled'\n"
        + header[header.index("def sort_reads("):header.index("def reads_for_mode(")]
        + trim.split("workflow TRIMMING{")[0]
        + "workflow {\n    trim(Channel.of([file('s_R1_dedup.fastq.gz'), file('s_R2_dedup.fastq.gz')]))\n"
          "    trim.out.trim.flatten().view{ read -> 'name ' + read.name }\n}\n"))
    for read in ("R1", "R2"):
        (tmp_path / f"s_{read}_dedup.fastq.gz").write_bytes(gzip.compress(read.encode()))
    done = subprocess.run(["nextflow", "run", "trim.nf", "-ansi-log", "false", "-work-dir", str(tmp_path / "work")],
                          cwd=tmp_path, capture_output=True, text=True, timeout=600)
    assert done.returncode == 0, done.stdout + done.stderr
    assert sorted(re.findall(r"^name (.*)", done.stdout, flags=re.M)) == ["s_R1_trimmed.fastq.gz", "s_R2_trimmed.fastq.gz"]
    assert gzip.decompress((tmp_path / "TRIMMED_FASTQ/star-umitools/A/s_R2_trimmed.fastq.gz").read_bytes()) == b"R2"
