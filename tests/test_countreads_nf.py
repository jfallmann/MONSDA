"""The COUNTING step with featureCounts: which files are counted, and what a run leaves of them."""

import gzip
import re
import subprocess

import pytest

from MONSDA.Workflows import nf_paramize

pytest.importorskip("snakemake.utils")

import test_analysis_sets as tas  # noqa: E402
import test_de_on_peaks as dep  # noqa: E402
from test_analysis_sets_nf import _jobs  # noqa: E402
from test_de_peaks_nf_run import _nextflow, _snakemake, bindir  # noqa: E402,F401
from test_template_errors import WORKFLOWS  # noqa: E402

# A BAM of these tests holds the names of its reads. Like the real one, featureCounts stops if it is
# to count pairs in a file without reads
FAKES = {
    "samtools": """#!/usr/bin/env bash
cat "${@: -1}"
""",
    "featureCounts": """#!/usr/bin/env bash
bam=${@: -1}; n=$(wc -l < "$bam")
if [[ " $* " == *" -p "* && $n == 0 ]]; then echo "ERROR: No paired-end reads were detected in paired-end read library : $bam" >&2; exit 255; fi
while [[ $1 != -o ]]; do shift; done
echo "fake featureCounts" >&2
{ printf '# Program:featureCounts\\nGeneid\\tChr\\tStart\\tEnd\\tStrand\\tLength\\t%s\\n' "$bam"; awk -v n=$n 'BEGIN{OFS="\\t"} {print $0, $4-$3+1, n}' /dev/stdin; } > "$2"
printf 'Status\\t%s\\nAssigned\\t%s\\n' "$bam" $n > "$2.summary"
""",
    # CPM_TPM_from_counts.R
    "Rscript": """#!/usr/bin/env bash
touch "$3" "$4"
""",
}


@pytest.fixture
def counting(tmp_path, bindir, monkeypatch, tree_paths):  # noqa: F811
    """Two samples with their files, and a function that runs the COUNTING step on them."""
    for name, text in FAKES.items():
        (bindir / name).write_text(text)

    def prepare(engine, layout, fastq, mapped, tool=""):
        """fastq: {folder and name of the FASTQ files: reads}, mapped: {sample: reads in its BAM files}."""
        config = tas.cfg(conds=("wt",), workflows="MAPPING" + (tool and ",DEDUP"))
        config["SETTINGS"][tas.ID]["wt"].update(SAMPLES=list(mapped), GROUPS=["wt", "wt"], SEQUENCING=layout)
        config["BINS"] = str(dep.REPO / "scripts")
        if tool:
            config["DEDUP"] = {"TOOLS": {tool: tool}, tas.ID: {"wt": {tool: {"OPTIONS": {}}}}}
        tas.with_step(config, "COUNTING", tool="countreads", options={"QUANT": ""})
        config["COUNTING"].update(TOOLS={"countreads": "featureCounts"}, FEATURES={"gene": "gene_id"})
        files = {tmp_path / path.format(sample=sample, cond=f"{tas.ID}/wt"): gzip.compress(b"@r\nA\n+\nI\n" * reads)
                 for path, reads in fastq.items() for sample in mapped}
        for bamtype in ("sorted", "sorted_unique") + (("sorted_dedup", "sorted_unique_dedup") if tool else ()):
            files.update({tmp_path / f"MAPPED/{'-'.join(filter(None, ['star', tool]))}/{tas.ID}/wt/{sample}_mapped_{bamtype}.bam":
                          b"".join(b"r%d\n" % i for i in range(reads)) for sample, reads in mapped.items()})
        files[tmp_path / "GENOMES/ref.gtf.gz"] = gzip.compress(b"g1\tchr1\t11\t60\t+\n")
        for path, content in files.items():
            path.parent.mkdir(parents=True, exist_ok=True)
            path.write_bytes(content)
        monkeypatch.chdir(tmp_path)
        job, = _jobs(config, "COUNTING", engine)
        return lambda: (_nextflow if engine == "nf" else _snakemake)(tmp_path, bindir, job)

    return prepare


def _counts(path):
    """The line of the gene g1, by the names of the columns."""
    header, line = (x.split() for x in gzip.decompress(path.read_bytes()).decode().splitlines()[-2:])
    return dict(zip(header, line))


@pytest.mark.engine
@pytest.mark.parametrize("tool,missing", [
    # picard writes no FASTQ files, which is no reason to stop and none for a message
    ("picard", "TRIMMED_FASTQ/star-picard/E/wt/ip10_trimmed.fastq.gz"),
    ("umitools", "DEDUP_FASTQ/star-umitools/E/wt/ip10_dedup.fastq.gz"),
])
def test_counts_of_single_end_reads_after_a_deduplication(tmp_path, counting, tool, missing):
    """A file that a step writes and that is gone is named, and the mapped reads are counted without it."""
    fastq = {"FASTQ/{cond}/{sample}.fastq.gz": 2, f"TRIMMED_FASTQ/star-{tool}/{{cond}}/{{sample}}_trimmed.fastq.gz": 1}
    if tool == "umitools":
        fastq["DEDUP_FASTQ/star-umitools/{cond}/{sample}_dedup.fastq.gz"] = 1
    run = counting("nf", "single", fastq, {"ip1": 7, "ip10": 3}, tool)
    (tmp_path / missing).unlink()
    done = run()
    assert done.returncode == 0, done.stdout + done.stderr
    named = re.findall(r"WARN: (\S+) does not exist, its reads are missing in the summary", done.stdout + done.stderr)
    assert named == [str(tmp_path / missing)]
    summary = (tmp_path / f"COUNTS/star-{tool}/countreads/{tas.ID}/wt/summary").read_text()
    expected = {f"{sample}_{step}_fq.count": n for step, n in [("raw", "2"), ("trimmed", "1")] + [("dedup", "1")] * (tool == "umitools")
                for sample in ("ip1", "ip10") if f"{sample}_{step}.fastq.gz" not in missing}
    expected.update({f"{sample}_mapped_sorted{kind}.count": n for sample, n in (("ip1", "7"), ("ip10", "3"))
                     for kind in ("", "_unique", "_dedup", "_unique_dedup")})
    assert sorted(x.split("\t") for x in summary.splitlines()) == sorted(map(list, expected.items()))
    tables = tmp_path / f"COUNTS/Featurecounts_genes/star-{tool}/countreads/{tas.ID}/wt"
    for kind in ("", "_unique", "_dedup", "_unique_dedup"):
        assert _counts(tables / f"COUNTS_mapped{kind}.counts.gz") == {"ID": "g1", "Length": "50", "ip1": "7", "ip10": "3"}
    assert _counts(tables / "ip1_mapped_sorted.counts.gz")["ip1_mapped_sorted.bam"] == "7"
    assert "Assigned\t7" in (tables / "ip1_mapped_sorted.counts.summary").read_text()

    # a sample without one of its BAM files is an error, not a sample without these counts
    (tmp_path / f"MAPPED/star-{tool}/{tas.ID}/wt/ip10_mapped_sorted_unique.bam").unlink()
    done = run()
    assert done.returncode != 0
    assert re.search("no file found for sample 'E/wt/ip10' with '.*_mapped_sorted_unique.bam'", done.stdout + done.stderr)

@pytest.mark.parametrize("engine", ["smk", pytest.param("nf", marks=pytest.mark.engine)])
@pytest.mark.parametrize("layout", ["paired", "singlecell"])
def test_both_reads_of_a_sample_are_counted(tmp_path, counting, layout, engine):
    """Single-cell data has the files of paired-end data, its BAM files hold single reads."""
    done = counting(engine, layout, {"FASTQ/{cond}/{sample}_R1.fastq.gz": 2, "FASTQ/{cond}/{sample}_R2.fastq.gz": 2,
                                     "TRIMMED_FASTQ/star/{cond}/{sample}_R1_trimmed.fastq.gz": 1,
                                     "TRIMMED_FASTQ/star/{cond}/{sample}_R2_trimmed.fastq.gz": 1}, {"ip1": 7, "ip10": 3})()
    assert done.returncode == 0, done.stdout + done.stderr
    assert "does not exist" not in done.stdout + done.stderr
    counted = {path.name: path.read_text().strip() for path in (tmp_path / "COUNTS/star").rglob("*_fq.count")}
    name = "{sample}_{step}_{read}_fq.count" if engine == "nf" else "{sample}_{read}_{step}_fq.count"
    assert counted == {name.format(sample=sample, step=step, read=read): reads for sample in ("ip1", "ip10")
                       for step, reads in (("raw", "2"), ("trimmed", "1")) for read in ("R1", "R2")}
    table, = (tmp_path / "COUNTS/Featurecounts_genes").rglob("COUNTS_mapped.counts.gz")
    assert _counts(table) == {"ID": "g1", "Length": "50", "ip1": "7", "ip10": "3"}


@pytest.mark.parametrize("engine", ["smk", pytest.param("nf", marks=pytest.mark.engine)])
def test_paired_end_sample_without_mapped_reads_has_zero_counts(tmp_path, counting, engine):
    fastq = {f"{folder}_{read}{step}.fastq.gz": 1 for read in ("R1", "R2")
             for folder, step in (("FASTQ/{cond}/{sample}", ""), ("TRIMMED_FASTQ/star-picard/{cond}/{sample}", "_trimmed"))}
    done = counting(engine, "paired", fastq, {"ip1": 7, "ip10": 0}, "picard")()
    assert done.returncode == 0, done.stdout + done.stderr
    tables = {path.name: path for path in (tmp_path / "COUNTS/Featurecounts_genes").rglob("COUNTS_*.counts.gz")}
    for kind in ("", "_unique", "_dedup", "_unique_dedup"):
        assert _counts(tables[f"COUNTS_mapped{kind}.counts.gz"]) == {"ID": "g1", "Length": "50", "ip1": "7", "ip10": "0"}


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
