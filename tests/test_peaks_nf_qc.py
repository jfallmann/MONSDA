"""The ChIP QC of the Nextflow MACS templates (workflow PEAKQC of peakqc.nf), run with Nextflow.

The processes and their channel functions are taken from ``workflows/peakqc.nf`` and called
as the workflow of ``workflows/macs{2,3}.nf`` calls them, on files that stand for the output
of FilterPeakBam, FindPeaks, PeakConsensus, PeakIDRSummary and UnzipGenome. The tools are the
fakes of ``test_peak_qc_summary.py`` (samtools, preseq, run_spp.R, deepTools, HOMER,
MultiQC), ``PeakQCSummary.py`` runs for real. The shells of the Snakemake rules run on the
same input in a second directory. What both engines write has to be the same: the published
paths, file contents, logs and the calls of the tools, also what MultiQC finds in the
directory it reads (a directory of its own with a link per input, a sample under its label).

So this checks the scripts and the wiring of the channels, not the real tools.
"""

import gzip
import json
import os
import re
import shutil
import subprocess
import sys
from pathlib import Path

import pytest

smk_utils = pytest.importorskip("snakemake.utils")

import test_peak_qc_summary as smkqc  # noqa: E402

from MONSDA.Workflows import nf_paramize  # noqa: E402

# every test of this file starts Nextflow
pytestmark = pytest.mark.engine

REPO = Path(__file__).resolve().parents[1]
WORKFLOWS = REPO / "workflows"
# macs2.nf and macs2.smk are the templates of macs3 up to the name of the tool and
# MACS3_NUM_THREADS, compared as whole files in test_peaks_nf_parity.py
# (test_macs2_template_is_the_macs3_template): one run, for macs3
TOOLS = ["macs3"]
# a run with DEDUP: the QC reads the deduplicated unique reads, preseq the unique reads
TYPES = ["sorted", "sorted_unique", "sorted_dedup", "sorted_unique_dedup"]
QCTYPE = "sorted_unique_dedup"
Files = smkqc.Files

PREFIX = """def get_always(parameter){
    return params.containsKey(parameter) ? params[parameter] : null
}
BINS = get_always('BINS')
THREADS = 2
COMBO = 'map'
SCOMBO = 'map/TOOL'
PEAKSENV = 'TOOL'
LONGSAMPLES = []
PEAKTYPES = ['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup']
PEAKIDR = get_always('PEAKIDR') ?: null
PEAKCHIPQC = get_always('PEAKCHIPQC') ?: null
"""

# The outputs of the processes the QC reads from, as the templates emit them:
# FilterPeakBam.out.bam (sample, type, bam, bai) for the samples of QCBAMS, FindPeaks.out.peak
# (sample, type, peak file) and FindPeaks.out.macs (sample, type, files of MACS; nothing for
# a BAM without reads, one path for one file) for the samples of QCPEAKS,
# PeakConsensus.out.consensus, PeakIDRSummary.out.table, PeakSummary.out.tab (the summary of
# the peak calls of the run, one file) and UnzipGenome.out.unzipped
CHANNELS = """    top = "${workflow.workDir}/../PEAKS/${SCOMBO}"
    filtered = Channel.fromList(get_always('QCBAMS').split(',') as List).flatMap{ sample ->
        return PEAKTYPES.collect{ type -> tuple(sample, type, file("${top}/FILTERED/${sample}_mapped_${type}.bam"), file("${top}/FILTERED/${sample}_mapped_${type}.bam.bai")) }
    }
    peaks = Channel.fromList(get_always('QCPEAKS').split(',') as List).flatMap{ sample ->
        return PEAKTYPES.collect{ type -> tuple(sample, type, file("${top}/${sample}_peak_${type}.bed.gz")) }
    }
    macs = Channel.fromList(get_always('QCPEAKS').split(',') as List).flatMap{ sample ->
        return PEAKTYPES.collect{ type -> [sample, type, files("${top}/${sample}_peak_${type}_peaks.*")] }.findAll{ entry -> entry[2] }.collect{ entry -> tuple(entry[0], entry[1], entry[2].size() == 1 ? entry[2][0] : entry[2]) }
    }
    consensus = Channel.fromList(PEAKTYPES).map{ type -> tuple(type, file("${top}/CONSENSUS/consensus_${type}.bed.gz"), file("${top}/CONSENSUS/consensus_${type}.saf"), file("${top}/CONSENSUS/consensus_${type}.gtf.gz"), file("${top}/CONSENSUS/consensus_${type}.boolean.tsv.gz")) }
    idrtables = Channel.fromList(PEAKTYPES).map{ type -> tuple(type, file("${top}/IDR/idr_${type}_mqc.tsv")) }
    summary = Channel.fromPath("${top}/peak_summary.tsv")
    genome = Channel.fromPath("${workflow.workDir}/../GENOMES/genome.fa")
"""

# the outputs in the call of the template and the channels above
OUTPUTS = [
    ("FilterPeakBam.out.bam", "filtered"), ("FindPeaks.out.peak", "peaks"), ("FindPeaks.out.macs", "macs"),
    ("PeakConsensus.out.consensus", "consensus"), ("PeakIDRSummary.out.table", "idrtables"),
    ("PeakSummary.out.tab", "summary"), ("UnzipGenome.out.unzipped", "genome"),
]

# The fakes of the Snakemake tests as they are. The fake MultiQC lists what it finds in the
# directory it reads: the name, the file a link points to and its first line. Both engines
# hand MultiQC a directory of links; a link of a Nextflow task ends in the work directory of
# the task that wrote the file, at the path of the rule (_calls leaves the work directory out)
FAKE_TOOL = smkqc.FAKE_TOOL
assert "readlink -f" in FAKE_TOOL and "found %s" in FAKE_TOOL, FAKE_TOOL

# sample key -> reads of its filtered BAMs, peaks of an IP sample, read layout
CASES = {
    "A/ip1": {"reads": [("chr1", 100), ("chr1", 150), ("chr1", 200), ("chr2", 150)],
              "peaks": [("chr1", 90, 200), ("chr3", 1, 5)]},
    # an IP without peaks, MACS left no report; paired-end
    "A/ip2": {"reads": [("chr1", 100)] * 3, "peaks": [], "paired": True},
    "A/in1": {"reads": [("chr1", 7)] * 2},
    # a control without reads, the same sample name as in A
    "B/in1": {"reads": []},
    "B/ip1": {"reads": [("chr2", 20)] * 5, "peaks": [("chr2", 10, 50)]},
}
# tool options of the conditions, read per sample, and of the calls for all samples
SAMPLE_OPTIONS = {"A": {"PRESEQ": "-seg_len 100", "CROSSCORR": "-s=-100:5:600", "ANNOTATE": "-gid"}, "B": {}}
RUN_OPTIONS = {
    "FINGERPRINT": "--skipZeros", "CORRELATION": "--binSize 500", "CORRPLOT": "--corMethod pearson",
    "PROFILE": "-b 500 -a 500", "ANNOTATE": "-gid", "MULTI": "--title ChIP",
}
# consensus sets, one is empty
CONSENSUS = {"sorted": [("chr1", 90, 200)], "sorted_unique": [], "sorted_dedup": [("chr1", 90, 200), ("chr2", 10, 50)],
             "sorted_unique_dedup": [("chr1", 95, 200)]}
IDR_ROWS = ("A_ip1_vs_A_ip2\t10\t4",)
# what an earlier run left in the directory of the QC files
STALE = ["idr_sorted_mqc.tsv", f"idr_{QCTYPE}_mqc.tsv", f"A/ip2_peak_{QCTYPE}_peaks.xls", f"A/ip9_{QCTYPE}.flagstat",
         "A/ip9.lc_extrap.txt"]


def _label(sample):
    return re.sub(r"[^A-Za-z0-9_]", "_", sample)


def _ips(cases):
    return sorted(x for x in cases if "peaks" in cases[x])


def _bam(tool, sample, bamtype=QCTYPE):
    return f"PEAKS/map/{tool}/FILTERED/{sample}_mapped_{bamtype}.bam"


def _peak(tool, sample, bamtype=QCTYPE):
    return f"PEAKS/map/{tool}/{sample}_peak_{bamtype}.bed.gz"


def _consensus(tool, bamtype, ext="bed.gz"):
    return f"PEAKS/map/{tool}/CONSENSUS/consensus_{bamtype}.{ext}"


def _idrtable(tool, bamtype=QCTYPE):
    return f"PEAKS/map/{tool}/IDR/idr_{bamtype}_mqc.tsv"


def _summary(tool):
    return f"PEAKS/map/{tool}/peak_summary.tsv"


def _summary_rows(cases, bamtype):
    """The lines of the summary of the peak calls for a BAM type as PeakSummary.py writes
    them: an IP of A is called with the control A/in1, one of B has a control without reads."""
    rows = []
    for sample in _ips(cases):
        case = cases[sample]
        reads = len(case["reads"]) * (1 if bamtype.endswith("dedup") else 2)
        if sample.startswith("A/"):
            control, creads, status = "A/in1", str(len(cases["A/in1"]["reads"]) * (1 if bamtype.endswith("dedup") else 2)), "called with control"
        else:
            control, creads, status = "B/in1", "0", "WARNING: called without control: the control has no fragments"
        rows.append([sample, bamtype, control, str(reads), creads, str(len(case["peaks"])), status])
    return rows


def _qc(tool, name):
    return f"QC/PEAKS/map/{tool}/{name}"


def _log(tool, name, sample=None):
    return f"LOGS/map/{tool}/" + (sample + "/" if sample else "") + f"PEAKS/{tool}/peakqc_{name}.log"


def _write_peaks(path, intervals):
    path.parent.mkdir(parents=True, exist_ok=True)
    text = "".join(f"{c}\t{s}\t{e}\tp{i}\t250\t.\t8.1\t30.2\t27.5\t4\n" for i, (c, s, e) in enumerate(intervals))
    path.write_bytes(gzip.compress(text.encode()))


def _tree(root, tool, cases, idr_rows=IDR_ROWS):
    """Input of a run below root: filtered BAMs of the fake samtools with their indices for
    every sample and BAM type, peak files and reports of MACS for the IP samples, the
    consensus sets, the tables of the IDR step, the summary of the peak calls and the genome."""
    for sample, case in cases.items():
        for bamtype in TYPES:
            bam = root / _bam(tool, sample, bamtype)
            bam.parent.mkdir(parents=True, exist_ok=True)
            # the duplicates are still there in the BAMs that are not deduplicated
            reads = case["reads"] * (1 if bamtype.endswith("dedup") else 2)
            bam.write_text("".join(f"{c}\t{p}\n" for c, p in reads))
            Path(str(bam) + ".bai").write_text("index\n")
            if "peaks" not in case:
                continue
            _write_peaks(root / _peak(tool, sample, bamtype), case["peaks"])
            if case["peaks"]:
                prefix = str(root / _peak(tool, sample, bamtype))[:-len(".bed.gz")]
                Path(prefix + "_peaks.xls").write_text(f"# name = {os.path.basename(sample)}_peak_{bamtype}\n")
                # one sample with a second file of MACS, the output of FindPeaks is a list then
                if sample == "A/ip1":
                    Path(prefix + "_peaks.narrowPeak.gz").write_bytes(gzip.compress(b"chr1\t90\t200\n"))
    for bamtype in TYPES:
        _write_peaks(root / _consensus(tool, bamtype), CONSENSUS[bamtype])
        for ext in ("saf", "gtf.gz", "boolean.tsv.gz"):
            (root / _consensus(tool, bamtype, ext)).write_text("")
        table = root / _idrtable(tool, bamtype)
        table.parent.mkdir(parents=True, exist_ok=True)
        table.write_text(f"# id: 'peak_idr_{bamtype}'\npair\tpeaks_tested\tpeaks_passing_idr_0.05\n"
                         + "".join(x + "\n" for x in idr_rows))
    # the table of PeakSummary, the lines of all BAM types
    (root / _summary(tool)).write_text(
        "sample\tbam_type\tcontrol\tfragments_ip\tfragments_control\tpeaks\tstatus\n"
        + "".join("\t".join(row) + "\n" for bamtype in TYPES for row in _summary_rows(cases, bamtype)))
    (root / "GENOMES").mkdir()
    (root / "GENOMES" / "genome.fa").write_text(">chr1\nACGT\n")
    # the header of the Snakemake workflow creates TMP
    (root / "TMP").mkdir()


@pytest.fixture
def bindir(tmp_path):
    if not shutil.which("nextflow"):
        pytest.skip("nextflow not on PATH")
    path = tmp_path / "bin"
    path.mkdir()
    for tool in ("samtools", "preseq", "run_spp.R", "bamCoverage", "plotFingerprint", "multiBamSummary",
                 "plotCorrelation", "computeMatrix", "plotProfile", "annotatePeaks.pl", "multiqc"):
        (path / tool).write_text(smkqc.FAKE_SAMTOOLS if tool == "samtools" else FAKE_TOOL)
        (path / tool).chmod(0o755)
    # one annotation for both engines, the profile names it in a message
    smkqc.write_gz(tmp_path / "anno.gtf.gz", smkqc.GTF)
    return path


def _env(bindir, calls, genes, extra=None):
    env = dict(os.environ, FAKE_CALLS=str(calls), FAKE_GENES=str(genes), **(extra or {}))
    for name in ("FAKE_FAIL", "FAKE_FAIL_MSG", "FAKE_SILENT", "FAKE_CORR_HEADER"):
        if name not in (extra or {}):
            env.pop(name, None)
    # python3 of the rules is the interpreter of the tests
    env["PATH"] = str(bindir) + os.pathsep + os.path.dirname(sys.executable) + os.pathsep + env["PATH"]
    return env


def _annotation(bindir):
    return str(bindir.parent / "anno.gtf.gz")


def _qc_meta(bindir, cases, sample_options, run_options, anno=True, filteronly=()):
    """PEAKQCMETA as nf_peak_qc writes it: empty values are left out of run and sample."""
    samples = sorted(cases)
    ips = _ips(cases)
    meta = {"type": QCTYPE, "samples": samples, "labels": [_label(x) for x in samples],
            "extend": "--extendReads" if all(cases[x].get("paired") for x in samples) else ""}
    run = dict(run_options)
    if anno:
        meta["anno"] = _annotation(bindir)
        meta["annofmt"] = "-gtf"
    else:
        run.pop("PROFILE", None)
        run.pop("ANNOTATE", None)
    meta["run"] = {k: v for k, v in run.items() if v}
    meta["sample"] = {}
    for sample in samples:
        options = sample_options.get(sample.split("/")[0], {})
        entry = {"paired": True} if cases[sample].get("paired") else {}
        entry.update({k: options[k] for k in ("PRESEQ", "CROSSCORR") if options.get(k)})
        if anno and sample in ips and options.get("ANNOTATE"):
            entry["ANNOTATE"] = options["ANNOTATE"]
        if entry:
            meta["sample"][sample] = entry
    meta["filteronly"] = list(filteronly)
    return meta


def _consensus_meta(cases):
    """PEAKCONSENSUS as nf_peak_consensus writes it, the QC reads samples and labels."""
    ips = _ips(cases)
    return {"samples": ips, "labels": [_label(x) for x in ips], "groups": ["g"] * len(ips), "minreps": 2}


# --------------------------------------------------------------------------- #
# Snakemake: the shells of the rules, as test_peak_qc_summary.py runs them
# --------------------------------------------------------------------------- #


def _smk_jobs(root, bindir, tool, cases, sample_options, run_options, anno=True, idr=True):
    """The jobs of the QC of a run: (rule, sample or BAM type or None, what the shell of
    the rule is formatted with), with the values the rules of peakqc.smk get."""
    samples, ips = sorted(cases), _ips(cases)
    labels = " ".join(_label(x) for x in samples)
    annotation = _annotation(bindir)
    jobs = []
    for sample in samples:
        bam = _bam(tool, sample)
        base = _qc(tool, sample)
        options = sample_options.get(sample.split("/")[0], {})
        paired = cases[sample].get("paired")
        jobs.append(("PeakQC_samtools", sample, dict(
            input=Files(bam=bam, bai=bam + ".bai"),
            output=Files(flagstat=f"{base}_{QCTYPE}.flagstat", idxstats=f"{base}_{QCTYPE}.idxstats",
                         stats=f"{base}_{QCTYPE}.stats"),
            log=_log(tool, "samtools", sample))))
        jobs.append(("PeakQC_preseq", sample, dict(
            input=Files(bam=_bam(tool, sample, "sorted_unique")), output=Files(lc=f"{base}.lc_extrap.txt"),
            params=Files(paired="-P" if paired else "", ppara=options.get("PRESEQ", "")),
            log=_log(tool, "preseq", sample))))
        jobs.append(("PeakQC_crosscorr", sample, dict(
            input=Files(bam=bam), output=Files(spp=f"{base}_{QCTYPE}.spp.out", pdf=f"{base}_{QCTYPE}.spp.pdf"),
            params=Files(cpara=options.get("CROSSCORR", "")), log=_log(tool, "crosscorr", sample))))
        jobs.append(("PeakQC_bigwig", sample, dict(
            input=Files(bam=bam, bai=bam + ".bai"), output=Files(bw=f"{base}_{QCTYPE}.bw"),
            params=Files(pext="--extendReads" if paired else ""), log=_log(tool, "bigwig", sample))))
    bams = Files(bams=" ".join(_bam(tool, x) for x in samples), bais=" ".join(_bam(tool, x) + ".bai" for x in samples))
    extend = "--extendReads" if all(cases[x].get("paired") for x in samples) else ""
    jobs.append(("PeakQC_fingerprint", None, dict(
        input=bams,
        output=Files(raw=_qc(tool, f"fingerprint_{QCTYPE}.raw.txt"), metrics=_qc(tool, f"fingerprint_{QCTYPE}.qcmetrics.txt"),
                     pdf=_qc(tool, f"fingerprint_{QCTYPE}.pdf")),
        params=Files(labels=labels, pext=extend, fpara=run_options.get("FINGERPRINT", "")),
        log=_log(tool, "fingerprint"))))
    jobs.append(("PeakQC_correlation", None, dict(
        input=bams,
        output=Files(npz=_qc(tool, f"correlation_{QCTYPE}.npz"), tab=_qc(tool, f"correlation_{QCTYPE}.tab"),
                     pdf=_qc(tool, f"correlation_{QCTYPE}.pdf")),
        params=Files(labels=labels, cpara=run_options.get("CORRELATION", ""), ppara=run_options.get("CORRPLOT", "")),
        log=_log(tool, "correlation"))))
    homer = [_qc(tool, f"{x}_peak_{QCTYPE}.annotatePeaks.txt") for x in ips]
    if anno:
        jobs.append(("PeakQC_profile", None, dict(
            input=Files(bw=" ".join(_qc(tool, f"{x}_{QCTYPE}.bw") for x in samples)),
            output=Files(mat=_qc(tool, f"profile_{QCTYPE}.mat.gz"), tab=_qc(tool, f"profile_{QCTYPE}.tab"),
                         pdf=_qc(tool, f"profile_{QCTYPE}.pdf")),
            params=Files(anno=annotation, labels=labels, ppara=run_options.get("PROFILE", "")),
            log=_log(tool, "profile"))))
        fa = str(root / "GENOMES" / "genome.fa")
        for sample, out in zip(ips, homer):
            options = sample_options.get(sample.split("/")[0], {})
            jobs.append(("PeakQC_annotate", sample, dict(
                input=Files(pk=_peak(tool, sample), fa="GENOMES/genome.fa"), output=Files(anno=out),
                params=Files(anno=annotation, fmt="-gtf", fa=fa, apara=options.get("ANNOTATE", "")),
                log=_log(tool, "annotate", sample))))
        for bamtype in TYPES:
            jobs.append(("PeakQC_annotate_consensus", bamtype, dict(
                input=Files(pk=_consensus(tool, bamtype), fa="GENOMES/genome.fa"),
                output=Files(anno=_consensus(tool, bamtype, "annotatePeaks.txt")),
                params=Files(anno=annotation, fmt="-gtf", fa=fa, apara=run_options.get("ANNOTATE", "")),
                log=_log(tool, f"annotate_consensus_{bamtype}"))))
    peaks = " ".join(_peak(tool, x) for x in ips)
    jobs.append(("PeakQC_tables", None, dict(
        input=Files(bams=" ".join(_bam(tool, x) for x in ips), peaks=peaks, homer=" ".join(homer) if anno else "",
                    summary=_summary(tool)),
        output=Files(frip=_qc(tool, "frip_mqc.tsv"), peakcount=_qc(tool, "peakcount_mqc.tsv"),
                     summary=_qc(tool, "peak_summary_mqc.tsv"), anno=_qc(tool, "annotation_mqc.tsv") if anno else ""),
        params=Files(bins=str(REPO / "scripts"), labels=" ".join(_label(x) for x in ips), qctype=QCTYPE),
        log=_log(tool, "tables"))))
    # the files MultiQC gets a link for, as the rule builds them from the samples of the run
    persample = {key: " ".join(_qc(tool, x + suffix) for x in samples) for key, suffix, _ in smkqc.MQC_SAMPLE_FILES}
    jobs.append(("PeakQC_multiqc", None, dict(
        input=Files(qc="", runqc=" ".join(_qc(tool, x) for x in _runqc(anno)), peaks=peaks,
                    idr=_idrtable(tool) if idr else "", **persample),
        output=Files(html=f"QC/Multi/PEAKS/map/{tool}/multiqc_report.html"),
        params=Files(mpara=run_options.get("MULTI", ""), labels=labels, iplabels=" ".join(_label(x) for x in ips)),
        log=_log(tool, "multiqc"))))
    return jobs


def _runqc(anno=True):
    """input.runqc of PeakQC_multiqc: the files of the run MultiQC reads, in the order of the rule."""
    names = [f"fingerprint_{QCTYPE}.raw.txt", f"fingerprint_{QCTYPE}.qcmetrics.txt", f"correlation_{QCTYPE}.tab",
             "frip_mqc.tsv", "peakcount_mqc.tsv", "peak_summary_mqc.tsv"]
    return names + ([f"profile_{QCTYPE}.tab", "annotation_mqc.tsv"] if anno else [])


def _smk(root, bindir, rule, fmt, extra=None):
    """Run the shell of a rule in root. Snakemake removes the outputs of an earlier run of
    the job, creates the directories of outputs and log and runs the shell in bash strict
    mode."""
    for files in (fmt.get("output"), fmt.get("log")):
        for path in (vars(files).values() if isinstance(files, Files) else [files]):
            if path:
                (root / path).parent.mkdir(parents=True, exist_ok=True)
                if files is not fmt.get("log") and (root / path).exists():
                    (root / path).unlink()
    cmd = smk_utils.format(smkqc._shell(rule), threads=2, **fmt)
    return subprocess.run(["bash", "-c", "set -euo pipefail; " + cmd], cwd=root, capture_output=True, text=True,
                          timeout=120, env=_env(bindir, root / "calls.txt", root / "genes_seen.bed", extra))


def _snakemake(root, bindir, tool, cases, sample_options=SAMPLE_OPTIONS, run_options=RUN_OPTIONS, anno=True, idr=True,
               extra=None, only=None):
    """All jobs of the QC, or the ones of 'only': (rule, sample or BAM type or None)."""
    ran = 0
    for rule, key, fmt in _smk_jobs(root, bindir, tool, cases, sample_options, run_options, anno, idr):
        if only is not None and (rule, key) not in only:
            continue
        proc = _smk(root, bindir, rule, fmt, extra)
        assert proc.returncode == 0, (rule, key, proc.stderr)
        ran += 1
    return ran


# --------------------------------------------------------------------------- #
# Nextflow
# --------------------------------------------------------------------------- #


def _source(tool):
    header = (WORKFLOWS / "header.nf").read_text()
    helpers = header[header.index("//Post-processing sub-workflows run once"):header.index("//Params from CL")]
    macs = (WORKFLOWS / f"{tool}.nf").read_text()
    # the call as the workflow of the template makes it
    call = re.search(r"\n(    if \(PEAKCHIPQC\)\{\n.*?\n    \}\n)", macs, flags=re.S).group(1)
    assert call.count("\n") == 3 and "        PEAKQC(" in call, call
    for old, new in OUTPUTS:
        assert call.count(old) == 1, (old, call)
        call = call.replace(old, new)
    workflow = "\nworkflow {\n" + CHANNELS + call + "}\n"
    return (PREFIX.replace("TOOL", tool) + helpers + (WORKFLOWS / "peakfilter.nf").read_text()
            + (WORKFLOWS / "peakconsensus.nf").read_text() + (WORKFLOWS / "peakqc.nf").read_text() + workflow)


def _nextflow(root, bindir, tool, cases, sample_options=SAMPLE_OPTIONS, run_options=RUN_OPTIONS, anno=True, idr=True,
              extra=None, bams=None, qc=True, meta=True, resume=False):
    """bams are the samples FilterPeakBam has BAMs for; qc and meta: with the parameters
    PEAKCHIPQC and PEAKQCMETA."""
    workflow = root / "peaks.nf"
    workflow.write_text(nf_paramize(_source(tool)))
    args = ["--BINS", str(REPO / "scripts"), "--QCBAMS", ",".join(sorted(cases) if bams is None else bams),
            "--QCPEAKS", ",".join(_ips(cases)), "--PEAKCONSENSUS", json.dumps(_consensus_meta(cases))]
    if qc:
        args += ["--PEAKCHIPQC", "enabled"]
    if meta:
        args += ["--PEAKQCMETA", json.dumps(_qc_meta(bindir, cases, sample_options, run_options, anno))]
    if idr:
        args += ["--PEAKIDR", "enabled"]
    # one file for the calls of all tasks: HOMER and MultiQC do not run in the work
    # directory of their task
    env = _env(bindir, root / "calls.txt", root / "genes_seen.bed", extra)
    env["JAVA_TOOL_OPTIONS"] = "-XX:-UseContainerSupport"
    return subprocess.run(
        ["nextflow", "run", str(workflow), "-ansi-log", "false", "-work-dir", str(root / "work")]
        + (["-resume"] if resume else []) + args,
        cwd=root, capture_output=True, text=True, timeout=900, env=env,
    )


def _scripts(root, marker=""):
    return [x for x in (root / "work").glob("*/*/.command.sh") if marker in x.read_text()]


def _tasks(root):
    return len(_scripts(root))


def _calls(root):
    """The calls of the fake tools in a run directory, without what differs between two
    runs: the directory of the run, the work directory of a task, the genome HOMER gets by
    its absolute path and the names of temporary directories."""
    found = []
    calls = root / "calls.txt"
    for line in (calls.read_text().splitlines() if calls.exists() else []):
        line = re.sub(r"\S+/genome\.fa\b", "<genome>", line)
        line = line.replace(str(root) + "/", "<run>/")
        line = re.sub(r"<run>/work/\w\w/\w+/", "<run>/", line)
        found.append(re.sub(r"\b(peakqc_\w+)\.\w{6}\b", r"\1.XXXXXX", line))
    return sorted(found)


def _published(root, tops=("PEAKS", "QC", "LOGS")):
    """Published files below root: path -> link target, or None for a file."""
    return {
        str(p.relative_to(root)): (os.readlink(p) if p.is_symlink() else None)
        for top in tops if (root / top).is_dir() for p in (root / top).rglob("*") if p.is_symlink() or p.is_file()
    }


def _content(path):
    """The bytes of a file, those of a gzip file unpacked: its header holds the second it was
    made. By the first bytes, the fake tools write text into some files named .gz."""
    data = path.read_bytes()
    return gzip.decompress(data) if data.startswith(b"\x1f\x8b") else data


def _assert_same(nf, smk):
    published, expected = _published(nf), _published(smk)
    assert sorted(published) == sorted(expected)
    assert published == expected
    for path in published:
        assert _content(nf / path) == _content(smk / path), path
    return published


def _inputs(root):
    """The files of _tree: what is there before the QC runs."""
    return set(_published(root, tops=("PEAKS",)))


def _found(root):
    """What the fake MultiQC found in the directory it read: name -> (the file a link points
    to or 'copy', number of lines, the line a name is taken from)."""
    found = {}
    for line in _calls(root):
        if line.startswith("found "):
            # the first line of a table has tabs of its own
            name, to, lines, first = line[len("found "):].split("\t", 3)
            found[name] = (to, int(lines), first)
    return found


@pytest.mark.parametrize("tool", TOOLS)
def test_nextflow_writes_what_snakemake_writes(tmp_path, bindir, tool):
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    for root in (nf, smk):
        _tree(root, tool, CASES)
        # files of an earlier run in the directory of the QC files: the copy of an IDR table,
        # the copy of a report of MACS and the files of a sample that is not part of the run
        # any more. MultiQC read that directory, now it reads its inputs only: the files stay
        # and are not in the report, in both engines
        for name in STALE:
            (root / _qc(tool, name)).parent.mkdir(parents=True, exist_ok=True)
            (root / _qc(tool, name)).write_text("old\n")
    inputs = _inputs(nf)
    assert _snakemake(smk, bindir, tool, CASES) == 32
    result = _nextflow(nf, bindir, tool, CASES)
    assert result.returncode == 0, result.stdout + result.stderr

    # same paths, same content, the logs as well
    published = _assert_same(nf, smk)
    written = set(published) - inputs
    samples, ips = sorted(CASES), _ips(CASES)
    expected = set()
    for sample in samples:
        expected |= {_qc(tool, f"{sample}_{QCTYPE}.{ext}") for ext in ("flagstat", "idxstats", "stats", "spp.out", "spp.pdf", "bw")}
        expected.add(_qc(tool, f"{sample}.lc_extrap.txt"))
        expected |= {_log(tool, x, sample) for x in ("samtools", "preseq", "crosscorr", "bigwig")}
    for sample in ips:
        expected |= {_qc(tool, f"{sample}_peak_{QCTYPE}.annotatePeaks.txt"), _log(tool, "annotate", sample)}
    for name in ("fingerprint", "correlation", "profile"):
        exts = {"fingerprint": ("raw.txt", "qcmetrics.txt", "pdf"), "correlation": ("npz", "tab", "pdf"),
                "profile": ("mat.gz", "tab", "pdf")}[name]
        expected |= {_qc(tool, f"{name}_{QCTYPE}.{ext}") for ext in exts}
        expected.add(_log(tool, name))
    for bamtype in TYPES:
        expected |= {_consensus(tool, bamtype, "annotatePeaks.txt"), _log(tool, f"annotate_consensus_{bamtype}")}
    expected |= {_qc(tool, f"{x}_mqc.tsv") for x in ("frip", "peakcount", "peak_summary", "annotation")}
    expected |= {_log(tool, "tables"), _log(tool, "multiqc")}
    expected |= {f"QC/Multi/PEAKS/map/{tool}/multiqc_report.html", f"QC/Multi/PEAKS/map/{tool}/multiqc_data.zip"}
    # nothing is copied into the directory of the QC files any more, what an earlier run left is as it was
    stale = {_qc(tool, x) for x in STALE}
    assert written == expected | stale
    assert all((nf / x).read_text() == "old\n" for x in stale)
    # regular files, nothing links into the work directory
    assert all(published[x] is None for x in written)
    assert _tasks(nf) == 32

    # the tools were called as the rules call them, MultiQC found the same files
    calls = _calls(nf)
    assert calls == _calls(smk)
    assert [x for x in calls if x.startswith(("broken ", "directory "))] == []
    # MultiQC runs in a directory of its own below TMP and reads nothing else
    assert "cwd <run>/TMP/peakqc_multiqc.XXXXXX" in calls
    assert ("multiqc -f --title ChIP --cl-config fn_clean_exts: ['.'] --cl-config fn_clean_trim: [] -m samtools -m preseq "
            "-m phantompeakqualtools -m deeptools -m macs2 -m custom_content -n multiqc_report.html "
            f"--cl-config data_dir_name: multiqc_data -k json -z -o <run>/QC/Multi/PEAKS/map/{tool} .") in calls
    # a link per input of the rule, a file of a sample under the label of the sample; the
    # reports of MACS are copies that name the run by the label
    found = _found(nf)
    assert found == _found(smk)
    scanned = {}
    for sample in samples:
        for key, suffix, name in smkqc.MQC_SAMPLE_FILES:
            scanned[_label(sample) + name] = "<run>/" + _qc(tool, sample + suffix)
    scanned.update({x: "<run>/" + _qc(tool, x) for x in _runqc()})
    scanned[f"idr_{QCTYPE}_mqc.tsv"] = "<run>/" + _idrtable(tool)
    scanned.update({f"{_label(x)}.macs_peaks.xls": "copy" for x in ips if CASES[x]["peaks"]})
    assert {name: entry[0] for name, entry in found.items()} == scanned
    assert {name: entry[2] for name, entry in found.items() if name.endswith(".macs_peaks.xls")} == {
        "A_ip1.macs_peaks.xls": "# name = A_ip1", "B_ip1.macs_peaks.xls": "# name = B_ip1"}
    # the reports of MACS themselves are as they were
    assert (nf / (_peak(tool, "A/ip1")[:-len(".bed.gz")] + "_peaks.xls")).read_text() == f"# name = ip1_peak_{QCTYPE}\n"
    assert (nf / _log(tool, "multiqc")).read_text() == (
        f"no report of MACS for {_peak(tool, 'A/ip2')}\nfake multiqc\n")

    # per sample: the option of the condition and the read layout of the sample
    assert f"preseq lc_extrap -B -o {_qc(tool, 'A/ip1.lc_extrap.txt')} -seg_len 100 {_bam(tool, 'A/ip1', 'sorted_unique')}" in calls
    assert f"preseq lc_extrap -B -P -o {_qc(tool, 'A/ip2.lc_extrap.txt')} -seg_len 100 {_bam(tool, 'A/ip2', 'sorted_unique')}" in calls
    assert f"preseq lc_extrap -B -o {_qc(tool, 'B/ip1.lc_extrap.txt')} {_bam(tool, 'B/ip1', 'sorted_unique')}" in calls
    spp = [x for x in calls if x.startswith("run_spp.R")]
    assert len(spp) == 4 and sum(1 for x in spp if x.endswith(" -tmpdir=TMP -s=-100:5:600")) == 3
    assert f"run_spp.R -c={_bam(tool, 'B/ip1')} -savp={_qc(tool, f'B/ip1_{QCTYPE}.spp.pdf')} " \
           f"-out={_qc(tool, f'B/ip1_{QCTYPE}.spp.out')} -tmpdir=TMP" in spp
    coverage = [x for x in calls if x.startswith("bamCoverage")]
    assert len(coverage) == 4 and [x for x in coverage if "--extendReads" in x] == [
        f"bamCoverage -b {_bam(tool, 'A/ip2')} -o {_qc(tool, f'A/ip2_{QCTYPE}.bw')} --normalizeUsing CPM --extendReads -p 2"]
    # the BAM without reads: empty files, no call
    for ext in ("spp.out", "spp.pdf", "bw"):
        assert (nf / _qc(tool, f"B/in1_{QCTYPE}.{ext}")).read_text() == ""
    assert (nf / _log(tool, "bigwig", "B/in1")).read_text() == f"File {_bam(tool, 'B/in1')} empty\n"

    # all samples in one call, in the order of the labels, without the BAM without reads;
    # --extendReads only if every sample is paired-end
    withreads = [x for x in samples if CASES[x]["reads"]]
    bams, labels = " ".join(_bam(tool, x) for x in withreads), " ".join(_label(x) for x in withreads)
    assert (f"plotFingerprint -b {bams} --labels {labels} --outRawCounts {_qc(tool, f'fingerprint_{QCTYPE}.raw.txt')} "
            f"--outQualityMetrics {_qc(tool, f'fingerprint_{QCTYPE}.qcmetrics.txt')} "
            f"--plotFile {_qc(tool, f'fingerprint_{QCTYPE}.pdf')} -p 2 --skipZeros") in calls
    assert (f"multiBamSummary bins --bamfiles {bams} --labels {labels} --outFileName {_qc(tool, f'correlation_{QCTYPE}.npz')} "
            "-p 2 --binSize 500") in calls
    assert [x for x in calls if x.startswith("plotCorrelation")] == [
        f"plotCorrelation --corData {_qc(tool, f'correlation_{QCTYPE}.npz')} --corMethod spearman --whatToPlot heatmap "
        f"--plotNumbers --skipZeros --plotFile {_qc(tool, f'correlation_{QCTYPE}.pdf')} "
        f"--outFileCorMatrix {_qc(tool, f'correlation_{QCTYPE}.tab')} --corMethod pearson"]
    assert (nf / _qc(tool, f"correlation_{QCTYPE}.tab")).read_text() == smkqc.CORRMATRIX
    for name in ("fingerprint", "correlation"):
        assert (nf / _log(tool, name)).read_text() == f"File {_bam(tool, 'B/in1')} empty, left out\n"
    tracks = " ".join(_qc(tool, f"{x}_{QCTYPE}.bw") for x in withreads)
    assert (f"computeMatrix scale-regions -S {tracks} -R TMP/peakqc_profile.XXXXXX/genes.bed --samplesLabel {labels} "
            f"-o {_qc(tool, f'profile_{QCTYPE}.mat.gz')} -p 2 -b 500 -a 500") in calls
    assert (nf / _log(tool, "profile")).read_text() == f"File {_qc(tool, f'B/in1_{QCTYPE}.bw')} empty, left out\n"
    # the genes of the staged annotation reached computeMatrix
    assert (nf / "genes_seen.bed").read_text() == (smk / "genes_seen.bed").read_text()
    assert len((nf / "genes_seen.bed").read_text().splitlines()) == 3

    # HOMER: the option of the condition for a sample, the one of the run for the consensus
    # sets; not called for a sample or a set without peaks
    homer = [x for x in calls if x.startswith("annotatePeaks.pl")]
    assert sorted(homer) == sorted(["annotatePeaks.pl peaks.bed <genome> -gtf annotation -gid"] * 4
                                   + ["annotatePeaks.pl peaks.bed <genome> -gtf annotation"])
    assert (nf / _qc(tool, f"A/ip2_peak_{QCTYPE}.annotatePeaks.txt")).read_text() == ""
    assert (nf / _log(tool, "annotate", "A/ip2")).read_text() == f"File {_peak(tool, 'A/ip2')} empty\n"
    assert (nf / _consensus(tool, "sorted_unique", "annotatePeaks.txt")).read_text() == ""
    assert len((nf / _consensus(tool, "sorted_dedup", "annotatePeaks.txt")).read_text().splitlines()) == 3

    # the tables: a row per IP sample in the order of the labels
    rows = [x.split("\t") for x in (nf / _qc(tool, "frip_mqc.tsv")).read_text().splitlines() if not x.startswith("#")]
    assert rows[1:] == [["A_ip1", "2", "4", "0.500000"], ["A_ip2", "0", "3", "0.000000"], ["B_ip1", "5", "5", "1.000000"]]
    rows = [x.split("\t") for x in (nf / _qc(tool, "peakcount_mqc.tsv")).read_text().splitlines() if not x.startswith("#")]
    assert rows[1:] == [["A_ip1", "2"], ["A_ip2", "0"], ["B_ip1", "1"]]
    rows = [x.split("\t") for x in (nf / _qc(tool, "annotation_mqc.tsv")).read_text().splitlines() if not x.startswith("#")]
    assert [x[0] for x in rows[1:]] == ["A_ip1", "A_ip2", "B_ip1"]
    # the summary of the peak calls: the lines of the BAM type of the QC, samples and controls by their label
    rows = [x.split("\t") for x in (nf / _qc(tool, "peak_summary_mqc.tsv")).read_text().splitlines() if not x.startswith("#")]
    assert rows[0] == ["sample", "control", "fragments_ip", "fragments_control", "peaks", "status"]
    assert rows[1:] == [["A_ip1", "A_in1", "4", "2", "2", "called with control"],
                        ["A_ip2", "A_in1", "3", "2", "0", "called with control"],
                        ["B_ip1", "B_in1", "5", "0", "1", "WARNING: called without control: the control has no fragments"]]
    assert (nf / _log(tool, "tables")).read_text() == ""


def test_changed_options_take_effect_in_a_resumed_run(tmp_path, bindir):
    """A second run of the directory with -resume, after the tool option CROSSCORR of one
    condition and MULTI changed. Snakemake runs a job again when its params change.
    Nextflow has to do the same: what a task needs to know is its input, so the tasks that
    are concerned run again and the others come from the cache."""
    tool = "macs3"
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    for root in (nf, smk):
        _tree(root, tool, CASES)
    _snakemake(smk, bindir, tool, CASES)
    result = _nextflow(nf, bindir, tool, CASES)
    assert result.returncode == 0, result.stdout + result.stderr
    _assert_same(nf, smk)
    assert _tasks(nf) == 32

    sample_options = {"A": dict(SAMPLE_OPTIONS["A"], CROSSCORR="-s=-100:10:600"), "B": {}}
    run_options = dict(RUN_OPTIONS, MULTI="--title Other")
    again = {("PeakQC_crosscorr", x) for x in CASES if x.startswith("A/")} | {("PeakQC_multiqc", None)}
    assert _snakemake(smk, bindir, tool, CASES, sample_options, run_options, only=again) == 4
    result = _nextflow(nf, bindir, tool, CASES, sample_options, run_options, resume=True)
    assert result.returncode == 0, result.stdout + result.stderr
    _assert_same(nf, smk)
    assert _tasks(nf) == 32 + 4
    # the calls of both runs
    calls = _calls(nf)
    assert calls == _calls(smk)
    assert len([x for x in calls if x.endswith(" -tmpdir=TMP -s=-100:10:600")]) == 3
    assert len([x for x in calls if x.startswith("multiqc -f --title Other --cl-config ")]) == 1

    # nothing changed: nothing runs
    result = _nextflow(nf, bindir, tool, CASES, sample_options, run_options, resume=True)
    assert result.returncode == 0, result.stdout + result.stderr
    assert _tasks(nf) == 36
    _assert_same(nf, smk)


@pytest.mark.parametrize("idr", [False, True])
def test_without_annotation_no_profile_and_no_homer(tmp_path, bindir, idr):
    """Without annotation the profile and the annotation of the peaks are left out and the
    tables are two. Without IDR MultiQC gets no table of that step, and none either if IDR
    is switched on and found no pair."""
    tool = "macs3"
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    for root in (nf, smk):
        _tree(root, tool, CASES, idr_rows=())
    inputs = _inputs(nf)
    assert _snakemake(smk, bindir, tool, CASES, anno=False, idr=idr) == 24
    result = _nextflow(nf, bindir, tool, CASES, anno=False, idr=idr)
    assert result.returncode == 0, result.stdout + result.stderr
    published = _assert_same(nf, smk)
    assert _tasks(nf) == 24
    written = set(published) - inputs
    assert not [x for x in written if "annotat" in x or "profile" in x or "/idr_" in x]
    assert {_qc(tool, f"{x}_mqc.tsv") for x in ("frip", "peakcount", "peak_summary")} <= written
    calls = _calls(nf)
    assert calls == _calls(smk)
    assert not [x for x in calls if x.startswith(("annotatePeaks.pl", "computeMatrix", "plotProfile"))]
    # MultiQC gets the files of the run the rule names without annotation, the table of the
    # IDR step only with a pair
    found = _found(nf)
    assert found == _found(smk)
    assert {x for x in found if not x.split(".")[0] in {_label(s) for s in CASES}} == set(_runqc(anno=False))
    log = (nf / _log(tool, "multiqc")).read_text()
    assert (f"no pair in {_idrtable(tool)}, left out\n" in log) == idr
    assert f"QC/Multi/PEAKS/map/{tool}/multiqc_report.html" in written


@pytest.mark.parametrize("failing,message", [("preseq", smkqc.PRESEQ_DATA_MESSAGES[0]), ("run_spp.R", smkqc.SPP_DATA_MESSAGES[0])])
def test_library_a_tool_stops_on_gives_empty_files_in_both_engines(tmp_path, bindir, failing, message):
    """preseq and run_spp.R stop on some libraries, with a message that names the library as
    the reason. The files are written empty, the log says so and the run goes on to the
    report."""
    tool = "macs3"
    cases = {x: CASES[x] for x in ("A/ip1", "A/in1")}
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    for root in (nf, smk):
        _tree(root, tool, cases)
    extra = {"FAKE_FAIL": failing, "FAKE_FAIL_MSG": message}
    _snakemake(smk, bindir, tool, cases, extra=extra)
    result = _nextflow(nf, bindir, tool, cases, extra=extra)
    assert result.returncode == 0, result.stdout + result.stderr
    published = _assert_same(nf, smk)
    assert f"QC/Multi/PEAKS/map/{tool}/multiqc_report.html" in published
    for sample in cases:
        if failing == "preseq":
            assert (nf / _qc(tool, f"{sample}.lc_extrap.txt")).read_text() == ""
            assert (nf / _log(tool, "preseq", sample)).read_text() == (
                f"preseq: {message}\npreseq lc_extrap failed for {_bam(tool, sample, 'sorted_unique')}, writing an empty file\n")
        else:
            assert (nf / _qc(tool, f"{sample}_{QCTYPE}.spp.out")).read_text() == ""
            assert (nf / _log(tool, "crosscorr", sample)).read_text() == (
                f"run_spp.R: {message}\nrun_spp.R failed for {_bam(tool, sample)}, writing empty files\n")
    # the empty files are inputs of the report as any other
    found = _found(nf)
    assert found == _found(smk) and {"A_ip1.lc_extrap.txt", "A_ip1.spp.out"} <= set(found)


# --------------------------------------------------------------------------- #
# Errors stop the run
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("failing,rule,name,option,unique", [
    ("preseq", "PeakQC_preseq", "preseq", "PRESEQ", "sorted_unique"),
    ("run_spp.R", "PeakQC_crosscorr", "crosscorr", "CROSSCORR", QCTYPE),
])
def test_other_failure_of_preseq_or_run_spp_stops_both_engines(tmp_path, bindir, failing, rule, name, option, unique):
    """Any other failure of preseq or run_spp.R, e.g. a wrong argument in the tool option, is
    an error: no empty file for every sample and no report without the numbers. The message
    of the tool and the one of the rule are shown with the error of the Nextflow task."""
    tool = "macs3"
    cases = {x: CASES[x] for x in ("A/ip1", "A/in1")}
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    for root in (nf, smk):
        _tree(root, tool, cases)
    extra = {"FAKE_FAIL": failing, "FAKE_FAIL_MSG": "ERROR: cannot open file: -bogus"}
    job = [x for x in _smk_jobs(smk, bindir, tool, cases, SAMPLE_OPTIONS, RUN_OPTIONS) if x[:2] == (rule, "A/ip1")]
    assert len(job) == 1
    proc = _smk(smk, bindir, job[0][0], job[0][2], extra)
    tested = "preseq lc_extrap" if failing == "preseq" else "run_spp.R"
    error = f"ERROR: {tested} failed for {_bam(tool, 'A/ip1', unique)}"
    assert proc.returncode == 1 and error in proc.stderr and f"tool option {option}" in proc.stderr
    log = (smk / _log(tool, name, "A/ip1")).read_text()
    assert log.index(f"{failing}: ERROR: cannot open file: -bogus") < log.index(error)

    result = _nextflow(nf, bindir, tool, cases, extra=extra)
    output = result.stdout + result.stderr
    assert result.returncode != 0, output
    assert rule in output
    # the task of either sample can be the one that stops the run
    assert re.search(rf"ERROR: {re.escape(tested)} failed for PEAKS/map/macs3/FILTERED/A/\w+_mapped_{unique}\.bam", output), output
    assert f"tool option {option}" in output and f"{failing}: ERROR: cannot open file: -bogus" in output
    # the log of a failed task is not published, and there is no report
    assert not [x for x in _published(nf, tops=("LOGS",)) if x.endswith(f"peakqc_{name}.log")]
    assert not (nf / "QC" / "Multi").exists()


def test_homer_without_output_stops_both_engines(tmp_path, bindir):
    """HOMER ends an argument it does not know with a message, no output and exit status 0.
    The rule fails then. The log of a failed Nextflow task is not published, its content is
    shown with the error instead: the message of HOMER and the one of the rule."""
    tool = "macs3"
    cases = {x: CASES[x] for x in ("A/ip1", "A/in1")}
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    for root in (nf, smk):
        _tree(root, tool, cases)
    extra = {"FAKE_SILENT": "annotatePeaks.pl"}
    job = [x for x in _smk_jobs(smk, bindir, tool, cases, SAMPLE_OPTIONS, RUN_OPTIONS) if x[0] == "PeakQC_annotate"]
    assert len(job) == 1
    proc = _smk(smk, bindir, job[0][0], job[0][2], extra)
    error = f"ERROR: annotatePeaks.pl wrote no annotation for {_peak(tool, 'A/ip1')}"
    assert proc.returncode == 1 and error in proc.stderr
    log = (smk / _log(tool, "annotate", "A/ip1")).read_text()
    assert log.index("annotatePeaks.pl: -sizes not recognized") < log.index(error)

    result = _nextflow(nf, bindir, tool, cases, extra=extra)
    output = result.stdout + result.stderr
    assert result.returncode != 0, output
    assert "PeakQC_annotate" in output
    # the task of the sample or of a consensus set can be the one that stops the run
    assert re.search(r"ERROR: annotatePeaks\.pl wrote no annotation for PEAKS/map/macs3/\S+\.bed\.gz", output), output
    assert "annotatePeaks.pl: -sizes not recognized" in output
    # the temporary directory of the task is removed as by the rule. A task that Nextflow
    # ended because the other one had failed (no exit status of its own, or that of a
    # signal) runs its clean-up as well, but Nextflow does not wait for it: the directory
    # can still be there when Nextflow returns, so such a task is left out
    checked = 0
    for script in _scripts(nf, "annotatePeaks.pl peaks.bed"):
        status = script.parent / ".exitcode"
        if not status.exists() or not status.read_text().strip().isdigit() or int(status.read_text()) > 128:
            continue
        checked += 1
        if (script.parent / "TMP").exists():
            assert list((script.parent / "TMP").iterdir()) == []
    # the task that failed has an exit status of its own: the check is never empty
    assert checked
    # nothing of the sample is published, and no report (the task of a consensus set without
    # peaks does not call HOMER and can have ended before)
    assert not (nf / _qc(tool, f"A/ip1_peak_{QCTYPE}.annotatePeaks.txt")).exists()
    assert not (nf / _log(tool, "annotate", "A/ip1")).exists()
    assert not (nf / "QC" / "Multi").exists()


def test_failing_tool_stops_both_engines(tmp_path, bindir):
    """A deepTools call that stops on BAMs with reads is an error (a wrong argument in the
    tool option), no empty file. The log of the task is shown with the error."""
    tool = "macs3"
    cases = {x: CASES[x] for x in ("A/ip1", "A/in1")}
    nf, smk = tmp_path / "nf", tmp_path / "smk"
    for root in (nf, smk):
        _tree(root, tool, cases)
    extra = {"FAKE_FAIL": "multiBamSummary"}
    job = [x for x in _smk_jobs(smk, bindir, tool, cases, SAMPLE_OPTIONS, RUN_OPTIONS) if x[0] == "PeakQC_correlation"]
    proc = _smk(smk, bindir, job[0][0], job[0][2], extra)
    assert proc.returncode != 0
    assert "multiBamSummary: boom" in (smk / _log(tool, "correlation")).read_text()
    result = _nextflow(nf, bindir, tool, cases, extra=extra)
    output = result.stdout + result.stderr
    assert result.returncode != 0, output
    assert "PeakQC_correlation" in output and "multiBamSummary: boom" in output
    assert not [x for x in _published(nf) if "correlation" in x]
    assert not (nf / "QC" / "Multi").exists()


def test_sample_of_the_qc_without_bam_stops_the_run(tmp_path, bindir):
    """Snakemake does not start a job with a missing input. The calls for all samples are
    never made on fewer BAMs than the QC has samples."""
    tool = "macs3"
    nf = tmp_path / "nf"
    _tree(nf, tool, CASES)
    result = _nextflow(nf, bindir, tool, CASES, bams=[x for x in sorted(CASES) if x != "B/in1"])
    output = result.stdout + result.stderr
    assert result.returncode != 0, output
    assert (f"PEAKQC BAMs: files of type {QCTYPE} for [A/in1, A/ip1, A/ip2, B/ip1], "
            "expected for [A/in1, A/ip1, A/ip2, B/in1, B/ip1]") in output, output
    assert not [x for x in _published(nf, tops=("QC",)) if "fingerprint" in x or "correlation" in x or "/Multi/" in x]


def test_run_without_the_qc_parameter_stops(tmp_path, bindir):
    """The samples, the BAM type and the options of the QC are never guessed in the template."""
    nf = tmp_path / "nf"
    _tree(nf, "macs3", CASES)
    result = _nextflow(nf, bindir, "macs3", CASES, meta=False)
    assert result.returncode != 0, result.stdout + result.stderr
    assert "peak_run_meta: parameter 'PEAKQCMETA' is not set" in result.stdout + result.stderr
    assert _tasks(nf) == 0


def test_without_the_switch_no_qc_runs(tmp_path, bindir):
    """PEAKCHIPQC is not set unless CHIPQC is switched on: no task, no file."""
    nf = tmp_path / "nf"
    _tree(nf, "macs3", CASES)
    inputs = _inputs(nf)
    result = _nextflow(nf, bindir, "macs3", CASES, qc=False, meta=False)
    assert result.returncode == 0, result.stdout + result.stderr
    assert _tasks(nf) == 0
    assert set(_published(nf, tops=("PEAKS",))) == inputs
    assert not (nf / "QC").exists() and not (nf / "LOGS").exists()


# --------------------------------------------------------------------------- #
# BAMs that are filtered for the QC only
# --------------------------------------------------------------------------- #

FILTER_WORKFLOW = """
workflow {
    peak_filter_inputs(['A/ip1:A/in1'], PEAKTYPES).mix(peak_qc_filter_inputs()).map{ sample, type, meta, bam, bai, blacklist ->
        return "FILTERINPUT ${sample} ${type} filter=${meta.filter} layout=${meta.layout} ${bam.name} ${bai ? bai.name : '-'}"
    }.view()
}
"""


@pytest.mark.parametrize("qc", [False, True])
def test_bams_of_a_control_no_ip_of_the_run_uses_are_filtered_for_the_qc(tmp_path, bindir, qc):
    """Snakemake takes the samples of the QC from the controls of the whole pool
    (get_peak_controls), so the control of a sample that is itself only a control is one of
    them and its BAMs are filtered because the QC asks for them: the BAM type of the QC and
    the one preseq reads. FilterPeakBam of Nextflow gets these BAMs as further input
    (filteronly of PEAKQCMETA), and only with the QC."""
    tool = "macs3"
    root = tmp_path / "nf"
    for sample in ("A/ip1", "A/in1", "C/in9"):
        for bamtype in TYPES:
            bam = root / f"MAPPED/map/{sample}_mapped_{bamtype}.bam"
            bam.parent.mkdir(parents=True, exist_ok=True)
            bam.write_text("bam\n")
            if sample != "C/in9":
                Path(str(bam) + ".bai").write_text("index\n")
    header = (WORKFLOWS / "header.nf").read_text()
    helpers = header[header.index("//Post-processing sub-workflows run once"):header.index("//Params from CL")]
    source = (PREFIX.replace("TOOL", tool) + helpers + (WORKFLOWS / "peakfilter.nf").read_text()
              + (WORKFLOWS / "peakconsensus.nf").read_text() + (WORKFLOWS / "peakqc.nf").read_text() + FILTER_WORKFLOW)
    (root / "peaks.nf").write_text(nf_paramize(source))
    cases = {"A/ip1": {"reads": [], "peaks": []}, "A/in1": {"reads": []}, "C/in9": {"reads": []}}
    meta = _qc_meta(bindir, cases, {}, {}, anno=False, filteronly=["C/in9"])
    bams = {"A/ip1": {"layout": "single", "format": {x: "BAM" for x in TYPES}}, "A/in1": {"layout": "single"},
            "C/in9": {"filter": "-q 30", "layout": "paired"}}
    args = ["--PEAKBAMS", json.dumps(bams), "--PEAKQCMETA", json.dumps(meta)] + (["--PEAKCHIPQC", "enabled"] if qc else [])
    env = dict(os.environ, JAVA_TOOL_OPTIONS="-XX:-UseContainerSupport")
    result = subprocess.run(
        ["nextflow", "run", str(root / "peaks.nf"), "-ansi-log", "false", "-work-dir", str(root / "work")] + args,
        cwd=root, capture_output=True, text=True, timeout=600, env=env)
    assert result.returncode == 0, result.stdout + result.stderr
    lines = sorted(x.splitlines()[0] for x in re.split(r"(?=FILTERINPUT )", result.stdout) if x.startswith("FILTERINPUT "))
    called = sorted(
        f"FILTERINPUT {sample} {bamtype} filter= layout=single {os.path.basename(sample)}_mapped_{bamtype}.bam "
        f"{os.path.basename(sample)}_mapped_{bamtype}.bam.bai" for sample in ("A/ip1", "A/in1") for bamtype in TYPES)
    only = sorted(f"FILTERINPUT C/in9 {bamtype} filter=-q 30 layout=paired in9_mapped_{bamtype}.bam -"
                  for bamtype in (QCTYPE, "sorted_unique"))
    assert lines == sorted(called + (only if qc else []))
