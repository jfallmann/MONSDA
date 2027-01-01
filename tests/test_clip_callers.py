"""The CLIP peak callers peaks, piranha and scyphy: the shell text of their rules in both engines,
and a run of both engines with the Perl and Python scripts of MONSDA and fakes for the other tools."""

import ast
import gzip
import os
import re
import shutil
import subprocess
from pathlib import Path
from types import SimpleNamespace

import pytest

pytest.importorskip("snakemake.utils")

import test_analysis_sets as tas  # noqa: E402
from test_analysis_sets_nf import _jobs  # noqa: E402
from test_annotatebed_names import _perl  # noqa: E402
from test_de_peaks_nf_run import _nextflow, _snakemake  # noqa: E402
from test_resolve import template  # noqa: E402
from test_template_errors import WORKFLOWS, _gz, _scripts, _smk_shell  # noqa: E402

import MONSDA.Resolve as mr  # noqa: E402

# What bedtools bamtobed prints for a fragment of an RNA of the plus strand: a mate has the suffix
# /1 or /2, a single-end read has none
FORWARD, REVERSE = "chr1\t100\t130\tr{}\t60\t+\n", "chr1\t170\t200\tr{}\t60\t-\n"
READS = {
    ("single", "fr"): FORWARD.format(""),
    ("single", "rf"): REVERSE.format(""),
    ("paired", "fr"): FORWARD.format("/1") + REVERSE.format("/2"),
    ("paired", "rf"): FORWARD.format("/2") + REVERSE.format("/1"),
}


def _bash(script, cwd):
    result = subprocess.run(["bash", "-uec", script], cwd=cwd, capture_output=True, text=True)
    assert result.returncode == 0, result.stderr
    return result


def _nf_script(template, process, **values):
    """The script of a process, its variables filled by name."""
    script, = (x for name, x in _scripts(WORKFLOWS / template) if name == process)
    for name, value in dict({"{task.cpus}": 1, "{sortmem}": 1}, **values).items():
        script = script.replace(f"${name}", str(value))
    return script


@pytest.mark.parametrize("layout", ["single", "paired"])
@pytest.mark.parametrize("engine", ["smk", "nf"])
@pytest.mark.parametrize("tool", ["peaks", "piranha", "scyphy"])
def test_reads_get_the_strand_of_the_rna(tmp_path, tool, engine, layout):
    """With every word for the strandedness the tool knows. Which of them mean the same, and that no
    strandedness is fr, is what the check of the conditions of a run takes from Resolve.py."""
    (tmp_path / "TMP").mkdir()
    text = template("PEAKS", tool, engine)
    for word in ("", "fr", "rf") + mr.strand_words("PEAKS", tool, engine, layout):
        flipped = mr._effective(mr.Run("PEAKS", tool, None, ()), engine, "rawstranded", word)
        (tmp_path / "reads").write_text(READS[layout, "rf" if flipped else "fr"])
        if engine == "nf":
            words, yes, no = re.search(r"def mates = STRANDED in (\[.*?\]) \? '(.*?)' : '(.*?)'", text).groups()
            script = _nf_script("clippeaks.nf", "BamToBed", bam="r.bam", oz="r.bed.gz", ol="log",
                                mates=yes if word in ast.literal_eval(words) else no)
        else:
            tests = re.findall(r"^ *(?:el)?if (.*\bstranded\b.*):$", text, re.M)
            rule, = (n for n, x in enumerate(tests) if eval(x, {"stranded": word}))
            script = _smk_shell(f"{tool}.smk", "BamToBed", rule, input=["r.bam"], output=["r.bed.gz"],
                                log="log", params=SimpleNamespace(sortmem=1))[-1]
        _bash("bedtools(){ cat reads; }; " + script, tmp_path)
        assert {x.split("\t")[5] for x in _gz(tmp_path / "r.bed.gz").splitlines()} == {"+"}, word


@pytest.mark.parametrize("engine", ["smk", "nf"])
def test_every_peak_of_piranha_is_kept(tmp_path, engine):
    """Piranha prints no header, and a line without a p-value is no peak."""
    (tmp_path / "TMP").mkdir()
    with gzip.open(tmp_path / "pre.bed.gz", "wt") as handle:
        handle.write("chr1\t1\t2\t1:1\t1\t+\t1\n")
    peaks = "chr1\t100\t200\tX\t9\t+\t0.001\nchr1\t500\t600\tX\t7\t-\t0.002\n"
    (tmp_path / "peaks").write_text(peaks + "chr1\t700\t800\tX\t1\t-\tnan\n")
    if engine == "smk":
        script = _smk_shell(
            "piranha.smk", "FindPeaks", threads=1, log="log", input=SimpleNamespace(pre="pre.bed.gz"),
            params=SimpleNamespace(peak="Piranha", ppara="", sortmem=1),
            output=SimpleNamespace(peak="peak.bed.gz", srt="srt.tmp", found="found.tmp"))[-1]
    else:
        script = _nf_script("piranha.nf", "FindPeaks", PEAKSBIN="Piranha", PEAKSPARAMS="", pre="pre.bed.gz",
                            oz="peak.bed.gz", ol="log")
    _bash("Piranha(){ cat peaks; }; " + script, tmp_path)
    assert _gz(tmp_path / "peak.bed.gz") == peaks


@pytest.mark.parametrize("damaged", ["", "map_re_rev"])
def test_scyphy_tracks_of_a_sample_without_reads_on_a_strand(tmp_path, damaged):
    """bedGraphToBigWig stops at an empty file; a file that can not be read stops the rule."""
    names = ["fw", "re"] + [f"map_{strand}{kind}" for kind in ("", "_ext", "_rev") for strand in ("fw", "re")]
    for name in names:
        with gzip.open(tmp_path / name, "wt") as handle:
            handle.write("" if "re" in name.split("_") else "chr1\t1\t2\t3\n")
    if damaged:
        (tmp_path / damaged).write_bytes((tmp_path / "fw").read_bytes()[:-9])
    script = _smk_shell(
        "scyphy.smk", "PeakToTRACKS", log="log", input=SimpleNamespace(fas="sizes", **{x: x for x in names}),
        output=SimpleNamespace(**{x: f"{x}.bw" for x in names}, **{f"t{x.replace('_', '', 1)}": f"{x}.tmp" for x in names}))[-1]
    done = subprocess.run(["bash", "-euo", "pipefail", "-c", 'bedGraphToBigWig(){ [[ -s $1 ]] && cp "$1" "$3"; }; ' + script],
                          cwd=tmp_path, capture_output=True, text=True)
    assert (done.returncode != 0) == bool(damaged), done.stderr
    if not damaged:
        assert (tmp_path / "map_fw_rev.bw").read_text() == "chr1\t1\t2\t3\n"
        assert _gz(tmp_path / "map_re.bw") == ""


@pytest.mark.parametrize("env,pin,reason", [
    ("piranha", "bamtools =2.5.1", "conda takes an old build of piranha 1.2.1 next to a later version, which can not start"),
    ("scyphy", "bamtools =2.5.1", "as for piranha"),
    ("scyphy", "setuptools =80.9.0", "pyfaidx 0.7.0 imports pkg_resources, which setuptools 82 and later do not have"),
])
def test_a_pin_the_tools_need_is_kept(env, pin, reason):
    """An environment that solves is not enough: with other versions of these the tool does not start."""
    pins = (WORKFLOWS.parent / "envs" / f"{env}.yaml").read_text().splitlines()
    assert f"  - {pin}" in pins, reason


# A BAM of these tests holds the lines bedtools bamtobed prints for it
FAKES = {
    "samtools": """#!/usr/bin/env bash
case $1 in
    faidx) awk '/^>/{name = substr($1, 2); next} {print name "\\t" length($0) "\\t6\\t50\\t51"}' "$2" > "$2.fai";;
    sort) while [[ $1 != -o ]]; do shift; done; cat > "$2";;
    index) touch "$2.bai";;
esac
""",
    "bedtools": """#!/usr/bin/env python3
import collections, gzip, sys
tool, args = sys.argv[1], dict(zip(sys.argv[2:], sys.argv[3:]))
if tool == "bamtobed":
    print(open(args["-i"]).read(), end="")
elif tool == "genomecov":
    depth = collections.Counter()
    for chrom, start, end, _name, _score, strand in (x.split() for x in gzip.open(args["-i"], "rt")):
        depth.update((chrom, pos) for pos in range(int(start), int(end)) if strand == args["-strand"])
    for (chrom, pos), reads in sorted(depth.items()):
        print(chrom, pos, pos + 1, reads, sep="\\t")
elif tool == "getfasta":
    genome = dict(x.split()[:2] for x in open(args["-fi"]).read().split(">")[1:])
    with open(args["-fo"], "w") as out:
        for chrom, start, end, name in (x.split()[:4] for x in open(args["-bed"])):
            print(name, genome[chrom][int(start):int(end)], sep="\\t", file=out)
""",
    "Piranha": """#!/usr/bin/env bash
cut -f1-6 "${@: -1}" | sed 's/$/\\t0.01/'
""",
    # like the real one it stops at an empty file
    "bedGraphToBigWig": """#!/usr/bin/env bash
[[ -s $1 ]] && cp "$1" "$3"
""",
}


def _left(root):
    """What a run leaves: path -> lines. Of a log and of the hub file, which is named after the
    last track written, only the name. Nextflow has a log of its own for each track of the reads,
    Snakemake makes them with those of the peaks."""
    found = {}
    for path in sorted(root.glob("*/**/*")):
        name = str(path.relative_to(root))
        if path.is_file() and re.match("BED/|PEAKS/|TRACKS/|MAPPED/|LOGS/.*/PEAKS/.*(?<!_mapped)_sorted", name):
            if name.endswith((".log", "hub.txt")):
                found[name] = None
            else:
                found[name] = sorted((_gz(path) if name.endswith(".gz") else path.read_text(errors="replace")).splitlines())
    return found


@pytest.mark.engine
@pytest.mark.parametrize("tool,ip", [("piranha", "iCLIP"), ("scyphy", "")])
def test_both_engines_leave_the_same_files(tmp_path, monkeypatch, tree_paths, tool, ip):
    """Two conditions with a sample of the same name, and a BAM without reads."""
    perl = Path(_perl())
    bindir = tmp_path / "bin"
    shutil.copytree(WORKFLOWS.parent / "scripts", tmp_path / "scripts")
    (tmp_path / "scripts/Analysis/RemoveSoftClip.py").write_text("import sys\nprint(open(sys.argv[sys.argv.index('-b') + 1]).read(), end='')\n")
    bindir.mkdir()
    for name, text in FAKES.items():
        (bindir / name).write_text(text)
        (bindir / name).chmod(0o755)
    # bc comes with the Perl of envs/perl.yaml
    for name in ("perl", "bc"):
        if (perl.parent / name).exists():
            (bindir / name).symlink_to(perl.parent / name)
    config = tas.cfg()
    config["BINS"] = str(tmp_path / "scripts")
    config["PEAKS"] = {"TOOLS": {tool: "Piranha"}, "ANNOTATION": "GENOMES/ref.gtf.gz", tas.ID: {}}
    for cond, settings in ((x, config["SETTINGS"][tas.ID][x]) for x in ("wt", "ko")):
        settings.update(SAMPLES=["ip1"], GROUPS=[cond], SEQUENCING="single,rf", **({"IP": ip} if ip else {}))
        config["PEAKS"][tas.ID][cond] = {tool: {"OPTIONS": {"PREPROCESS": "", "FINDPEAKS": "", "SOFTCLIP": ""}}}
    left = {}
    for engine, run in (("smk", _snakemake), ("nf", _nextflow)):
        root = tmp_path / engine
        tas._fastq(root, monkeypatch, config)
        (root / "GENOMES").mkdir()
        with gzip.open(root / "GENOMES/ref.fa.gz", "wt") as handle:
            handle.write(">chr1\n" + "ACGGT" * 200 + "\n")
        with gzip.open(root / "GENOMES/ref.gtf.gz", "wt") as handle:
            handle.write('chr1\tx\tgene\t101\t300\t.\t-\t.\tgene_id "geneA"; gene_name "A";\n')
        for cond, start in (("wt", 150), ("ko", 400)):
            reads = "".join(f"chr1\t{start + i % 3}\t{start + 30 + i % 3}\tr{i}\t60\t{'+-'[i % 4 == 0]}\n" for i in range(40))
            for bamtype, text in (("sorted", reads), ("sorted_unique", reads if cond == "wt" else "")):
                bam = root / f"MAPPED/star/{tas.ID}/{cond}/ip1_mapped_{bamtype}.bam"
                bam.parent.mkdir(parents=True, exist_ok=True)
                bam.write_text(text)
                bam.with_suffix(".bam.bai").touch()
        job, = _jobs(config, "PEAKS", engine)
        done = run(root, bindir, job)
        assert done.returncode == 0, done.stdout + done.stderr
        left[engine] = _left(root)
    assert sorted(left["nf"]) == sorted(left["smk"])
    for name, content in left["smk"].items():
        assert left["nf"][name] == content, name
    for cond, bamtype, peaks in (("wt", "sorted", True), ("ko", "sorted", True), ("ko", "sorted_unique", False)):
        for name in ("peak", "peak_seq", "peak_anno"):
            assert bool(left["nf"][f"PEAKS/star/{tool}/{tas.ID}/{cond}/ip1_{name}_{bamtype}.bed.gz"]) == peaks, (cond, name, bamtype)
