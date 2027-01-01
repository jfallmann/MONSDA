"""DEMUX: the generated sub-workflows run by Snakemake and Nextflow with stub binaries.

``fqtk``, ``samtools``, ``fastq-multx``, ``fastp``, ``bcl-convert`` and ``bcl2fastq`` are small
scripts on PATH that check their arguments and write the files the real tools would write.
"""
import gzip
import os
import re
import shutil
import subprocess
from pathlib import Path

import pytest
from demux_helpers import _demux_config, _require_engine, _runfolder, _runnable, _skeleton

import MONSDA.Demux as md

STUB_FQTK = r'''#!/usr/bin/env python3
import gzip, os, sys
args = sys.argv[1:]
with open(os.environ["STUB_LOG"], "a") as fh:
    fh.write("fqtk " + " ".join(args) + "\n")
assert args[0] == "demux", args
opts, key = {}, None
for a in args[1:]:
    if a.startswith("--"):
        key = a[2:]
        opts[key] = []
    else:
        opts[key].append(a)
inputs, structures = opts["inputs"], opts["read-structures"]
assert len(inputs) == len(structures), (inputs, structures)
for i in inputs:
    assert os.path.isfile(i), i
assert int(opts["threads"][0]) >= 5, opts["threads"]
out = opts["output"][0]
assert os.path.isdir(out), out
nt = sum("T" in s for s in structures)
skip = set(os.environ.get("STUB_FQTK_SKIP", "").split(","))
rows = [line.rstrip("\n").split("\t") for line in open(opts["sample-metadata"][0])]
assert rows[0] == ["sample_id", "barcode"], rows
for sid, bc in rows[1:]:
    assert "-" not in bc, bc
    if sid in skip:
        continue
    for r in range(1, nt + 1):
        with gzip.open(os.path.join(out, f"{sid}.R{r}.fq.gz"), "wt") as f:
            f.write(f"@{sid}_{r}\n{bc}\n+\n{'I' * len(bc)}\n")
with gzip.open(os.path.join(out, "unmatched.R1.fq.gz"), "wt") as f:
    f.write("")
with open(os.path.join(out, "demux-metrics.txt"), "w") as f:
    f.write("sample_id\ttemplates\n")
print("stub fqtk done")
'''

BAM_EOF = "1f8b08040000000000ff0600424302001b0003000000000000000000"

STUB_SAMTOOLS = r'''#!/usr/bin/env python3
import gzip, os, sys
args = sys.argv[1:]
with open(os.environ["STUB_LOG"], "a") as fh:
    fh.write("samtools " + " ".join(args) + "\n")
if args[0] == "quickcheck":
    # the real one looks for the empty block at the end of a complete BAM
    sys.exit(0 if open(args[-1], "rb").read().endswith(bytes.fromhex(os.environ["STUB_BAM_EOF"])) else 16)
assert args[0] == "fastq", args
seqs = {"-0": "AAAA", "-1": "AAAA", "-2": "CCCC", "--i1": "ACGTACGT", "--i2": "TTGACCAA"}
i, files = 1, {}
while i < len(args) - 1:
    if args[i] in seqs:
        files[args[i]] = args[i + 1]
        i += 2
    elif args[i] in ("--index-format", "-@", "--barcode-tag"):
        i += 2
    else:
        i += 1
assert os.path.isfile(args[-1]), args[-1]
for flag, path in files.items():
    with gzip.open(path, "wt") as f:
        f.write(f"@r\n{seqs[flag]}\n+\n{'I' * len(seqs[flag])}\n")
'''


# fastq-multx: writes one record per sample and output (`%` -> barcode id, plus
# `unmatched`), named <id>:<first read file>, so the tests can tell the passes apart.
# The end is that of the real tool (1.4.2): the first input decides how many reads there are,
# another one with fewer reads is an error, a first one that is cut off is not, and a damaged
# record of an only input is left out; the summary on stdout has the number of reads as `total`
STUB_MULTX = r'''#!/usr/bin/env python3
import gzip, os, subprocess, sys
args = sys.argv[1:]
with open(os.environ["STUB_LOG"], "a") as fh:
    fh.write("fastq-multx " + " ".join(args) + "\n")
opts, inputs, outs, i = {}, [], [], 0
while i < len(args):
    if args[i] in ("-B", "-m", "-d", "-q"):
        opts[args[i]] = args[i + 1]
        i += 2
    elif args[i] == "-o":
        outs.append(args[i + 1])
        i += 2
    elif args[i] == "-b":
        opts["-b"] = True
        i += 1
    else:
        inputs.append(args[i])
        i += 1
assert "-B" in opts and "-m" in opts and opts.get("-d") == "2" and opts.get("-b"), args
assert inputs and len(outs) == len(inputs), args
na = [o == "n/a" for o in outs]
assert na == sorted(na, reverse=True), "index reads (n/a outputs) come first"
for f, o in zip(inputs, outs):
    assert (o == "n/a") == ("_I" in os.path.basename(f)), (f, o)
    assert o == "n/a" or "%" in o, o
tag = os.path.basename(inputs[sum(na)])
skip = set(os.environ.get("STUB_MULTX_SKIP", "").split(","))
rows = [line.split() for line in open(opts["-B"]) if line.strip()]
print("Id\tCount\tFile(s)")
for sid, bc in rows + [["unmatched", os.environ.get("STUB_MULTX_UNMATCHED", "NNNNNN")]]:
    print(f"{sid}\t{int(sid not in skip)}\t{outs[-1]}")
    if sid in skip:
        continue
    for o in outs:
        if o != "n/a":
            with gzip.open(o.replace("%", sid), "wt") as f:
                f.write(f"@{sid}:{tag}\n{bc}\n+\n{'I' * len(bc)}\n")
def reads(path):
    lines = subprocess.run(["gzip", "-cd", path], stdout=subprocess.PIPE).stdout.decode().split("\n")
    return sum(len(lines[i + 1]) == len(lines[i + 3]) for i in range(0, len(lines) - 4, 4))
total = reads(inputs[0])
for f in inputs[1:]:
    if reads(f) < total:
        sys.exit(f"# of rows in mate file '{f}' doesn't match primary file, quitting!")
print(f"total\t{total}")
'''

# a read without bases is dropped, as by the real fastp with all filters off
STUB_FASTP = r'''#!/usr/bin/env python3
import gzip, os, sys
args = sys.argv[1:]
with open(os.environ["STUB_LOG"], "a") as fh:
    fh.write("fastp " + " ".join(args) + "\n")
for flag in ("--disable_adapter_trimming", "--disable_quality_filtering", "--disable_trim_poly_g",
             "--disable_length_filtering", "--dont_eval_duplication"):
    assert flag in args, flag
assert args[args.index("--trim_front1") + 1] == "1" and "--in2" not in args, args
src, dst = args[args.index("--in1") + 1], args[args.index("--out1") + 1]
lines = gzip.open(src, "rt").read().splitlines()
with gzip.open(dst, "wt") as f:
    for n in range(0, len(lines), 4):
        head, seq, plus, qual = lines[n:n + 4]
        if seq[1:]:
            f.write(f"{head}\n{seq[1:]}\n{plus}\n{qual[1:]}\n")
for key in ("--json", "--html"):
    if key in args:
        open(args[args.index(key) + 1], "w").write("{}")
'''

# bcl-convert and bcl2fastq (mode from the program name): sample sheet rows give
# <Sample_ID>_S<k>_<R|I><n>_001.fastq.gz in row order, Undetermined is S0
STUB_BCL = r'''#!/usr/bin/env python3
import csv, gzip, os, re, sys
tool = os.path.basename(sys.argv[0])
args = sys.argv[1:]
with open(os.environ["STUB_LOG"], "a") as fh:
    fh.write(tool + " " + " ".join(args) + "\n")
def opt(name):
    return args[args.index(name) + 1]
if tool == "bcl-convert":
    run, out, section, side = opt("--bcl-input-directory"), opt("--output-directory"), "[BCLConvert_Data]", ("Reports", "Logs")
    assert opt("--no-lane-splitting") == "true" and opt("--fastq-gzip-compression-level") == "4", args
    assert not os.path.exists(out), "bcl-convert refuses an existing output directory"
else:
    run, out, section, side = opt("--runfolder-dir"), opt("--output-dir"), "[Data]", ("Reports", "Stats")
    for flag in ("--no-lane-splitting", "--create-fastq-for-index-reads"):
        assert flag in args, flag
    int(opt("--barcode-mismatches")), opt("--use-bases-mask")
reads = re.findall(r'IsIndexedRead="([YN])"', open(os.path.join(run, "RunInfo.xml")).read())
rows = list(csv.reader(open(opt("--sample-sheet"))))
start = rows.index([section]) + 1
ids = []
for row in rows[start + 1:]:
    sid = row[rows[start].index("Sample_ID")]
    if sid not in ids:
        ids.append(sid)
os.makedirs(out, exist_ok=True)
skip = set(os.environ.get("STUB_BCL_SKIP", "").split(","))
for k, sid in enumerate(["Undetermined"] + ids):
    if sid in skip:
        continue
    n = {"Y": 0, "N": 0}
    for flag in reads:
        n[flag] += 1
        with gzip.open(os.path.join(out, f"{sid}_S{k}_{'I' if flag == 'Y' else 'R'}{n[flag]}_001.fastq.gz"), "wt") as f:
            f.write(f"@{sid}\nACGT\n+\nIIII\n")
for d in side:
    os.makedirs(os.path.join(out, d))
    open(os.path.join(out, d, "stub.txt"), "w").write(tool)
print("stub", tool, "done")
'''


@pytest.fixture
def demux_dir(tmp_path, monkeypatch):
    raw = tmp_path / "RAW"
    raw.mkdir()
    for name in ("p_R1.fastq.gz", "p_R2.fastq.gz", "p_I1.fastq.gz", "s_R1.fastq.gz"):
        with gzip.open(raw / name, "wt") as fh:
            fh.write("@r\nACGT\n+\nIIII\n")
    (raw / "pool.bam").write_bytes(b"BAM\x01" + bytes.fromhex(BAM_EOF))
    _runfolder(tmp_path)
    stubs = tmp_path / "stubs"
    stubs.mkdir()
    for name, body in (
        ("fqtk", STUB_FQTK), ("samtools", STUB_SAMTOOLS), ("fastq-multx", STUB_MULTX),
        ("fastp", STUB_FASTP), ("bcl-convert", STUB_BCL), ("bcl2fastq", STUB_BCL),
    ):
        (stubs / name).write_text(body)
        (stubs / name).chmod(0o755)
    monkeypatch.setenv("PATH", str(stubs) + os.pathsep + os.environ["PATH"])
    monkeypatch.setenv("STUB_LOG", str(tmp_path / "stub.log"))
    monkeypatch.setenv("STUB_BAM_EOF", BAM_EOF)
    monkeypatch.chdir(tmp_path)
    yield tmp_path


ENGINE_SAMPLES = {("Test", "WT"): (["WT_1", "WT.2"], "paired")}


def _engine_config(settings=ENGINE_SAMPLES, tools=None, **kw):
    pool = {
        "TOOL": "fqtk",
        "INPUT": ["RAW/p_R1.fastq.gz", "RAW/p_R2.fastq.gz", "RAW/p_I1.fastq.gz"],
        "READ_STRUCTURE": "+T +T 8B",
        "BARCODES": {"WT_1": "ACGTACGT", "WT.2": "TTGACCAA"},
    }
    pool.update(kw)
    return _runnable(_demux_config({"lane1": pool}, settings, tools))


def _run_demux(mw, engine, cfg, root, ok=True):
    if engine == "nf":
        _skeleton("SubFlows")
        jobs = mw.nf_make_demux(cfg, "SubFlows", "INFO")
        assert len(jobs) == 1, jobs
        nfo, _confo, tp, params = jobs[0]
        pars = " ".join(f"--{key} {value}" for key, value in params.items())
        result = subprocess.run(
            f"nextflow -log {root}/run.log run {nfo} -w {root}/NextFlowWork {pars} {tp}",
            shell=True, capture_output=True, text=True, timeout=600,
            env={**os.environ, "JAVA_TOOL_OPTIONS": "-XX:-UseContainerSupport"},
        )
    else:
        _skeleton("SubSnakes")
        jobs = mw.make_demux(cfg, "SubSnakes", "INFO")
        assert len(jobs) == 1, jobs
        smko, confo = jobs[0]
        result = subprocess.run(
            [shutil.which("snakemake"), "-p", "-j", "2", "-s", smko, "--configfile",
             confo, "--directory", ".", "--nolock"],
            capture_output=True, text=True, timeout=600,
        )
    assert (result.returncode == 0) == ok, result.stdout + result.stderr
    return result


def _gz(path):
    assert Path(path).is_file(), path
    with gzip.open(path, "rt") as fh:
        return fh.read()


@pytest.mark.parametrize("engine", ["smk", pytest.param("nf", marks=pytest.mark.engine)])
def test_fqtk_workflow(demux_dir, mw, engine):
    _require_engine(engine)
    cfg = _engine_config()
    _run_demux(mw, engine, cfg, demux_dir)
    for sample, barcode in (("WT_1", "ACGTACGT"), ("WT.2", "TTGACCAA")):
        for read in ("R1", "R2"):
            text = _gz(demux_dir / "FASTQ" / "Test" / "WT" / f"{sample}_{read}.fastq.gz")
            assert text.splitlines()[1] == barcode, (sample, read, text)
    assert (demux_dir / "DEMUX" / "lane1" / "demux-metrics.txt").is_file()
    assert (demux_dir / "DEMUX" / "lane1" / "samples.tsv").is_file()
    assert (demux_dir / "LOGS" / "DEMUX" / "lane1" / "fqtk.log").is_file()
    calls = (demux_dir / "stub.log").read_text().splitlines()
    assert len(calls) == 1 and "--max-mismatches 1" in calls[0], calls
    if engine == "smk":
        # a finished demux is not redone
        again = _run_demux(mw, engine, cfg, demux_dir)
        assert "Nothing to be done" in again.stdout + again.stderr
        assert len((demux_dir / "stub.log").read_text().splitlines()) == 1


@pytest.mark.parametrize("engine", ["smk", pytest.param("nf", marks=pytest.mark.engine)])
def test_fqtk_zero_read_sample_gets_empty_fastq(demux_dir, mw, monkeypatch, engine):
    _require_engine(engine)
    cfg = _engine_config()
    skipped = md.demux_manifest(cfg)["lane1"]["samples"]["Test/WT/WT.2"]["tool_id"]
    monkeypatch.setenv("STUB_FQTK_SKIP", skipped)
    _run_demux(mw, engine, cfg, demux_dir)
    for read in ("R1", "R2"):
        assert _gz(demux_dir / "FASTQ" / "Test" / "WT" / f"WT.2_{read}.fastq.gz") == ""
        assert _gz(demux_dir / "FASTQ" / "Test" / "WT" / f"WT_1_{read}.fastq.gz")
    logtext = (demux_dir / "LOGS" / "DEMUX" / "lane1" / "fqtk.log").read_text()
    # the warning names the sample, not only the tool id
    assert f"WARNING: no reads for sample {skipped} (Test/WT/WT.2) read 1 in pool lane1" in logtext, logtext


def test_fqtk_bam_input(demux_dir, mw):
    _require_engine("smk")
    cfg = _engine_config(INPUT="RAW/pool.bam")
    result = _run_demux(mw, "smk", cfg, demux_dir)
    out = result.stdout + result.stderr
    assert "samtools fastq" in out and "--i1" in out and '--index-format "i8"' in out, out
    calls = (demux_dir / "stub.log").read_text().splitlines()
    assert calls[0] == "samtools quickcheck -u RAW/pool.bam", calls
    assert calls[1].startswith("samtools fastq") and "--index-format i8" in calls[1], calls
    fqtk = [c for c in calls if c.startswith("fqtk")]
    assert len(fqtk) == 1 and "R1.fq.gz" in fqtk[0] and "I1.fq.gz" in fqtk[0], fqtk
    for sample in ("WT_1", "WT.2"):
        for read in ("R1", "R2"):
            assert _gz(demux_dir / "FASTQ" / "Test" / "WT" / f"{sample}_{read}.fastq.gz")
    assert not list((demux_dir / "DEMUX" / "lane1").glob("bam2fastq*"))


@pytest.mark.engine
def test_nf_several_pools_one_job(demux_dir, mw):
    """The tasks of several pools finish (and publish) concurrently in one nextflow run."""
    _require_engine("nf")
    names = [f"WT_{i}" for i in range(1, 9)]
    pools = {
        f"lane{n}": {
            "TOOL": "fqtk",
            "INPUT": ["RAW/p_R1.fastq.gz", "RAW/p_R2.fastq.gz", "RAW/p_I1.fastq.gz"],
            "READ_STRUCTURE": "+T +T 8B",
            "BARCODES": {names[2 * n - 2]: "ACGTACGT", names[2 * n - 1]: "TTGACCAA"},
        }
        for n in range(1, 5)
    }
    cfg = _runnable(_demux_config(pools, {("Test", "WT"): (names, "paired")}))
    _run_demux(mw, "nf", cfg, demux_dir)
    for sample in names:
        for read in ("R1", "R2"):
            assert _gz(demux_dir / "FASTQ" / "Test" / "WT" / f"{sample}_{read}.fastq.gz")


@pytest.mark.parametrize("engine", ["smk", pytest.param("nf", marks=pytest.mark.engine)])
def test_all_samples_empty_fails(demux_dir, mw, monkeypatch, engine):
    """One empty sample is a warning, a pool without reads for any sample is an error."""
    _require_engine(engine)
    monkeypatch.setenv("STUB_FQTK_SKIP", "S1,S2")
    result = _run_demux(mw, engine, _engine_config(), demux_dir, ok=False)
    msg = "ERROR: no reads for any sample of pool lane1"
    if engine == "smk":
        logtext = (demux_dir / "LOGS" / "DEMUX" / "lane1" / "fqtk.log").read_text()
        assert msg in logtext and "WARNING: no reads for sample S1" in logtext, logtext
    else:
        # nextflow shows the stderr of the failed task
        assert msg in result.stdout + result.stderr, result.stdout + result.stderr
    assert not list(demux_dir.glob("FASTQ/**/*.fastq.gz"))


MULTX_LAYOUTS = {
    "paired-index": ("+T +T 8B", ["RAW/p_R1.fastq.gz", "RAW/p_R2.fastq.gz", "RAW/p_I1.fastq.gz"],
                     "paired", ("ACGTACGT", "TTGACCAA")),
    "paired-inline": ("6B+T +T", ["RAW/p_R1.fastq.gz", "RAW/p_R2.fastq.gz"], "paired", ("ACGTAC", "TTGACC")),
    "single-inline": ("6B+T", ["RAW/s_R1.fastq.gz"], "single", ("ACGTAC", "TTGACC")),
}


@pytest.mark.parametrize("layout", sorted(MULTX_LAYOUTS))
@pytest.mark.parametrize("engine", ["smk", pytest.param("nf", marks=pytest.mark.engine)])
def test_multx_workflow(demux_dir, mw, engine, layout):
    _require_engine(engine)
    structure, inputs, seq, barcodes = MULTX_LAYOUTS[layout]
    inline = "B+T" in structure
    cfg = _engine_config(
        settings={("Test", "WT"): (["WT_1", "WT.2"], seq)},
        tools={"multx": "fastq-multx"},
        TOOL="multx", INPUT=inputs, READ_STRUCTURE=structure,
        BARCODES=dict(zip(("WT_1", "WT.2"), barcodes)),
    )
    _run_demux(mw, engine, cfg, demux_dir)
    reads = ["R1", "R2"] if seq == "paired" else ["R1"]
    # natsort puts WT.2 before WT_1, take the tool ids from the manifest
    tids = {s.rsplit("/", 1)[1]: i["tool_id"] for s, i in md.demux_manifest(cfg)["lane1"]["samples"].items()}
    expected = sorted(zip((tids["WT_1"], tids["WT.2"]), barcodes))
    for sample, tid, bc in (("WT_1", tids["WT_1"], barcodes[0]), ("WT.2", tids["WT.2"], barcodes[1])):
        for read in reads:
            name = f"{sample}_{read}.fastq.gz" if seq == "paired" else f"{sample}.fastq.gz"
            lines = _gz(demux_dir / "FASTQ" / "Test" / "WT" / name).splitlines()
            # inline: pass 1 on the input plus pass 2 on the trimmed unmatched reads
            heads = lines[0::4]
            assert len(heads) == (2 if inline else 1), lines
            assert all(h.startswith(f"@{tid}:") for h in heads) and lines[1] == bc, lines
            if inline:
                assert heads[1] == f"@{tid}:trimmed.R1.fq.gz", heads
    d = demux_dir / "DEMUX" / "lane1"
    for read in reads:
        unmatched = _gz(d / f"unmatched_{read}.fastq.gz")
        assert unmatched.startswith("@unmatched:" + ("trimmed" if inline else "p_R1")), unmatched
    assert (d / "barcodes.txt").read_text() == "".join(f"{t}\t{b}\n" for t, b in expected)
    assert not (d / "pass1").exists() and not (d / "pass2").exists()
    assert (demux_dir / "LOGS" / "DEMUX" / "lane1" / "multx.log").is_file()
    calls = (demux_dir / "stub.log").read_text().splitlines()
    multx = [c for c in calls if c.startswith("fastq-multx ")]
    fastp = [c for c in calls if c.startswith("fastp ")]
    assert len(multx) == (2 if inline else 1) and len(fastp) == (1 if inline else 0), calls
    assert f" -m {0 if inline else 1} " in multx[0], multx
    if not inline:
        # the index read goes first and its output is discarded
        assert multx[0].index("p_I1") < multx[0].index("p_R1") and " -o n/a " in multx[0], multx


def _reads(path, n, seq="ACGTACGT"):
    with gzip.open(path, "wt") as fh:
        fh.write("".join(f"@r{i}\n{seq}\n+\n{'I' * len(seq)}\n" for i in range(n)))


def _cut_off(path):
    data = Path(path).read_bytes()
    Path(path).write_bytes(data[: len(data) // 2])


def _damaged_record(path):
    text = gzip.open(path, "rt").read().splitlines()
    text[3] = text[3][1:]
    with gzip.open(path, "wt") as fh:
        fh.write("\n".join(text) + "\n")


INDEX2 = ["RAW/p_R1.fastq.gz", "RAW/p_R2.fastq.gz", "RAW/p_I1.fastq.gz", "RAW/p_I2.fastq.gz"]
# what is wrong with which input of a multx pool: read structure, number of inputs, damage, message
MULTX_LOSSES = {
    "barcode file cut off": ("+T +T 8B", 2, _cut_off, "input missing, cut off or damaged: RAW/p_I1.fastq.gz"),
    "barcode file missing": ("+T +T 8B", 2, os.remove, "input missing, cut off or damaged: RAW/p_I1.fastq.gz"),
    "barcode file shorter": ("+T +T 8B", 2, lambda p: _reads(p, 2), "RAW/p_R2.fastq.gz: 3 RAW/p_I1.fastq.gz: 2"),
    "barcode file longer": ("+T +T 8B", 2, lambda p: _reads(p, 4), "RAW/p_R2.fastq.gz: 3 RAW/p_I1.fastq.gz: 4"),
    "second index cut off": ("+T +T 8B 8B", 3, _cut_off, "input missing, cut off or damaged: RAW/p_I2.fastq.gz"),
    "mate cut off": ("+T +T 8B", 1, _cut_off, "input missing, cut off or damaged: RAW/p_R2.fastq.gz"),
    "inline barcode cut off": ("8B+T +T", 0, _cut_off, "input missing, cut off or damaged: RAW/p_R1.fastq.gz"),
    "mate longer": ("8B+T +T", 1, lambda p: _reads(p, 4), "RAW/p_R1.fastq.gz: 3 RAW/p_R2.fastq.gz: 4"),
    "damaged record": ("8B+T", 0, _damaged_record, "fastq-multx took 2 of 3 reads, damaged record"),
}


def _multx_shell(structure, out="DEMUX/lane1"):
    """Run the multx call of MONSDA.Demux.multx_cmd in bash, as the templates do."""
    n = len(structure.split())
    inputs = INDEX2[:n]
    for path in inputs:
        if not os.path.exists(path):
            _reads(path, 3)
    second = "-TTGACCAA" if structure.endswith("8B 8B") else ""
    cfg = _engine_config(
        settings={("Test", "WT"): (["WT_1", "WT.2"], "paired" if "+T +T" in structure else "single")},
        tools={"multx": "fastq-multx"}, TOOL="multx", INPUT=inputs, READ_STRUCTURE=structure,
        BARCODES={"WT_1": "ACGTACGT" + second, "WT.2": "TTGACCAA" + second},
    )
    pool = md.demux_job_manifest(cfg, "multx")["lane1"]
    os.makedirs(out)
    Path(out, "barcodes.txt").write_text(pool["multx_barcodes"])
    return lambda: subprocess.run(
        ["bash", "-ue", "-c", pool["multx_cmd"], "multx", *inputs], capture_output=True, text=True,
        env={**os.environ, "multx": "fastq-multx", "out": out, "log": f"{out}/multx.log", "threads": "2"},
    )


@pytest.mark.parametrize("loss", sorted(MULTX_LOSSES))
def test_multx_fails_if_reads_would_be_lost(demux_dir, loss):
    """fastq-multx itself ends with status 0 for most of these pools."""
    structure, which, damage, message = MULTX_LOSSES[loss]
    for path in INDEX2:
        _reads(path, 3)
    run = _multx_shell(structure)
    damage(INDEX2[which])
    result = run()
    assert result.returncode == 1, (result.stdout, result.stderr)
    line = [x for x in result.stderr.splitlines() if x.startswith("ERROR: pool lane1: ")]
    assert len(line) == 1 and message in line[0], result.stderr
    assert line[0] in Path("DEMUX/lane1/multx.log").read_text()
    assert sorted(os.listdir("DEMUX/lane1")) == ["barcodes.txt", "multx.log"]


@pytest.mark.parametrize("structure", ["+T +T 8B", "+T +T 8B 8B", "8B+T +T", "8B+T"])
def test_multx_complete_inputs_pass(demux_dir, structure):
    """An empty line at the end of one input is no difference."""
    for path in INDEX2:
        _reads(path, 3)
    run = _multx_shell(structure)
    with gzip.open(INDEX2[0], "at") as fh:
        fh.write("\n")
    result = run()
    assert result.returncode == 0, (result.stdout, result.stderr)
    assert result.stderr == "" and not list(Path("DEMUX/lane1").glob("reads.*"))


def test_multx_second_pass_keeps_pairs_in_step(demux_dir, monkeypatch):
    """fastp drops an unmatched R1 read of one base, all pairs after it would be mixed up."""
    monkeypatch.setenv("STUB_MULTX_UNMATCHED", "N")
    for structure, rc in (("8B+T", 0), ("8B+T +T", 1)):
        result = _multx_shell(structure, out=f"out{rc}")()
        assert result.returncode == rc, (structure, result.stdout, result.stderr)
    assert "ERROR: pool lane1: RAW/p_R1.fastq.gz has reads of less than 2 bases" in result.stderr
    assert sorted(os.listdir("out1")) == ["barcodes.txt", "fastp_pass2.html", "fastp_pass2.json", "multx.log"]


@pytest.mark.parametrize("tool", ["multx", "fqtk"])
@pytest.mark.parametrize("engine", ["smk", pytest.param("nf", marks=pytest.mark.engine)])
def test_cut_off_input_fails_the_workflow(demux_dir, mw, engine, tool):
    """multx: the barcode file of a FASTQ pool, fqtk: the BAM of a BAM pool."""
    _require_engine(engine)
    path = "RAW/p_I1.fastq.gz" if tool == "multx" else "RAW/pool.bam"
    kw = {} if tool == "multx" else {"INPUT": path}
    cfg = _engine_config(tools={tool: "fastq-multx" if tool == "multx" else tool}, TOOL=tool, **kw)
    _cut_off(path)
    result = _run_demux(mw, engine, cfg, demux_dir, ok=False)
    out = result.stdout + result.stderr
    # Nextflow names the staged file
    assert re.search(rf"ERROR: pool lane1: input missing, cut off or damaged: \S*{os.path.basename(path)}", out), out
    assert not list(demux_dir.glob("FASTQ/**/*.fastq.gz")) and not md.demux_done(cfg)
    assert not list(demux_dir.glob("DEMUX/lane1/*.fq.gz"))


def _bcl_workflow(root, mw, monkeypatch, engine, tool, binary):
    """Run a bcl pool in which WT.2 gets no reads; returns the tool argv and the sample sheet."""
    _require_engine(engine)
    cfg = _engine_config(
        tools={tool: binary}, TOOL=tool, INPUT="RAW/run42", READ_STRUCTURE="+T 8B 8B +T",
        BARCODES={"WT_1": "ACGTACGT-TTGACCAA", "WT.2": "TTGACCAA-ACGTACGT"},
    )
    samples = md.demux_manifest(cfg)["lane1"]["samples"]
    full, empty = samples["Test/WT/WT_1"]["tool_id"], samples["Test/WT/WT.2"]["tool_id"]
    monkeypatch.setenv("STUB_BCL_SKIP", empty)
    _run_demux(mw, engine, cfg, root)
    wt = root / "FASTQ" / "Test" / "WT"
    for read in ("R1", "R2"):
        assert _gz(wt / f"WT_1_{read}.fastq.gz").startswith(f"@{full}\n")
        assert _gz(wt / f"WT.2_{read}.fastq.gz") == ""
    logtext = (root / "LOGS" / "DEMUX" / "lane1" / f"{tool}.log").read_text()
    assert f"WARNING: no reads for sample {empty}" in logtext, logtext
    d = root / "DEMUX" / "lane1"
    assert (d / "Undetermined_S0_R1_001.fastq.gz").is_file() and (d / "Reports").is_dir()
    assert (d / ("Logs" if tool == "bclconvert" else "Stats")).is_dir()
    sheet = root / ("SubFlows" if engine == "nf" else "SubSnakes") / "PreDEMUX_lane1_SampleSheet.csv"
    calls = (root / "stub.log").read_text().splitlines()
    assert len(calls) == 1 and calls[0].startswith(binary + " "), calls
    if engine == "nf":
        # the sheet is a staged process input (relative name), not the absolute host path
        assert f"--sample-sheet {sheet.name} " in calls[0] and str(sheet) not in calls[0], calls
    else:
        assert f"--sample-sheet {sheet} " in calls[0], calls
    return calls[0], sheet.read_text()


@pytest.mark.parametrize("engine", ["smk", pytest.param("nf", marks=pytest.mark.engine)])
def test_bclconvert_workflow(demux_dir, mw, monkeypatch, engine):
    call, sheet = _bcl_workflow(demux_dir, mw, monkeypatch, engine, "bclconvert", "bcl-convert")
    assert "--no-lane-splitting true" in call and "--fastq-gzip-compression-level 4" in call
    assert "--bcl-input-directory " in call and "OverrideCycles,Y151;I8;I8;Y151" in sheet


@pytest.mark.parametrize("engine", ["smk", pytest.param("nf", marks=pytest.mark.engine)])
def test_bcl2fastq_workflow(demux_dir, mw, monkeypatch, engine):
    call, sheet = _bcl_workflow(demux_dir, mw, monkeypatch, engine, "bcl2fastq", "bcl2fastq")
    assert "--use-bases-mask Y151,I8,I8,Y151" in call and "--barcode-mismatches 1" in call
    assert "--no-lane-splitting" in call and "--create-fastq-for-index-reads" in call
    assert "[Data]" in sheet and "--runfolder-dir " in call
