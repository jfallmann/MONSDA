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
# the real one (0.5.0) has unmatched.R<n>.fq.gz next to the files of the samples, one per template read
for sid, bc in rows[1:] + [["unmatched", "GGGGGGGG"]]:
    assert "-" not in bc, bc
    if sid in skip:
        continue
    for r in range(1, nt + 1):
        with gzip.open(os.path.join(out, f"{sid}.R{r}.fq.gz"), "wt") as f:
            f.write(f"@{sid}_{r}\n{bc}\n+\n{'I' * len(bc)}\n")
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
# the unpacked BAM; the real one with threads can hang if it unpacks a damaged BAM itself
assert args[-1] == "-" and sys.stdin.buffer.read().startswith(b"BAM\x01"), args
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
    (raw / "pool.bam").write_bytes(gzip.compress(b"BAM\x01") + bytes.fromhex(BAM_EOF))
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
    # the unmatched reads have the name multx gives them and are no FASTQ of a sample
    d = demux_dir / "DEMUX" / "lane1"
    for n in (1, 2):
        assert _gz(d / f"unmatched_R{n}.fastq.gz").startswith(f"@unmatched_{n}\n")
    assert not list(d.glob("*.fq.gz")), os.listdir(d)
    assert len(list(demux_dir.glob("FASTQ/**/*.gz"))) == 4 and not list(demux_dir.glob("FASTQ/**/unmatched*"))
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
        # all reads are there, to look up the barcodes in them
        assert _gz(demux_dir / "DEMUX" / "lane1" / "unmatched_R1.fastq.gz")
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


INPUTS = ["RAW/p_R1.fastq.gz", "RAW/p_R2.fastq.gz", "RAW/p_I1.fastq.gz", "RAW/p_I2.fastq.gz"]
RECORDS = [f"@r{i} 1:N:0:1\nACGTACGT\n+\nIIIIIIII\n" for i in range(3)]


def _write(path, data):
    data = data if isinstance(data, bytes) else "".join(data).encode()
    Path(path).write_bytes(gzip.compress(data) if path.endswith(".gz") else data)


def _cut_off(path):
    data = Path(path).read_bytes()
    Path(path).write_bytes(data[: len(data) // 2])


def _flip_checksum(path):
    data = bytearray(Path(path).read_bytes())
    data[-6] ^= 0xFF
    Path(path).write_bytes(data)


def _second_record(old, new):
    return lambda path: _write(path, [RECORDS[0], RECORDS[1].replace(old, new), RECORDS[2]])


# what can be wrong with an input of a pool -> how it is made, what the ERROR line says about it
DAMAGED_GZIP = {
    "cut off": (_cut_off, "{f} is missing, cut off or damaged after "),
    "checksum": (_flip_checksum, "{f} is missing, cut off or damaged after 3 reads"),
    "trailing garbage": (lambda p: open(p, "ab").write(b"x"), "{f} is missing, cut off or damaged after 3 reads"),
    "zero bytes": (lambda p: Path(p).write_bytes(b""), "{f} is missing, cut off or damaged after 0 reads"),
}
DAMAGED = {
    "missing": (os.remove, "{f} is missing, cut off or damaged after 0 reads"),
    "no reads": (lambda p: _write(p, ""), "{f} has no reads"),
    "ends after line 1": (lambda p: _write(p, RECORDS[:2] + ["@r2\n"]), "{f} ends within record 3"),
    "ends after line 3": (lambda p: _write(p, RECORDS[:2] + ["@r2\nAC\n+\n"]), "{f} ends within record 3"),
    "no @": (_second_record("@", ""), "{f} has no @ at the start of record 2"),
    "no +": (_second_record("+", "-"), r"{f} has no \+ line in record 2"),
    "length": (_second_record("IIII\n", "III\n"), "{f} has a sequence and a quality of different length in record 2"),
    "empty line": (_second_record("@", "\n@"), "{f} has an empty line before record 2"),
}
NOT_TOGETHER = {
    "fewer reads": (lambda p: _write(p, RECORDS[:2]), r"the inputs differ in the number of reads: .*{f}: 2"),
    "more reads": (lambda p: _write(p, RECORDS + RECORDS[:1]), r"the inputs differ in the number of reads: .*{f}: 4"),
    "order lost": (
        lambda p: _write(p, [RECORDS[0], RECORDS[2], RECORDS[1]]),
        r"RAW/p_R1\S* and \S* do not have the same reads in the same order, read 2 is @r[12] and @r[12]",
    ),
}


def _check_inputs(inputs, tool="rc=0", pool=None):
    """The check of MONSDA.Demux.input_check around a tool that always ends with status 0."""
    pool = pool or {"input_type": "fastq", "samples": {"a": {"tool_id": "S1"}}}
    os.makedirs("out", exist_ok=True)
    _write("out/S1.R1.fq.gz", RECORDS)
    script = f'log=out/log; out=out; : > $log\n{md.input_check(pool, "lane1")}\n'
    script += f'start_check "$@"\n{tool}\nfinish_check demuxer "$@"'
    return subprocess.run(["bash", "-euo", "pipefail", "-c", script, "x", *inputs], capture_output=True, text=True)


def _fails(result, message, out="out"):
    assert result.returncode == 1, (result.stdout, result.stderr)
    assert re.search("ERROR: pool lane1: " + message, result.stderr), result.stderr
    assert result.stderr in Path(out, "multx.log" if Path(out, "multx.log").exists() else "log").read_text()
    # no FASTQ and nothing of the check is left
    assert not [f for f in os.listdir(out) if f.endswith(".gz") or f.startswith(("check", "pass"))], os.listdir(out)


@pytest.mark.parametrize("ext", ["fastq.gz", "fastq"])
@pytest.mark.parametrize("damage", [*DAMAGED_GZIP, *DAMAGED, *NOT_TOGETHER])
def test_malformed_input_is_an_error(demux_dir, damage, ext):
    """On any input of a pool; fqtk and fastq-multx end with status 0 for many of these."""
    if damage in DAMAGED_GZIP and ext == "fastq":
        pytest.skip("gzip only")
    make, message = {**DAMAGED_GZIP, **DAMAGED, **NOT_TOGETHER}[damage]
    inputs = [f.replace("fastq.gz", ext) for f in INPUTS]
    for bad in inputs:
        for path in inputs:
            _write(path, RECORDS)
        make(bad)
        _fails(_check_inputs(inputs), message.replace("{f}", re.escape(bad)))
        if damage not in NOT_TOGETHER:
            _fails(_check_inputs([bad]), message.replace("{f}", re.escape(bad)))


def test_sound_inputs_pass_the_check(demux_dir):
    """Every usual way to name the mates, Windows line ends, an empty line or no line end at the end."""
    heads = ("@r{i} {m}:N:0:1", "@r{i}/{m}", "@SRR1.{i}.{m} {i} length=8", "@SRR1.{i} {i} length=8", "@r{i}\tBC:Z:A{m}",
             "@r{i}#0/{m}", "@r{i}", "@r{i}_{m}:N:0:ACGT", "@r{i}/{m}\tBC:Z:A{m}\tCO:Z:a {m}")
    for head in heads:
        for end in ("\n", "\r\n"):
            for m, path in enumerate(INPUTS, 1):
                eol = end if m == 2 else "\n"
                _write(path, [eol.join([head.format(i=i, m=m), "ACGT", "+", "IIII", ""]) for i in range(12)])
            result = _check_inputs(INPUTS)
            assert result.returncode == 0 and result.stderr == "", (head, result.stderr)
    for end in ("\n", ""):
        _write(INPUTS[3], "".join([f"@r{i}\nACGT\n+\nIIII\n" for i in range(12)]).rstrip("\n") + 2 * end)
        assert _check_inputs(INPUTS).returncode == 0, end
    assert sorted(os.listdir("out")) == ["S1.R1.fq.gz", "log"]


@pytest.mark.parametrize("program", ["awk", "md5sum"])
def test_check_that_could_not_run_is_an_error(demux_dir, program):
    """A killed awk or md5sum (no memory left) gives no result, that is no sound input."""
    for path in INPUTS:
        _write(path, RECORDS)
    (demux_dir / "stubs" / program).write_text("#!/bin/sh\nkill -9 $$\n")
    (demux_dir / "stubs" / program).chmod(0o755)
    _fails(_check_inputs(INPUTS), r"RAW/p_R1.fastq.gz could not be checked, awk or md5sum did not run to the end")


def test_names_of_another_kind_need_an_option(demux_dir):
    """Mates that are named in another way, or a UMI in one of the names, can not be told from another order."""
    def check(**options):
        return _check_inputs(INPUTS, pool=md.demux_manifest(_engine_config(OPTIONS=options))["lane1"])

    def write(head, reads=(0, 1, 2), last=(0, 1, 2)):
        for m, path in enumerate(INPUTS, 1):
            _write(path, [f"{head.format(i=i, m=m)}\nACGT\n+\nIIII\n" for i in (last if m == 4 else reads)])

    for head in ("@r{i}_{m}", "@r{i}:UMI{m}"):
        write(head)
        for off in ({}, {"IGNORE_NAMES": ""}, {"IGNORE_NAMES": "False"}):
            _fails(check(**off), r"RAW/p_R1\S* and RAW/p_R2\S* do not have the same reads in the same order, read 1 is \S* and \S*"
                                 r"\. If this is the same read, set IGNORE_NAMES in the OPTIONS of the pool")
        for on in ("True", "yes", 1, True):
            result = check(IGNORE_NAMES=on)
            assert result.returncode == 0 and result.stderr == "", (head, on, result.stderr)
    # the numbers of reads and the format are still looked at, and a name that only looks like a mate number still counts
    write("@r{i}_{m}", last=(0, 1))
    _fails(check(IGNORE_NAMES="True"), "the inputs differ in the number of reads: ")
    write("r{i}_{m}")
    _fails(check(IGNORE_NAMES="True"), "RAW/p_R1.fastq.gz has no @ at the start of record 1")
    write("@r{i}_{m}:N:0:ACGT", last=(0, 2, 1))
    _fails(check(), r"RAW/p_R1\S* and RAW/p_I2\S* do not have the same reads in the same order, read 2 is @r1 and @r2")


# end of the log of fqtk 0.5.0 -> what the ERROR line has of it
PANIC = "\nthread 'chunked_read_ahead_thread' (7) panicked at src/bin/commands/demux.rs:"
NOTE = "note: run with `RUST_BACKTRACE=1` environment variable to display a backtrace\n"
FQTK_FAILURES = [
    (101, PANIC + "738:17:\nRead r1 had too few bases to demux 0 vs. 1 needed in read structure +T.\n" + NOTE
     + "[2027 INFO proglog] [fqtk] demultiplexed 4 records\n", "Read r1 had too few bases to demux 0 vs. 1 needed in read structure +T."),
    # status 0 if it is the thread that reads an only input
    (0, 2 * (PANIC + "724:35:\nUnexpected error parsing FASTQs: invalid gzip header\n") + "[2027 INFO demux] No records were skipped.\n",
     "Unexpected error parsing FASTQs: invalid gzip header"),
    (101, PANIC + "1:1:\nassertion `left == right` failed\n  left: 3\n right: 4\n" + NOTE, "assertion `left == right` failed   left: 3  right: 4"),
    (1, "Error: Comment in did not have 4 segments: r1 a:b:c:d:e\n", "Error: Comment in did not have 4 segments: r1 a:b:c:d:e"),
    (1, "Error: The following errors were detected:\nInputs failed validation!\n    - Invalid SegmentType: Q\n\n",
     "Error: The following errors were detected: Inputs failed validation!     - Invalid SegmentType: Q"),
    (2, "error: unexpected argument '--x' found\n\nUsage: fqtk demux\n\nFor more information, try '--help'.\n", "error: unexpected argument '--x' found"),
    (3, "no space\n", "[2027 INFO demux] Created sample and unmatched writers. no space"),
]


def test_failed_tool_is_an_error(demux_dir):
    for path in INPUTS:
        _write(path, RECORDS)
    for rc, lines, reason in FQTK_FAILURES:
        Path("tool.log").write_text("[2027 INFO demux] Created sample and unmatched writers.\n" + lines)
        _fails(_check_inputs(INPUTS, f"cat tool.log >> $log; rc={rc}"), f"demuxer ended with exit status {rc}: {re.escape(reason)} *\n")
    # the index reads of a BAM come from the BC tag
    bam = {"input_type": "bam", "samples": {"a": {"tool_id": "S1"}}, "read_structures": ["+T", "8B"]}
    _write(INPUTS[1], RECORDS[:2])
    _fails(_check_inputs(INPUTS[:2], pool=bam), r"the inputs differ in the number of reads \(reads without BC tag in the BAM\?\): ")


def _multx_shell(structure, out="DEMUX/lane1"):
    """Run the multx call of MONSDA.Demux.multx_cmd in bash, as the templates do."""
    inputs = INPUTS[:len(structure.split())]
    second = "-TTGACCAA" if structure.endswith("8B 8B") else ""
    cfg = _engine_config(
        settings={("Test", "WT"): (["WT_1", "WT.2"], "paired" if "+T" in structure.split() else "single")},
        tools={"multx": "fastq-multx"}, TOOL="multx", INPUT=inputs, READ_STRUCTURE=structure,
        BARCODES={"WT_1": "ACGTACGT" + second, "WT.2": "TTGACCAA" + second},
    )
    pool = md.demux_job_manifest(cfg, "multx")["lane1"]
    os.makedirs(out)
    Path(out, "barcodes.txt").write_text(pool["multx_barcodes"])
    return subprocess.run(
        ["bash", "-ue", "-c", pool["multx_cmd"], "multx", *inputs], capture_output=True, text=True,
        env={**os.environ, "multx": "fastq-multx", "out": out, "log": f"{out}/multx.log", "threads": "2"},
    )


@pytest.mark.parametrize("structure", ["+T +T 8B", "+T +T 8B 8B", "8B+T +T", "8B+T"])
def test_multx_takes_all_reads_or_fails(demux_dir, structure):
    """fastq-multx takes the last record of an input without a line end at its end for damaged."""
    for path in INPUTS:
        _write(path, RECORDS)
    result = _multx_shell(structure)
    assert result.returncode == 0 and result.stderr == "", (result.stdout, result.stderr)
    _write(INPUTS[0], "".join(RECORDS).rstrip("\n"))
    _fails(_multx_shell(structure, "again"), r"RAW/p_R1.fastq.gz has no line end after its last line", "again")


def test_multx_second_pass_keeps_pairs_in_step(demux_dir, monkeypatch):
    """fastp drops an unmatched R1 read of one base, all pairs after it would be mixed up."""
    monkeypatch.setenv("STUB_MULTX_UNMATCHED", "N")
    for path in INPUTS:
        _write(path, RECORDS)
    assert _multx_shell("8B+T", "single").returncode == 0
    _fails(_multx_shell("8B+T +T", "paired"), "RAW/p_R1.fastq.gz has reads of less than 2 bases", "paired")


@pytest.mark.parametrize("tool,path", [("multx", INPUTS[2]), ("fqtk", INPUTS[1]), ("fqtk", "RAW/pool.bam")])
@pytest.mark.parametrize("engine", ["smk", pytest.param("nf", marks=pytest.mark.engine)])
def test_malformed_input_fails_the_workflow(demux_dir, mw, engine, tool, path):
    """Both tools end with status 0 here (stubs), the message is in the output of both engines."""
    _require_engine(engine)
    for f in INPUTS[:3]:
        _write(f, RECORDS)
    message = "is missing, cut off or damaged"
    if path == INPUTS[1]:
        NOT_TOGETHER["order lost"][0](path)
        message = "do not have the same reads in the same order, read 2 is @r1 and @r2"
    else:
        _cut_off(path)
    kw = {"INPUT": path} if path.endswith(".bam") else {}
    cfg = _engine_config(tools={tool: "fastq-multx" if tool == "multx" else tool}, TOOL=tool, **kw)
    result = _run_demux(mw, engine, cfg, demux_dir, ok=False)
    out = result.stdout + result.stderr
    # Nextflow names the staged file
    assert re.search(rf"ERROR: pool lane1: .*{os.path.basename(path)} {message}", out), out
    assert not list(demux_dir.glob("FASTQ/**/*.fastq.gz")) and not md.demux_done(cfg)
    assert not list(demux_dir.glob("DEMUX/lane1/*.fq.gz"))


@pytest.mark.parametrize("engine", ["smk", pytest.param("nf", marks=pytest.mark.engine)])
@pytest.mark.parametrize("tool", ["fqtk", "multx"])
def test_bam_damaged_in_the_middle_fails_the_workflow(demux_dir, mw, engine, tool):
    """samtools quickcheck looks at the start and the end only."""
    _require_engine(engine)
    block = bytearray(gzip.compress(b"BAM\x01"))
    block[-6] ^= 0xFF  # its checksum
    (demux_dir / "RAW" / "pool.bam").write_bytes(block + bytes.fromhex(BAM_EOF))
    cfg = _engine_config(tools={tool: "fastq-multx" if tool == "multx" else tool}, TOOL=tool, INPUT="RAW/pool.bam")
    result = _run_demux(mw, engine, cfg, demux_dir, ok=False)
    out = result.stdout + result.stderr
    message = r"ERROR: pool lane1: \S*pool.bam is damaged or its reads can not be written: gzip: .*crc error"
    assert re.search(message, out), out
    if engine == "smk":
        assert re.search(message, (demux_dir / "LOGS" / "DEMUX" / "lane1" / f"{tool}.log").read_text())
    assert not list(demux_dir.glob("FASTQ/**/*.gz")) and not list(demux_dir.glob("DEMUX/**/*.gz"))


def _bcl_workflow(root, mw, monkeypatch, engine, tool, binary):
    """Run a bcl pool in which WT.2 gets no reads; returns the tool argv and the sample sheet."""
    _require_engine(engine)
    cfg = _engine_config(
        tools={tool: binary}, TOOL=tool, INPUT="RAW/run42", READ_STRUCTURE="+T 8B 8B +T",
        BARCODES={"WT_1": "ACGTACGT-TTGACCAA", "WT.2": "TTGACCAA-ACGTACGT"}, OPTIONS={"EXTRA": "--x '{sheet} b'"},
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
    assert len(calls) == 1 and calls[0].startswith(binary + " ") and calls[0].endswith(" --x {sheet} b"), calls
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
