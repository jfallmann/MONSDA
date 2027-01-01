"""DEMUX: the fields of the jobs, the generated sub-workflows and the first stage in RunMONSDA.

Also the tutorial config, the files of the wheel and the config validator. Snakemake is called for
a dry run and for the list of rules only, no demultiplexing tool runs.
"""
import json
import os
import shlex
import shutil
import subprocess
import sys
from pathlib import Path

import pytest
from demux_helpers import (
    PAIRED,
    _bcl_pool,
    _demux_config,
    _fq_pool,
    _require_engine,
    _runfolder,
    _runnable,
    _skeleton,
)

import MONSDA
import MONSDA.Demux as md
import MONSDA.RunMONSDA as mr

# --- sub-workflow generation and fqtk templates --------------------------------

REPO = Path(__file__).resolve().parents[1]


def test_pool_tools_groups_tools(raw):
    _runfolder(raw)
    cfg = _demux_config(
        {"lane1": _fq_pool(), "r": _bcl_pool(BARCODES={"KO_1": "ACGTACGT-TTGACCAA"})},
        {("Test", "WT"): (["WT_1", "WT_2"], "paired"), ("Test", "KO"): (["KO_1"], "paired")},
        tools={"fqtk": "fqtk", "bclconvert": "bcl-convert"},
    )
    assert md.pool_tools(cfg) == {"bclconvert": ["r"], "fqtk": ["lane1"]}


def test_fqtk_samplesheet(raw):
    pool = _fq_pool(
        INPUT=["RAW/p_R1.fastq.gz", "RAW/p_R2.fastq.gz", "RAW/p_I1.fastq.gz", "RAW/q_R1.fastq.gz"],
        READ_STRUCTURE="+T +T 8B 8B",
        BARCODES={"WT_1": "acgtacgt-ttgaccaa", "WT_2": "AAAAAAAA-CCCCCCCC"},
    )
    man = md.demux_manifest(_demux_config({"lane1": pool}, PAIRED))["lane1"]
    assert md.fqtk_samplesheet(man) == (
        "sample_id\tbarcode\nS1\tACGTACGTTTGACCAA\nS2\tAAAAAAAACCCCCCCC\n"
    )


def _bam_pool(raw, structure, settings=PAIRED, barcodes=None):
    pool = {
        "TOOL": "fqtk",
        "INPUT": "RAW/pool.bam",
        "READ_STRUCTURE": structure,
        "BARCODES": barcodes or {"WT_1": "ACGTACGT", "WT_2": "TTGACCAA"},
    }
    return md.demux_job_manifest(_demux_config({"b": pool}, settings), "fqtk")["b"]


def test_bam_to_fastq_layout(raw):
    pool = _bam_pool(raw, "+T +T 8B")
    assert pool["bam_fastqs"] == ["R1.fq.gz", "R2.fq.gz", "I1.fq.gz"]
    cmd = pool["bam2fastq"]
    assert "samtools fastq" in cmd
    assert '-1 "$fqdir/R1.fq.gz" -2 "$fqdir/R2.fq.gz"' in cmd
    assert '--i1 "$fqdir/I1.fq.gz"' in cmd and "--i2" not in cmd
    # quoted, so a format like i* is never globbed by the shell
    assert '--index-format "i8" ' in cmd and 'gzip -cd "$bam" | samtools fastq ' in cmd
    pool = _bam_pool(raw, "+T +T 8B+S")
    assert '--index-format "i*" ' in pool["bam2fastq"]

    # dual index: the separator in the BC tag decides the format at runtime
    pool = _bam_pool(
        raw, "+T +T 8B 6B2S", barcodes={"WT_1": "ACGTACGT-TTGACC", "WT_2": "TTGACCAA-ACGTAC"}
    )
    assert pool["bam_fastqs"] == ["R1.fq.gz", "R2.fq.gz", "I1.fq.gz", "I2.fq.gz"]
    cmd = pool["bam2fastq"]
    assert "fmt=i8i8;" in cmd and "fmt='i*i*'" in cmd and '--index-format "$fmt"' in cmd

    # inline barcode only, single end, structures without T are index reads
    single = {("Test", "WT"): (["WT_1", "WT_2"], "single")}
    pool = _bam_pool(raw, "8B+T", single)
    assert pool["bam_fastqs"] == ["R1.fq.gz"]
    assert '-0 "$fqdir/R1.fq.gz"' in pool["bam2fastq"]
    assert "--i1" not in pool["bam2fastq"] and "--index-format" not in pool["bam2fastq"]
    pool = _bam_pool(raw, "8B +T", single)
    assert pool["bam_fastqs"] == ["I1.fq.gz", "R1.fq.gz"]

    # FASTQ pools carry no BAM fields, only the check of the inputs is added
    fq = md.demux_job_manifest(_demux_config({"lane1": _fq_pool()}, PAIRED), "fqtk")
    assert "finish_check" in fq["lane1"].pop("input_check")
    assert fq == md.demux_manifest(_demux_config({"lane1": _fq_pool()}, PAIRED), "fqtk")


def test_pool_names_validated(raw):
    import re

    for bad in ("lane 1", "lane/1", "a;b", "$x", ".", "..", ".hidden", "-x"):
        cfg = _demux_config({bad: _fq_pool()}, PAIRED)
        with pytest.raises(ValueError, match=re.escape(f"Pool name '{bad}'")):
            md.demux_manifest(cfg)
    assert list(md.demux_manifest(_demux_config({"Lane-1.a_b": _fq_pool()}, PAIRED))) == ["Lane-1.a_b"]


def test_tool_input_type_checked(raw):
    _runfolder(raw)
    cfg = _demux_config({"r": _bcl_pool(TOOL="fqtk")}, PAIRED)
    with pytest.raises(ValueError, match="Pool r: TOOL fqtk .*run folder"):
        md.demux_manifest(cfg)
    cfg = _demux_config({"lane1": _fq_pool(TOOL="bcl2fastq")}, PAIRED, {"bcl2fastq": "bcl2fastq"})
    with pytest.raises(ValueError, match="Pool lane1: TOOL bcl2fastq needs a run folder"):
        md.demux_manifest(cfg)


@pytest.mark.parametrize(
    "tool, call, side",
    [
        (
            "bclconvert",
            '{bcl} --bcl-input-directory {runfolder} --output-directory "$out/out" --sample-sheet {sheet} '
            '--no-lane-splitting true --fastq-gzip-compression-level 4 {extra} >> "$log" 2>&1',
            "Logs",
        ),
        (
            "bcl2fastq",
            '{bcl} --runfolder-dir {runfolder} --output-dir "$out/out" --sample-sheet {sheet} '
            "--barcode-mismatches 0 --use-bases-mask Y151,I8,I8,Y151 --no-lane-splitting "
            '--create-fastq-for-index-reads {extra} >> "$log" 2>&1',
            "Stats",
        ),
    ],
)
def test_bcl_shell_text_is_in_the_manifest_only(raw, tool, call, side):
    _runfolder(raw)
    pool = _bcl_pool(TOOL=tool, OPTIONS={"MISMATCHES": 0})
    clean, run, move = md.demux_job_manifest(_demux_config({"r": pool}, PAIRED, {tool: tool}), tool)["r"]["bcl_cmd"].split("\n")
    assert clean == 'rm -rf "$out/out"' and run == call
    assert f'"$out/out/{side}"' in move and '"$out"/out/Undetermined_*' in move
    # the templates of both engines hold no copy of it
    for engine in ("smk", "nf"):
        text = (REPO / "workflows" / f"{tool}.{engine}").read_text()
        assert "demux_bcl(" in text
        assert not any(part in text for part in ("--sample-sheet", "Undetermined_*", "_001.fastq.gz"))


SINGLE = {("Test", "WT"): (["WT_1", "WT_2"], "single")}
SIX = {"WT_1": "ACGTAC", "WT_2": "TTGACC"}
EIGHT = {"WT_1": "ACGTACGT", "WT_2": "TTGACCAA"}
P3 = ["RAW/p_R1.fastq.gz", "RAW/p_R2.fastq.gz", "RAW/p_I1.fastq.gz"]


def _multx_pool(structure, inputs, barcodes, settings=PAIRED, **kw):
    pool = {"TOOL": "multx", "INPUT": inputs, "READ_STRUCTURE": structure, "BARCODES": barcodes}
    pool.update(kw)
    cfg = _demux_config({"m": pool}, settings, {"multx": "fastq-multx"})
    return md.demux_job_manifest(cfg, "multx")["m"]


def test_multx_structure_check(raw):
    _multx_pool("6B+T", ["RAW/single.fastq.gz"], SIX, SINGLE)
    _multx_pool("6B+T +T", P3[:2], SIX)
    _multx_pool("+T +T 8B", P3, EIGHT)
    _multx_pool(
        "+T +T 8B 8B", P3 + ["RAW/q_R1.fastq.gz"],
        {"WT_1": "ACGTACGT-TTGACCAA", "WT_2": "TTGACCAA-ACGTACGT"},
    )
    for bad, inputs, barcodes, settings in (
        ("2S6B+T", ["RAW/single.fastq.gz"], SIX, SINGLE),
        ("+T 6B+T", P3[:2], SIX, PAIRED),
        ("+T +T 6B2S", P3, SIX, PAIRED),
        ("6B+T +T 8B", P3, {"WT_1": "ACGTAC-ACGTACGT", "WT_2": "TTGACC-TTGACCAA"}, PAIRED),
    ):
        with pytest.raises(ValueError, match="Pool m: .*not supported by multx.*fqtk"):
            _multx_pool(bad, inputs, barcodes, settings)


def test_multx_job_fields(raw):
    pool = _multx_pool("+T +T 8B", P3, EIGHT)
    assert pool["multx_barcodes"] == "S1\tACGTACGT\nS2\tTTGACCAA\n"
    cmd = pool["multx_cmd"]
    # index read first, its output discarded; inputs are the positional parameters in structure order
    assert (
        '$multx -B "$out/barcodes.txt" -m 1 -d 2 -b "$3" "$1" "$2" '
        '-o n/a -o "$out/%.R1.fq.gz" -o "$out/%.R2.fq.gz" >> "$log" 2>&1'
    ) in cmd
    assert cmd.count("$multx ") == 1 and "fastp" not in cmd
    assert '"$out/unmatched_R$r.fastq.gz"' in cmd

    pool = _multx_pool(
        "+T +T 8B 8B", P3 + ["RAW/q_R1.fastq.gz"],
        {"WT_1": "ACGTACGT-TTGACCAA", "WT_2": "TTGACCAA-ACGTACGT"},
    )
    assert pool["multx_barcodes"] == "S1\tACGTACGT-TTGACCAA\nS2\tTTGACCAA-ACGTACGT\n"
    assert '"$3" "$4" "$1" "$2" -o n/a -o n/a -o "$out/%.R1.fq.gz"' in pool["multx_cmd"]

    # inline R1: second pass on the unmatched reads with 1 nt trimmed off by fastp
    pool = _multx_pool("6B+T", ["RAW/single.fastq.gz"], SIX, SINGLE, OPTIONS={"EXTRA": "-q 20"})
    cmd = pool["multx_cmd"]
    assert cmd.count("$multx -B") == 2 and cmd.count("-q 20") == 2 and "-m 0 " in cmd
    assert "-o n/a" not in cmd and '-o "$out/pass1/%.R1.fq.gz"' in cmd
    assert '-o "$out/pass2/%.R1.fq.gz"' in cmd and "%.R2" not in cmd
    for flag in (
        "--trim_front1 1", "--thread 1 ", "--disable_adapter_trimming", "--disable_quality_filtering",
        "--disable_trim_poly_g", "--disable_length_filtering", "--dont_eval_duplication",
    ):
        assert flag in cmd, flag
    pool = _multx_pool("6B+T +T", P3[:2], SIX)
    assert '"$out/pass2/trimmed.R1.fq.gz" "$out/pass1/unmatched.R2.fq.gz"' in pool["multx_cmd"]


def test_make_demux_two_tools_two_jobs(raw, mw):
    _runfolder(raw)
    cfg = _runnable(
        _demux_config(
            {"lane1": _fq_pool(), "r": _bcl_pool(BARCODES={"KO_1": "ACGTACGT-TTGACCAA"})},
            {("Test", "WT"): (["WT_1", "WT_2"], "paired"), ("Test", "KO"): (["KO_1"], "paired")},
            tools={"fqtk": "fqtk", "bclconvert": "bcl-convert"},
        )
    )
    _skeleton("SubSnakes")
    jobs = mw.make_demux(cfg, "SubSnakes", "INFO")
    assert sorted(os.path.basename(job[0]) for job in jobs) == [
        "PreDEMUX_bclconvert_subsnake.smk",
        "PreDEMUX_fqtk_subsnake.smk",
    ]
    mans = {}
    for smko, confo in jobs:
        conf = json.loads(Path(confo).read_text())
        tool = conf["DEMUXENV"]
        assert os.path.basename(smko) == f"PreDEMUX_{tool}_subsnake.smk"
        assert f"rule demux_{tool}:" in Path(smko).read_text()
        assert conf["DEMUXBIN"] == {"fqtk": "fqtk", "bclconvert": "bcl-convert"}[tool]
        mans[tool] = json.loads(Path(conf["DEMUX_MANIFEST"]).read_text())
    assert sorted(mans["fqtk"]) == ["lane1"] and sorted(mans["bclconvert"]) == ["r"]
    sheet = Path("SubSnakes") / "PreDEMUX_r_SampleSheet.csv"
    assert sheet.is_file() and mans["bclconvert"]["r"]["samplesheet"] == str(sheet.resolve())
    assert "S1,ACGTACGT,TTGACCAA" in sheet.read_text()
    assert "samplesheet" not in mans["fqtk"]["lane1"]


def test_make_demux_one_job_per_tool(raw, mw):
    settings = {("Test", "WT"): (["WT_1", "WT_2", "WT_3", "WT_4"], "paired")}
    pools = {
        "lane1": _fq_pool(),
        "lane2": _fq_pool(BARCODES={"WT_3": "ACGTACGT", "WT_4": "TTGACCAA"}),
    }
    cfg = _runnable(_demux_config(pools, settings))
    cfg["MAPPING"] = {"TOOLS": {"star": "STAR"}}
    cfg["RUNDEDUP"] = "enabled"
    _skeleton("SubSnakes")
    jobs = mw.make_demux(cfg, "SubSnakes", "INFO")
    assert [[os.path.basename(x) for x in job] for job in jobs] == [
        ["PreDEMUX_fqtk_subsnake.smk", "PreDEMUX_fqtk_subconfig.json"]
    ]
    smko, confo = jobs[0]
    assert os.path.isabs(smko) and os.path.isabs(confo)
    conf = json.loads(Path(confo).read_text())
    assert conf["DEMUXENV"] == "fqtk" and conf["DEMUXBIN"] == "fqtk"
    mfile = Path(conf["DEMUX_MANIFEST"])
    assert mfile.is_absolute() and mfile.name == "PreDEMUX_fqtk.manifest.json"
    assert mfile.parent == Path(smko).parent
    assert "MAPPING" not in conf and "RUNDEDUP" not in conf
    assert conf["SETTINGS"] == cfg["SETTINGS"] and conf["DEMUX"] == cfg["DEMUX"]
    man = json.loads(mfile.read_text())
    assert sorted(man) == ["lane1", "lane2"]
    assert man == md.demux_job_manifest(cfg, "fqtk")
    text = Path(smko).read_text()
    assert "rule themall:" in text and "rule demux_fqtk:" in text and "rule demux_link:" in text
    assert text.index("rule themall:") < text.index("rule demux_link:")

    _skeleton("SubFlows")
    jobs = mw.nf_make_demux(cfg, "SubFlows", "INFO")
    assert len(jobs) == 1
    nfo, confo, tp, params = jobs[0]
    assert os.path.basename(nfo) == "PreDEMUX_fqtk_subflow.nf"
    assert os.path.basename(confo) == "PreDEMUX_fqtk_subconfig.json"
    assert tp == ""
    assert shlex.split(params["DEMUX_MANIFEST"])[0] == str(Path(nfo).parent / mfile.name)
    publish = Path(shlex.split(params["DEMUX_PUBLISH"])[0])
    assert publish.name == "PreDEMUX_fqtk.publish.json"
    assert json.loads(publish.read_text()) == md.demux_outputs(man)
    assert params["DEMUXENV"] == "fqtk" and shlex.split(params["DEMUXBIN"]) == ["fqtk"]
    assert params["SAMPLES"] == ",".join(md.demux_samples(cfg))
    nf = Path(nfo).read_text()
    assert "process demux_fqtk" in nf and "workflow DEMUX" in nf
    # nf_paramize turns the header channel dummy into its getter dummy()
    assert nf.rstrip().endswith("workflow {\n    DEMUX(dummy())\n}")


def test_make_demux_pools_span_conditions(raw, mw):
    settings = {("Test", "WT"): (["WT_1"], "paired"), ("Test", "KO"): (["KO_1"], "paired")}
    cfg = _runnable(
        _demux_config({"lane1": _fq_pool(BARCODES={"WT_1": "ACGTACGT", "KO_1": "TTGACCAA"})}, settings)
    )
    _skeleton("SubSnakes")
    jobs = mw.make_demux(cfg, "SubSnakes", "INFO")
    assert len(jobs) == 1
    smko, confo = jobs[0]
    man = json.loads(Path(json.loads(Path(confo).read_text())["DEMUX_MANIFEST"]).read_text())
    expected = {
        "FASTQ/Test/WT/WT_1_R1.fastq.gz",
        "FASTQ/Test/WT/WT_1_R2.fastq.gz",
        "FASTQ/Test/KO/KO_1_R1.fastq.gz",
        "FASTQ/Test/KO/KO_1_R2.fastq.gz",
    }
    assert set(md.demux_outputs(man).values()) == expected
    if not shutil.which("snakemake"):
        pytest.skip("snakemake not on PATH, dry run of themall not checked")
    result = subprocess.run(
        [shutil.which("snakemake"), "-n", "-s", smko, "--configfile", confo,
         "--directory", ".", "--nolock"],
        capture_output=True, text=True, timeout=300,
    )
    out = result.stdout + result.stderr
    assert result.returncode == 0, out
    for path in expected:
        assert path in out, (path, out)
    assert "demux_fqtk" in out


# --- first stage dispatch in RunMONSDA ------------------------------------------


def _dispatch_config(tmp_path, workflows="DEMUX,QC"):
    """DEMUX (fqtk, paired) followed by QC on the demultiplexed samples."""
    cfg = _runnable(
        _demux_config(
            {"lane1": _fq_pool(BARCODES={"WT_1": "ACGTACGT", "WT_2": "TTGACCAA"})},
            {("Test",): (["WT_1", "WT_2"], "paired")},
        )
    )
    cfg["WORKFLOWS"] = workflows
    cfg["QC"] = {
        "TOOLS": {"fastqc": "fastqc"},
        "Test": {"fastqc": {"OPTIONS": {"QC": "", "MULTI": ""}}},
    }
    configfile = tmp_path / "config_demux.json"
    configfile.write_text(json.dumps(cfg))
    return cfg, str(configfile)


def _commands(tmp_path):
    return (tmp_path / "JOBS" / "MONSDA.commands").read_text().splitlines()


def test_run_snakemake_save_writes_demux_job(raw, mw):
    _require_engine("smk")
    cfg, configfile = _dispatch_config(raw)
    mr.run_snakemake(configfile, ".", False, 2, None, "INFO", save=True, optionalargs=[])

    first = _commands(raw)[0]
    assert "PreDEMUX_fqtk_subsnake.smk" in first, first
    generated = raw / "SubSnakes" / "PreDEMUX_fqtk_subsnake.smk"
    result = subprocess.run(
        [
            shutil.which("snakemake"), "-s", str(generated), "--configfile",
            str(raw / "SubSnakes" / "PreDEMUX_fqtk_subconfig.json"),
            "--directory", str(raw), "--list-rules",
        ],
        capture_output=True, text=True,
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "demux_fqtk" in result.stdout and "demux_link" in result.stdout, result.stdout
    # nothing has run under --save, QC is still generated for the demultiplexed samples
    assert list((raw / "SubSnakes").glob("*PreQC*subsnake.smk"))


def test_run_nextflow_save_writes_demux_job(raw, mw):
    _require_engine("nf")
    cfg, configfile = _dispatch_config(raw)
    mr.run_nextflow(configfile, ".", False, 2, None, "INFO", save=True, optionalargs=[])

    first = _commands(raw)[0]
    assert "PreDEMUX_fqtk_subflow.nf" in first and "--DEMUX_MANIFEST" in first, first
    assert "--DEMUX_PUBLISH" in first, first


def test_demux_skipped_when_outputs_exist(raw, mw, caplog):
    _require_engine("nf")
    cfg, configfile = _dispatch_config(raw)
    for dest in md.demux_outputs(md.demux_manifest(cfg)).values():
        p = Path(dest)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b"x")
    mr.run_nextflow(configfile, ".", False, 2, None, "INFO", save=True, optionalargs=[])

    cmds = _commands(raw)
    assert not any("PreDEMUX" in c for c in cmds), cmds
    assert any("QC" in c for c in cmds), cmds
    # QC gets the samples from disk
    assert "QC and SAMPLES: ['Test/WT_1_R1'" in caplog.text


def test_demux_with_fetch_rejected(raw, mw):
    cfg, _ = _dispatch_config(raw, workflows="DEMUX,FETCH")
    with pytest.raises(ValueError, match="DEMUX cannot be combined with FETCH or BASECALL"):
        mw.get_processes(cfg)
    cfg["WORKFLOWS"] = "BASECALL,DEMUX"
    with pytest.raises(ValueError, match="DEMUX cannot be combined"):
        mw.nf_get_processes(cfg)


# --- packaging, tutorial config, validator -----------------------------------------

TUTORIAL = REPO / "configs" / "tutorial_demux.json"


def _tutorial(tmp_path, processing=False):
    """The tutorial config with the installed VERSION and its RAW inputs created.

    processing=True adds TRIMMING (cutadapt) and MAPPING (bowtie2) for both conditions.
    """
    cfg = json.loads(TUTORIAL.read_text())
    cfg["VERSION"] = MONSDA.__version__
    if processing:
        cfg["WORKFLOWS"] = "DEMUX,QC,TRIMMING,MAPPING"
        conds = list(cfg["SETTINGS"]["Pool"])
        for c in conds:
            cfg["SETTINGS"]["Pool"][c].update(
                {"REFERENCE": "GENOMES/ref.fa.gz", "INDEX": "", "PREFIX": "",
                 "ANNOTATION": {"GTF": "", "GFF": ""}, "DECOY": "", "IP": ""}
            )
        cfg["TRIMMING"] = {
            "TOOLS": {"cutadapt": "cutadapt"},
            "Pool": {c: {"cutadapt": {"OPTIONS": {"TRIM": ""}}} for c in conds},
        }
        cfg["MAPPING"] = {
            "TOOLS": {"bowtie2": "bowtie2"},
            "Pool": {
                c: {"bowtie2": {"OPTIONS": {"INDEX": "", "MAP": "", "EXTENSION": ""}}}
                for c in conds
            },
        }
    for pool in cfg["DEMUX"]["POOLS"].values():
        for f in pool["INPUT"]:
            p = tmp_path / f
            p.parent.mkdir(parents=True, exist_ok=True)
            p.write_bytes(b"x")
    path = tmp_path / "config_tutorial_demux.json"
    path.write_text(json.dumps(cfg))
    return cfg, str(path)


def _save(engine, configfile):
    _require_engine(engine)
    run = mr.run_nextflow if engine == "nf" else mr.run_snakemake
    run(configfile, ".", False, 2, None, "INFO", save=True, optionalargs=[])
    return "SubFlows" if engine == "nf" else "SubSnakes"


@pytest.mark.parametrize("engine", ["smk", "nf"])
def test_tutorial_demux_config_generates(raw, mw, engine):
    # two conditions: QC is generated per condition for the samples DEMUX will write
    cfg, configfile = _tutorial(raw)
    assert cfg["WORKFLOWS"].startswith("DEMUX")
    sub = _save(engine, configfile)
    cmds = _commands(raw)
    ext = "subflow.nf" if engine == "nf" else "subsnake.smk"
    assert f"PreDEMUX_fqtk_{ext}" in cmds[0], cmds
    assert (raw / sub / f"PreDEMUX_fqtk_{ext}").is_file()
    qc = "pre_QC" if engine == "nf" else "PreQC"
    for cond in ("WT", "KO"):
        name = f"Pool_{cond}_{qc}_fastqc_{ext}"
        assert (raw / sub / name).is_file(), sorted(p.name for p in (raw / sub).iterdir())
        assert any(name in c for c in cmds[1:]), cmds


@pytest.mark.parametrize("engine", ["smk", "nf"])
def test_save_demux_with_processing_steps(raw, mw, engine):
    # DEMUX followed by processing steps generates every sub-workflow before the demux ran
    _, configfile = _tutorial(raw, processing=True)
    sub = _save(engine, configfile)
    cmds = _commands(raw)
    ext = "subflow.nf" if engine == "nf" else "subsnake.smk"
    assert f"PreDEMUX_fqtk_{ext}" in cmds[0], cmds
    files = sorted(p.name for p in (raw / sub).iterdir())
    for cond in ("WT", "KO"):
        name = f"Pool_{cond}_fastqc-cutadapt-bowtie2_{ext}"
        assert name in files, files
        assert any(name in c for c in cmds[1:]), cmds
    if engine == "nf":
        # the processing job lists only the samples of its condition
        wt = next(c for c in cmds if "Pool_WT_fastqc-cutadapt-bowtie2" in c)
        assert "Pool/WT/WT_1" in wt and "Pool/KO/KO_1" not in wt, wt


@pytest.mark.parametrize("engine", ["smk", "nf"])
def test_save_demux_mixed_with_samples_on_disk(raw, mw, engine):
    # WT_3 is already on disk, WT_1/WT_2 (pending demux) are not: all three get processed
    cfg, configfile = _tutorial(raw, processing=True)
    cfg["SETTINGS"]["Pool"]["WT"]["SAMPLES"].append("WT_3")
    Path(configfile).write_text(json.dumps(cfg))
    for r in (1, 2):
        p = raw / "FASTQ" / "Pool" / "WT" / f"WT_3_R{r}.fastq.gz"
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b"x")
    sub = _save(engine, configfile)
    cmds = _commands(raw)
    ext = "subflow.nf" if engine == "nf" else "subsnake.smk"
    assert f"PreDEMUX_fqtk_{ext}" in cmds[0], cmds
    for cond in ("WT", "KO"):
        assert (raw / sub / f"Pool_{cond}_fastqc-cutadapt-bowtie2_{ext}").is_file()
    if engine == "nf":
        wt = next(c for c in cmds if "Pool_WT_fastqc-cutadapt-bowtie2" in c)
        samples = wt.split("--SAMPLES ")[1].split()[0].split(",")
        assert sorted(samples) == ["Pool/WT/WT_1", "Pool/WT/WT_2", "Pool/WT/WT_3"], wt


def _demux_finished_raw_gone(cfg, root):
    """Demultiplexed FASTQs on disk, raw pool archived (RAW/ removed)."""
    for dest in md.demux_outputs(md.demux_manifest(cfg)).values():
        p = root / dest
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b"x")
    shutil.rmtree(root / "RAW")


@pytest.mark.parametrize("engine", ["smk", "nf"])
def test_finished_demux_skipped_without_raw_pool(raw, mw, engine):
    # no DEMUX job (both engines), downstream generated from the FASTQs on disk
    cfg, configfile = _tutorial(raw, processing=True)
    _demux_finished_raw_gone(cfg, raw)
    sub = _save(engine, configfile)
    cmds = _commands(raw)
    assert not any("PreDEMUX" in c for c in cmds), cmds
    assert not list((raw / sub).glob("PreDEMUX*")), sorted(p.name for p in (raw / sub).iterdir())
    ext = "subflow.nf" if engine == "nf" else "subsnake.smk"
    for cond in ("WT", "KO"):
        assert any(f"Pool_{cond}_fastqc-cutadapt-bowtie2_{ext}" in c for c in cmds), cmds


def test_wheel_ships_demux_files():
    for tool in ("fqtk", "multx", "bclconvert", "bcl2fastq", "demux_common"):
        for ext in ("smk", "nf"):
            assert (REPO / "workflows" / f"{tool}.{ext}").is_file(), (tool, ext)
    for tool in ("fqtk", "multx", "bclconvert", "bcl2fastq"):
        assert (REPO / "envs" / f"{tool}.yaml").is_file(), tool
    assert TUTORIAL.is_file()


def test_validate_config_accepts_demux(tmp_path):
    validator = REPO / ".agents" / "skills" / "monsda" / "scripts" / "validate_config.py"
    if not validator.is_file():
        pytest.skip("skill scripts are not part of this tree")
    _, configfile = _tutorial(tmp_path)
    result = subprocess.run(
        [sys.executable, str(validator), configfile], capture_output=True, text=True
    )
    assert result.returncode == 0, result.stdout + result.stderr
    assert "not in the known step" not in result.stdout, result.stdout
