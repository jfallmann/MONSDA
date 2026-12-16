import copy
from pathlib import Path

import pytest

import MONSDA.Demux as md  # noqa: E402


def _demux_config(pools, settings, tools=None):
    """Build a minimal config with a DEMUX step.

    settings: {("Test", "WT"): (["WT_1", "WT_2"], "paired")}
    """
    sett = {}
    for cond, (samples, seq) in settings.items():
        cur = sett
        for part in cond[:-1]:
            cur = cur.setdefault(part, {})
        cur[cond[-1]] = {"SAMPLES": list(samples), "SEQUENCING": seq}
    if tools is None:
        tools = {"fqtk": "fqtk"}
    return {
        "SETTINGS": sett,
        "WORKFLOWS": "DEMUX",
        "DEMUX": {"TOOLS": tools, "POOLS": pools},
    }


def _fq_pool(**kw):
    pool = {
        "TOOL": "fqtk",
        "INPUT": ["RAW/p_R1.fastq.gz", "RAW/p_R2.fastq.gz", "RAW/p_I1.fastq.gz"],
        "READ_STRUCTURE": "+T +T 8B",
        "BARCODES": {"WT_1": " acgtacgt ", "WT_2": "TTGACCAA"},
    }
    pool.update(kw)
    return pool


@pytest.fixture
def raw(tmp_path, monkeypatch):
    d = tmp_path / "RAW"
    d.mkdir()
    for n in (
        "p_R1.fastq.gz",
        "p_R2.fastq.gz",
        "p_I1.fastq.gz",
        "q_R1.fastq.gz",
        "pool.bam",
        "single.fastq.gz",
        "single_I1.fastq.gz",
    ):
        (d / n).write_bytes(b"x")
    monkeypatch.chdir(tmp_path)
    yield tmp_path


PAIRED = {("Test", "WT"): (["WT_1", "WT_2"], "paired")}


def test_parse_read_structure():
    assert md.parse_read_structure("8B+T") == [(8, "B"), (None, "T")]
    for bad in ("+T8B", "8X", ""):
        with pytest.raises(ValueError):
            md.parse_read_structure(bad)


def test_auto_mismatches():
    assert md.auto_mismatches([6, 6]) == 0
    assert md.auto_mismatches([8, 8]) == 1
    assert md.auto_mismatches([12, 12]) == 2
    assert md.auto_mismatches([6, 12]) == 1


def test_barcode_lengths():
    assert md.barcode_lengths(["8B+T", "+T", "6B"]) == [8, 6]
    with pytest.raises(ValueError):
        md.barcode_lengths(["+B"])


def test_barcode_normalisation_and_length(raw):
    pool = _fq_pool(
        INPUT=["RAW/p_R1.fastq.gz", "RAW/p_R2.fastq.gz", "RAW/p_I1.fastq.gz", "RAW/q_R1.fastq.gz"],
        READ_STRUCTURE="+T +T 8B 8B",
        BARCODES={"WT_1": " acgtacgt-ttgaccaa ", "WT_2": "AAAAAAAA-CCCCCCCC"},
    )
    cfg = _demux_config({"lane1": pool}, PAIRED)
    man = md.demux_manifest(cfg)
    assert man["lane1"]["samples"]["Test/WT/WT_1"]["barcode"] == "ACGTACGT-TTGACCAA"
    pool["BARCODES"]["WT_1"] = "ACGTACG-TTGACCAA"
    with pytest.raises(ValueError) as e:
        md.demux_manifest(cfg)
    msg = str(e.value)
    assert "lane1" in msg and "WT_1" in msg and "[8, 8]" in msg


def test_sample_key_resolution():
    cfg = _demux_config(
        {},
        {("Test", "WT"): (["WT_1", "S.1 x", "S"], "paired"), ("Test", "KO"): (["S"], "paired")},
    )
    assert md.resolve_sample("WT_1", cfg) == "Test/WT/WT_1"
    assert md.resolve_sample("S.1 x", cfg) == "Test/WT/S.1 x"
    with pytest.raises(ValueError):
        md.resolve_sample("S", cfg)
    assert md.resolve_sample("Test/WT/S", cfg) == "Test/WT/S"
    with pytest.raises(ValueError):
        md.resolve_sample("nope", cfg)


def test_manifest_fastq_paired(raw):
    cfg = _demux_config({"lane1": _fq_pool(BARCODES={"WT_2": "TTGACCAA", "WT_1": "acgtacgt"})}, PAIRED)
    pool = md.demux_manifest(cfg)["lane1"]
    assert pool["tool"] == "fqtk"
    assert pool["input_type"] == "fastq"
    assert pool["paired"] is True
    assert pool["mismatches"] == 1
    assert pool["read_structures"] == ["+T", "+T", "8B"]
    s = pool["samples"]
    assert s["Test/WT/WT_1"]["tool_id"] == "S1"
    assert s["Test/WT/WT_2"]["tool_id"] == "S2"
    assert s["Test/WT/WT_1"]["outputs"] == [
        "FASTQ/Test/WT/WT_1_R1.fastq.gz",
        "FASTQ/Test/WT/WT_1_R2.fastq.gz",
    ]
    assert md.demux_samples(cfg) == ["Test/WT/WT_1", "Test/WT/WT_2"]
    assert md.pool_tools(cfg) == {"fqtk": ["lane1"]}


def test_pairedness_must_match_sequencing(raw):
    pool = _fq_pool(
        INPUT=["RAW/single.fastq.gz", "RAW/single_I1.fastq.gz"], READ_STRUCTURE="+T 8B"
    )
    with pytest.raises(ValueError):
        md.demux_manifest(_demux_config({"p": pool}, PAIRED))
    ok = _demux_config({"p": pool}, {("Test", "WT"): (["WT_1", "WT_2"], "single")})
    assert md.demux_manifest(ok)["p"]["paired"] is False


def test_manifest_errors(raw):
    def check(mutate=None, cfg_mutate=None, pools=None):
        cfg = _demux_config(pools or {"lane1": _fq_pool()}, PAIRED)
        if mutate:
            mutate(cfg["DEMUX"]["POOLS"]["lane1"])
        if cfg_mutate:
            cfg_mutate(cfg)
        with pytest.raises(ValueError):
            md.demux_manifest(cfg)

    check(lambda p: p["BARCODES"].update(WT_2="ACGTACGT"))  # duplicate barcode
    check(lambda p: p["INPUT"].__setitem__(0, "RAW/missing.fastq.gz"))
    check(lambda p: p.update(TOOL="multx"))  # not in TOOLS
    check(lambda p: p.pop("TOOL"), lambda c: c["DEMUX"]["TOOLS"].update(multx="multx"))
    check(lambda p: p.update(READ_STRUCTURE="+T 8B"))  # structures != inputs
    check(lambda p: p["BARCODES"].update(GHOST="GGGGGGGG"))  # sample not in SETTINGS

    # a sample in two pools
    p2 = _fq_pool(BARCODES={"WT_2": "GGGGGGGG", "WT_1": "CCCCCCCC"})
    cfg = _demux_config({"a": _fq_pool(), "b": p2}, PAIRED)
    with pytest.raises(ValueError):
        md.demux_manifest(cfg)


def test_tool_omitted_single_tool(raw):
    pool = _fq_pool()
    pool.pop("TOOL")
    man = md.demux_manifest(_demux_config({"lane1": pool}, PAIRED))
    assert man["lane1"]["tool"] == "fqtk"
    cfg = _demux_config({"lane1": _fq_pool()}, PAIRED, tools={"fqtk": "fqtk", "multx": "multx"})
    assert md.demux_manifest(cfg, tool="multx") == {}
    assert list(md.demux_manifest(cfg, tool="fqtk")) == ["lane1"]


def test_barcodes_from_tsv(raw):
    inline = _demux_config({"lane1": _fq_pool(BARCODES={"WT_1": "ACGTACGT", "WT_2": "TTGACCAA"})}, PAIRED)
    tsv = raw / "bc.tsv"
    tsv.write_text("sample\tbarcode\nWT_1\tacgtacgt\nWT_2\t TTGACCAA \n")
    fromtsv = copy.deepcopy(inline)
    fromtsv["DEMUX"]["POOLS"]["lane1"]["BARCODES"] = str(tsv)
    assert md.demux_manifest(fromtsv) == md.demux_manifest(inline)
    assert md.load_barcodes(str(tsv)) == {"WT_1": "ACGTACGT", "WT_2": "TTGACCAA"}


def test_bam_input(raw):
    pool = {
        "TOOL": "fqtk",
        "INPUT": "RAW/pool.bam",
        "READ_STRUCTURE": "+T +T 8B",
        "BARCODES": {"WT_1": "ACGTACGT", "WT_2": "TTGACCAA"},
    }
    man = md.demux_manifest(_demux_config({"b": pool}, PAIRED))["b"]
    assert man["input_type"] == "bam"
    assert man["inputs"] == ["RAW/pool.bam"]
    assert man["paired"] is True
    assert man["read_structures"] == ["+T", "+T", "8B"]
    # interpreted in order R1, R2, I1, I2: first segment is a barcode, so single-end
    pool["READ_STRUCTURE"] = "8B +T"
    pool["BARCODES"] = {"WT_1": "ACGTACGT", "WT_2": "TTGACCAA"}
    cfg = _demux_config({"b": pool}, {("Test", "WT"): (["WT_1", "WT_2"], "single")})
    assert md.demux_manifest(cfg)["b"]["paired"] is False


RUNINFO = """<?xml version="1.0"?>
<RunInfo Version="6"><Run Id="run42" Number="1"><Reads>
<Read Number="1" NumCycles="151" IsIndexedRead="N"/>
<Read Number="2" NumCycles="8" IsIndexedRead="Y"/>
<Read Number="3" NumCycles="8" IsIndexedRead="Y"/>
<Read Number="4" NumCycles="151" IsIndexedRead="N"/>
</Reads></Run></RunInfo>
"""
READS = [
    {"number": 1, "cycles": 151, "index": False},
    {"number": 2, "cycles": 8, "index": True},
    {"number": 3, "cycles": 8, "index": True},
    {"number": 4, "cycles": 151, "index": False},
]


def _runfolder(raw):
    d = raw / "RAW" / "run42"
    d.mkdir()
    (d / "RunInfo.xml").write_text(RUNINFO)
    return d


def _bcl_pool(**kw):
    pool = {
        "TOOL": "bclconvert",
        "INPUT": "RAW/run42",
        "BARCODES": {"WT_1": "ACGTACGT-TTGACCAA", "WT_2": "TTGACCAA-ACGTACGT"},
    }
    pool.update(kw)
    return pool


def test_read_runinfo(raw):
    d = _runfolder(raw)
    assert md.read_runinfo(str(d)) == READS
    with pytest.raises(ValueError, match="RunInfo.xml"):
        md.read_runinfo(str(raw / "RAW"))


def test_default_bcl_structures_single_index_on_dual_run():
    assert md.default_bcl_structures(READS, [8]) == ["+T", "8B", "8S", "+T"]
    assert md.default_bcl_structures(READS, [8, 8]) == ["+T", "8B", "8B", "+T"]
    assert md.default_bcl_structures(READS, [6, 8]) == ["+T", "6B2S", "8B", "+T"]


def test_override_cycles_and_bases_mask():
    rs = ["+T", "8B", "8B", "+T"]
    assert md.override_cycles(rs, READS) == "Y151;I8;I8;Y151"
    assert md.bases_mask(rs, READS) == "Y151,I8,I8,Y151"
    rs = ["+T", "6B2S", "8B", "+T"]
    assert md.override_cycles(rs, READS) == "Y151;I6N2;I8;Y151"
    assert md.bases_mask(rs, READS) == "Y151,I6N2,I8,Y151"
    with pytest.raises(ValueError, match="cycles"):
        md.override_cycles(["+T", "6B", "8B", "+T"], READS)


def test_bcl_inline_rejected(raw):
    _runfolder(raw)
    pool = _bcl_pool(READ_STRUCTURE="8B+T 8B 8B +T")
    with pytest.raises(ValueError, match="inline barcodes from BCL are not supported yet"):
        md.demux_manifest(_demux_config({"r": pool}, PAIRED, {"bclconvert": "bclconvert"}))


def test_manifest_runfolder(raw):
    _runfolder(raw)
    cfg = _demux_config({"r": _bcl_pool()}, PAIRED, {"bclconvert": "bclconvert"})
    man = md.demux_manifest(cfg)["r"]
    assert man["input_type"] == "runfolder"
    assert man["paired"] is True
    assert man["reads"] == READS
    assert man["read_structures"] == ["+T", "8B", "8B", "+T"]
    assert man["samplesheet"] == ""
    assert man["samples"]["Test/WT/WT_1"]["tool_id"] == "S1"
    # single index barcode on a dual-index run
    pool = _bcl_pool(BARCODES={"WT_1": "ACGTACGT", "WT_2": "TTGACCAA"})
    man = md.demux_manifest(_demux_config({"r": pool}, PAIRED, {"bclconvert": "bclconvert"}))["r"]
    assert man["read_structures"] == ["+T", "8B", "8S", "+T"]
    # user structure must have one entry per read
    pool = _bcl_pool(READ_STRUCTURE="+T 8B 8B")
    with pytest.raises(ValueError, match="one read structure per read"):
        md.demux_manifest(_demux_config({"r": pool}, PAIRED, {"bclconvert": "bclconvert"}))


def _sheet_pool(raw, **kw):
    _runfolder(raw)
    cfg = _demux_config({"r": _bcl_pool(**kw)}, PAIRED, {"bclconvert": "bclconvert"})
    return md.demux_manifest(cfg)["r"]


def test_bclconvert_samplesheet(raw):
    pool = _sheet_pool(raw, BARCODES={"WT_1": "ACGTACGT-TTGACCAA", "WT_2": "TTGACCAA-ACGTACGT"})
    pool["mismatches"] = 1
    path = raw / "ss.csv"
    md.write_bclconvert_samplesheet(pool, str(path))
    text = path.read_text()
    lines = [x.rstrip(",") for x in text.splitlines()]
    for h in ("[Header]", "[BCLConvert_Settings]", "[BCLConvert_Data]"):
        assert h in lines
    assert "FileFormatVersion,2" in lines
    assert "OverrideCycles,Y151;I8;I8;Y151" in lines
    assert "BarcodeMismatchesIndex1,1" in lines
    assert "BarcodeMismatchesIndex2,1" in lines
    assert "CreateFastqForIndexReads,1" in lines
    assert "Sample_ID,Index,Index2" in lines
    assert "S1,ACGTACGT,TTGACCAA" in lines
    assert "S2,TTGACCAA,ACGTACGT" in lines
    assert "WT_1" not in text and "Lane" not in text
    pool["lanes"] = "1"
    md.write_bclconvert_samplesheet(pool, str(path))
    assert "Lane,Sample_ID,Index,Index2" in path.read_text()
    assert "1,S1,ACGTACGT,TTGACCAA" in path.read_text()


def test_bclconvert_samplesheet_single_index(raw):
    pool = _sheet_pool(raw, BARCODES={"WT_1": "ACGTACGT", "WT_2": "TTGACCAA"})
    path = raw / "ss.csv"
    md.write_bclconvert_samplesheet(pool, str(path))
    text = path.read_text()
    assert "BarcodeMismatchesIndex2" not in text
    assert "OverrideCycles,Y151;I8;N8;Y151" in text
    assert "Sample_ID,Index" in text and "Index2" not in text
    assert "S1,ACGTACGT" in text


def test_multi_lane_samplesheets_and_validation(raw):
    pool = _sheet_pool(raw, LANES="1, 2")
    assert pool["lanes"] == "1,2"
    path = raw / "ml.csv"
    md.write_bclconvert_samplesheet(pool, str(path))
    lines = [x.rstrip(",") for x in path.read_text().splitlines()]
    rows = lines[lines.index("Lane,Sample_ID,Index,Index2") + 1 :]
    assert rows == [
        "1,S1,ACGTACGT,TTGACCAA",
        "1,S2,TTGACCAA,ACGTACGT",
        "2,S1,ACGTACGT,TTGACCAA",
        "2,S2,TTGACCAA,ACGTACGT",
    ]
    md.write_bcl2fastq_samplesheet(pool, str(path))
    lines = [x.rstrip(",") for x in path.read_text().splitlines()]
    assert lines[2:] == [
        "1,S1,S1,ACGTACGT,TTGACCAA",
        "1,S2,S2,TTGACCAA,ACGTACGT",
        "2,S1,S1,ACGTACGT,TTGACCAA",
        "2,S2,S2,TTGACCAA,ACGTACGT",
    ]
    pool = _bcl_pool(LANES="1,x")
    with pytest.raises(ValueError, match="Pool r: LANES entry 'x'"):
        md.demux_manifest(_demux_config({"r": pool}, PAIRED, {"bclconvert": "bclconvert"}))


def test_bcl2fastq_samplesheet(raw):
    pool = _sheet_pool(raw)
    path = raw / "ss2.csv"
    md.write_bcl2fastq_samplesheet(pool, str(path))
    lines = [x.rstrip(",") for x in path.read_text().splitlines()]
    assert "[Data]" in lines
    assert "Sample_ID,Sample_Name,index,index2" in lines
    assert "S1,S1,ACGTACGT,TTGACCAA" in lines
    assert "WT_1" not in path.read_text()
    pool["lanes"] = "2"
    md.write_bcl2fastq_samplesheet(pool, str(path))
    assert "Lane,Sample_ID,Sample_Name,index,index2" in path.read_text()


def test_demux_outputs_and_done(raw):
    cfg = _demux_config(
        {"lane1": _fq_pool(), "s": None},
        {("Test",): (["WT_1", "WT_2"], "paired")},
    )
    del cfg["DEMUX"]["POOLS"]["s"]
    man = md.demux_manifest(cfg)
    outs = md.demux_outputs(man)
    assert outs["lane1/S1_R1.fastq.gz"] == "FASTQ/Test/WT_1_R1.fastq.gz"
    assert outs["lane1/S2_R2.fastq.gz"] == "FASTQ/Test/WT_2_R2.fastq.gz"
    assert md.demux_done(cfg) is False
    for dest in outs.values():
        p = Path(dest)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b"x")
    assert md.demux_done(cfg) is True
    Path(outs["lane1/S1_R1.fastq.gz"]).write_bytes(b"")
    assert md.demux_done(cfg) is False


def test_demux_outputs_single_end(raw):
    pool = _fq_pool(
        INPUT=["RAW/single.fastq.gz", "RAW/single_I1.fastq.gz"], READ_STRUCTURE="+T 8B"
    )
    cfg = _demux_config({"lane1": pool}, {("Test",): (["WT_1", "WT_2"], "single")})
    outs = md.demux_outputs(md.demux_manifest(cfg))
    assert outs == {
        "lane1/S1_R1.fastq.gz": "FASTQ/Test/WT_1.fastq.gz",
        "lane1/S2_R1.fastq.gz": "FASTQ/Test/WT_2.fastq.gz",
    }


def test_duplicate_sample_keys_rejected(raw):
    pool = _fq_pool(BARCODES={"WT_1": "AAAAAAAA", "Test/WT/WT_1": "CCCCCCCC", "WT_2": "TTGACCAA"})
    with pytest.raises(ValueError, match="Pool lane1: sample Test/WT/WT_1 has more than one"):
        md.demux_manifest(_demux_config({"lane1": pool}, PAIRED))
    tsv = raw / "dup.tsv"
    tsv.write_text("sample\tbarcode\nWT_1\tAAAAAAAA\nWT_1\tCCCCCCCC\n")
    with pytest.raises(ValueError, match=r"Sample WT_1 appears twice in .*dup\.tsv"):
        md.load_barcodes(str(tsv))


# --- samplesheet POOL/BARCODE columns -----------------------------------------


def _sheet(tmp_path, rows, name="sheet.csv"):
    path = tmp_path / name
    path.write_text(
        "CONDITION,SAMPLE,SEQUENCING,POOL,BARCODE\n" + "\n".join(rows) + "\n"
    )
    return str(path)


def _write_cfg(tmp_path, cfg):
    import json

    path = tmp_path / "config.json"
    path.write_text(json.dumps(cfg))
    return str(path)


def test_samplesheet_barcodes(tmp_path):
    import MONSDA.Params as mp

    sheet = _sheet(
        tmp_path,
        [
            "Test/WT,WT_1,paired,lane1, acgtacgt ",
            "Test/WT,WT_2,paired,lane1,TTGACCAA",
            "Test/KO,KO_1,paired,,",
        ],
    )
    assert mp.samplesheet_demux_barcodes(sheet) == {
        "lane1": {"Test/WT/WT_1": "ACGTACGT", "Test/WT/WT_2": "TTGACCAA"}
    }
    bad = _sheet(tmp_path, ["Test/WT,WT_1,paired,lane1,"], name="bad.csv")
    with pytest.raises(ValueError, match="lane1"):
        mp.samplesheet_demux_barcodes(bad)


def test_inject_barcodes_with_existing_settings(tmp_path, raw):
    import json
    import MONSDA.Params as mp

    cfg = _demux_config(
        {"lane1": _fq_pool(BARCODES={"WT_2": "ttgaccaa"})},
        {("Test", "WT"): (["WT_1", "WT_2"], "paired")},
    )
    path = _write_cfg(tmp_path, cfg)
    sheet = _sheet(
        tmp_path,
        ["Test/WT,WT_1,paired,lane1,ACGTACGT", "Test/WT,WT_2,paired,lane1,TTGACCAA"],
    )
    out = mp.inject_samplesheet_settings(path, sheet)
    assert out != path
    new = json.load(open(out))
    assert new["SETTINGS"] == cfg["SETTINGS"]
    bcs = new["DEMUX"]["POOLS"]["lane1"]["BARCODES"]
    assert bcs["Test/WT/WT_1"] == "ACGTACGT"
    assert {md.resolve_sample(k, new): v for k, v in bcs.items()} == {
        "Test/WT/WT_1": "ACGTACGT",
        "Test/WT/WT_2": "TTGACCAA",
    }
    md.demux_manifest(new)  # still a valid manifest


def test_inject_barcodes_from_tsv_and_nothing_to_do(tmp_path):
    import json
    import MONSDA.Params as mp

    tsv = tmp_path / "bc.tsv"
    tsv.write_text("sample\tbarcode\nWT_2\tttgaccaa\n")
    cfg = _demux_config(
        {"lane1": _fq_pool(BARCODES=str(tsv))},
        {("Test", "WT"): (["WT_1", "WT_2"], "paired")},
    )
    path = _write_cfg(tmp_path, cfg)
    sheet = _sheet(tmp_path, ["Test/WT,WT_1,paired,lane1,ACGTACGT"])
    new = json.load(open(mp.inject_samplesheet_settings(path, sheet)))
    assert new["DEMUX"]["POOLS"]["lane1"]["BARCODES"] == {
        "WT_2": "TTGACCAA",
        "Test/WT/WT_1": "ACGTACGT",
    }
    plain = _sheet(tmp_path, ["Test/WT,WT_1,paired,,"], name="plain.csv")
    assert mp.inject_samplesheet_settings(path, plain) == path


def test_inject_barcode_conflict(tmp_path):
    import MONSDA.Params as mp

    cfg = _demux_config(
        {"lane1": _fq_pool(BARCODES={"WT_1": "AAAAAAAA"})},
        {("Test", "WT"): (["WT_1", "WT_2"], "paired")},
    )
    path = _write_cfg(tmp_path, cfg)
    sheet = _sheet(tmp_path, ["Test/WT,WT_1,paired,lane1,CCCCCCCC"])
    with pytest.raises(ValueError, match="AAAAAAAA.*CCCCCCCC|CCCCCCCC.*AAAAAAAA"):
        mp.inject_samplesheet_settings(path, sheet)


def test_samplesheet_template_still_parses():
    import MONSDA.Params as mp

    settings = mp.samplesheet_to_settings(
        str(Path(__file__).resolve().parent.parent / "configs" / "samplesheet_template.csv")
    )
    leaf = settings["FGUMI"]["WT"]["dummylevel"]
    assert leaf["SAMPLES"] == ["Sample1", "Sample2", "Sample3"]
    assert set(leaf) == {
        "SAMPLES", "GROUPS", "TYPES", "BATCHES", "SEQUENCING", "REFERENCE",
        "INDEX", "PREFIX", "IP", "ANNOTATION", "DECOY",
    }


# --- sub-workflow generation and fqtk templates --------------------------------

import gzip  # noqa: E402
import json  # noqa: E402
import os  # noqa: E402
import shlex  # noqa: E402
import shutil  # noqa: E402
import subprocess  # noqa: E402

import MONSDA  # noqa: E402

REPO = Path(__file__).resolve().parents[1]


@pytest.fixture
def mw(monkeypatch):
    """MONSDA.Workflows reading the templates and envs of this tree."""
    pytest.importorskip("snakemake")
    import MONSDA.Workflows as workflows

    monkeypatch.setattr(workflows, "workflowpath", str(REPO / "workflows"))
    monkeypatch.setattr(workflows, "envpath", str(REPO / "envs") + os.sep)
    return workflows


def _runnable(cfg):
    """Top level keys every generated sub-workflow needs."""
    for leaf in md._conditions(cfg):
        node = cfg["SETTINGS"]
        for part in leaf[0].split("/"):
            node = node[part]
        node.update(
            {"REFERENCE": "", "DECOY": "", "ANNOTATION": {"GTF": "", "GFF": ""}, "IP": ""}
        )
    cfg.update({"BINS": "", "MAXTHREADS": "2", "VERSION": MONSDA.__version__})
    return cfg


def _skeleton(subdir):
    import MONSDA.Params as mp

    mp.create_skeleton(subdir, None)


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
    assert "--index-format i8 " in cmd and cmd.rstrip().endswith('"$bam" 2>> "$log"')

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

    # FASTQ pools carry no BAM fields
    fq = md.demux_job_manifest(_demux_config({"lane1": _fq_pool()}, PAIRED), "fqtk")
    assert fq == md.demux_manifest(_demux_config({"lane1": _fq_pool()}, PAIRED), "fqtk")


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
    assert man == md.demux_manifest(cfg, "fqtk")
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

STUB_SAMTOOLS = r'''#!/usr/bin/env python3
import gzip, os, sys
args = sys.argv[1:]
with open(os.environ["STUB_LOG"], "a") as fh:
    fh.write("samtools " + " ".join(args) + "\n")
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


@pytest.fixture
def demux_dir(tmp_path, monkeypatch):
    raw = tmp_path / "RAW"
    raw.mkdir()
    for name in ("p_R1.fastq.gz", "p_R2.fastq.gz", "p_I1.fastq.gz"):
        with gzip.open(raw / name, "wt") as fh:
            fh.write("@r\nACGT\n+\nIIII\n")
    (raw / "pool.bam").write_bytes(b"BAM\x01")
    stubs = tmp_path / "stubs"
    stubs.mkdir()
    for name, body in (("fqtk", STUB_FQTK), ("samtools", STUB_SAMTOOLS)):
        (stubs / name).write_text(body)
        (stubs / name).chmod(0o755)
    monkeypatch.setenv("PATH", str(stubs) + os.pathsep + os.environ["PATH"])
    monkeypatch.setenv("STUB_LOG", str(tmp_path / "stub.log"))
    monkeypatch.chdir(tmp_path)
    yield tmp_path


def _require_engine(engine):
    if not shutil.which("nextflow" if engine == "nf" else "snakemake"):
        pytest.skip(f"{engine} not on PATH")


ENGINE_SAMPLES = {("Test", "WT"): (["WT_1", "WT.2"], "paired")}


def _engine_config(**kw):
    pool = {
        "TOOL": "fqtk",
        "INPUT": ["RAW/p_R1.fastq.gz", "RAW/p_R2.fastq.gz", "RAW/p_I1.fastq.gz"],
        "READ_STRUCTURE": "+T +T 8B",
        "BARCODES": {"WT_1": "ACGTACGT", "WT.2": "TTGACCAA"},
    }
    pool.update(kw)
    return _runnable(_demux_config({"lane1": pool}, ENGINE_SAMPLES))


def _run_demux(mw, engine, cfg, root):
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
    assert result.returncode == 0, result.stdout + result.stderr
    return result


def _gz(path):
    assert Path(path).is_file(), path
    with gzip.open(path, "rt") as fh:
        return fh.read()


@pytest.mark.parametrize("engine", ["smk", "nf"])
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


@pytest.mark.parametrize("engine", ["smk", "nf"])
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
    assert "WARNING" in logtext and skipped in logtext, logtext


def test_fqtk_bam_input(demux_dir, mw):
    _require_engine("smk")
    cfg = _engine_config(INPUT="RAW/pool.bam")
    result = _run_demux(mw, "smk", cfg, demux_dir)
    out = result.stdout + result.stderr
    assert "samtools fastq" in out and "--i1" in out and "--index-format i8" in out, out
    calls = (demux_dir / "stub.log").read_text().splitlines()
    assert calls[0].startswith("samtools fastq") and "--index-format i8" in calls[0], calls
    fqtk = [c for c in calls if c.startswith("fqtk")]
    assert len(fqtk) == 1 and "R1.fq.gz" in fqtk[0] and "I1.fq.gz" in fqtk[0], fqtk
    for sample in ("WT_1", "WT.2"):
        for read in ("R1", "R2"):
            assert _gz(demux_dir / "FASTQ" / "Test" / "WT" / f"{sample}_{read}.fastq.gz")
    assert not list((demux_dir / "DEMUX" / "lane1").glob("bam2fastq*"))


# --- first stage dispatch in RunMONSDA ------------------------------------------

import MONSDA.RunMONSDA as mr  # noqa: E402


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
