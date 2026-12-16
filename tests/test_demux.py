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


def test_runfolder_needs_task2(raw):
    (raw / "RUN").mkdir()
    pool = {
        "TOOL": "fqtk",
        "INPUT": "RUN",
        "READ_STRUCTURE": "+T 8B",
        "BARCODES": {"WT_1": "ACGTACGT", "WT_2": "TTGACCAA"},
    }
    with pytest.raises(NotImplementedError):
        md.demux_manifest(_demux_config({"r": pool}, PAIRED))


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
