"""DEMUX: read structures, barcodes, the manifest of the pools and the sample sheets.

Calls ``MONSDA.Demux`` and the samplesheet functions of ``MONSDA.Params``; no workflow is generated.
"""
import copy
from pathlib import Path

import pytest
from demux_helpers import PAIRED, READS, _bcl_pool, _demux_config, _fq_pool, _runfolder

import MONSDA.Demux as md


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


def test_barcode_invalid_characters(raw):
    # right length, wrong letters: report the letters, not the length
    for bc in ("ACGTACGX", "ACGT ACG", "ACGTAC.T"):
        cfg = _demux_config({"lane1": _fq_pool(BARCODES={"WT_1": bc, "WT_2": "TTGACCAA"})}, PAIRED)
        with pytest.raises(ValueError, match="^Pool lane1: barcode .* of sample WT_1 contains characters other than A, C, G, T, N") as e:
            md.demux_manifest(cfg)
        assert "lengths" not in str(e.value)


def test_mismatches_validated(raw):
    def manifest(mm, pool=None, tools=None):
        pool = pool or _fq_pool()
        pool["OPTIONS"] = {"MISMATCHES": mm}
        return md.demux_manifest(_demux_config({"lane1": pool}, PAIRED, tools))["lane1"]

    assert manifest("auto")["mismatches"] == 1
    assert manifest(0)["mismatches"] == 0
    assert manifest("3")["mismatches"] == 3  # fqtk has no upper limit
    for bad in (-1, "-2", "x", "1.5"):
        with pytest.raises(ValueError, match="^Pool lane1: OPTIONS MISMATCHES must be"):
            manifest(bad)
    _runfolder(raw)
    for tool in ("bclconvert", "bcl2fastq"):
        assert manifest(2, _bcl_pool(TOOL=tool), {tool: tool})["mismatches"] == 2
        with pytest.raises(ValueError, match=f"^Pool lane1: {tool} allows 0, 1 or 2 barcode mismatches, got 3"):
            manifest(3, _bcl_pool(TOOL=tool), {tool: tool})


def test_lanes_on_fastq_pool_warns(raw, caplog):
    md.demux_manifest(_demux_config({"lane1": _fq_pool(LANES="1,2")}, PAIRED))
    assert "Pool lane1: LANES is only used for run folder input" in caplog.text


def test_unpooled_missing_samples(raw):
    # WT_3 is in SETTINGS, in no pool and not on disk; WT_4 is on disk
    settings = {("Test", "WT"): (["WT_1", "WT_2", "WT_3", "WT_4"], "paired")}
    cfg = _demux_config({"lane1": _fq_pool()}, settings)
    d = raw / "FASTQ" / "Test" / "WT"
    d.mkdir(parents=True)
    (d / "WT_4_R1.fastq.gz").write_bytes(b"x")
    assert md.unpooled_missing_samples(cfg) == ["Test/WT/WT_3"]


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


@pytest.mark.parametrize(
    "pool, message",
    [
        ({"BARCODES": "missing.tsv"}, "Barcode file missing.tsv does not exist"),
        ({"BARCODES": "twice.tsv"}, "Sample WT_1 appears twice in twice.tsv"),
        ({"BARCODES": "space.tsv"}, "Line 1 of space.tsv needs sample and barcode separated by a tab"),
        ({"BARCODES": ["ACGTACGT"]}, "BARCODES must be a dict or a path to a TSV file"),
        ({"BARCODES": {"GHOST": "ACGTACGT"}}, "Sample 'GHOST' is not defined in SETTINGS"),
        ({"READ_STRUCTURE": "+T +T 8X"}, "Unknown operator 'X' in read structure '8X'"),
        ({"READ_STRUCTURE": "+T +T +B"}, "Barcode segment of '+B' needs a fixed length"),
        ({"INPUT": "RAW/norun", "TOOL": "bclconvert"}, "No RunInfo.xml found in run folder RAW/norun"),
        ({"INPUT": "RAW/broken", "TOOL": "bclconvert"}, "Cannot parse RAW/broken/RunInfo.xml"),
        ({"BARCODES": {"WT_1": "A-C-G", "WT_2": "C-G-T"}}, "3 barcode segments but the run has only 2 index reads"),
        ({"READ_STRUCTURE": "+T 6B 8B +T"}, "Read structure '6B' covers 6 cycles but read 2 has 8 cycles"),
        ({"LANES": "1,x"}, "LANES entry 'x' is not a positive integer"),
        ({"INPUT": "RAW/nonumber", "TOOL": "bclconvert"}, "<Read> without a number in Number or NumCycles in RAW/nonumber/RunInfo.xml"),
        (
            {"INPUT": ["RAW/p_R1.fastq.gz", "RAW/p_R1.fastq.gz", "RAW/p_I1.fastq.gz"]},
            "INPUT has the same file twice: RAW/p_R1.fastq.gz, RAW/p_R1.fastq.gz",
        ),
        (
            {"INPUT": ["RAW/p_R1.fastq.gz", "./RAW/p_I1.fastq.gz", "RAW/link_I1.fastq.gz"]},
            "INPUT has the same file twice: ./RAW/p_I1.fastq.gz, RAW/link_I1.fastq.gz",
        ),
        ({"OPTIONS": "--x"}, "OPTIONS must be a dict, got '--x'"),
        ({"OPTIONS": ["--x"]}, "OPTIONS must be a dict, got ['--x']"),
    ],
)
def test_errors_name_the_pool(raw, pool, message):
    (raw / "twice.tsv").write_text("WT_1\tAAAAAAAA\nWT_1\tCCCCCCCC\n")
    (raw / "space.tsv").write_text("WT_1 AAAAAAAA\n")
    (raw / "RAW" / "norun").mkdir()
    (raw / "RAW" / "broken").mkdir()
    (raw / "RAW" / "broken" / "RunInfo.xml").write_text("<RunInfo>")
    (raw / "RAW" / "link_I1.fastq.gz").symlink_to("p_I1.fastq.gz")
    (raw / "RAW" / "nonumber").mkdir()
    (raw / "RAW" / "nonumber" / "RunInfo.xml").write_text('<RunInfo><Read NumCycles="8"/></RunInfo>')
    _runfolder(raw)
    bcl = "cycles" in message or "index reads" in message or "LANES" in message
    cfg = _demux_config(
        {"lane1": _bcl_pool(**pool) if bcl else _fq_pool(**pool)},
        PAIRED,
        {"fqtk": "fqtk", "bclconvert": "bclconvert"},
    )
    with pytest.raises(ValueError) as err:
        md.demux_manifest(cfg)
    assert str(err.value).startswith(f"Pool lane1: {message}")
    # the barcodes are read before the pool is validated, see expected_outputs
    if "BARCODES" in pool and not bcl:
        with pytest.raises(ValueError) as err:
            md.demux_done(cfg)
        assert str(err.value).startswith(f"Pool lane1: {message}")


@pytest.mark.parametrize("pool", ["RAW/p_R1.fastq.gz", ["RAW/p_R1.fastq.gz"]])
def test_pool_that_is_no_dict_is_named(raw, pool):
    cfg = _demux_config({"lane1": pool}, PAIRED)
    for call in (md.demux_manifest, md.demux_done):
        with pytest.raises(ValueError) as err:
            call(cfg)
        assert str(err.value).startswith("Pool lane1: the settings of a pool must be a dict with TOOL, INPUT, ")


@pytest.mark.parametrize("barcodes", [None, {}, "empty.tsv"])
def test_pool_without_barcodes_is_not_finished(raw, barcodes):
    # the outputs of the other pool exist, those of this pool are not known
    (raw / "empty.tsv").write_text("sample\tbarcode\n")
    cfg = _demux_config({"a": _fq_pool(), "b": _fq_pool(BARCODES=barcodes)}, PAIRED)
    if barcodes is None:
        del cfg["DEMUX"]["POOLS"]["b"]["BARCODES"]
    (raw / "FASTQ" / "Test" / "WT").mkdir(parents=True)
    for sample in ("WT_1", "WT_2"):
        for read in "12":
            (raw / "FASTQ" / "Test" / "WT" / f"{sample}_R{read}.fastq.gz").write_bytes(b"x")
    with pytest.raises(ValueError, match="^Pool b: BARCODES is empty$"):
        md.demux_done(cfg)


def test_sample_in_two_pools_names_both(raw):
    cfg = _demux_config({"a": _fq_pool(), "b": _fq_pool(BARCODES={"WT_2": "GGGGGGGG"})}, PAIRED)
    with pytest.raises(ValueError, match="^Pool b: sample Test/WT/WT_2 is also in pool a$"):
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


@pytest.mark.parametrize("tool", ["bclconvert", "bcl2fastq"])
@pytest.mark.parametrize(
    "structure, barcodes, match",
    [
        # barcode only in index read 2 would be written to the sheet as Index (i7)
        ("+T 8S 8B +T", {"WT_1": "ACGTACGT", "WT_2": "TTGACCAA"}, "index read 3 .*index read 2"),
        # a template segment inside an index read
        ("+T 8B 8T +T", {"WT_1": "ACGTACGT", "WT_2": "TTGACCAA"}, "template \\(T\\) segment.*read 3"),
        ("+T 4B4T 8S +T", {"WT_1": "ACGT", "WT_2": "TTGA"}, "template \\(T\\) segment.*read 2"),
        # two barcode segments in one index read would become Index and Index2
        ("+T 4B4B 8S +T", {"WT_1": "ACGT-ACGT", "WT_2": "TTGA-TTGA"}, "2 barcode segments.*read 2"),
    ],
)
def test_bcl_structure_guards(raw, tool, structure, barcodes, match):
    _runfolder(raw)
    pool = _bcl_pool(TOOL=tool, READ_STRUCTURE=structure, BARCODES=barcodes)
    with pytest.raises(ValueError, match="^Pool r: .*" + match):
        md.demux_manifest(_demux_config({"r": pool}, PAIRED, {tool: tool}))


@pytest.mark.parametrize("tool", ["bclconvert", "bcl2fastq"])
def test_bcl_pool_with_three_barcode_segments(raw, tool):
    run = _runfolder(raw) / "RunInfo.xml"
    run.write_text(run.read_text().replace("</Reads>", '<Read Number="5" NumCycles="8" IsIndexedRead="Y"/></Reads>'))
    barcodes = {"WT_1": "ACGTACGT-TTGACCAA-CCCCCCCC", "WT_2": "TTGACCAA-ACGTACGT-GGGGGGGG"}
    for pool in (_bcl_pool(TOOL=tool, BARCODES=barcodes), _bcl_pool(TOOL=tool, BARCODES=barcodes, READ_STRUCTURE="+T 8B 8B +T 8B")):
        with pytest.raises(ValueError, match="^Pool r: BCL sample sheets support at most two barcode segments"):
            md.demux_manifest(_demux_config({"r": pool}, PAIRED, {tool: tool}))


def test_bcl_structure_guards_accept_valid(raw):
    _runfolder(raw)
    for structure, barcodes in (
        ("+T 8B 8S +T", {"WT_1": "ACGTACGT", "WT_2": "TTGACCAA"}),
        ("+T 6B2S 8B +T", {"WT_1": "ACGTAC-TTGACCAA", "WT_2": "TTGACC-ACGTACGT"}),
        ("+T 8B 8B +T", {"WT_1": "ACGTACGT-TTGACCAA", "WT_2": "TTGACCAA-ACGTACGT"}),
    ):
        pool = _bcl_pool(READ_STRUCTURE=structure, BARCODES=barcodes)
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


@pytest.mark.parametrize("write", [md.write_bclconvert_samplesheet, md.write_bcl2fastq_samplesheet])
def test_samplesheets_have_lf_line_ends(raw, write):
    write(_sheet_pool(raw), str(raw / "ss.csv"))
    text = (raw / "ss.csv").read_bytes()
    assert b"\r" not in text
    assert text.endswith(b"S2,TTGACCAA,ACGTACGT\n")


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


@pytest.mark.parametrize("seq", ["paired", "single"])
def test_demux_done_without_raw_pool(raw, seq):
    # the raw pool is often archived after demultiplexing: a finished demux must
    # still be recognised, only running it again needs the inputs
    pool = _fq_pool() if seq == "paired" else _fq_pool(
        INPUT=["RAW/single.fastq.gz", "RAW/single_I1.fastq.gz"], READ_STRUCTURE="+T 8B"
    )
    cfg = _demux_config({"lane1": pool}, {("Test",): (["WT_1", "WT_2"], seq)})
    outs = list(md.demux_outputs(md.demux_manifest(cfg)).values())
    for f in (raw / "RAW").iterdir():
        f.unlink()
    with pytest.raises(ValueError, match="does not exist"):
        md.demux_manifest(cfg)
    assert md.demux_done(cfg) is False
    assert md.demux_samples(cfg) == ["Test/WT_1", "Test/WT_2"]
    for dest in outs:
        p = Path(dest)
        p.parent.mkdir(parents=True, exist_ok=True)
        p.write_bytes(b"x")
    assert md.demux_done(cfg) is True
    assert md.demux_samples(cfg) == ["Test/WT_1", "Test/WT_2"]
    Path(outs[-1]).unlink()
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


def test_samplesheet_barcode_row_without_sample_warns(tmp_path, caplog):
    import MONSDA.Params as mp

    sheet = _sheet(
        tmp_path,
        ["Test/WT,WT_1,paired,lane1,ACGTACGT", ",WT_2,paired,lane1,TTGACCAA", "Test/WT,,paired,lane1,GGCATTCA"],
    )
    assert mp.samplesheet_demux_barcodes(sheet) == {"lane1": {"Test/WT/WT_1": "ACGTACGT"}}
    assert caplog.text.count("has POOL and BARCODE but no CONDITION or SAMPLE, skipped") == 2, caplog.text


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


def test_inject_barcode_errors_name_the_pool(tmp_path):
    import MONSDA.Params as mp

    cfg = _demux_config({"lane1": _fq_pool(BARCODES={"GHOST": "AAAAAAAA"})}, PAIRED)
    sheet = _sheet(tmp_path, ["Test/WT,WT_1,paired,lane1,CCCCCCCC"])
    with pytest.raises(ValueError, match="^Pool lane1: Sample 'GHOST' is not defined in SETTINGS"):
        mp.inject_samplesheet_settings(_write_cfg(tmp_path, cfg), sheet)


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
