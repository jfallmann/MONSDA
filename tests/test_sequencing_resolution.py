"""One SEQUENCING resolution for every workflow step and both engines.

Lookup order: tool level, condition level, step level. Without a value a step
downstream of MAPPING uses the MAPPING value (carried into its sub-config as
``MAPPING_SEQUENCING``), QC/TRIMMING/DEDUP/MAPPING and DTU the global one.

The Snakemake side is the real ``workflows/header.smk``, executed against the
config, so the test cannot drift from it. The Nextflow side is ``nf_fetch_params``.
"""

import copy
import json
import os
from pathlib import Path

import pytest

pytest.importorskip("snakemake")

from snakemake.io import expand  # noqa: E402

import MONSDA.Params as mp  # noqa: E402
import MONSDA.Workflows as mw  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
HEADER = REPO / "workflows" / "header.smk"

# step: tool, the toolenv does not matter for the lookup
TOOLS = {
    "PEAKS": "macs2",
    "TRACKS": "ucsc",
    "COUNTING": "feature",
    "DE": "deseq2",
    "DEU": "dexseq",
    "DAS": "diego",
    "DTU": "drimseq",
    "CIRCS": "ciri2",
    "FUSIONS": "ctat",
}
DOWNSTREAM = [s for s in TOOLS if s != "DTU"]


def nf_key(step, what="PAIRED"):
    """name of the value in the Nextflow params (PEAKS: PEAKPAIRED, PEAKSTRANDED)"""
    if step == "PEAKS":
        return {"PAIRED": "PEAKPAIRED", "STRANDED": "PEAKSTRANDED"}[what]
    return step + what


def base_cfg(glob="paired"):
    return {
        "SETTINGS": {
            "A": {
                "SAMPLES": ["ip1", "in1"],
                "GROUPS": ["ip", "in"],
                "SEQUENCING": glob,
                "REFERENCE": "GENOMES/ref.fa",
                "ANNOTATION": {"GTF": "GENOMES/ref.gtf"},
                "IP": "wiggle",
            }
        },
        "WORKFLOWS": "MAPPING",
        "MAXTHREADS": "2",
        "BINS": "",
    }


def add_step(cfg, step, tool, tool_seq=None, cond_seq=None, step_seq=None, tools=True):
    sec = {"A": {tool: {"OPTIONS": {}}}}
    if tools:
        sec["TOOLS"] = {tool: tool}
    if tool_seq:
        sec["A"][tool]["SEQUENCING"] = tool_seq
    if cond_seq:
        sec["A"]["SEQUENCING"] = cond_seq
    if step_seq:
        sec["SEQUENCING"] = step_seq
    if not tools:
        sec["A"][step + "ENV"] = tool
        sec["A"][step + "BIN"] = tool
    cfg[step] = sec
    cfg["WORKFLOWS"] += "," + step


def mapping_cfg(glob="paired", mapping=None, tool_seq=None):
    cfg = base_cfg(glob)
    add_step(cfg, "MAPPING", "star", tool_seq=tool_seq, step_seq=mapping)
    cfg["MAPPING"]["A"]["star"]["OPTIONS"] = {"INDEX": "", "MAP": ""}
    return cfg


def subconfig(cfg, step, mapper=None, conditions=(("A",),)):
    """The sub-config of a post-processing step as MONSDA generates it, for the
    combo with this mapper, merged over the conditions like make_post does"""
    tool = TOOLS[step]
    _, confs = mw.create_subworkflow(
        cfg,
        step,
        list(conditions),
        [tool] if cfg[step].get("TOOLS") else None,
        "POST",
        mapper=mapper,
    )
    sub = confs[0]
    for other in confs[1:]:
        sub = mw.mu.merge_dicts(sub, other)
    sub = json.loads(json.dumps(sub))
    sub[step + "ENV"] = tool
    sub[step + "BIN"] = tool
    return sub


@pytest.fixture(autouse=True)
def staged(tmp_path, monkeypatch):
    """a work dir with the FASTQ files of the samples"""
    monkeypatch.chdir(tmp_path)
    (tmp_path / "LOGS").mkdir()
    for cond, names in (("A", ("ip1", "in1")), ("B", ("ip2", "in2"))):
        (tmp_path / "FASTQ" / cond).mkdir(parents=True)
        for x in names:
            (tmp_path / "FASTQ" / cond / f"{x}.fastq.gz").touch()


def smk_values(sub, step, tmp_path, monkeypatch, cond=("A",)):
    """(PAIRED, STRANDED) of a step as the real header.smk resolves them, which
    works on the first condition of SETTINGS"""
    sub = copy.deepcopy(sub)
    if cond[0] in sub["SETTINGS"]:
        sub["SETTINGS"] = {
            k: v for k, v in sorted(sub["SETTINGS"].items(), key=lambda kv: kv[0] != cond[0])
        }
    # snakemake puts expand into the namespace of a Snakefile
    ns = {
        "config": copy.deepcopy(sub),
        "expand": expand,
        "__file__": str(HEADER),
        "__name__": "header",
    }
    exec(compile(HEADER.read_text(), str(HEADER), "exec"), ns)
    return ns[step + "_PAIRED"], ns[step + "_STRANDED"]


def nf_values(sub, step, tmp_path, monkeypatch, cond=("A",)):
    f = tmp_path / "config.json"
    f.write_text(json.dumps(sub))
    ret = mw.nf_fetch_params(str(f), condition=cond, combi=("combo", TOOLS.get(step, "")))
    return ret[nf_key(step)], ret[nf_key(step, "STRANDED")]


def both(sub, step, tmp_path, monkeypatch, cond=("A",)):
    smk = smk_values(sub, step, tmp_path, monkeypatch, cond)
    nf = nf_values(sub, step, tmp_path, monkeypatch, cond)
    assert smk == nf
    return smk


# --------------------------------------------------------------------------- #
# the helper
# --------------------------------------------------------------------------- #


def test_step_sequencing_order_and_missing_values():
    cfg = {"PEAKS": {"SEQUENCING": "s", "A": {"SEQUENCING": "c", "macs2": {"SEQUENCING": "t"}}}}
    assert mp.step_sequencing(cfg, "PEAKS", ("A",), "macs2") == "t"
    assert mp.step_sequencing(cfg, "PEAKS", ("A",), "other") == "c"
    assert mp.step_sequencing(cfg, "PEAKS", ("A",), None) == "c"
    assert mp.step_sequencing(cfg, "PEAKS", ("B",), "macs2") == "s"
    assert mp.step_sequencing(cfg, "DE", ("A",), "deseq2") is None
    assert mp.step_sequencing({"PEAKS": {"A": {}}}, "PEAKS", ("A",), "macs2") is None
    assert mp.step_sequencing({"PEAKS": {"A": {"macs2": None}}}, "PEAKS", ("A",), "macs2") is None


def test_unstranded_in_the_value_of_a_step_is_no_strand():
    """SETTINGS reads 'unstranded' as no strand (checkstranded). In SEQUENCING of a step it
    was passed on as the strand: a template that asks for 'no strand, fr or rf' then found
    none of the three, ucsc.smk defined no BamToBed rule and the TRACKS run had no BED files."""
    assert mp.resolve_sequencing("paired,unstranded", "single", "rf") == ("paired", "")
    assert mp.resolve_sequencing("single,rf", "paired", "") == ("single", "rf")
    assert mp.resolve_sequencing(None, "paired", "fr") == ("paired", "fr")


# --------------------------------------------------------------------------- #
# lookup order, both engines, every step
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("step", list(TOOLS))
@pytest.mark.parametrize("level", ["tool_seq", "cond_seq", "step_seq"])
def test_unstranded_at_every_level_of_a_step(tmp_path, monkeypatch, step, level):
    cfg = base_cfg("paired,rf")
    add_step(cfg, step, TOOLS[step], **{level: "single,unstranded"})
    assert both(subconfig(cfg, step), step, tmp_path, monkeypatch) == ("single", "")


@pytest.mark.parametrize("step", DOWNSTREAM)
def test_unstranded_of_mapping_reaches_the_steps_after_it(tmp_path, monkeypatch, step):
    cfg = mapping_cfg("paired,rf", mapping="paired,unstranded")
    add_step(cfg, step, TOOLS[step])
    assert both(subconfig(cfg, step), step, tmp_path, monkeypatch) == ("paired", "")


@pytest.mark.parametrize("tools", [True, False], ids=["TOOLS", "noTOOLS"])
@pytest.mark.parametrize("step", list(TOOLS))
@pytest.mark.parametrize(
    "kw, expected",
    [
        ({"tool_seq": "single", "cond_seq": "paired"}, "single"),
        ({"tool_seq": "single", "cond_seq": "paired", "step_seq": "paired"}, "single"),
        ({"cond_seq": "single", "step_seq": "paired"}, "single"),
        ({"step_seq": "single"}, "single"),
        ({}, "paired"),
    ],
    ids=["tool>cond", "tool>cond>step", "cond>step", "step", "global"],
)
def test_lookup_order(tmp_path, monkeypatch, step, tools, kw, expected):
    cfg = base_cfg("paired")
    add_step(cfg, step, TOOLS[step], tools=tools, **kw)
    ret = both(subconfig(cfg, step), step, tmp_path, monkeypatch)
    assert ret[0] == expected


@pytest.mark.parametrize("step", ["TRIMMING", "DEDUP"])
def test_lookup_order_of_the_steps_before_mapping(tmp_path, monkeypatch, step):
    tool = {"TRIMMING": "trimgalore", "DEDUP": "umitools"}[step]
    cfg = base_cfg("paired")
    add_step(cfg, step, tool, tool_seq="single", cond_seq="paired", step_seq="paired")
    cfg[step + "ENV"] = tool
    cfg[step + "BIN"] = tool
    assert both(cfg, step, tmp_path, monkeypatch)[0] == "single"
    cfg = base_cfg("paired")
    add_step(cfg, step, tool, step_seq="single")
    cfg[step + "ENV"] = tool
    cfg[step + "BIN"] = tool
    assert both(cfg, step, tmp_path, monkeypatch)[0] == "single"


@pytest.mark.parametrize(
    "kw, expected",
    [
        ({"tool_seq": "single", "mapping": "paired"}, "single"),
        ({"mapping": "single,rf"}, "single"),
        ({}, "paired"),
    ],
)
def test_mapping_itself(tmp_path, monkeypatch, kw, expected):
    cfg = mapping_cfg(**kw)
    cfg["MAPPINGENV"] = "star"
    cfg["MAPPINGBIN"] = "STAR"
    assert both(cfg, "MAPPING", tmp_path, monkeypatch)[0] == expected


# --------------------------------------------------------------------------- #
# the MAPPING value reaches the steps downstream of it
# --------------------------------------------------------------------------- #


@pytest.mark.parametrize("tools", [True, False], ids=["TOOLS", "noTOOLS"])
@pytest.mark.parametrize("step", list(TOOLS))
def test_mapping_value_reaches_downstream_steps(tmp_path, monkeypatch, step, tools):
    cfg = mapping_cfg("paired", mapping="single,rf")
    add_step(cfg, step, TOOLS[step], tools=tools)
    sub = subconfig(cfg, step)
    assert "SEQUENCING" not in sub[step]
    paired, stranded = both(sub, step, tmp_path, monkeypatch)
    if step == "DTU":
        # default quantification starts from the trimmed reads: global value,
        # DTU is not given the key
        assert "MAPPING_SEQUENCING" not in sub
        assert (paired, stranded) == ("paired", "")
    else:
        assert mp.carried_mapping_sequencing(sub, ("A",)) == "single,rf"
        assert (paired, stranded) == ("single", "rf")


def test_mapping_tool_level_value_is_carried(tmp_path, monkeypatch):
    cfg = mapping_cfg("paired", mapping="paired", tool_seq="single,rf")
    add_step(cfg, "PEAKS", "macs2")
    sub = subconfig(cfg, "PEAKS")
    assert mp.carried_mapping_sequencing(sub, ("A",)) == "single,rf"
    assert both(sub, "PEAKS", tmp_path, monkeypatch) == ("single", "rf")


@pytest.mark.parametrize("step", list(TOOLS))
def test_step_value_wins_over_the_carried_mapping_value(tmp_path, monkeypatch, step):
    cfg = mapping_cfg("paired", mapping="single,rf")
    add_step(cfg, step, TOOLS[step], step_seq="paired")
    sub = subconfig(cfg, step)
    assert sub[step]["SEQUENCING"] == "paired"
    assert both(sub, step, tmp_path, monkeypatch)[0] == "paired"


@pytest.mark.parametrize("step", DOWNSTREAM)
def test_no_overrides_means_global_and_no_carried_key(tmp_path, monkeypatch, step):
    cfg = mapping_cfg("paired")
    add_step(cfg, step, TOOLS[step])
    sub = subconfig(cfg, step)
    assert "MAPPING_SEQUENCING" not in sub
    assert both(sub, step, tmp_path, monkeypatch) == ("paired", "")


def test_no_mapping_section_no_carried_key():
    cfg = base_cfg("paired")
    add_step(cfg, "PEAKS", "macs2")
    assert "MAPPING_SEQUENCING" not in subconfig(cfg, "PEAKS")


def test_user_set_peaks_sequencing_is_unchanged_by_the_carry():
    cfg = mapping_cfg("paired", mapping="single")
    add_step(cfg, "PEAKS", "macs2", step_seq="paired,fr")
    sub = subconfig(cfg, "PEAKS")
    assert sub["PEAKS"]["SEQUENCING"] == "paired,fr"
    assert mp.carried_mapping_sequencing(sub, ("A",)) == "single"


# --------------------------------------------------------------------------- #
# Snakemake: every step goes through the helper, nothing is looked up inline
# --------------------------------------------------------------------------- #


def test_header_resolves_every_step_through_the_helper():
    text = HEADER.read_text()
    assert text.count("step_sequencing(") == 7  # one call per resolution site
    # the only inline lookups left are the global one and the carried MAPPING one
    inline = [
        line.strip()
        for line in text.splitlines()
        if "get('SEQUENCING'" in line or 'get("SEQUENCING"' in line
    ]
    assert inline == ["SEQUENCING = SETTINGS.get('SEQUENCING')"], inline


# --------------------------------------------------------------------------- #
# the carried value is the one of the combo's mapper and of the condition
# --------------------------------------------------------------------------- #


def two_mapper_cfg(**kw):
    cfg = mapping_cfg("paired", **kw)
    cfg["MAPPING"]["TOOLS"]["bwa"] = "bwa mem"
    cfg["MAPPING"]["A"]["bwa"] = {"OPTIONS": {"INDEX": "", "MAP": ""}}
    return cfg


@pytest.mark.parametrize("step", ["PEAKS", "COUNTING", "DE"])
@pytest.mark.parametrize(
    "mapper, expected", [("star", "single"), ("bwa", "paired")], ids=["star", "bwa"]
)
def test_post_config_carries_the_value_of_the_combos_mapper(
    tmp_path, monkeypatch, step, mapper, expected
):
    cfg = two_mapper_cfg(tool_seq="single")
    add_step(cfg, step, TOOLS[step])
    sub = subconfig(cfg, step, mapper=mapper)
    assert ("MAPPING_SEQUENCING" in sub) == (mapper == "star")
    assert both(sub, step, tmp_path, monkeypatch)[0] == expected


def test_condition_level_value_applies_to_every_mapper(tmp_path, monkeypatch):
    cfg = two_mapper_cfg()
    cfg["MAPPING"]["A"]["SEQUENCING"] = "single"
    cfg["MAPPING"]["A"]["bwa"]["SEQUENCING"] = "paired"
    add_step(cfg, "PEAKS", "macs2")
    assert both(subconfig(cfg, "PEAKS", mapper="star"), "PEAKS", tmp_path, monkeypatch)[0] == "single"
    assert both(subconfig(cfg, "PEAKS", mapper="bwa"), "PEAKS", tmp_path, monkeypatch)[0] == "paired"


@pytest.mark.parametrize("mapper", ["star", None])
def test_mapping_defined_by_env_and_bin_instead_of_tools(tmp_path, monkeypatch, mapper):
    cfg = base_cfg("paired")
    cfg["MAPPING"] = {
        "A": {
            "ENV": "star",
            "BIN": "STAR",
            "star": {"OPTIONS": {"INDEX": "", "MAP": ""}, "SEQUENCING": "single"},
        }
    }
    add_step(cfg, "PEAKS", "macs2")
    sub = subconfig(cfg, "PEAKS", mapper=mapper)
    assert both(sub, "PEAKS", tmp_path, monkeypatch)[0] == "single"


def test_unknown_mapper_with_disagreeing_tools_carries_the_condition_value(caplog):
    cfg = two_mapper_cfg(tool_seq="single")
    cfg["MAPPING"]["A"]["SEQUENCING"] = "paired,rf"
    with caplog.at_level("WARNING"):
        assert mp.mapping_sequencing(cfg, ("A",)) == "paired,rf"
    assert any("MAPPING" in r.getMessage() for r in caplog.records)
    # one mapper, or agreeing ones: no warning needed, the tool value is used
    cfg = mapping_cfg("paired", tool_seq="single")
    assert mp.mapping_sequencing(cfg, ("A",)) == "single"


def test_combo_mapper_is_taken_from_the_combination():
    combinations = {
        ("A",): [
            [{"QC": "fastqc"}, {"MAPPING": "star"}],
            [{"QC": "fastqc"}, {"MAPPING": "bwa"}],
        ]
    }
    combname = mp.get_combo_name(combinations)
    assert [mw.combo_mapper(combname, ("A",), i) for i in (0, 1)] == ["star", "bwa"]
    combname = mp.get_combo_name({("A",): [[{"QC": "fastqc"}]]})
    assert mw.combo_mapper(combname, ("A",), 0) is None


def two_condition_cfg(values, glob="paired"):
    """MAPPING with condition level SEQUENCING per condition, PEAKS in both"""
    cfg = base_cfg(glob)
    cfg["SETTINGS"]["B"] = copy.deepcopy(cfg["SETTINGS"]["A"])
    cfg["SETTINGS"]["B"]["SAMPLES"] = ["ip2", "in2"]  # Nextflow needs unique names
    add_step(cfg, "PEAKS", "macs2")
    cfg["PEAKS"]["B"] = copy.deepcopy(cfg["PEAKS"]["A"])
    cfg["MAPPING"] = {"TOOLS": {"star": "STAR"}}
    for cond in ("A", "B"):
        cfg["MAPPING"][cond] = {"star": {"OPTIONS": {"INDEX": "", "MAP": ""}}}
        if values.get(cond):
            cfg["MAPPING"][cond]["SEQUENCING"] = values[cond]
    return cfg


@pytest.mark.parametrize(
    "values, expected",
    [
        ({"A": "single"}, {"A": ("single", ""), "B": ("paired", "")}),
        ({"B": "single,rf"}, {"A": ("paired", ""), "B": ("single", "rf")}),
        ({"A": "single", "B": "paired,fr"}, {"A": ("single", ""), "B": ("paired", "fr")}),
    ],
    ids=["A only", "B only", "different"],
)
@pytest.mark.parametrize("cond", ["A", "B"])
def test_carried_value_is_per_condition(tmp_path, monkeypatch, values, expected, cond):
    cfg = two_condition_cfg(values)
    sub = subconfig(cfg, "PEAKS", conditions=(("A",), ("B",)))
    # the merged post config has an entry for each condition that sets a value
    assert sorted(sub.get("MAPPING_SEQUENCING", {})) == sorted(values)
    assert both(sub, "PEAKS", tmp_path, monkeypatch, cond=(cond,)) == expected[cond]
