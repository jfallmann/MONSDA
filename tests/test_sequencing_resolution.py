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


def subconfig(cfg, step):
    """The sub-config of a post-processing step as MONSDA generates it"""
    tool = TOOLS[step]
    _, confs = mw.create_subworkflow(
        cfg, step, [("A",)], [tool] if cfg[step].get("TOOLS") else None, "POST"
    )
    sub = json.loads(json.dumps(confs[0]))
    sub[step + "ENV"] = tool
    sub[step + "BIN"] = tool
    return sub


@pytest.fixture(autouse=True)
def staged(tmp_path, monkeypatch):
    """a work dir with the FASTQ files of the samples"""
    monkeypatch.chdir(tmp_path)
    (tmp_path / "FASTQ" / "A").mkdir(parents=True)
    (tmp_path / "LOGS").mkdir()
    for x in ("ip1", "in1"):
        (tmp_path / "FASTQ" / "A" / f"{x}.fastq.gz").touch()


def smk_values(sub, step, tmp_path, monkeypatch):
    """(PAIRED, STRANDED) of a step as the real header.smk resolves them"""
    # snakemake puts expand into the namespace of a Snakefile
    ns = {
        "config": copy.deepcopy(sub),
        "expand": expand,
        "__file__": str(HEADER),
        "__name__": "header",
    }
    exec(compile(HEADER.read_text(), str(HEADER), "exec"), ns)
    return ns[step + "_PAIRED"], ns[step + "_STRANDED"]


def nf_values(sub, step, tmp_path, monkeypatch):
    f = tmp_path / "config.json"
    f.write_text(json.dumps(sub))
    ret = mw.nf_fetch_params(str(f), condition=("A",), combi=("combo", ""))
    return ret[nf_key(step)], ret[nf_key(step, "STRANDED")]


def both(sub, step, tmp_path, monkeypatch):
    smk = smk_values(sub, step, tmp_path, monkeypatch)
    nf = nf_values(sub, step, tmp_path, monkeypatch)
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


# --------------------------------------------------------------------------- #
# lookup order, both engines, every step
# --------------------------------------------------------------------------- #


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
    assert sub["MAPPING_SEQUENCING"] == "single,rf"
    assert "SEQUENCING" not in sub[step]
    paired, stranded = both(sub, step, tmp_path, monkeypatch)
    if step == "DTU":
        # default quantification starts from the trimmed reads: global value
        assert (paired, stranded) == ("paired", "")
    else:
        assert (paired, stranded) == ("single", "rf")


def test_mapping_tool_level_value_is_carried(tmp_path, monkeypatch):
    cfg = mapping_cfg("paired", mapping="paired", tool_seq="single,rf")
    add_step(cfg, "PEAKS", "macs2")
    sub = subconfig(cfg, "PEAKS")
    assert sub["MAPPING_SEQUENCING"] == "single,rf"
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
    assert sub["MAPPING_SEQUENCING"] == "single"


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
