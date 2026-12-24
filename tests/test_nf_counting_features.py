"""COUNTING with several FEATURES under Nextflow.

Nextflow cannot loop over the features inside one process, so MONSDA generates one call of the
countreads sub-workflow per feature: each call gets its own ``COUNTINGFEAT`` (the directory
``COUNTS/Featurecounts_<feature>s``) and ``COUNTINGMAP`` (``-t <feature> -g <id>``), as the
Snakemake rules count every feature of ``COUNTING.FEATURES``. A second COUNTING tool next to
countreads is generated for the combination it belongs to.
"""

import os
from pathlib import Path

import pytest

pytest.importorskip("snakemake.utils")

import MONSDA.Params as mp  # noqa: E402
import MONSDA.Workflows as mw  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
ID, COND = "E", "wt"
SAMPLES = ["a", "b"]
BINS = {"countreads": "featureCounts", "salmon": "salmon"}
FEATURES = {"exon": "Parent", "gene": "ID"}


def cfg(mappers=("star",), tools=("countreads",), features=None):
    """COUNTING for one condition, after MAPPING with the given mappers (none: COUNTING alone)."""
    config = {
        "WORKFLOWS": "MAPPING,COUNTING" if mappers else "COUNTING", "BINS": "", "MAXTHREADS": "2",
        "SETTINGS": {ID: {COND: {
            "SAMPLES": list(SAMPLES), "GROUPS": [COND] * len(SAMPLES), "SEQUENCING": "single",
            "REFERENCE": "GENOMES/ref.fa.gz", "ANNOTATION": {"GTF": "GENOMES/ref.gtf.gz", "GFF": ""},
            "TYPES": "", "BATCHES": "", "INDEX": "", "PREFIX": "",
        }}},
        "COUNTING": {
            "TOOLS": {tool: BINS[tool] for tool in tools},
            "FEATURES": dict(FEATURES if features is None else features),
            ID: {COND: {tool: {"OPTIONS": {"INDEX": "", "QUANT": "-O"}} for tool in tools}},
        },
    }
    if mappers:
        config["MAPPING"] = {
            "TOOLS": {mapper: mapper for mapper in mappers},
            ID: {COND: {mapper: {"OPTIONS": {"INDEX": "", "MAP": "", "EXTENSION": ""}} for mapper in mappers}},
        }
    return config


def calls(config, tmp_path, monkeypatch):
    """The calls of the COUNTING sub-workflows as RunMONSDA asks for them:
    [(name of the sub-workflow, parameters of the call)], in the order they are run."""
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(mw, "workflowpath", str(REPO / "workflows"))
    monkeypatch.setattr(mw, "envpath", str(REPO / "envs") + os.sep)
    fastq = tmp_path / "FASTQ" / ID / COND
    fastq.mkdir(parents=True)
    for sample in SAMPLES:
        (fastq / f"{sample}.fastq.gz").touch()
    conds = mp.get_conditions(config)
    _pre, sub, _post = mw.get_processes(config)
    combos = mw.get_combo(sub, config, conds) if sub else None
    mp.create_skeleton("SubFlows", None)
    jobs = mw.nf_make_post(
        "COUNTING", config, mp.get_samples_postprocess(config, "COUNTING"), conds, "SubFlows", "INFO",
        combinations=combos,
    )
    assert jobs is not None, "the generation of the COUNTING sub-workflows failed"
    return [(os.path.basename(nfo), para) for nfo, _confo, _tpl, para in jobs]


@pytest.mark.parametrize("mappers", [("star",), ()], ids=["combination", "COUNTING-alone"])
def test_every_feature_has_its_own_call(tmp_path, monkeypatch, mappers):
    """Every call carried the feature and the id of the last entry of FEATURES: the last
    feature was counted once per feature, the others never."""
    found = calls(cfg(mappers=mappers), tmp_path, monkeypatch)
    assert len(found) == len(FEATURES)
    assert len({name for name, _para in found}) == 1
    assert [(para["COUNTINGFEAT"], para["COUNTINGMAP"]) for _name, para in found] == [
        ("exon", "'-t exon -g Parent'"), ("gene", "'-t gene -g ID'"),
    ]
    # apart from the feature the calls are the same one
    rest = [
        {key: value for key, value in para.items() if key not in ("COUNTINGFEAT", "COUNTINGMAP")}
        for _name, para in found
    ]
    assert rest[0] == rest[1]
    assert not [key for key in rest[0] if key.endswith("LIST")], "the lists are no parameters of a call"


def test_one_feature_is_one_call(tmp_path, monkeypatch):
    found = calls(cfg(features={"gene": "gene_id"}), tmp_path, monkeypatch)
    assert [(para["COUNTINGFEAT"], para["COUNTINGMAP"]) for _name, para in found] == [("gene", "'-t gene -g gene_id'")]


@pytest.mark.parametrize("mappers", [("star",), ("star", "hisat2")], ids=["one-combination", "two-combinations"])
def test_a_second_counting_tool_keeps_its_combination(tmp_path, monkeypatch, mappers):
    """The loop over the features used the index of the combination: the tool after countreads
    was generated for the combination with the number of the last feature (twice for one
    combination and never for the other), or the generation of the step ended with an
    IndexError and MONSDA had no COUNTING call at all."""
    found = calls(cfg(mappers=mappers, tools=("countreads", "salmon")), tmp_path, monkeypatch)
    expected = []
    for mapper in mappers:
        for feature in FEATURES:
            expected.append((f"allconditions_{mapper}_COUNTING_countreads_subflow.nf", mapper, f"{mapper}/countreads", feature))
        expected.append((f"allconditions_{mapper}_COUNTING_salmon_subflow.nf", mapper, f"{mapper}/salmon", None))
    assert [
        (name, para["COMBO"], para["SCOMBO"], para.get("COUNTINGFEAT")) for name, para in found
    ] == expected
