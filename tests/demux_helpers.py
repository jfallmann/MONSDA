"""Config builders and helpers the DEMUX test files (``test_demux_*.py``) share.

The test files import the names they use. The two fixtures they share, ``raw`` and ``mw``, are in
``conftest.py``: flake8 reports a fixture that is imported by name as redefined (F811) in every
test that asks for it.
"""
import shutil

import pytest

import MONSDA
import MONSDA.Demux as md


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


PAIRED = {("Test", "WT"): (["WT_1", "WT_2"], "paired")}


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


def _require_engine(engine):
    if not shutil.which("nextflow" if engine == "nf" else "snakemake"):
        pytest.skip(f"{engine} not on PATH")
