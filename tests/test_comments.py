"""A key ``comment`` holds text for the user: at no level of the config it changes a check or a generated file"""

import json
import shutil
import sys
from pathlib import Path

import pytest

pytest.importorskip("snakemake.utils")

import MONSDA  # noqa: E402
import MONSDA.RunMONSDA as mr  # noqa: E402

CONDS = {"ko": ["a", "b"], "wt": ["c", "d"]}
# keys that the startup checks look for at any level
KEYS = ("UNIQUEPAIRS", "COUNTON", "PEAKTOOL", "SAMPLES", "SEQUENCING", "SET", "INDEX", "POSTDE", "OPTIONS")


def _config():
    def step(tool, options, **keys):
        return {"TOOLS": {tool: tool}, **keys, "E": {x: {tool: {"OPTIONS": dict(options)}} for x in CONDS}}

    return {
        "WORKFLOWS": "QC,TRIMMING,MAPPING,DEDUP,COUNTING,TRACKS,PEAKS,DE", "BINS": "", "MAXTHREADS": "2",
        "VERSION": MONSDA.__version__,
        "SETTINGS": {"E": {x: {
            "SAMPLES": list(y), "GROUPS": [x] * 2, "SEQUENCING": "paired", "REFERENCE": "GENOMES/ref.fa.gz",
            "ANNOTATION": {"GTF": "GENOMES/ref.gtf.gz", "GFF": ""}, "INDEX": "", "PREFIX": ""} for x, y in CONDS.items()}},
        "QC": step("fastqc", {"QC": ""}), "TRIMMING": step("trimgalore", {"TRIM": "-q 15"}),
        "MAPPING": step("star", {"INDEX": "", "MAP": "--a b"}, UNIQUEPAIRS="on"), "DEDUP": step("picard", {"DEDUP": ""}),
        "COUNTING": step("countreads", {"QUANT": "-t exon"}, FEATURES={"exon": "gene_id"}),
        "TRACKS": step("ucsc", {"UCSC": ""}),
        "PEAKS": step("macs3", {"FINDPEAKS": "-g 1e6"}, COMPARABLE={"a": "b", "c": "d"}),
        "DE": {**step("deseq2", {"QUANT": "-t exon"}, COMPARABLE={"ko-vs-wt": [["ko"], ["wt"]]}),
               "CUTOFFS": {"pvalue": "0.05", "lfc": "1"}},
    }


def _commented(node):
    if not isinstance(node, dict):
        return node
    said = {"comment": {**{x: f"what {x} is" for x in (*node, *KEYS)}, "tool": {"OPTIONS": {"MAP": "text"}}}}
    return {**said, **{x: _commented(y) for x, y in node.items()}}


@pytest.mark.parametrize("engine", ["smk", "nf"])
def test_a_config_with_comments_at_every_level_gives_the_same_workflows(tmp_path, monkeypatch, caplog, tree_paths, engine):
    for name in ("ref.fa.gz", "ref.gtf.gz"):
        (tmp_path / "GENOMES").mkdir(exist_ok=True)
        (tmp_path / "GENOMES" / name).touch()
    for cond, samples in CONDS.items():
        (tmp_path / "FASTQ" / "E" / cond).mkdir(parents=True)
        for x in samples:
            for r in ("R1", "R2"):
                (tmp_path / "FASTQ" / "E" / cond / f"{x}_{r}.fastq.gz").touch()
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(mr.mw, "sm_check_version", lambda *a, **k: True)
    monkeypatch.setattr(mr.mw, "nf_check_version", lambda *a, **k: "99.0.0")
    monkeypatch.setenv("MONSDA_SHELL_EXECUTABLE", "/bin/bash")
    monkeypatch.setattr(sys, "argv", ["monsda", "-c", "config.json", "-d", str(tmp_path), "-j", "2", "--save"]
                        + (["--nextflow"] if engine == "nf" else []))

    def generated(config):
        caplog.clear()
        Path("config.json").write_text(json.dumps(config))
        level = mr.log.level
        try:
            with caplog.at_level("WARNING"):
                mr.main()
        finally:
            mr.log.setLevel(level)
        subdir = "SubFlows" if engine == "nf" else "SubSnakes"
        files = {x.name: x.read_text() for x in (*Path(subdir).iterdir(), Path("JOBS/MONSDA.commands")) if x.is_file()}
        said = sorted({x.getMessage() for x in caplog.records})
        for name in (subdir, "JOBS"):
            shutil.rmtree(name)
        return files, said

    plain = generated(_config())
    assert len(plain[0]) > 10
    assert generated(_commented(_config())) == plain
