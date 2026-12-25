"""What a post-processing run takes for each of its conditions (MONSDA.Resolve).

Pure functions on the whole config: nothing is generated and no file is read.
"""

import pytest

pytest.importorskip("snakemake")

import MONSDA.Resolve as mr  # noqa: E402

ID = "T"


def cfg(conds):
    """config with MAPPING (star) and the conditions {name: SEQUENCING or SETTINGS keys}"""
    settings = {ID: {}}
    for name, value in conds.items():
        leaf = {
            "SAMPLES": [f"{name}1", f"{name}2"],
            "SEQUENCING": "paired",
            "REFERENCE": "GENOMES/ref.fa",
            "ANNOTATION": {"GTF": "GENOMES/ref.gtf"},
        }
        leaf.update({"SEQUENCING": value} if isinstance(value, str) else value)
        settings[ID][name] = leaf
    return {
        "WORKFLOWS": "MAPPING",
        "MAXTHREADS": "2",
        "BINS": "",
        "SETTINGS": settings,
        "MAPPING": {"TOOLS": {"star": "STAR"}, ID: {x: {"star": {"OPTIONS": {}}} for x in conds}},
    }


def add_step(config, step, tools, conds=None, options=None, **keys):
    """a post-processing step: an entry per tool for the given (default: all) conditions

    options: {condition: OPTIONS of every tool}, keys: keys of the level of the step
    """
    section = {"TOOLS": {x: x for x in tools}, ID: {}}
    section.update(keys)
    for cond in conds or list(config["SETTINGS"][ID]):
        section[ID][cond] = {x: {"OPTIONS": dict((options or {}).get(cond, {}))} for x in tools}
    config[step] = section
    config["WORKFLOWS"] += "," + step
    return config


def conds_of(run):
    return [mr.condition_name(x) for x in run.conditions]


# --------------------------------------------------------------------------- #
# The runs of a step
# --------------------------------------------------------------------------- #


def test_a_step_without_a_section_has_no_run():
    assert mr.post_runs(cfg({"wt": "paired"}), "COUNTING") == []


def test_one_run_per_tool_over_the_conditions_with_an_entry():
    config = add_step(cfg({"ko": "paired", "wt": "paired", "x": "single"}), "COUNTING",
                      ["countreads", "salmon"], conds=["ko", "wt"])
    runs = mr.post_runs(config, "COUNTING")
    assert [(x.step, x.tool, x.setname) for x in runs] == [
        ("COUNTING", "countreads", None), ("COUNTING", "salmon", None),
    ]
    assert [conds_of(x) for x in runs] == [["T/ko", "T/wt"]] * 2


def test_one_run_per_analysis_set_and_tool():
    config = cfg({"a": {"SET": "one"}, "b": {"SET": "one"}, "c": {"SET": "two"}})
    add_step(config, "TRACKS", ["ucsc"])
    runs = mr.post_runs(config, "TRACKS")
    assert [(x.tool, x.setname, conds_of(x)) for x in runs] == [
        ("ucsc", "one", ["T/a", "T/b"]), ("ucsc", "two", ["T/c"]),
    ]


def test_a_macs_tool_runs_for_the_conditions_with_an_entry_for_it():
    config = add_step(cfg({"ip": "paired", "clip": "single"}), "PEAKS", ["macs3", "peaks"])
    del config["PEAKS"][ID]["clip"]["macs3"]
    runs = {x.tool: conds_of(x) for x in mr.post_runs(config, "PEAKS")}
    assert runs == {"macs3": ["T/ip"], "peaks": ["T/clip", "T/ip"]}
    del config["PEAKS"][ID]["ip"]["macs3"]
    assert [x.tool for x in mr.post_runs(config, "PEAKS")] == ["peaks"]


def test_a_step_runs_once_per_mapper_dtu_takes_none():
    config = add_step(cfg({"wt": "paired"}), "DTU", ["drimseq"])
    config["MAPPING"]["TOOLS"]["hisat2"] = "hisat2"
    assert mr.post_mappers(config, "COUNTING") == ["star", "hisat2"]
    assert mr.post_mappers(config, "DTU") == [None]
    del config["MAPPING"]
    assert mr.post_mappers(config, "COUNTING") == [None]
