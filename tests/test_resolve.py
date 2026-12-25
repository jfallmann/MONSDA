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


# --------------------------------------------------------------------------- #
# The map of a run: what each condition gets
# --------------------------------------------------------------------------- #

# every level that can hold SEQUENCING with a value of its own, the first one that is set wins
LEVELS = {
    "tool": "single,rf",
    "condition": "single,fr",
    "step": "single",
    "mapper": "paired,rf",
    "mapping": "paired,fr",
    "settings": "paired",
}


def layered(step, tool, levels):
    """one condition, SEQUENCING set at the given levels with the value of LEVELS"""
    config = add_step(cfg({"wt": LEVELS["settings"]}), step, [tool])
    if "tool" in levels:
        config[step][ID]["wt"][tool]["SEQUENCING"] = LEVELS["tool"]
    if "condition" in levels:
        config[step][ID]["wt"]["SEQUENCING"] = LEVELS["condition"]
    if "step" in levels:
        config[step]["SEQUENCING"] = LEVELS["step"]
    if "mapper" in levels:
        config["MAPPING"][ID]["wt"]["star"]["SEQUENCING"] = LEVELS["mapper"]
    if "mapping" in levels:
        config["MAPPING"][ID]["wt"]["SEQUENCING"] = LEVELS["mapping"]
    return config


def layout(config, step, mapper="star", cond="T/wt"):
    (run,) = mr.post_runs(config, step)
    got = mr.resolve_run(config, run, mapper)["cond"][cond]
    return ",".join(x for x in (got["paired"], got["stranded"]) if x)


@pytest.mark.parametrize("step, tool", [("COUNTING", "countreads"), ("DE", "deseq2"), ("TRACKS", "ucsc")])
@pytest.mark.parametrize("winner", list(LEVELS))
def test_the_first_level_that_sets_sequencing_wins(winner, step, tool):
    below = list(LEVELS)[list(LEVELS).index(winner):]
    assert layout(layered(step, tool, below), step) == LEVELS[winner]


def test_dtu_does_not_read_sequencing_of_mapping():
    config = layered("DTU", "drimseq", ["mapper", "mapping"])
    assert layout(config, "DTU", mapper=None) == LEVELS["settings"]
    config["DTU"]["SEQUENCING"] = LEVELS["step"]
    assert layout(config, "DTU", mapper=None) == LEVELS["step"]


def test_the_entry_of_the_mapper_of_the_run_is_read():
    config = layered("COUNTING", "countreads", ["mapper", "mapping"])
    config["MAPPING"]["TOOLS"]["hisat2"] = "hisat2"
    config["MAPPING"][ID]["wt"]["hisat2"] = {"OPTIONS": {}}
    assert layout(config, "COUNTING", "star") == LEVELS["mapper"]
    assert layout(config, "COUNTING", "hisat2") == LEVELS["mapping"]


def test_the_layout_of_the_fastq_files_is_the_one_of_settings():
    config = layered("COUNTING", "countreads", ["tool", "mapper"])
    config["SETTINGS"][ID]["wt"]["SEQUENCING"] = "paired,unstranded"
    (run,) = mr.post_runs(config, "COUNTING")
    got = mr.resolve_run(config, run, "star")["cond"]["T/wt"]
    assert (got["paired"], got["stranded"]) == ("single", "rf")
    assert (got["rawpaired"], got["rawstranded"]) == ("paired", "")


def test_unstranded_is_no_strand_at_every_level():
    config = layered("COUNTING", "countreads", [])
    config["COUNTING"]["SEQUENCING"] = "single,unstranded"
    assert layout(config, "COUNTING") == "single"


def test_every_condition_gets_its_own_options_and_ip():
    config = cfg({"ko": {"IP": "iCLIP"}, "wt": "single", "x": "paired"})
    add_step(config, "PEAKS", ["peaks"], options={"ko": {"FINDPEAKS": "-l 0.6"}, "wt": {"PREPROCESS": "-b"}})
    config["PEAKS"][ID]["wt"]["IP"] = "revCLIP"
    config["PEAKS"][ID]["x"]["peaks"] = {}
    (run,) = mr.post_runs(config, "PEAKS")
    got = mr.resolve_run(config, run, "star")
    assert {k: (v["ip"], v["options"]) for k, v in got["cond"].items()} == {
        "T/ko": ("iCLIP", {"FINDPEAKS": "-l 0.6"}),
        "T/wt": ("revCLIP", {"PREPROCESS": "-b"}),
        "T/x": ("", {}),
    }
    assert got["sample"] == {}


# --------------------------------------------------------------------------- #
# Tool arguments derived from the values of a condition
# --------------------------------------------------------------------------- #


def args_of(config, step, tool=None):
    """{condition: args} of the run of a tool (default: the only run of the step)"""
    (run,) = [x for x in mr.post_runs(config, step) if tool in (None, x.tool)]
    return {k: v["args"] for k, v in mr.resolve_run(config, run, "star")["cond"].items()}


@pytest.mark.parametrize("sequencing, paired, stranded", [
    ("paired", "-p --countReadPairs", ""),
    ("paired,fr", "-p --countReadPairs", "-s 1"),
    ("paired,rf", "-p --countReadPairs", "-s 2"),
    ("single,rf", "", "-s 2"),
    ("single,unstranded", "", ""),
])
def test_featurecounts_arguments_of_a_library(sequencing, paired, stranded):
    config = add_step(cfg({"wt": sequencing}), "COUNTING", ["countreads"])
    assert args_of(config, "COUNTING") == {"T/wt": {"fc_paired": paired, "fc_stranded": stranded}}


def test_every_condition_gets_the_arguments_of_its_own_library():
    config = cfg({"ko": "paired,rf", "ont": "single"})
    add_step(config, "COUNTING", ["countreads", "salmon"])
    assert args_of(config, "COUNTING", "countreads") == {
        "T/ko": {"fc_paired": "-p --countReadPairs", "fc_stranded": "-s 2"},
        "T/ont": {"fc_paired": "", "fc_stranded": ""},
    }
    assert args_of(config, "COUNTING", "salmon") == {"T/ko": {}, "T/ont": {}}


def test_a_step_that_counts_with_another_tool_has_no_featurecounts_arguments():
    config = cfg({"ko": "paired,rf", "ont": "single"})
    add_step(config, "DEU", ["dexseq"])
    add_step(config, "DE", ["deseq2"], options={"ko": {"COUNTTOOL": "featureCounts"}, "ont": {"COUNTTOOL": "oarfish"}})
    assert args_of(config, "DEU")["T/ko"] == {"fc_paired": "-p --countReadPairs", "fc_stranded": "-s 2"}
    assert args_of(config, "DE") == {
        "T/ko": {"fc_paired": "-p --countReadPairs", "fc_stranded": "-s 2"},
        "T/ont": {},
    }


def test_de_on_peaks_counts_with_the_layout_of_the_peaks_run_and_without_strand():
    config = add_step(cfg({"k27": "paired,rf", "jun": "paired,rf"}), "PEAKS", ["macs3"])
    config["PEAKS"][ID]["jun"]["macs3"]["SEQUENCING"] = "single"
    add_step(config, "DE", ["edger"], COUNTON="peaks", SEQUENCING="paired,fr")
    assert args_of(config, "DE") == {
        "T/jun": {"fc_paired": "", "fc_stranded": "-s 0 -F SAF"},
        "T/k27": {"fc_paired": "-p --countReadPairs", "fc_stranded": "-s 0 -F SAF"},
    }
