"""The startup check of what the conditions of one post-processing run have to share (check_runs).

What each tool takes once is tested in test_resolve.py, here: when MONSDA stops, with which
message, and that the advice of the message helps.
"""

import inspect
import json
import logging
import re
import sys

import pytest

pytest.importorskip("snakemake")

from test_resolve import ID, MIXES, REPO, ROWS, add_step, cfg, changed, chip, chipseq, every_step, template, two  # noqa: E402

from snakemake.common.configfile import load_configfile  # noqa: E402

import MONSDA.Params as mp  # noqa: E402
import MONSDA.Resolve as mr  # noqa: E402
import MONSDA.RunMONSDA as run_monsda  # noqa: E402
from MONSDA.Utils import ConfigError  # noqa: E402

BOTH = pytest.mark.parametrize("engine", list(mr.ENGINES))


def problems(config, engine="smk"):
    """the lines of the ConfigError of the check, none if MONSDA starts"""
    try:
        mr.check_runs(config, engine)
    except ConfigError as err:
        return str(err).splitlines()
    return []


def groups(config, step="DE", comparable=None, **labels):
    """GROUPS of the conditions (default: their names) and a comparison of ko and wt"""
    for name, leaf in config["SETTINGS"][ID].items():
        leaf["GROUPS"] = labels.get(name, [name] * len(leaf["SAMPLES"]))
    config[step]["COMPARABLE"] = {"ko-vs-wt": [["ko"], ["wt"]]} if comparable is None else comparable
    return config


# --------------------------------------------------------------------------- #
# Conditions that differ
# --------------------------------------------------------------------------- #


@BOTH
@pytest.mark.parametrize("name", list(MIXES))
def test_a_mix_stops_monsda_as_the_resolver_says(name, engine):
    config, step, expected = MIXES[name]
    if isinstance(expected, tuple):
        expected = expected[list(mr.ENGINES).index(engine)]
    found = [x for x in problems(config(), engine) if x.startswith(step + ":")]
    assert found == [] if expected is None else len(found) == 1 and expected in found[0]


def test_every_step_is_named_once_with_all_its_tools():
    config = two("paired,rf", "paired", "COUNTING", "countreads")
    add_step(config, "COUNTING", ["countreads", "kallisto", "oarfish"])
    add_step(config, "DEU", ["dexseq", "edger"])
    start = ": the conditions without SET (they are analysed together) differ in the strandedness"
    end = (" takes this value once for all its conditions. Please give them equal values, or a SET of their own "
           "in SETTINGS if they are not to be analysed together.")
    assert problems(config) == [
        f"COUNTING{start} (T/ko: rf; T/wt: unstranded). A run of countreads{end}",
        f"COUNTING{start} of SETTINGS (T/ko: rf; T/wt: unstranded). A run of kallisto{end}",
        f"DEU{start} (T/ko: rf; T/wt: unstranded). A run of dexseq or edger{end}",
    ]


def test_the_engine_is_named_where_the_other_one_can_do_it():
    options = {"ko": {"QUANT": "-Q 10"}, "wt": {"QUANT": "-O"}}
    config = two("paired", "paired", "COUNTING", "countreads", options=options)
    assert problems(config, "smk") == []
    (text,) = problems(config, "nf")
    assert ("differ in OPTIONS.QUANT (T/ko: -Q 10; T/wt: -O). A run of countreads takes this value once for all its "
            "conditions under Nextflow, not under Snakemake.") in text


def test_the_mapper_is_named_where_it_makes_the_difference():
    config = two("paired", "paired", "COUNTING", "countreads")
    config["MAPPING"]["TOOLS"]["hisat2"] = "hisat2"
    config["MAPPING"][ID]["wt"]["hisat2"] = {"SEQUENCING": "paired,rf"}
    (text,) = problems(config)
    assert "(T/ko: unstranded; T/wt: rf) with the mapper hisat2. " in text
    config["SETTINGS"][ID]["ko"]["SEQUENCING"] = "single"
    assert [re.findall(r" with the mapper (\w+)\.", x) for x in problems(config)] == [["star"], ["hisat2"]]
    del config["MAPPING"][ID]["wt"]["hisat2"]
    assert len(problems(config)) == 1 and "mapper" not in problems(config)[0]


def test_what_a_tool_does_not_read_may_differ_inside_a_set():
    config = two({"SET": "a", "SEQUENCING": "paired,rf"}, {"SET": "a", "SEQUENCING": "single"}, "COUNTING", "oarfish")
    assert problems(config) == []
    (text,) = problems(add_step(config, "TRACKS", ["ucsc"]))
    assert text.startswith("TRACKS: the analysis set 'a' mixes conditions that differ in the read layout (T/ko: paired")


@pytest.mark.parametrize("step, tool, key, mapper", [("CIRCS", "ciri2", "CIRC", "bwa"), ("FUSIONS", "starfusion", "FUSION", "star")])
def test_a_step_that_is_not_generated_is_not_compared(step, tool, key, mapper):
    """ciri2 and starfusion run on the files of their mapper only, and without MAPPING in WORKFLOWS on those that are there"""
    config = two("paired", "paired", step, tool, options={"ko": {key: "a"}, "wt": {key: "b"}})
    for tools, steps, refused in (((mapper,), "MAPPING", 1), (("hisat2",), "MAPPING", 0), (("hisat2", mapper), "MAPPING", 1),
                                  (("hisat2",), "", 1)):
        config["MAPPING"]["TOOLS"] = dict.fromkeys(tools, "x")
        config["WORKFLOWS"] = f"{steps},{step}".strip(",")
        assert len(problems(config, "nf")) == refused


@BOTH
def test_a_narrow_next_to_a_broad_mark_starts(engine):
    assert problems(chipseq(), engine) == problems(chipseq(sets=True), engine) == problems(chip(), engine) == []


# --------------------------------------------------------------------------- #
# What the message advises
# --------------------------------------------------------------------------- #

NO_SET = "Please give them equal values. A SET of their own does not help, every set needs "


@pytest.mark.parametrize("name", [x for x in MIXES if not x.startswith("salmon without")])
def test_the_set_the_message_advises_helps(name):
    config = MIXES[name][0]()
    if any("or a SET of their own" in x for x in problems(config)):
        for cond in ("ko", "wt"):
            config["SETTINGS"][ID][cond]["SET"] = cond
        mp.check_analysis_sets(config)
        assert problems(config) == []


@pytest.mark.parametrize("labels, comparable, advice", [
    ({}, None, NO_SET + "the groups of every comparison of DE (ko-vs-wt)."),
    ({}, {}, NO_SET + "two groups to compare in DE."),
    ({"ko": ["ko", "wt"], "wt": ["ko", "wt"]}, None, "or a SET of their own in SETTINGS"),
    ({"ko": ["ko", "wt"], "wt": ["ko", "wt"]}, {}, "or a SET of their own in SETTINGS"),
    ({"wt": ["wt", "x"]}, {"a": [["ko"], ["wt+x"]]}, NO_SET + "the groups of every comparison of DE (a)."),
])
def test_a_set_is_no_advice_if_it_splits_a_comparison(labels, comparable, advice):
    """also for the steps next to the one with the comparison: a SET holds for all steps"""
    config = add_step(two("paired,rf", "paired", "DE", "edger"), "TRACKS", ["ucsc"])
    found = problems(groups(config, comparable=comparable, **labels))
    assert [x.split(":")[0] for x in found] == ["DE", "TRACKS"]
    assert all(advice in x for x in found), found


# --------------------------------------------------------------------------- #
# The words of the strandedness
# --------------------------------------------------------------------------- #


@BOTH
@pytest.mark.parametrize("path", [
    ("SETTINGS", ID, "wt"), ("MAPPING", ID, "wt", "star"), ("COUNTING",), ("COUNTING", ID, "wt", "oarfish"),
])
@pytest.mark.parametrize("value, message", [
    (["single", "rf"], "has to be text, e.g. 'paired,rf', got ['single', 'rf']"),
    ("paired, rf", "is 'paired, rf': the strandedness ' rf' is none of fr, rf, unstranded, "),
    ("paired,reverse", "the strandedness 'reverse' is none of fr, rf, unstranded, "),
])
def test_a_sequencing_nothing_reads_stops(path, value, message, engine):
    config = changed(two("paired", "paired", "COUNTING", "oarfish"), *path, "SEQUENCING", value=value)
    (text,) = problems(config, engine)
    assert text.startswith(".".join(path) + ".SEQUENCING ") and message in text


STRANDED = [x for x in ROWS if x[1] not in ("macs2", "macs3", "oarfish", "simpleaf", "alevinfry", "ciri2", "starfusion")]
STRANDED += [(step, tool) for step, tools in mr.STRANDED_TOOLS.items() for tool in tools]


@BOTH
@pytest.mark.parametrize("step, tool", STRANDED)
def test_the_words_of_a_tool_are_those_of_its_template(step, tool, engine):
    text = template(step, tool, engine)
    read = set(re.findall(r"['\"](rf|ISF|ISR|SF|SR|ff)['\"]", text))
    if step in ("TRACKS", "PEAKS") and engine == "nf":
        read.add("ISF")  # they ask for the libraries to flip only, and take ISF as it is
    # U and IU are what salmon gets without a strandedness
    known = {x for paired in ("paired", "single") for x in mr.strand_words(step, tool, engine, paired)} - {"U", "IU"}
    assert known | {"rf"} == read


@BOTH
def test_no_other_template_reads_the_strandedness(engine):
    """annotatebed is a template no step uses, *_trim the one of Snakemake without TRIMMING"""
    found = {x.stem for x in (REPO / "workflows").glob(f"*.{engine}") if re.search(r"['\"]rf['\"]", x.read_text())}
    assert {x.replace("_trim", "") for x in found} - {"annotatebed", "dtu_base"} == {
        x for step, tool in STRANDED if step != "DTU" for x in (tool, f"{tool}_{step}") if x in found}


@pytest.mark.parametrize("step, tool, value, refused", [
    ("COUNTING", "countreads", "paired,ISF", ("smk",)), ("DEU", "dexseq", "paired,ISR", ("smk",)),
    ("COUNTING", "countreads", "paired,SR", ("smk", "nf")), ("COUNTING", "salmon", "paired,ISF", ()),
    ("COUNTING", "salmon", "paired,IU", ()), ("COUNTING", "salmon", "single,SR", ()), ("DTU", "spit", "single,U", ()),
    ("COUNTING", "salmon", "single,ISF", ("smk", "nf")), ("DTU", "drimseq", "paired,SF", ("smk", "nf")),
    ("COUNTING", "kallisto", "single,ISF", ()), ("TRACKS", "ucsc", "paired,ISR", ()),
    ("TRACKS", "ucsc", "single,SF", ("smk", "nf")), ("PEAKS", "peaks", "single,U", ("smk", "nf")),
    ("PEAKS", "macs3", "paired,SR", ()), ("COUNTING", "oarfish", "single,ff", ()),
])
def test_a_word_a_tool_does_not_know_stops_also_if_all_agree(step, tool, value, refused):
    config = two(value, value, step, tool)
    word = value.split(",")[1]
    for engine in mr.ENGINES:
        found = problems(config, engine)
        assert len(found) == (engine in refused), found
        if found:
            assert found[0].startswith(f"{step}: the strandedness {word} in SEQUENCING of T/ko, T/wt is not known to {tool}")
            assert ("Snakemake" in found[0]) == (len(refused) == 1)
            assert " Known are fr, rf" in found[0]


@BOTH
def test_a_word_is_refused_only_where_the_tool_runs(engine):
    config = cfg({"ko": "single,rf", "wt": "single,SR"})
    config["MAPPING"]["TOOLS"] = {"hisat2": "hisat2"}
    config.update(WORKFLOWS="QC,MAPPING", QC={"TOOLS": {"rustqc": "rustqc"}, ID: {x: {"rustqc": {"OPTIONS": {}}} for x in ("ko", "wt")}})
    assert [x.split(":")[0] for x in problems(config, engine)] == ["QC", "MAPPING"]
    del config["QC"][ID]["wt"]
    assert [x.split(":")[0] for x in problems(config, engine)] == ["MAPPING"]
    del config["MAPPING"][ID]["wt"]
    assert problems(config, engine) == []


def test_a_word_of_a_condition_without_a_counted_sample():
    """DE.EXCLUDE: nothing of the condition is counted, but Snakemake takes the strandedness of the first one for the others"""
    config = two("paired,rf", "paired,ISR", "DE", "edger", EXCLUDE=["wt1", "wt2"])
    assert problems(config) == []
    config = two("paired,ISR", "paired,rf", "DE", "edger", EXCLUDE=["ko1", "ko2"])
    assert "strandedness ISR in SEQUENCING of T/ko is not known to edger under Snakemake." in problems(config)[0]


def test_the_message_says_which_word_means_the_same():
    (text,) = problems(two("paired,rf", "paired,ISR", "COUNTING", "countreads"))
    assert text == ("COUNTING: the strandedness ISR in SEQUENCING of T/wt is not known to countreads under Snakemake. "
                    "Known are fr, rf and unstranded, rf means the same.")
    (text,) = problems(two("single,ISF", "single", "COUNTING", "salmon"))
    assert "not known to salmon for single-end reads. Known are fr, rf, SF, SR, U and unstranded, fr means" in text


@BOTH
def test_the_mapper_and_rustqc_know_their_words(engine):
    config = cfg({"ko": "paired,ff", "wt": "paired,ISF"})
    assert problems(config, engine) == []  # star reads none for bulk reads
    config["MAPPING"]["TOOLS"] = {"hisat2": "hisat2", "bwa": "bwa mem"}
    (text,) = problems(config, engine)
    assert text.startswith("MAPPING: the strandedness ISF in SEQUENCING of T/wt is not known to hisat2. Known are fr, rf, ff")
    config["MAPPING"]["SEQUENCING"] = "paired"
    assert problems(config, engine) == []
    config.update(WORKFLOWS="QC,MAPPING", QC={"TOOLS": {"fastqc": "fastqc", "rustqc": "rustqc"}, ID: {x: {"rustqc": {}} for x in ("ko", "wt")}})
    assert [x.split(" Known")[0] for x in problems(config, engine)] == [
        f"QC: the strandedness {x} in SEQUENCING of T/{y} is not known to rustqc." for x, y in (("ff", "ko"), ("ISF", "wt"))]
    config = cfg({"wt": "singlecell,ISF"})
    assert "not known to star." in problems(config, engine)[0]


# --------------------------------------------------------------------------- #
# Entries a run cannot start with
# --------------------------------------------------------------------------- #


@BOTH
@pytest.mark.parametrize("value", ["", None, " "])
@pytest.mark.parametrize("step, tool, default", [
    ("DE", "deseq2", "featureCounts"), ("DEU", "edger", "featureCounts"), ("DAS", "diego", "featureCounts"), ("DTU", "spit", "salmon"),
])
def test_an_empty_counttool_stops_also_if_all_agree(step, tool, default, value, engine):
    config = two("paired", "paired", step, tool, options={x: {"COUNTTOOL": value} for x in ("ko", "wt")})
    assert problems(config, engine) == [
        f"{step}: COUNTTOOL in OPTIONS of {tool} is empty for T/ko, T/wt. Please name the tool that counts, or take "
        f"the key out for the default, {default}."]


@BOTH
def test_a_condition_without_an_entry_for_a_tool_stops(engine):
    config = add_step(cfg({"ko": "paired", "wt": "paired", "x": "paired"}), "DE", ["deseq2", "edger"], conds=["ko", "wt"])
    assert problems(config, engine) == []
    del config["DE"][ID]["wt"]["edger"], config["DE"][ID]["ko"]["edger"]["OPTIONS"]
    assert problems(config, engine) == [
        "DE: T/ko, T/wt have no entry with OPTIONS for edger. A tool of DE runs for every condition with an entry in "
        'DE. Please add it, "OPTIONS": {} takes the defaults.']
    config["DE"]["EXCLUDE"] = ["wt1", "wt2"]  # nothing of it is counted
    assert [x.split(" has")[0] for x in problems(config, engine)] == ["DE: T/ko"]
    config = chipseq()  # MACS runs for the conditions with an entry for it, an empty one is enough
    config["PEAKS"][ID]["in"] = {}
    config["PEAKS"][ID]["igg"]["macs3"] = {}
    assert problems(config, engine) == []


# --------------------------------------------------------------------------- #
# Startup
# --------------------------------------------------------------------------- #


@BOTH
def test_an_exception_of_the_resolver_stops_monsda(monkeypatch, engine):
    """a run that cannot be resolved has no values to be generated with, the other steps are checked all the same"""
    config = add_step(two("paired,rf", "paired", "TRACKS", "ucsc"), "COUNTING", ["salmon"])
    real = mr._once

    def broken(config, run, *args):
        if run.step == "COUNTING":
            raise KeyError("boom")
        return real(config, run, *args)

    monkeypatch.setattr(mr, "_once", broken)
    tracks, counting = problems(config, engine)
    assert tracks.startswith("TRACKS: the conditions")
    assert counting.startswith("COUNTING with salmon: what a run takes for its conditions cannot be resolved (KeyError: 'boom').")


def test_the_check_runs_after_the_one_of_de_on_peaks():
    """an unresolvable control of the peak calling is the error of that check, not of the resolver"""
    source = inspect.getsource(run_monsda.main)
    call = 'check_runs(config, "nf" if knownargs.nextflow else "smk")'
    assert source.index("mp.check_peak_options(config)") < source.index("mp.check_de_counton(config)") < source.index(call)
    assert source.index("mw.check_tool_templates(") < source.index(call)


@BOTH
def test_monsda_stops_before_anything_is_generated(tmp_path, monkeypatch, tree_paths, engine):
    config = two("paired,rf", "paired", "COUNTING", "countreads")
    config["VERSION"] = run_monsda.__version__
    (tmp_path / "config.json").write_text(json.dumps(config))
    monkeypatch.chdir(tmp_path)
    monkeypatch.setattr(sys, "argv", ["monsda", "-c", "config.json", "-d", str(tmp_path), "--save"]
                        + (["--nextflow"] if engine == "nf" else []))
    with pytest.raises(SystemExit) as err:
        run_monsda.main()
    assert str(err.value).startswith("Config invalid: COUNTING: the conditions without SET")
    assert not [x for x in ("SubSnakes", "SubFlows", "JOBS") if (tmp_path / x).exists()]


@BOTH
def test_the_shipped_configs_start(engine):
    files = [*(REPO / "configs").glob("tutorial_*.json"), *(REPO / "tests" / "data").glob("*.json"),
             REPO / "configs" / "template_umicollapse.json", REPO / "configs" / "template_base_commented.json"]
    assert len(files) > 12
    assert {x.name: problems(load_configfile(str(x)), engine) for x in files} == {x.name: [] for x in files}
    assert problems(every_step(), engine) == []


def test_the_check_is_silent_about_the_legacy_count_key(caplog):
    """the run that is generated warns about it, once"""
    config = two("paired", "paired", "COUNTING", "countreads", options={x: {"COUNT": "-O"} for x in ("ko", "wt")})
    with caplog.at_level(logging.WARNING):
        assert mr.check_runs(config, "nf") == []
    assert caplog.records == []


@BOTH
def test_a_comment_is_no_value(engine):
    """the explanations of template_base_commented.json, at every level a user can leave them"""
    said = load_configfile(str(REPO / "configs" / "template_base_commented.json"))
    config = two("paired,rf", "paired,rf", "COUNTING", "countreads", options={x: {"comment": x} for x in ("ko", "wt")})
    config["SETTINGS"]["comment"] = said["SETTINGS"]["comment"]
    config["MAPPING"]["comment"] = config["COUNTING"]["comment"] = said["MAPPING"]["bowtie2"]["comment"]
    for cond in ("ko", "wt"):
        config["SETTINGS"][ID][cond]["comment"] = {"SEQUENCING": ["text"]}
        config["COUNTING"][ID][cond]["countreads"]["comment"] = {"SEQUENCING": "single, or paired"}
    assert problems(config, engine) == []
    (run,) = mr.post_runs(add_step(cfg({"ko": "paired", "wt": "paired"}), "TRACKS", ["ucsc"],
                                   options={x: {"comment": x} for x in ("ko", "wt")}), "TRACKS")
    assert mr.resolve_run(config | {"TRACKS": config["COUNTING"]}, run._replace(tool="countreads"), "star", engine)["run"]["options"] == {}


def test_a_config_without_postprocessing_is_not_compared():
    assert problems(cfg({"ko": "paired,rf", "wt": {"REFERENCE": "GENOMES/other.fa"}})) == []


# --------------------------------------------------------------------------- #
# Groups of other libraries
# --------------------------------------------------------------------------- #


def warned(config, caplog, engine="smk"):
    caplog.clear()
    with caplog.at_level(logging.WARNING):
        got = mr.check_runs(config, engine)
    assert [x for x in got if not any(x in y.getMessage() for y in caplog.records)] == []
    return got


@BOTH
def test_compared_groups_of_another_library_are_a_warning(caplog, engine):
    config = groups(chip())
    config["DE"]["TOOLS"]["deseq2"] = "deseq2"
    for cond in ("ko", "wt"):
        config["DE"][ID][cond]["deseq2"] = {"OPTIONS": {}}
    assert warned(config, caplog, engine) == [
        "DE: the groups of the comparison ko-vs-wt differ in the read layout (ko: paired; wt: single). The run counts "
        "them, but what it finds between these groups can come from the libraries."]
    # both groups have both libraries: the comparison is balanced
    assert warned(groups(chip(), ko=["ko", "wt"], wt=["ko", "wt"]), caplog, engine) == []
    config = groups(two("paired,fr", "paired,rf", "DTU", "spit", options={x: {"COUNTTOOL": "oarfish"} for x in ("ko", "wt")}),
                    "DTU", comparable={})
    (text,) = warned(config, caplog, engine)
    assert text.startswith("DTU: the groups of the comparison ko-vs-wt differ in the strandedness (ko: fr; wt: rf).")
    assert warned(groups(two("paired,fr", "paired,ISF", "DTU", "spit"), "DTU"), caplog, engine) == []


def test_the_controls_of_the_peak_calling_are_in_no_compared_group(caplog):
    config = groups(chipseq(), comparable={"a": [["narrow"], ["broad"]]}, igg=["broad", "broad"])
    config["SETTINGS"][ID]["broad"]["SEQUENCING"] = "paired"
    assert warned(config, caplog) == []
