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

from test_resolve import ID, MIXES, REPO, ROWS, add_step, cfg, changed, chip, chipseq, every_step, mappers, template, two  # noqa: E402

from snakemake.common.configfile import load_configfile  # noqa: E402

import MONSDA.Params as mp  # noqa: E402
import MONSDA.Resolve as mr  # noqa: E402
import MONSDA.RunMONSDA as run_monsda  # noqa: E402
from MONSDA.Utils import ConfigError, without_comments  # noqa: E402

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
    once = (" takes this value once for all its conditions. If the libraries are the same, please give them equal "
            "values. If not, give them a SET of their own in SETTINGS if they are not to be analysed together, or ")
    one = "give all of them the same SEQUENCING in {0} ('paired,unstranded' takes them without strand), or "
    out = "analyse only those that are alike: take the entries of the others out of {0}."
    assert problems(config) == [
        f"COUNTING{start} (T/ko: rf; T/wt: unstranded). A run of countreads{once}{(one + out).format('COUNTING')}",
        f"COUNTING{start} of SETTINGS (T/ko: rf; T/wt: unstranded). A run of kallisto{once}{out.format('COUNTING')}",
        f"DEU{start} (T/ko: rf; T/wt: unstranded). A run of dexseq or edger{once}{(one + out).format('DEU')}",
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
    mappers(config, "star", "hisat2")
    config["MAPPING"][ID]["wt"]["hisat2"]["SEQUENCING"] = "paired,rf"
    (text,) = problems(config)
    assert "(T/ko: unstranded; T/wt: rf) with the mapper hisat2. " in text
    config["SETTINGS"][ID]["ko"]["SEQUENCING"] = "single"
    assert [re.findall(r" with the mapper (\w+)\.", x) for x in problems(config)] == [["star"], ["hisat2"]]
    del config["MAPPING"][ID]["wt"]["hisat2"]["SEQUENCING"]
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
        mappers(config, *tools)
        config["WORKFLOWS"] = f"{steps},{step}".strip(",")
        assert len(problems(config, "nf")) == refused


@BOTH
def test_a_narrow_next_to_a_broad_mark_starts(engine):
    assert problems(chipseq(), engine) == problems(chipseq(sets=True), engine) == problems(chip(), engine) == []


# --------------------------------------------------------------------------- #
# What the message advises
# --------------------------------------------------------------------------- #

NO_SET = " A SET of their own does not help, every set needs "
A_SET = "give them a SET of their own in SETTINGS"


@pytest.mark.parametrize("name", [x for x in MIXES if not x.startswith("salmon without")])
def test_the_set_the_message_advises_helps(name):
    config = MIXES[name][0]()
    if any("a SET of their own in SETTINGS" in x for x in problems(config)):
        for cond in ("ko", "wt"):
            config["SETTINGS"][ID][cond]["SET"] = cond
        mp.check_analysis_sets(config)
        assert problems(config) == []


@pytest.mark.parametrize("labels, comparable, advice", [
    ({}, None, NO_SET + "the groups of every comparison of DE (ko-vs-wt)."),
    ({}, {}, NO_SET + "two groups to compare in DE."),
    ({"ko": ["ko", "wt"], "wt": ["ko", "wt"]}, None, A_SET),
    ({"ko": ["ko", "wt"], "wt": ["ko", "wt"]}, {}, A_SET),
    ({"wt": ["wt", "x"]}, {"a": [["ko"], ["wt+x"]]}, NO_SET + "the groups of every comparison of DE (a)."),
])
def test_a_set_is_no_advice_if_it_splits_a_comparison(labels, comparable, advice):
    """also for the steps next to the one with the comparison: a SET holds for all steps"""
    config = add_step(two("paired,rf", "paired", "DE", "edger"), "TRACKS", ["ucsc"])
    found = problems(groups(config, comparable=comparable, **labels))
    assert [x.split(":")[0] for x in found] == ["DE", "TRACKS"]
    assert all(advice in x for x in found), found


@BOTH
@pytest.mark.parametrize("comparable", [None, {}])
def test_no_condition_can_be_left_out_if_one_group_remains(comparable, engine):
    (text,) = problems(groups(two("paired,rf", "paired", "DE", "edger"), comparable=comparable), engine)
    assert "If not, give all of them the same SEQUENCING in DE ('paired,unstranded' takes them without strand). A SET" in text
    config = groups(two("paired", "single", "DE", "edger"), comparable=comparable)
    (text,) = problems(config, engine)
    assert "please give them equal values. If not, DE cannot analyse them in one run. A SET of their own does not help" in text
    del config["DE"][ID]["ko"]
    config["DE"]["COMPARABLE"] = {}
    with pytest.raises(ConfigError, match="less than two groups left to compare"):
        mp.check_compared_groups(config)


def test_options_are_no_matter_of_the_library():
    config = two("paired", "paired", "DE", "edger", options={"ko": {"DE": "a"}})
    assert problems(config)[0].endswith("conditions. Please give them equal values, or a SET of their own in SETTINGS "
                                        "if they are not to be analysed together.")
    (text,) = problems(groups(config))
    assert ". Please give them equal values. A SET of their own does not help" in text and "library" not in text


@BOTH
@pytest.mark.parametrize("step, tool, ko, wt, sequencing", [
    ("COUNTING", "countreads", "paired,rf", "paired", "paired,unstranded"), ("TRACKS", "ucsc", "single,fr", "single,rf", None),
    ("DTU", "spit", "single,rf", "single", "single,unstranded"), ("DE", "edger", "paired,rf", "paired", "paired,unstranded"),
    ("COUNTING", "salmon", "paired,rf", "paired", None), ("PEAKS", "piranha", "single,rf", "single", None),
    ("DEU", "edger", "paired,rf", "single", None), ("PEAKS", "scyphy", {"IP": "iCLIP"}, "paired", None),
])
def test_what_the_message_says_about_other_libraries_helps(step, tool, ko, wt, sequencing, engine):
    """SEQUENCING of the step where the tool reads it, can count without strand and it is the strandedness alone, and
    to leave conditions out. ucsc takes unstranded as fr: that would swap the strands of the library with rf"""
    config = two(ko, wt, step, tool)
    (text,) = problems(config, engine)
    assert "If the libraries are the same, please give them equal values. If not, give them a SET" in text
    assert (f"give all of them the same SEQUENCING in {step} ('{sequencing}' takes" in text) == (sequencing is not None)
    assert ("SEQUENCING" in text) == (sequencing is not None)
    if sequencing:
        config[step]["SEQUENCING"] = sequencing
        assert problems(config, engine) == []
        del config[step]["SEQUENCING"]
    assert text.endswith(f"or analyse only those that are alike: take the entries of the others out of {step}.")
    del config[step][ID]["ko"]
    assert problems(config, engine) == []


@BOTH
def test_the_way_with_one_sequencing_names_what_else_differs(engine):
    config = two("paired,rf", {"SEQUENCING": "paired"}, "DE", "edger", options={"ko": {"DE": "a"}, "wt": {"DE": "b"}})
    (text,) = problems(config, engine)
    assert ("or give all of them the same SEQUENCING in DE ('paired,unstranded' takes them without strand) and equal "
            "values of the rest, or ") in text
    config["DE"]["SEQUENCING"] = "paired,unstranded"
    config["DE"][ID]["wt"]["edger"]["OPTIONS"]["DE"] = "a"
    assert problems(config, engine) == []


@BOTH
def test_a_condition_that_is_left_out_takes_its_groups_out_of_the_comparisons(engine):
    config = groups(add_step(cfg({"ko": "paired", "odd": "paired,rf", "wt": "paired"}), "DE", ["edger"]),
                    comparable={"ko-vs-wt": [["ko"], ["wt"]], "odd-vs-wt": [["odd"], ["wt"]]})
    (text,) = problems(config, engine)
    assert ("or analyse only those that are alike: take the entries of the others out of DE, and out of COMPARABLE the "
            "groups that only they have. A SET of their own does not help, every set needs the groups of every comparison of DE (") in text
    del config["DE"][ID]["odd"]
    with pytest.raises(ConfigError, match="odd-vs-wt"):
        mp.check_compared_groups(config)
    del config["DE"]["COMPARABLE"]["odd-vs-wt"]
    mp.check_compared_groups(config)
    assert problems(config, engine) == []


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
    """annotatebed is a template no step uses, *_trim the one of Snakemake without TRIMMING, clippeaks
    belongs to peaks, piranha and scyphy, see template()"""
    found = {x.stem for x in (REPO / "workflows").glob(f"*.{engine}") if re.search(r"['\"]rf['\"]", x.read_text())}
    assert {x.replace("_trim", "") for x in found} - {"annotatebed", "dtu_base", "clippeaks"} == {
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
    mappers(config, "hisat2")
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


def test_the_message_says_what_to_do_about_the_word_of_hisat2():
    """ff: SEQUENCING of the step where the tool reads it, else ff in MAPPING only"""
    for step, tool in (("COUNTING", "countreads"), ("TRACKS", "ucsc"), ("DE", "edger"), ("DTU", "spit")):
        config = two("paired,ff", "paired,ff", step, tool)
        for engine in mr.ENGINES:
            assert problems(config, engine)[0].endswith(
                f" and unstranded. Only hisat2 knows ff: set SEQUENCING in {step} for this step, e.g. 'paired,unstranded'.")
        mappers(config, "hisat2")
        config[step]["SEQUENCING"] = "paired,unstranded"
        assert problems(config) == problems(config, "nf") == []
    for step, tool in (("COUNTING", "kallisto"), ("PEAKS", "piranha")):
        config = two("paired,ff", "paired,ff", step, tool)
        assert problems(config)[0].endswith(
            f" Only hisat2 knows ff: {tool} reads SEQUENCING of SETTINGS, please set ff in MAPPING only.")
        config = two("paired", "paired", step, tool)
        mappers(config, "hisat2")
        config["MAPPING"]["SEQUENCING"] = "paired,ff"
        assert problems(config) == problems(config, "nf") == []
    config = cfg({"wt": "single,ff"})
    mappers(config, "hisat2")
    assert problems(config)[0].endswith("for single-end reads. Known are fr, rf and unstranded.")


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
    mappers(config, "hisat2", "bwa")
    (text,) = problems(config, engine)
    assert text.startswith("MAPPING: the strandedness ISF in SEQUENCING of T/wt is not known to hisat2. Known are fr, rf, ff")
    config["MAPPING"]["SEQUENCING"] = "paired"
    assert problems(config, engine) == []
    config.update(WORKFLOWS="QC,MAPPING", QC={"TOOLS": {"rustqc": "rustqc"}, ID: {x: {"rustqc": {"OPTIONS": {}}} for x in ("ko", "wt")}})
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
def test_an_unknown_bam_of_salmon_stops(engine):
    for value in ("genome", "Transcriptome", "", None):
        config = two("paired", "paired", "COUNTING", "salmon", options={x: {"BAM": value} for x in ("ko", "wt")})
        assert problems(config, engine) == []
    config = two("paired", "paired", "COUNTING", "salmon", options={x: {"BAM": "yes"} for x in ("ko", "wt")})
    assert problems(config, engine) == [
        "COUNTING: BAM in OPTIONS of salmon is 'yes' for T/ko, T/wt. Please set it to transcriptome or genome, what the "
        "BAM files are mapped to, or take it out to count the reads."]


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


@BOTH
@pytest.mark.parametrize("step", mp.SUB_STEPS)
def test_every_tool_of_the_preprocessing_needs_the_entry_of_a_condition(step, engine):
    """the generators combine all tools of TOOLS for every condition"""
    config = add_step(cfg({"ko": "paired", "wt": "paired", "x": "paired"}), step, ["one", "two"], conds=["ko", "wt"])
    assert problems(config, engine) == []
    del config[step][ID]["ko"]["two"], config[step][ID]["wt"]["two"]["OPTIONS"]
    assert problems(config, engine) == [
        f"{step}: T/ko, T/wt have no entry with OPTIONS for two. A tool of {step} runs for every condition with an entry "
        f'in {step}. Please add it, "OPTIONS": {{}} takes the defaults.']
    config[step][ID]["ko"] = {"REFERENCE": "GENOMES/other.fa"}
    assert problems(config, engine)[0].startswith(f"{step}: T/ko has no entry with OPTIONS for one.")


def pre_steps(mapping=True, **tools):
    """QC, TRIMMING and DEDUP with their tools ('a+b'), and MAPPING"""
    config = cfg({"ko": "paired", "wt": "paired"})
    for step, names in tools.items():
        config[step] = {"TOOLS": {x: x for x in names.split("+")},
                        ID: {x: {y: {"OPTIONS": {}} for y in names.split("+")} for x in ("ko", "wt")}}
    config["WORKFLOWS"] = ",".join([*tools, *["MAPPING"] * mapping])
    return config


@BOTH
def test_fastqc_and_rastqc_do_not_run_in_one_config(engine):
    text = ("QC: the results of fastqc and rastqc have the same names, a config can use only one of them. Please take "
            "the other one out of TOOLS of QC.")
    for mapping in (True, False):
        for tools in ("fastqc", "rastqc", "fastqc+rustqc", "rastqc+rustqc"):
            assert problems(pre_steps(mapping, QC=tools), engine) == []
        config = pre_steps(mapping, QC="fastqc+rustqc+rastqc")
        assert problems(config, engine) == [text]
        # one for each condition does not help, and is said once
        del config["QC"][ID]["ko"]["fastqc"], config["QC"][ID]["wt"]["rastqc"]
        assert problems(config, engine) == [text]


@BOTH
def test_picard_needs_the_bam_files_of_mapping(engine):
    text = ("DEDUP: picard reads the BAM files of MAPPING, which is not in WORKFLOWS. Please add MAPPING, or take "
            "picard out of TOOLS of DEDUP.")
    for tools in ("picard", "picard+umitools"):
        assert problems(pre_steps(QC="fastqc", DEDUP=tools), engine) == []
        for others in ({}, {"QC": "fastqc"}, {"TRIMMING": "cutadapt"}):
            assert problems(pre_steps(False, **others, DEDUP=tools), engine) == [text]
    assert problems(pre_steps(False, QC="fastqc", DEDUP="umitools"), engine) == []


@BOTH
def test_an_entry_for_a_tool_that_is_not_in_tools_is_a_warning_in_every_step(caplog, engine):
    config = every_step()
    before = warned(config, caplog, engine)
    steps = [x for x in mp.workflow_steps(config) if x in mp.SUB_STEPS + mp.POST_STEPS]
    assert set(steps) >= {"MAPPING", *mp.POST_STEPS}
    names = {x: [y for y in config["SETTINGS"][ID] if y in config[x][ID]] for x in steps}
    for step in steps:
        config[step][ID][names[step][0]]["other"] = {"OPTIONS": {}}
    text = "{0}: entries for tools that are not in TOOLS of {0} and do not run: "
    got = [x for x in warned(config, caplog, engine) if x not in before]
    assert got == [text.format(x) + f"other (T/{names[x][0]})." for x in steps]
    # one line for a step, however many tools there are
    config["COUNTING"][ID][names["COUNTING"][1]].update({x: {"OPTIONS": {}} for x in ("other", "more")})
    first, second = [f"T/{x}" for x in names["COUNTING"][:2]]
    got = [x for x in warned(config, caplog, engine) if x.startswith("COUNTING: entries")]
    assert got == [text.format("COUNTING") + f"other ({first}, {second}); more ({second})."]
    del config["COUNTING"][ID][names["COUNTING"][1]]["more"]
    for name in names["COUNTING"]:  # a tool of the condition itself
        config["COUNTING"][ID][name]["POSTENV"] = "other"
    assert not [x for x in warned(config, caplog, engine) if x.startswith("COUNTING: ") and "other" in x]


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
    assert {x.name: problems(without_comments(load_configfile(str(x))), engine) for x in files} == {x.name: [] for x in files}
    assert problems(every_step(), engine) == []


def test_the_templates_read_the_options_of_salmon_in_the_shipped_configs():
    def options(node):
        for key, value in node.items() if isinstance(node, dict) else ():
            yield from value.get("OPTIONS") or () if key == "salmon" and isinstance(value, dict) else options(value)

    used = {y for x in (REPO / "configs").glob("*.json") for y in options(load_configfile(str(x)).get("COUNTING"))}
    for name, pattern in (("salmon.smk", r"\['OPTIONS'\]\.get\('(\w+)'"), ("salmon.nf", r"salmon_params_(\w+)'")):
        assert used == set(re.findall(pattern, (REPO / "workflows" / name).read_text()))


def test_the_check_is_silent_about_the_legacy_count_key(caplog):
    """the run that is generated warns about it, once"""
    config = two("paired", "paired", "COUNTING", "countreads", options={x: {"COUNT": "-O"} for x in ("ko", "wt")})
    with caplog.at_level(logging.WARNING):
        assert mr.check_runs(config, "nf") == []
    assert caplog.records == []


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
