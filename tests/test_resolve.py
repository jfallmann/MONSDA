"""What a post-processing run takes for each of its conditions (MONSDA.Resolve).

Pure functions on the whole config: nothing is generated and no file is read.
"""

import re
from pathlib import Path

import pytest

pytest.importorskip("snakemake")

from snakemake.common.configfile import load_configfile  # noqa: E402

import MONSDA.Params as mp  # noqa: E402
import MONSDA.Resolve as mr  # noqa: E402
from MONSDA.Utils import ConfigError  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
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
    got = mr.resolve_conditions(config, run, mapper)[cond]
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
    got = mr.resolve_conditions(config, run, "star")["T/wt"]
    assert (got["paired"], got["stranded"]) == ("single", "rf")
    assert (got["rawpaired"], got["rawstranded"]) == ("paired", "")


def test_unstranded_is_no_strand_at_every_level():
    config = layered("COUNTING", "countreads", [])
    config["COUNTING"]["SEQUENCING"] = "single,unstranded"
    assert layout(config, "COUNTING") == "single"


@pytest.mark.parametrize("path", [
    ("SETTINGS", ID, "wt"), ("MAPPING", ID, "wt", "star"), ("COUNTING",), ("COUNTING", ID, "wt", "countreads"),
])
def test_sequencing_that_is_no_text_is_an_error(path):
    config = changed(layered("COUNTING", "countreads", []), *path, "SEQUENCING", value=["single", "rf"])
    (run,) = mr.post_runs(config, "COUNTING")
    for mapper in ("star", None):
        with pytest.raises(ConfigError, match=r"SEQUENCING of the condition T/wt has to be text.*\['single', 'rf'\]"):
            mr.resolve_conditions(config, run, mapper)


def test_every_condition_gets_its_own_options_and_ip():
    config = cfg({"ko": {"IP": "iCLIP"}, "wt": "single", "x": "paired"})
    add_step(config, "PEAKS", ["peaks"], options={"ko": {"FINDPEAKS": "-l 0.6"}, "wt": {"PREPROCESS": "-b"}})
    config["PEAKS"][ID]["wt"]["IP"] = "revCLIP"
    config["PEAKS"][ID]["ko"]["IP"] = "revCLIP"  # SETTINGS comes first
    config["PEAKS"][ID]["x"]["peaks"] = {}
    (run,) = mr.post_runs(config, "PEAKS")
    got = mr.resolve_conditions(config, run, "star")
    assert {k: (v["ip"], v["options"]) for k, v in got.items()} == {
        "T/ko": ("iCLIP", {"FINDPEAKS": "-l 0.6"}),
        "T/wt": ("revCLIP", {"PREPROCESS": "-b"}),
        "T/x": ("", {}),
    }


# --------------------------------------------------------------------------- #
# Tool arguments derived from the values of a condition
# --------------------------------------------------------------------------- #


def args_of(config, step, tool=None):
    """{condition: args} of the run of a tool (default: the only run of the step)"""
    (run,) = [x for x in mr.post_runs(config, step) if tool in (None, x.tool)]
    return {k: v["args"] for k, v in mr.resolve_conditions(config, run, "star").items()}


@pytest.mark.parametrize("sequencing, paired, stranded", [
    ("paired", "-p --countReadPairs", ""),
    ("paired,fr", "-p --countReadPairs", "-s 1"),
    ("paired,rf", "-p --countReadPairs", "-s 2"),
    ("single,rf", "", "-s 2"),
    ("paired,ISF", "-p --countReadPairs", "-s 1"),
    ("paired,ISR", "-p --countReadPairs", "-s 2"),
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
    add_step(config, "DEU", ["dexseq"], options={"ko": {"COUNTTOOL": ""}})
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


# --------------------------------------------------------------------------- #
# What a run takes once for all its conditions, and what per sample
# --------------------------------------------------------------------------- #


def two(ko, wt, step, tool, options=None, **keys):
    """the conditions ko and wt with their SETTINGS (or SEQUENCING), one tool of a step"""
    return add_step(cfg({"ko": ko, "wt": wt}), step, [tool], options=options, **keys)


def resolve(config, step, engine="smk", mapper="star"):
    (run,) = mr.post_runs(config, step)
    return mr.resolve_run(config, run, mapper, engine)


def test_the_run_part_holds_what_all_conditions_agree_in():
    config = two("paired,rf", "paired,rf", "COUNTING", "countreads", FEATURES={"exon": "gene_id"},
                 options={"ko": {"QUANT": "-Q 10", "X": "1"}, "wt": {"COUNT": "-O", "X": "1"}})
    config["COUNTING"][ID]["ko"]["FEATURES"] = {"gene": "gene_id"}  # the level of the step comes first
    for cond in ("ko", "wt"):
        config["COUNTING"][ID][cond]["countreads"].update(REFERENCE="tool.fa", ANNOTATION="tool.gtf")
    got = resolve(config, "COUNTING")
    assert got["run"] == {
        "reference": "tool.fa", "annotation": "tool.gtf",
        "features": {"exon": "gene_id"}, "options": {"X": "1"},
    }
    assert {k: v["options"]["QUANT"] for k, v in got["cond"].items()} == {"T/ko": "-Q 10", "T/wt": "-O"}
    assert got["sample"] == {}


def test_a_key_that_one_engine_resolves_per_sample_stops_the_other():
    config = two("paired", "paired", "COUNTING", "countreads",
                 options={"ko": {"QUANT": "-Q 10"}, "wt": {"QUANT": "-O"}})
    resolve(config, "COUNTING", "smk")
    with pytest.raises(ConfigError) as err:
        resolve(config, "COUNTING", "nf")
    assert str(err.value) == (
        "COUNTING: the conditions without SET (they are analysed together) differ in "
        "OPTIONS.QUANT (T/ko: -Q 10; T/wt: -O). countreads takes this value once for all "
        "conditions of a run under Nextflow."
    )


def test_the_mapper_is_named_where_it_makes_the_difference():
    config = two("paired", "single", "COUNTING", "countreads")
    config["MAPPING"]["TOOLS"]["hisat2"] = "hisat2"
    texts = set()
    for mapper in ("star", "hisat2"):
        with pytest.raises(ConfigError) as err:
            resolve(config, "COUNTING", mapper=mapper)
        texts.add(str(err.value))
    assert len(texts) == 1 and "mapper" not in texts.pop()
    config["MAPPING"][ID]["wt"]["hisat2"] = {"SEQUENCING": "paired,rf"}
    with pytest.raises(ConfigError, match=r"wt: rf\) .* with the mapper hisat2\. "):
        resolve(config, "COUNTING", mapper="hisat2")


def test_a_tool_without_a_row_takes_every_key_once():
    config = two("paired", {"IP": "CLIP", "DECOY": {"newtool": "one"}}, "COUNTING", "newtool", options={"ko": {"QUANT": "-a"}})
    with pytest.raises(ConfigError) as err:
        resolve(config, "COUNTING")
    assert "newtool takes these values once" in str(err.value)
    assert "IP (T/ko: ''; T/wt: CLIP)" in str(err.value)
    assert "DECOY (T/ko: not set; T/wt: one)" in str(err.value)
    assert "OPTIONS.QUANT (T/ko: -a; T/wt: not set)" in str(err.value)


def test_a_step_without_tools_takes_the_tool_of_its_conditions():
    config = two("paired", "paired", "COUNTING", "countreads", options={"ko": {"X": "1"}})
    del config["COUNTING"]["TOOLS"]
    assert mr.post_runs(config, "COUNTING") == []
    for cond in ("ko", "wt"):
        config["COUNTING"][ID][cond].update(POSTENV="countreads", POSTBIN="featureCounts")
    with pytest.raises(ConfigError, match=r"OPTIONS.X \(T/ko: 1; T/wt: not set\)\. countreads takes"):
        resolve(config, "COUNTING")


def test_the_message_names_the_analysis_set():
    config = two({"SET": "one", "SEQUENCING": "paired,rf"}, {"SET": "one"}, "TRACKS", "ucsc")
    with pytest.raises(ConfigError, match="the analysis set 'one' mixes conditions that differ in the strandedness"):
        resolve(config, "TRACKS")


def test_an_engine_that_is_not_known_is_an_error():
    with pytest.raises(ValueError, match="engine"):
        resolve(two("paired", "paired", "TRACKS", "ucsc"), "TRACKS", "cwl")


def de(ko, wt, counttools=("featureCounts", "featureCounts"), **keys):
    options = {"ko": {"COUNTTOOL": counttools[0]}, "wt": {"COUNTTOOL": counttools[1]}}
    return two(ko, wt, "DE", "deseq2", options=options, **keys)


def on_bam(ko, wt, **options):
    """salmon that is to quantify the BAM files of the mapper, options of ko"""
    return two(ko, wt, "COUNTING", "salmon", options={"ko": {"BAM": "genome", **options}, "wt": {"BAM": "genome"}})


def chip(**keys):
    """single-end next to paired-end, a narrow next to a broad mark, MACS and DE on the peaks"""
    config = two("paired", "single", "PEAKS", "macs3", **keys, options={
        "ko": {"FINDPEAKS": "-g mm", "FILTER": "-q 30"}, "wt": {"FINDPEAKS": "-g mm --broad"},
    })
    return add_step(config, "DE", ["edger"], COUNTON="peaks")


def de_on_peaks(options):
    """chip with OPTIONS of the DE tool per condition"""
    config = chip()
    for cond, value in options.items():
        config["DE"][ID][cond]["edger"]["OPTIONS"] = value
    return config


def chipseq(sets=False):
    """a narrow next to a broad mark, each with its inputs in a condition with an empty entry, DE on the peaks"""
    marks = {"narrow": "in", "broad": "igg"}
    config = cfg({"narrow": {"SET": "one"} if sets else "paired", "broad": {"SET": "two"} if sets else "single",
                  "in": "paired", "igg": "single"})
    add_step(config, "TRACKS", ["ucsc"], options={"narrow": {"UCSC": "-n a"}})
    add_step(config, "PEAKS", ["macs3"], COMPARABLE={f"{x}{i}": f"{y}{i}" for x, y in marks.items() for i in (1, 2)},
             options={"narrow": {"FINDPEAKS": "-q 0.05", "FILTER": "-q 30"}, "broad": {"FINDPEAKS": "--broad"}})
    return add_step(config, "DE", ["edger"], conds=list(marks) if sets else None, COUNTON="peaks",
                    options={"narrow": {"DE": "a", "QUANT": "-Q 10"}, "broad": {"DE": "a", "QUANT": ""}})


def changed(config, *path, value):
    node = config
    for key in path[:-1]:
        node = node[key]
    node[path[-1]] = value
    return config


# What a mix does today, per tool: None if the run resolves, else the part of the
# message that names key, conditions and values. One value: the same in both engines.
MIXES = {
    "countreads, single and paired": (lambda: two("paired", "single", "COUNTING", "countreads"), "COUNTING",
                                      "the read layout (T/ko: paired; T/wt: single)"),
    "countreads, features of the conditions": (
        lambda: changed(two("paired", "paired", "COUNTING", "countreads"), "COUNTING", ID, "ko", "FEATURES",
                        value={"exon": "gene_id"}), "COUNTING", 'FEATURES (T/ko: {"exon": "gene_id"}; T/wt: not set)'),
    "salmon reads SETTINGS, not the step": (
        lambda: two("paired", "single", "COUNTING", "salmon", SEQUENCING="paired"), "COUNTING",
        "the read layout of SETTINGS (T/ko: paired; T/wt: single)"),
    "salmon on BAM files reads no layout and no index": (
        lambda: changed(on_bam({"SEQUENCING": "paired,rf", "DECOY": {"salmon": "one"}}, "single", INDEX="-k 25"),
                        "WORKFLOWS", value="TRIMMING,MAPPING,COUNTING"), "COUNTING", None),
    "salmon without TRIMMING, Snakemake counts the FASTQ files": (
        lambda: on_bam("paired,rf", "paired"), "COUNTING",
        ("the strandedness of SETTINGS (T/ko: rf; T/wt: unstranded)", None)),
    "salmon, BAM next to FASTQ files": (
        lambda: two("paired", "single", "COUNTING", "salmon", options={"ko": {"BAM": "genome"}}), "COUNTING",
        "the read layout of SETTINGS (T/ko: paired; T/wt: single) and in OPTIONS.BAM (T/ko: genome; T/wt: not set)"),
    "ucsc, strandedness": (lambda: two("paired,rf", "paired,fr", "TRACKS", "ucsc"), "TRACKS",
                           "the strandedness (T/ko: rf; T/wt: fr)"),
    "ucsc, single and paired with an rf library": (
        lambda: two("paired,rf", "single,rf", "TRACKS", "ucsc"), "TRACKS", "the read layout (T/ko: paired; T/wt: single)"),
    "ucsc, options and annotation": (
        lambda: changed(two("paired", "paired", "TRACKS", "ucsc", options={"ko": {"UCSC": "-n a"}, "wt": {"TRACKS": "-n b"}}),
                        "SETTINGS", ID, "ko", "ANNOTATION", value={"GTF": "other.gtf"}), "TRACKS", None),
    "piranha, protocol": (lambda: two({"IP": "iCLIP"}, {"IP": "revCLIP"}, "PEAKS", "piranha"), "PEAKS",
                          "IP (T/ko: iCLIP; T/wt: revCLIP)"),
    "peaks, a protocol without a rule of its own": (lambda: two({"IP": "CLIP"}, "paired", "PEAKS", "peaks"), "PEAKS", None),
    "scyphy, CLIP has the rule of iCLIP": (lambda: two({"IP": "CLIP"}, {"IP": "iCLIP"}, "PEAKS", "scyphy"), "PEAKS", None),
    "scyphy, CLIP next to none": (lambda: two({"IP": "CLIP"}, "paired", "PEAKS", "scyphy"), "PEAKS", "IP (T/ko: CLIP; T/wt: '')"),
    "piranha, strandedness of SETTINGS": (lambda: two("paired,rf", "paired", "PEAKS", "piranha", SEQUENCING="paired,rf"),
                                          "PEAKS", "the strandedness of SETTINGS (T/ko: rf; T/wt: unstranded)"),
    "macs, layout and options per sample": (chip, "PEAKS", None),
    "macs, two genomes": (lambda: changed(chip(), "SETTINGS", ID, "ko", "REFERENCE", value="GENOMES/mm.fa"),
                          "PEAKS", "REFERENCE (T/ko: GENOMES/mm.fa; T/wt: GENOMES/ref.fa)"),
    "DE on peaks, layout of the PEAKS run": (chip, "DE", None),
    "DE on peaks, QUANT": (lambda: de_on_peaks({"ko": {"QUANT": "-Q 10"}, "wt": {"QUANT": "-Q 30"}}), "DE", None),
    "DE on peaks, R options": (lambda: de_on_peaks({"ko": {"DE": "a"}}), "DE", "OPTIONS.DE (T/ko: a; T/wt: not set)"),
    "DE on peaks, annotation": (lambda: changed(chip(), "DE", ID, "wt", "ANNOTATION", value="other.gtf"), "DE", None),
    "DE, sequencing of one condition": (
        lambda: changed(de("paired,rf", "paired,rf"), "DE", ID, "wt", "SEQUENCING", value="paired,fr"), "DE",
        "the strandedness (T/ko: rf; T/wt: fr)"),
    "DE, counting tools": (lambda: de("paired", "paired", ("featureCounts", "oarfish")), "DE",
                           "OPTIONS.COUNTTOOL (T/ko: featureCounts; T/wt: oarfish)"),
    "DE without featureCounts reads no layout": (lambda: de("paired,rf", "single", ("oarfish", "oarfish")), "DE", None),
    "DE, an empty COUNTTOOL is featureCounts": (lambda: de("paired", "single", ("", "")), "DE", "the read layout"),
    "DE, annotation": (lambda: changed(de("paired", "paired"), "DE", ID, "wt", "ANNOTATION", value="other.gtf"), "DE",
                       "ANNOTATION (T/ko: GENOMES/ref.gtf; T/wt: other.gtf)"),
    "DTU, R options": (lambda: two("paired", "paired", "DTU", "drimseq", options={"ko": {"DTU": "a"}, "wt": {"DTU": "b"}}),
                       "DTU", "OPTIONS.DTU (T/ko: a; T/wt: b)"),
    "DTU without salmon reads no layout, decoy, index and TERMINUS": (
        lambda: two({"SEQUENCING": "single,rf", "DECOY": {"spit": "one"}}, "paired", "DTU", "spit", options={
            "ko": {"COUNTTOOL": "oarfish", "INDEX": "-k 25", "TERMINUS": ""}, "wt": {"COUNTTOOL": "oarfish"}}), "DTU", None),
    "DTU with salmon reads no DTU_IMPORT": (
        lambda: two("paired", "paired", "DTU", "drimseq", options={"ko": {"DTU_IMPORT": "scaledTPM"}}), "DTU", None),
    "DTU without salmon reads DTU_IMPORT": (
        lambda: two("paired", "paired", "DTU", "dexseq", options={"ko": {"COUNTTOOL": "oarfish", "DTU_IMPORT": "scaledTPM"},
                                                                  "wt": {"COUNTTOOL": "oarfish"}}),
        "DTU", "OPTIONS.DTU_IMPORT (T/ko: scaledTPM; T/wt: not set)"),
    "spit reads no DTU_IMPORT": (
        lambda: two("paired", "paired", "DTU", "spit", options={
            "ko": {"COUNTTOOL": "oarfish", "DTU_IMPORT": "no"}, "wt": {"COUNTTOOL": "oarfish"}}), "DTU", None),
    "simpleaf, an empty INDEX": (lambda: two("paired", "paired", "COUNTING", "simpleaf", options={"ko": {"INDEX": ""}}),
                                 "COUNTING", ("OPTIONS.INDEX (T/ko: ''; T/wt: not set)", None)),
    "DTU, an empty TERMINUS": (lambda: two("paired", "paired", "DTU", "spit", options={"ko": {"TERMINUS": ""}}), "DTU",
                               ("OPTIONS.TERMINUS (T/ko: ''; T/wt: not set)", None)),
    "STAR-Fusion, FASTQ mode": (
        lambda: two("paired", "single", "FUSIONS", "starfusion", options={x: {"FASTQ": "true"} for x in ("ko", "wt")}),
        "FUSIONS", "the read layout of SETTINGS (T/ko: paired; T/wt: single)"),
}


@pytest.mark.parametrize("engine", list(mr.ENGINES))
@pytest.mark.parametrize("name", list(MIXES))
def test_what_a_mix_of_conditions_does_per_tool(name, engine):
    config, step, expected = MIXES[name]
    if isinstance(expected, tuple):
        expected = expected[list(mr.ENGINES).index(engine)]
    mapper = None if step == "DTU" else "star"
    if expected is None:
        assert sorted(resolve(config(), step, engine, mapper)["cond"]) == ["T/ko", "T/wt"]
    else:
        with pytest.raises(ConfigError) as err:
            resolve(config(), step, engine, mapper)
        assert expected in str(err.value)


@pytest.mark.parametrize("engine", list(mr.ENGINES))
@pytest.mark.parametrize("step, tool, ko, wt, handed_on", [
    ("DTU", "dexseq", {"DTU": "a = 1,  b = 2"}, {"DTU": "a = 1, b = 2 "}, {"DTU": "a = 1,  b = 2"}),
    ("DE", "deseq2", {}, {"DE": ""}, {"DE": ""}),
    ("DE", "deseq2", {}, {"COUNTTOOL": "featureCounts"}, {"COUNTTOOL": "featureCounts"}),
    ("DAS", "diego", {"COUNTTOOL": ""}, {"COUNTTOOL": "featureCounts"}, {"COUNTTOOL": "featureCounts"}),
    ("DTU", "spit", {"COUNTTOOL": "salmon"}, {}, {"COUNTTOOL": "salmon"}),
    ("COUNTING", "simpleaf", {}, {"INDEX": "--ref-type spliced+unspliced"}, {"INDEX": "--ref-type spliced+unspliced"}),
    ("FUSIONS", "starfusion", {"FASTQ": "true"}, {"FASTQ": "Yes"}, {"FASTQ": "true"}),
])
def test_values_that_give_the_same_commands_do_not_differ(step, tool, ko, wt, handed_on, engine):
    config = two("paired", "paired", step, tool, options={"ko": ko, "wt": wt})
    assert resolve(config, step, engine)["run"]["options"] == handed_on


@pytest.mark.parametrize("step, tool, ko, wt, same", [
    ("COUNTING", "salmon", "paired,fr", "paired,ISF", True), ("COUNTING", "kallisto", "paired,ISR", "paired,rf", True),
    ("DTU", "spit", "paired,rf", "paired,ISR", True), ("COUNTING", "salmon", "paired,fr", "paired,ISR", False),
    ("COUNTING", "salmon", "single,fr", "single,ISF", False),  # salmon writes SF for single-end reads
    ("COUNTING", "countreads", "paired,fr", "paired,ISF", False),  # featureCounts of Snakemake knows fr and rf only
])
@pytest.mark.parametrize("engine", list(mr.ENGINES))
def test_the_strandedness_can_be_spelled_as_salmon_does(step, tool, ko, wt, same, engine):
    config = two(ko, wt, step, tool)
    if same:
        assert resolve(config, step, engine)["run"]["reference"] == "GENOMES/ref.fa"
    else:
        with pytest.raises(ConfigError, match="the strandedness"):
            resolve(config, step, engine)


@pytest.mark.parametrize("step, tool, reads", [
    ("COUNTING", "salmon", True), ("COUNTING", "kallisto", True), ("COUNTING", "simpleaf", False),
    ("DTU", "spit", True), ("COUNTING", "oarfish", False), ("DE", "edger", False),
])
@pytest.mark.parametrize("engine", list(mr.ENGINES))
def test_decoys_are_compared_where_the_tool_reads_one(step, tool, reads, engine):
    config = two({"DECOY": {tool: "one"}}, {"DECOY": {tool: "two"}}, step, tool)
    if reads:
        with pytest.raises(ConfigError, match=r"DECOY \(T/ko: one; T/wt: two\)"):
            resolve(config, step, engine)
        config[step][ID]["ko"][tool]["DECOY"] = "two"
        assert resolve(config, step, engine)["run"]["decoy"] == "two"
    else:
        assert "decoy" not in resolve(config, step, engine)["run"]


@pytest.mark.parametrize("value, decoy", [("one", "one"), ("", "settings"), ({"salmon": "one"}, "settings")])
def test_a_decoy_of_the_condition_comes_before_settings(value, decoy):
    config = two(*[{"DECOY": {"salmon": "settings"}}] * 2, "COUNTING", "salmon")
    for cond in ("ko", "wt"):
        config["COUNTING"][ID][cond]["DECOY"] = value
    assert resolve(config, "COUNTING")["run"]["decoy"] == decoy


@pytest.mark.parametrize("step, tool, section, refused", [
    ("COUNTING", "salmon", "COUNTING", ("smk", "nf")), ("COUNTING", "salmon", "SETTINGS", ("smk",)),
    ("COUNTING", "simpleaf", "COUNTING", ("nf",)), ("COUNTING", "simpleaf", "SETTINGS", ()),
    ("DTU", "drimseq", "DTU", ("smk", "nf")), ("DTU", "drimseq", "SETTINGS", ("smk", "nf")),
    ("COUNTING", "countreads", "COUNTING", ()),
])
@pytest.mark.parametrize("engine", list(mr.ENGINES))
def test_indices_are_compared_where_the_header_looks_for_one(step, tool, section, refused, engine):
    config = changed(two("paired", "paired", step, tool), section, ID, "ko", "INDEX", value="one.idx")
    if engine in refused:
        with pytest.raises(ConfigError, match=r"INDEX \(T/ko: one.idx; T/wt: not set\)"):
            resolve(config, step, engine)
    else:
        assert resolve(config, step, engine)["run"].get("index") is None


@pytest.mark.parametrize("engine", list(mr.ENGINES))
def test_de_on_peaks_compares_the_conditions_with_a_de_sample(engine):
    config = chipseq()
    got = resolve(config, "DE", engine)
    assert got["run"]["options"] == {"DE": "a"}
    assert sorted(got["cond"]) == ["T/broad", "T/igg", "T/in", "T/narrow"]
    config["DE"][ID]["broad"]["edger"]["OPTIONS"] = {}
    with pytest.raises(ConfigError, match=r"OPTIONS.DE \(T/broad: not set; T/narrow: a\)"):
        resolve(config, "DE", engine)
    config["DE"]["EXCLUDE"] = ["broad1", "T/broad/broad2"]
    assert resolve(config, "DE", engine)["run"]["options"] == {"DE": "a"}


@pytest.mark.parametrize("engine", list(mr.ENGINES))
@pytest.mark.parametrize("step, rf, exclude, refused", [
    ("DE", "wt", ["wt1", "T/wt/wt2"], False), ("DE", "wt", ["wt1"], True),
    ("DE", "ko", ["ko1", "ko2"], True),  # the layout of the run is that of its first condition
    ("DEU", "wt", ["wt1", "wt2"], True),  # the other steps count the samples in EXCLUDE
])
def test_de_takes_nothing_from_an_excluded_condition_but_the_first(step, rf, exclude, refused, engine):
    config = changed(two("paired", "paired", step, "edger", EXCLUDE=exclude), "SETTINGS", ID, rf, "SEQUENCING", value="paired,rf")
    if refused:
        with pytest.raises(ConfigError, match="the strandedness"):
            resolve(config, step, engine)
    else:
        assert resolve(config, step, engine)["run"]["annotation"] == "GENOMES/ref.gtf"


def test_a_control_of_another_set_is_compared_in_its_own():
    config = cfg({"a": {"SET": "one"}, "b": {"SET": "two"}, "c": {"SET": "two"}})
    add_step(config, "PEAKS", ["macs3"], COMPARABLE={"a1": "b1", "a2": "b2"})
    add_step(config, "DE", ["edger"], COUNTON="peaks", options={"b": {"DE": "x"}})
    with pytest.raises(ConfigError, match=r"set 'two' .* OPTIONS.DE \(T/b: x; T/c: not set\)"):
        mr.resolve_run(config, mr.post_runs(config, "DE")[1], "star")


def every_step():
    """every step and tool for two organisms in two sets, paired rf next to single fr, two steps for one of them only"""
    mouse = {"SET": "mouse", "SEQUENCING": "paired,rf"}
    human = {"SET": "human", "SEQUENCING": "single,fr", "REFERENCE": "GENOMES/hs.fa", "ANNOTATION": {"GTF": "GENOMES/hs.gtf"}}
    config = cfg({"ctl": mouse, "drug": mouse, "skin": human, "liver": human})
    for step, tools in mr.TOOL_KEYS.items():
        add_step(config, step, list(tools), conds={"PEAKS": ["skin", "liver"], "DTU": ["ctl", "drug"]}.get(step),
                 options={x: {"QUANT": "-Q 20", step: "a"} for x in ("skin", "liver")})
    return config


def resolve_all(config, engine):
    """every run of every step of a config, {(step, tool, set)}"""
    runs = [x for step in mp.SET_STEPS for x in mr.post_runs(config, step)]
    for run in runs:
        for mapper in mr.post_mappers(config, run.step):
            mr.resolve_run(config, run, mapper, engine)
    return {(x.step, x.tool, x.setname) for x in runs}


@pytest.mark.parametrize("engine", list(mr.ENGINES))
def test_no_run_of_an_experiment_is_refused(engine):
    assert resolve_all(every_step(), engine) == {
        (*row, name) for row in ROWS for name in ("human", "mouse")
        if (row[0], name) not in (("PEAKS", "mouse"), ("DTU", "human"))
    }
    steps = {("TRACKS", "ucsc"), ("PEAKS", "macs3"), ("DE", "edger")}
    assert resolve_all(chipseq(), engine) == {(*x, None) for x in steps}
    assert resolve_all(chipseq(sets=True), engine) == {(*x, name) for x in steps for name in ("one", "two")}


@pytest.mark.parametrize("engine", list(mr.ENGINES))
def test_no_run_of_a_tutorial_is_refused(engine):
    configs = {x.stem: load_configfile(str(x)) for x in (REPO / "configs").glob("tutorial_*.json")}
    assert {"tutorial_" + x for x in ("chipseq", "chipseq_sets", "exhaustive", "postprocess")} == {
        name for name, config in configs.items() if resolve_all(config, engine)
    }


# --------------------------------------------------------------------------- #
# The table against the templates and the tools of the config templates
# --------------------------------------------------------------------------- #

ROWS = [(step, tool) for step, tools in mr.TOOL_KEYS.items() for tool in tools]


# Two conditions that differ in one setting, a letter each for single next to paired, rf next to unstranded,
# fr next to unstranded, IP, ANNOTATION and the option per sample: x refused, n refused under Nextflow only,
# . resolved. Found with the commands of Snakemake dry runs and the parameters the Nextflow templates read.
EVERY_TOOL = {
    "xxx.xn": ["COUNTING countreads", "COUNTING salmon", "COUNTING kallisto", "DE deseq2", "DE edger", "DEU dexseq",
               "DEU edger", "DAS diego", "DAS edger", "DTU dexseq", "DTU drimseq", "DTU spit"],
    "x...xn": ["COUNTING simpleaf"],
    "....xn": ["COUNTING alevinfry", "COUNTING oarfish", "CIRCS ciri2", "FUSIONS starfusion"],
    ".x....": ["TRACKS ucsc"],
    ".x.xxn": ["PEAKS peaks", "PEAKS piranha", "PEAKS scyphy"],
    "....x.": ["PEAKS macs2", "PEAKS macs3"],
}


@pytest.mark.parametrize("step, tool", ROWS)
def test_every_tool_on_conditions_that_differ_in_one_setting(step, tool):
    option = {"TRACKS": "UCSC", "PEAKS": "FINDPEAKS", "CIRCS": "CIRC", "FUSIONS": "FUSION"}.get(step, "QUANT")
    found = ""
    for ko, wt, options in [("paired", "single", {}), ("paired,rf", "paired", {}), ("paired,fr", "paired", {}),
                            ({"IP": "iCLIP"}, {"IP": "revCLIP"}, {}), ({"ANNOTATION": {"GTF": "a.gtf"}}, "paired", {}),
                            ("paired", "paired", {"ko": {option: "-a"}})]:
        config, refused = two(ko, wt, step, tool, options=options), []
        for engine in mr.ENGINES:
            try:
                resolve(config, step, engine, None if step == "DTU" else "star")
            except ConfigError:
                refused.append(engine)
        found += {"": ".", "smk nf": "x", "nf": "n"}[" ".join(refused)]
    assert f"{step} {tool}" in EVERY_TOOL[found]


def template(step, tool, engine):
    """text of the template of a tool, <tool> or <tool>_<STEP>, DTU with the shared quantification"""
    names = [f"{tool}.{engine}", f"{tool}_{step}.{engine}"] + ([f"dtu_base.{engine}"] if step == "DTU" else [])
    return "".join((REPO / "workflows" / x).read_text() for x in names if (REPO / "workflows" / x).is_file())


def test_the_tools_of_the_config_templates_are_the_rows_of_the_table():
    # template.json is annotated with comments that no parser reads
    configs = [load_configfile(str(x)) for x in sorted((REPO / "configs").glob("*.json")) if x.name != "template.json"]
    tools = {(s, t) for c in configs for s in mp.SET_STEPS for t in (c.get(s) or {}).get("TOOLS") or {}}
    assert tools == set(ROWS)


@pytest.mark.parametrize("step, tool", ROWS)
def test_a_row_names_the_options_the_snakemake_template_reads_per_sample(step, tool):
    text = template(step, tool, "smk")
    read = set(re.findall(r"tool_params\(wildcards\.file\b.*?\['OPTIONS'\]\.get\('(\w+)'", text))
    if "opts['UCSC'] if 'UCSC' in opts else opts.get('TRACKS'" in text:  # track_options of ucsc.smk
        read |= {"UCSC", "TRACKS"}
    row = mr.TOOL_KEYS[step][tool]["smk"]
    assert text and (mr.ALL in row or {x.split(".")[1] for x in row} == read)


@pytest.mark.parametrize("tool", list(mr.TOOL_KEYS["DE"]))
def test_the_nextflow_template_for_de_on_peaks_reads_layout_and_quant_per_sample(tool):
    text = (REPO / "workflows" / f"{tool}_DE_peaks.nf").read_text()
    read = set(re.findall(r"\bknown\.(\w+) \?", text.split("def de_count_meta(")[1].split("\n}")[0]))
    config = chip()
    config["DE"]["TOOLS"] = {tool: tool}
    (run,) = mr.post_runs(config, "DE")
    per_sample, _ = mr.tool_keys(config, run, "nf", {"T/ko": {"options": {}}})
    assert {{"quant": "options.QUANT"}.get(x, x) for x in read} == per_sample - {"stranded"} == {"paired", "options.QUANT"}


@pytest.mark.parametrize("step, tool", ROWS)
@pytest.mark.parametrize("engine", list(mr.ENGINES))
def test_a_row_says_whether_the_template_reads_a_decoy(step, tool, engine):
    reads = bool(re.search(r"\$decoy|params\.decoy", template(step, tool, engine)))
    assert reads == ("decoy" not in mr.TOOL_KEYS[step][tool]["unread"])


@pytest.mark.parametrize("tool, protocols", [
    ("peaks", {"iCLIP", "revCLIP"}), ("piranha", {"iCLIP", "revCLIP"}), ("scyphy", {"iCLIP", "CLIP", "revCLIP"}),
])
@pytest.mark.parametrize("engine", list(mr.ENGINES))
def test_the_protocols_with_a_rule_of_their_own(tool, protocols, engine):
    rules = re.findall(r"^.*if\b.*\bIP\b.*$", template("PEAKS", tool, engine), re.M)
    assert set(re.findall(r"'(\w*CLIP)'", " ".join(rules))) == protocols


def test_the_defaults_of_options_are_those_of_the_nextflow_templates():
    default = re.compile(r"get_always\('\w+?_params_(\w+)'\) \?: '([^']+)'")
    found = {(tool, k): v for step, tool in ROWS for k, v in default.findall(template(step, tool, "nf"))}
    assert found == mr._DEFAULTS


@pytest.mark.parametrize("step, tool", ROWS)
def test_a_row_says_whether_the_nextflow_template_reads_values_per_sample(step, tool):
    text = template(step, tool, "nf")
    assert text and bool(re.search(r"\bsample_(params|meta)\(", text)) == bool(mr.TOOL_KEYS[step][tool]["nf"])
