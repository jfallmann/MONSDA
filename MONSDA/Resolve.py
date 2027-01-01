"""What a post-processing run takes for each of its conditions

A post-processing step is generated once per analysis set and tool (and once
per combination of pre-processing tools) for several conditions. ``post_runs``
lists these runs from the whole config, ``resolve_run`` says for one of them
what every condition gets and what the run takes once, and ``TOOL_KEYS`` which
of the two holds for a key, per tool and engine. ``check_runs`` stops MONSDA at
startup for conditions that differ in what their run takes once.
"""

import json
import os
import traceback as tb
from typing import NamedTuple, Optional

import MONSDA.Params as mp
import MONSDA.Utils as mu


class Run(NamedTuple):
    """one run of a post-processing step: a tool over the conditions of an analysis set"""

    step: str
    tool: str
    setname: Optional[str]  # None for the one run of a config without SET
    conditions: tuple  # the conditions as tuples of their keys


def condition_name(condition) -> str:
    """the name of a condition in messages and as key of a map, e.g. 'Ecoli/KO'"""
    return os.sep.join(str(x) for x in condition)


def post_runs(config: dict, step: str) -> list:
    """the runs of a post-processing step

    One per analysis set that takes part in the step (mp.step_sets) and tool
    of the step, in that order. A condition takes part if it has an entry in
    the section of the step. A MACS tool of PEAKS runs for the conditions with
    an entry for the tool only, every other tool for all conditions of the set.
    A tool that is left without a condition has no run. Without TOOLS the tools
    are those the conditions name in POSTENV.

    Parameters
    ----------
    config : dict
        the whole config, not the sub-config of a run
    step : str
        post-processing step

    Returns
    -------
    list
        Run tuples in the order of the generators, empty for a step without a
        section in the config
    """
    section = config.get(step)
    if step not in mp.SET_STEPS or not mu.dict_inst(section):
        return []
    conditions = mp.get_conditions(config)
    runs = []
    for setname, setconds in mp.step_sets(config, step, conditions).items():
        named = [_node(config, step, x).get("POSTENV") for x in setconds]
        for tool in dict.fromkeys(str(x) for x in section.get("TOOLS") or named if x):
            called = mp._set_tool_conditions(step, tool, setconds, config)
            if called:
                runs.append(Run(step, tool, setname, tuple(tuple(x) for x in called)))
    return runs


def post_mappers(config: dict, step: str) -> list:
    """the mappers a post-processing step is generated for, ``[None]`` without one

    The step runs once per tool of MAPPING.TOOLS, and SEQUENCING of MAPPING can
    be set in the entry of a mapper. DTU quantifies from the FASTQ files and
    takes nothing from MAPPING. CIRCS and FUSIONS are left out of the
    combinations without their mapper: an empty list if MAPPING does not run it.
    """
    mapping = config.get("MAPPING")
    tools = mapping.get("TOOLS") if mu.dict_inst(mapping) else None
    mappers = [str(x) for x in tools] if mu.dict_inst(tools) else []
    needed = {"CIRCS": "bwa", "FUSIONS": "star"}.get(step)
    if needed and "MAPPING" in mp.workflow_steps(config):
        return [x for x in mappers if x == needed]
    return mappers if mappers and step != "DTU" else [None]


ENGINES = {"smk": "Snakemake", "nf": "Nextflow"}
# every key of a condition
ALL = "*"
LAYOUT = ("paired", "stranded")
RAWLAYOUT = ("rawpaired", "rawstranded")
_FIELDS = LAYOUT + RAWLAYOUT + ("ip",)
_INDEX = ("decoy", "index")
# The words for the strandedness in SEQUENCING and what they mean: fr and rf of RSeQC, the
# library types of salmon for paired-end and single-end reads, and ff of hisat2 (--ff).
# strand_words says which of them a tool knows
STRANDS = {
    "fr": "fr", "rf": "rf", "unstranded": "", "ff": "ff",
    "ISF": "fr", "ISR": "rf", "IU": "", "SF": "fr", "SR": "rf", "U": "",
}
# tools before the post-processing that read the strandedness, star and rustar of single cells
STRANDED_TOOLS = {"QC": ("rustqc",), "MAPPING": ("hisat2", "salmonalign", "star", "rustar")}
# tools that read of the strandedness only whether the reads are flipped
_FLIPPING = ("ucsc", "peaks", "piranha", "scyphy")
# COUNTTOOL of a step without one in OPTIONS
_COUNTTOOL = {"DE": "featureCounts", "DEU": "featureCounts", "DAS": "featureCounts", "DTU": "salmon"}
# what the templates take for another option without a value, where that is not nothing
_DEFAULTS = {
    ("simpleaf", "INDEX"): "--ref-type spliced+unspliced",
    ("simpleaf", "QUANT"): "--chemistry 10xv3 --resolution cr-like --expected-ori fw --unfiltered-pl",
    ("alevinfry", "PERMIT"): "--unfiltered-pl",
    ("dexseq", "DTU_IMPORT"): "no",
    ("drimseq", "DTU_IMPORT"): "no",
}


def _row(smk=(), nf=(), unread=(), index=()) -> dict:
    """a row of TOOL_KEYS, index: what of _INDEX the tool reads, most tools read neither"""
    unread = tuple(unread) + tuple(x for x in _INDEX if x not in index)
    return {"smk": tuple(smk), "nf": tuple(nf), "unread": unread}


_QUANT = ("options.QUANT",)
_UCSC = ("options.UCSC", "options.TRACKS")
_CLIP = ("options.FINDPEAKS", "options.PREPROCESS")
# tools that count with featureCounts or quantify for a model of all samples
_MODEL = _row(smk=_QUANT, unread=RAWLAYOUT + ("ip",))
_DTU = _row(smk=_QUANT, unread=RAWLAYOUT + ("ip",), index=_INDEX)
# the MACS chain resolves layout and options per sample, but not all: CONSENSUS and the
# options of the QC plots (mp.PEAK_RUN_OPTIONS) are one value per run. Conditions that
# differ there are stopped by the checks of PEAKS (mp.check_peak_options), not by this row
_MACS = _row(smk=(ALL,), nf=(ALL,))
_CLIPCALLER = _row(smk=_CLIP, unread=LAYOUT + ("rawpaired",))

# What the templates of a tool do with the keys of a condition, per step and tool.
# The keys are those of a condition in the map of resolve_run ("paired", "stranded",
# "rawpaired", "rawstranded", "ip", "options.<KEY>") and those of the run ("annotation",
# "features", "decoy", "index").
#   "smk", "nf": the keys the templates of that engine resolve per sample (ALL: every
#                key). Conditions of a run can differ in them.
#   "unread":    the keys the tool does not read in any engine. They are not compared.
# Every other key, also every key of OPTIONS that is not named, is taken once per run:
# the conditions of a run have to agree in it. A tool without a row has no key per
# sample and none that is unread, so a template that is new or forgotten here is
# refused on a mix instead of being silently wrong. REFERENCE is once for every tool.
# tool_keys adds what depends on the options of a run.
TOOL_KEYS = {
    "COUNTING": {
        # featureCounts with the layout of the step, the FASTQ counts with that of SETTINGS
        "countreads": _row(smk=_QUANT, unread=("rawstranded", "ip")),
        "salmon": _row(smk=_QUANT, unread=LAYOUT + ("ip", "features"), index=_INDEX),
        "kallisto": _row(smk=_QUANT, unread=LAYOUT + ("ip", "features"), index=_INDEX),
        "simpleaf": _row(
            smk=_QUANT, unread=LAYOUT + ("rawstranded", "ip", "features"), index=("index",)
        ),
        # counts the RAD file of the mapper
        "alevinfry": _row(
            smk=_QUANT + ("options.PERMIT",), unread=LAYOUT + RAWLAYOUT + ("ip", "features")
        ),
        "oarfish": _row(smk=_QUANT, unread=LAYOUT + RAWLAYOUT + ("ip", "features")),
    },
    # ucsc.nf gets the options of the condition of a sample in TRACKMETA
    "TRACKS": {"ucsc": _row(smk=_UCSC, nf=_UCSC, unread=RAWLAYOUT + ("ip", "annotation"))},
    "PEAKS": {
        # an ANNOTATION in PEAKS for one condition has the peaks of all annotated: no
        # difference here if it is the one of SETTINGS
        "macs2": _MACS,
        "macs3": _MACS,
        # the strandedness of SETTINGS picks the rule that makes the BED, IP the protocol
        "peaks": _CLIPCALLER,
        "piranha": _CLIPCALLER,
        "scyphy": _row(smk=_CLIP + ("options.SOFTCLIP",), unread=LAYOUT + ("rawpaired",)),
    },
    "DE": {"deseq2": _MODEL, "edger": _MODEL},
    "DEU": {"dexseq": _MODEL, "edger": _MODEL},
    "DAS": {"diego": _MODEL, "edger": _MODEL},
    "DTU": {
        "dexseq": _DTU,
        "drimseq": _DTU,
        "spit": _row(
            smk=_QUANT, unread=RAWLAYOUT + ("ip", "options.DTU_IMPORT"), index=_INDEX
        ),
    },
    "CIRCS": {"ciri2": _row(smk=("options.CIRC",), unread=LAYOUT + RAWLAYOUT + ("ip",))},
    "FUSIONS": {
        "starfusion": _row(smk=("options.FUSION",), unread=LAYOUT + ("rawstranded", "ip"))
    },
}


def _on_peaks(config: dict, run: Run) -> bool:
    """True for DE that counts on the consensus peaks of a PEAKS run"""
    return run.step == "DE" and mp.de_counton(config) == "peaks"


def tool_keys(config: dict, run: Run, engine: str, cond: dict) -> tuple:
    """the keys a run resolves per sample and those it does not read, two sets

    The row of the tool in TOOL_KEYS and what depends on the options of the
    conditions, ``cond`` of resolve_conditions.
    """
    if engine not in ENGINES:
        raise ValueError(f"engine has to be one of {', '.join(ENGINES)}, got {engine!r}")
    row = TOOL_KEYS.get(run.step, {}).get(run.tool) or _row(index=_INDEX)
    per_sample, unread = set(row[engine]), set(row["unread"])
    options = [x["options"] for x in cond.values()]
    if _on_peaks(config, run):
        # the layout is that of the PEAKS run, and both engines read QUANT per sample
        per_sample.update(LAYOUT + _QUANT)
        unread.add("annotation")
    elif run.step in _COUNTTOOL and all(
        x.get("COUNTTOOL") not in (None, _COUNTTOOL[run.step]) for x in options
    ):
        # the tools for long reads count the BAM files whatever the library is
        unread.update(LAYOUT + _INDEX)
        if run.step == "DTU":
            unread.update(("options.INDEX", "options.TERMINUS"))
    elif run.step == "DTU":
        unread.add("options.DTU_IMPORT")
    if (run.step, run.tool) == ("COUNTING", "salmon") and all(
        mp.salmon_bam({"OPTIONS": x}) for x in options
    ):
        unread.update(RAWLAYOUT + _INDEX + ("options.INDEX",))
    if (run.step, run.tool) == ("FUSIONS", "starfusion") and not any(
        _effective(run, engine, "options.FASTQ", x.get("FASTQ")) for x in options
    ):
        unread.add("rawpaired")
    if (run.step, run.tool) == ("TRACKS", "ucsc") and not any(
        STRANDS.get(x["stranded"]) == "rf" for x in cond.values()
    ):
        unread.add("paired")  # read to flip the reads of an rf library by mate
    return per_sample, unread


def _node(config: dict, section: str, keys) -> dict:
    """the dict below the keys in a section of the config, {} if there is none"""
    node = config.get(section)
    for key in keys:
        node = node.get(key) if mu.dict_inst(node) else None
    return node if mu.dict_inst(node) else {}


def _options(config: dict, step: str, condition, tool) -> dict:
    """OPTIONS of the entry of a tool for a condition as mp.tool_params returns them, {} without"""
    options = _node(config, step, list(condition) + [tool]).get("OPTIONS")
    if not mu.dict_inst(options):
        return {}
    counts = step in mp.COUNT_STAGES
    return dict(mp.normalize_count_options(options, quiet=True) if counts else options)


def _ip(config: dict, condition) -> str:
    """IP of a condition: SETTINGS, then the level of the condition in PEAKS, '' without"""
    for section in ("SETTINGS", "PEAKS"):
        value = _node(config, section, condition).get("IP")
        if value:
            return str(value)
    return ""


def _condition(config: dict, run: Run, condition, mapper) -> dict:
    """what a run takes for one of its conditions, see resolve_run for the keys"""
    step, tool = run.step, run.tool
    if _on_peaks(config, run):
        # the BAM files of the PEAKS run are counted: single-end or paired-end
        # is what PEAKS resolves for the condition, not what DE says
        step, tool = "PEAKS", mp.resolve_peak_env(config)
    paired, stranded = mp.step_layout(config, step, condition, tool, mapper)
    rawpaired, rawstranded = mp._settings_layout(config, condition)
    return {
        "paired": paired or "",
        "stranded": stranded or "",
        "rawpaired": rawpaired or "",
        "rawstranded": rawstranded or "",
        "ip": _ip(config, condition),
        "options": _options(config, run.step, condition, run.tool),
    }


def resolve_conditions(config: dict, run: Run, mapper: str = None) -> dict:
    """what a run takes for each of its conditions: ``cond`` of resolve_run

    Without the comparison of the values the run takes once, so also for a
    run that resolve_run refuses for a difference.
    """
    return {condition_name(x): _condition(config, run, x, mapper) for x in run.conditions}


def _compared(config: dict, run: Run) -> list:
    """the conditions whose values a run uses

    DE takes none from a condition that has no sample to count: the samples in
    DE.EXCLUDE and, on consensus peaks, the controls of the peak calling are
    left out. The first condition of a run always counts in gene mode, the
    generators read from it what they take once. The samples are those of
    SETTINGS, no FASTQ file is looked for.
    """
    if run.step != "DE":
        return list(run.conditions)
    controls, first = set(), run.conditions[:1]
    if _on_peaks(config, run):
        names = mp.check_set_names(config) if run.setname else {}
        called = mp._de_peak_called(
            config,
            mp.resolve_peak_env(config),
            mp._settings_samples,
            [list(x) for x, name in names.items() if name == run.setname] or None,
        )
        pool = mp._settings_samples(config, mp.sequencing_keysets(config), "PEAKS")
        controls = {mp.resolve_peak_control(x, config, pool, quiet=True) for x in called}
        first = ()
    return [
        x
        for x in run.conditions
        if x in first or set(mp._settings_samples(config, [x], "DE")) - controls
    ]


def _features(config: dict, condition):
    """FEATURES of COUNTING: the level of the step, without it that of the condition

    The generators do not find the one of a condition yet, create_subworkflow
    looks for it in a nested dict: such a run gets no FEATURES today.
    """
    return (
        _node(config, "COUNTING", ()).get("FEATURES")
        or _node(config, "COUNTING", condition).get("FEATURES")
        or None
    )


def _decoy(config: dict, run: Run, condition):
    """DECOY of the entry of the tool, else of the condition, of the step or of SETTINGS for the tool"""
    value, _ = mp._step_level(
        config, run.step, condition, run.tool, "DECOY", ("tool", "condition", "step")
    )
    if value and not mu.dict_inst(value):
        return value
    return _node(config, "SETTINGS", list(condition) + ["DECOY"]).get(run.tool)


def _once(config: dict, run: Run, cond: dict, engine: str, compared: list) -> dict:
    """{key: {condition: value}} of what the run takes once, for the conditions of _compared"""
    compared = {condition_name(x): x for x in compared}
    per_sample, unread = tool_keys(config, run, engine, {k: cond[k] for k in compared})
    values = dict()
    for name, condition in compared.items():
        ref, anno = mp.step_reference(config, run.step, condition, run.tool)
        got = {"reference": ref, "annotation": anno}
        got["decoy"] = _decoy(config, run, condition)
        got["index"] = mp.step_index(config, run.step, condition, run.tool)[0]
        if run.step == "COUNTING":
            got["features"] = _features(config, condition)
        if ALL not in per_sample:
            got.update({k: cond[name][k] for k in _FIELDS})
            got.update({"options." + k: v for k, v in cond[name]["options"].items()})
        for key, value in got.items():
            if key not in per_sample and key not in unread:
                values.setdefault(key, dict())[name] = value
    # a key of OPTIONS that only some conditions set: the others have no value
    return {k: {x: v.get(x) for x in compared} for k, v in values.items()}


def _differing(run: Run, engine: str, once: dict) -> dict:
    """the keys of _once in which the conditions differ"""
    return {
        k: v
        for k, v in once.items()
        if len({_effective(run, engine, k, x) for x in v.values()}) > 1
    }


def _effective(run: Run, engine: str, key: str, value):
    """a value as the tool sees it, for the comparison only: what gives the same commands is equal

    An option without a value is the default of the tool, whether the key is
    missing or empty, and white space in an option is collapsed. Snakemake
    tells missing from empty in two options: INDEX of simpleaf (empty: not
    the default) and TERMINUS (empty: terminus runs). Words of the strandedness
    with one meaning are equal: one that the tool does not know stops before
    (_strand_problems), and so does an empty COUNTTOOL (_entry_problems).
    """
    if key in ("stranded", "rawstranded"):
        value = STRANDS.get(value, value)
        return value == "rf" if run.tool in _FLIPPING else value
    if key == "ip" and run.tool in _FLIPPING:
        # the protocols with a rule of their own, scyphy has one for iCLIP and CLIP
        value = "iCLIP" if (run.tool, value) == ("scyphy", "CLIP") else value
        return value if value in ("iCLIP", "revCLIP") else None
    if not key.startswith("options."):
        return json.dumps(value or None, sort_keys=True)
    key = key.split(".", 1)[1]
    text = " ".join(str("" if value is None else value).split())
    if key == "FASTQ":
        return text.lower() in ("1", "true", "yes")
    if key == "BAM":
        text = text.lower()
    empty = key == "TERMINUS" or (run.tool, key) == ("simpleaf", "INDEX")
    if text or (empty and engine == "smk" and value is not None):
        return text
    return _COUNTTOOL.get(run.step) if key == "COUNTTOOL" else _DEFAULTS.get((run.tool, key))


_KEY_NAMES = {
    "paired": "the read layout",
    "stranded": "the strandedness",
    "rawpaired": "the read layout of SETTINGS",
    "rawstranded": "the strandedness of SETTINGS",
    "ip": "IP",
    "reference": "REFERENCE",
    "annotation": "ANNOTATION",
    "features": "FEATURES",
    "decoy": "DECOY",
    "index": "INDEX",
}


def _shown(key: str, value) -> str:
    """a value as the messages write it"""
    if value is None:
        return "not set"
    if value == "":
        return "unstranded" if key.endswith("stranded") else "''"
    return value if isinstance(value, str) else json.dumps(value, sort_keys=True)


def _advice(config: dict, run: Run, mapper: str, engine: str, differing: dict) -> str:
    """what to do about conditions that differ

    Conditions in different sets are never analysed together, in no step. So
    SET is no way out if a set would lack a group that a comparison needs, and
    to leave conditions out of the step is none if a single group remains.
    What SEQUENCING says about a library is only to be changed if it is wrong.
    One SEQUENCING for all is no way out for the tools that always separate the
    strands: they take unstranded as fr, which swaps the strands of rf.
    """
    alike, lacks, out = dict(), list(), f"take the entries of the others out of {run.step}"
    for condition in run.conditions:
        name = condition_name(condition)
        found = [_effective(run, engine, k, v[name]) for k, v in differing.items() if name in v]
        if found:
            alike.setdefault(str(found), list()).append(condition)
    for step in [x for x in mp.REPLICATE_STEPS if x in mp.workflow_steps(config)]:
        parts = [set(_groups(config, step, x)) for x in alike.values()]
        every = set().union(*parts)
        sides = mp.comparison_sides(config[step].get("COMPARABLE"), ())
        split = [
            name
            for name, pair in sides.items()
            if any(x and every.intersection(sum(pair, [])) - x for x in parts)
        ]
        if split:
            lacks.append(f"the groups of every comparison of {step} ({', '.join(split)})")
        elif not sides and len(every) > 1 and any(len(x) == 1 for x in parts):
            lacks.append(f"two groups to compare in {step}")
        if step == run.step and max(map(len, parts)) == 1:
            out = None
        elif step == run.step and split:
            out += ", and out of COMPARABLE the groups that only they have"
    no_set = f" A SET of their own does not help, every set needs {lacks[0]}." if lacks else ""
    own_set = "a SET of their own in SETTINGS if they are not to be analysed together"
    library = set(differing).intersection(_FIELDS)
    if not library:
        return f"Please give them equal values{'' if lacks else ', or ' + own_set}.{no_set}"
    ways = [] if lacks else [f"give them {own_set}"]
    if library == {"stranded"} and run.tool not in _FLIPPING:
        name = next(iter(differing["stranded"]))
        paired = resolve_conditions(config, run, mapper)[name]["paired"] or "single"
        ways.append(
            f"give all of them the same SEQUENCING in {run.step} ('{paired},unstranded' takes them "
            + "without strand)"
            + ("" if set(differing) == library else " and equal values of the rest")
        )
    if out:
        ways.append(f"analyse only those that are alike: {out}")
    return (
        "If the libraries are the same, please give them equal values. If not, "
        + (", or ".join(ways) or f"{run.step} cannot analyse them in one run")
        + f".{no_set}"
    )


def _groups(config: dict, step: str, conditions) -> dict:
    """{group: its conditions} of the samples a step counts, {} if none has an entry in the step"""
    ret = dict()
    for condition in conditions:
        if mp._step_has_entry(config, step, condition):
            samples = mp._settings_samples(config, [condition], step)
            for group in filter(None, mp.peak_groups(samples, config)):
                ret.setdefault(group, dict())[condition_name(condition)] = None
    return ret


def _refusals(config: dict, run: Run, engine: str, compared: list) -> list:
    """a message per difference between the conditions of a run, with {tools} for the tool

    The mapper is named only if the runs of the mappers do not all differ in the same.
    """

    def differing(mapper, engine):
        cond = resolve_conditions(config, run, mapper)
        return _differing(run, engine, _once(config, run, cond, engine, compared))

    found = {x: differing(x, engine) for x in post_mappers(config, run.step) or [None]}
    first = next(iter(found))
    several = any(x != found[first] for x in found.values())
    other = next(x for x in ENGINES if x != engine)
    ret = list()
    for mapper, keys in found.items() if several else [(first, found[first])]:
        if not keys:
            continue
        parts = list()
        for key, values in keys.items():
            seen = dict()
            for name, value in values.items():
                seen.setdefault(_shown(key, value), list()).append(name)
            detail = "; ".join(f"{', '.join(names)}: {shown}" for shown, names in seen.items())
            parts.append(f"{_KEY_NAMES.get(key, key.replace('options.', 'OPTIONS.'))} ({detail})")
        ret.append(
            f"{run.step}: {mp._set_label(run.setname)} "
            + ("differ" if run.setname is None else "mixes conditions that differ")
            + f" in {' and in '.join(parts)}"
            + (f" with the mapper {mapper}" if several else "")
            + ". A run of {tools} takes "
            + ("this value" if len(parts) == 1 else "these values")
            + " once for all its conditions"
            + (
                f" under {ENGINES[engine]}, not under {ENGINES[other]}. "
                if not differing(mapper, other)
                else ". "
            )
            + _advice(config, run, mapper, engine, keys)
        )
    return ret


def resolve_run(config: dict, run: Run, mapper: str = None, engine: str = "smk") -> dict:
    """what one post-processing run takes, as a whole and for each of its conditions

    Parameters
    ----------
    config : dict
        the whole config: the sub-config of a run holds values of one
        condition at the level of the step
    run : Run
        a run of post_runs
    mapper : str, optional
        the mapper of the combination the run is generated for (post_mappers),
        SEQUENCING of MAPPING is read from its entry. Without it see
        mp.mapping_sequencing
    engine : str
        'smk' or 'nf': what a run takes once depends on the templates of the
        engine (TOOL_KEYS)

    Returns
    -------
    dict
        ``run``: what the conditions agree in, each key only where the tool
        reads it: ``reference``, ``annotation`` (mp.step_reference, not made
        absolute), ``features``, ``decoy``, ``index`` and ``options``, the
        keys of OPTIONS the tool takes once as the first condition that sets a
        key writes them. The values are those of Snakemake. Nextflow
        (nf_fetch_params) still takes another one in two cases: for CIRCS and
        FUSIONS it ignores REFERENCE in the entry of the tool, and with an
        empty GTF next to a GFF in SETTINGS a step other than PEAKS gets no
        annotation.

        ``cond``: per condition (condition_name) ``paired`` and ``stranded``
        of the step (mp.step_layout), ``rawpaired`` and ``rawstranded`` of
        SETTINGS, the layout of the FASTQ files ('' for not stranded), ``ip``
        and ``options``, all OPTIONS of the entry of the tool.

    Raises
    ------
    ConfigError
        if the conditions the run uses (_compared) differ in a key that the
        tool takes once, naming step, tool, keys, conditions and values
    """
    cond, compared = resolve_conditions(config, run, mapper), _compared(config, run)
    once = _once(config, run, cond, engine, compared)
    if _differing(run, engine, once):
        found = _refusals(config, run, engine, compared)
        raise mu.ConfigError("\n".join(found).replace("{tools}", run.tool))
    # as written by the first condition that sets the key
    once = {k: max(v.values(), key=lambda x: (x is not None, bool(x))) for k, v in once.items()}
    keys = ("reference", "annotation", "features") + _INDEX
    whole = {k: once[k] for k in keys if k in once}
    whole["options"] = {
        k.split(".", 1)[1]: v for k, v in once.items() if k.startswith("options.")
    }
    return {"run": whole, "cond": cond}


def strand_words(step: str, tool: str, engine: str, paired: str) -> tuple:
    """the words for the strandedness a tool knows next to fr, rf and unstranded (STRANDS)

    Those its template compares with, for paired-end or for other reads.
    """
    if step == "DTU" or tool in ("salmon", "salmonalign"):
        return ("ISF", "ISR", "IU") if paired == "paired" else ("SF", "SR", "U")
    if tool == "kallisto":
        return ("ISF", "ISR", "SF", "SR")
    if tool == "hisat2":
        return ("ff",) if paired == "paired" else ()
    if tool in _FLIPPING or engine == "nf" and step in ("COUNTING", "DE", "DEU", "DAS"):
        return ("ISF", "ISR")
    return ()


def _sequencing_problems(config: dict) -> list:
    """every SEQUENCING that is no text or has a strandedness no tool knows, with its place"""
    problems = list()

    def walk(node, path):
        for key, value in node.items():
            where = f"{path}.{key}"
            if mu.dict_inst(value):
                walk(value, where)
            elif key == "SEQUENCING" and value and not isinstance(value, str):
                problems.append(f"{where} has to be text, e.g. 'paired,rf', got {value!r}")
            elif key == "SEQUENCING" and value:
                word = (value.split(",") + [""])[1]
                if word and word not in STRANDS:
                    problems.append(
                        f"{where} is {value!r}: the strandedness {word!r} is none of "
                        + f"{', '.join(STRANDS)}"
                    )

    # MAPPING also if it is not in WORKFLOWS: the steps after it read its SEQUENCING
    for section in dict.fromkeys(["SETTINGS", "MAPPING"] + mp.workflow_steps(config)):
        if mu.dict_inst(config.get(section)):
            walk(config[section], section)
    return problems


def _tool_layouts(config: dict, step: str, tool: str) -> dict:
    """{condition: (paired, stranded)} for a tool of STRANDED_TOOLS, where it reads the strandedness"""
    layouts, used = dict(), tool in config[step].get("TOOLS", ())
    for condition in mp.sequencing_keysets(config) if used else []:
        if not mp._step_has_entry(config, step, condition):
            continue
        value = mp.step_sequencing(config, step, condition, tool)
        layout = mp.resolve_sequencing(value, *mp._settings_layout(config, condition))
        if tool not in ("star", "rustar") or layout[0] == "singlecell":
            layouts[condition_name(condition)] = layout
    return layouts


def _run_layouts(config: dict, run: Run, mapper: str, engine: str, compared: list) -> dict:
    """{condition: (paired, stranded)} a run takes from the conditions of _compared, {} if it reads no strandedness"""
    if _on_peaks(config, run) or run.step == "PEAKS" and run.tool in mp.DE_PEAK_TOOLS:
        return {}
    cond = resolve_conditions(config, run, mapper)
    _, unread = tool_keys(config, run, engine, cond)
    for paired, stranded in (LAYOUT, RAWLAYOUT):
        if stranded not in unread:
            names = [condition_name(x) for x in compared]
            return {x: (cond[x][paired], cond[x][stranded]) for x in names}
    return {}


def _strand_problems(step: str, engine: str, tool: str, layouts: dict) -> list:
    """the words for the strandedness in the layouts that a tool does not know"""
    other = next(x for x in ENGINES if x != engine)
    unknown = dict()

    def hint(word, paired):
        if word != "ff":
            return f", {STRANDS[word] or 'unstranded'} means the same."
        if tool == "hisat2":
            return "."
        if "stranded" in TOOL_KEYS.get(step, {}).get(tool, {}).get("unread", ()):
            return (
                ". Only hisat2 knows ff: {tools} reads SEQUENCING of SETTINGS, please set ff in "
                + "MAPPING only."
            )
        return (
            f". Only hisat2 knows ff: set SEQUENCING in {step} for this step, e.g. "
            + f"'{paired or 'single'},unstranded'."
        )

    for name, (paired, word) in layouts.items():
        known = ("fr", "rf") + strand_words(step, tool, engine, paired)
        if word and word not in known:
            where = f" under {ENGINES[engine]}" if word in strand_words(step, tool, other, paired) else ""
            turned = "single" if paired == "paired" else "paired"
            if word in strand_words(step, tool, engine, turned):
                where = f" for {'paired-end' if paired == 'paired' else 'single-end'} reads"
            unknown.setdefault((word, where, known), list()).append(name)
    return [
        f"{step}: the strandedness {word} in SEQUENCING of {', '.join(names)} is not known to "
        + "{tools}"
        + f"{where}. Known are {', '.join(known)} and unstranded"
        + hint(word, layouts[names[0]][0])
        for (word, where, known), names in unknown.items()
    ]


def _entry_problems(config: dict, run: Run, compared: list) -> list:
    """entries of a tool a run cannot start with: without OPTIONS, with an empty COUNTTOOL or an
    unknown BAM of salmon"""
    step, without, empty, unknown = run.step, list(), list(), dict()
    for condition in compared:
        options = _node(config, step, condition + (run.tool,)).get("OPTIONS")
        if not mu.dict_inst(options):
            without.append(condition_name(condition))
        elif step in _COUNTTOOL and not str(options.get("COUNTTOOL", "-") or "").strip():
            empty.append(condition_name(condition))
        elif (step, run.tool) == ("COUNTING", "salmon") and str(options.get("BAM") or "").strip():
            if not mp.salmon_bam({"OPTIONS": options}):
                unknown.setdefault(repr(options["BAM"]), list()).append(condition_name(condition))
    problems = [
        f"COUNTING: BAM in OPTIONS of salmon is {value} for {', '.join(names)}. Please set it to "
        + f"{' or '.join(mp.SALMON_BAM)}, what the BAM files are mapped to, or take it out to count "
        + "the reads."
        for value, names in unknown.items()
    ]
    if without and not (step == "PEAKS" and run.tool in mp.DE_PEAK_TOOLS):
        problems.append(
            f"{step}: {', '.join(without)} ha{'ve' if len(without) > 1 else 's'} no entry with "
            + "OPTIONS for {tools}. "
            + f"A tool of {step} runs for every condition with an entry in {step}. Please add "
            + 'it, "OPTIONS": {} takes the defaults.'
        )
    if empty:
        problems.append(
            f"{step}: COUNTTOOL in OPTIONS of "
            + "{tools}"
            + f" is empty for {', '.join(empty)}. Please name the tool that counts, or take the "
            + f"key out for the default, {_COUNTTOOL[step]}."
        )
    return problems


def _pre_runs(config: dict, step: str) -> list:
    """a Run per tool of a pre-processing step: each runs for all conditions with an entry in it"""
    conditions = mp.get_conditions(config) if step in mp.SUB_STEPS else ()
    conditions = tuple(tuple(x) for x in conditions if mp._step_has_entry(config, step, x))
    tools = _node(config, step, ("TOOLS",)) if conditions else ()
    return [Run(step, x, None, conditions) for x in tools]


def _tool_problems(config: dict, step: str) -> list:
    """tools in TOOLS of QC and DEDUP that cannot run together, or not without MAPPING"""
    tools = _node(config, step, ("TOOLS",))
    if step == "QC" and "fastqc" in tools and "rastqc" in tools:
        return ["QC: the results of fastqc and rastqc have the same names, a config can use only one of "
                "them. Please take the other one out of TOOLS of QC."]
    if step == "DEDUP" and "picard" in tools and "MAPPING" not in mp.workflow_steps(config):
        return ["DEDUP: picard reads the BAM files of MAPPING, which is not in WORKFLOWS. Please add "
                "MAPPING, or take picard out of TOOLS of DEDUP."]
    return []


def _unused_entries(config: dict, step: str) -> list:
    """a warning that names the tools conditions have an entry for, but that the step does not run"""
    unused, tools = dict(), _node(config, step, ("TOOLS",))
    for condition in mp.get_conditions(config) if step in mp.SUB_STEPS + mp.POST_STEPS else ():
        entry = _node(config, step, condition)
        run = (*tools, entry.get("POSTENV"))
        for tool, node in entry.items():
            if mu.dict_inst(node) and "OPTIONS" in node and tool not in run:
                unused.setdefault(tool, list()).append(condition_name(condition))
    if not unused:
        return []
    found = "; ".join(f"{tool} ({', '.join(names)})" for tool, names in unused.items())
    return [f"{step}: entries for tools that are not in TOOLS of {step} and do not run: {found}."]


def _library_warnings(config: dict, run: Run, compared: list) -> list:
    """comparisons between groups of other libraries: a run that can count them can not tell
    the difference between the libraries from that between the groups"""
    if run.step not in mp.REPLICATE_STEPS:
        return []
    groups = _groups(config, run.step, compared)
    sides = mp.comparison_sides(config[run.step].get("COMPARABLE"), groups)
    ret = list()
    for mapper in post_mappers(config, run.step):
        cond = resolve_conditions(config, run, mapper)
        for key in LAYOUT:
            values = {
                group: sorted({STRANDS.get(cond[x][key], cond[x][key]) for x in names})
                for group, names in groups.items()
            }
            names, named = list(), dict()
            for name, pair in sides.items():
                found = [{y for g in side for y in values.get(g, ())} for side in pair]
                if all(found) and any(x != found[0] for x in found):
                    names.append(name)
                    named.update({g: values[g] for g in sum(pair, []) if g in values})
            if names:
                detail = "; ".join(
                    f"{g}: {' and '.join(_shown(key, x) for x in v)}" for g, v in named.items()
                )
                ret.append(
                    f"{run.step}: {'in ' + mp._set_label(run.setname) + ' ' if run.setname else ''}"
                    + f"the groups of the comparison{'s' if len(names) > 1 else ''} "
                    + f"{', '.join(names)} differ in {_KEY_NAMES[key]} ({detail}). The run counts "
                    + "them, but what it finds between these groups can come from the libraries."
                )
    return ret


def check_runs(config: dict, engine: str) -> list:
    """what the conditions of a run need and have to share, before anything is generated

    Parameters
    ----------
    config : dict
        the whole config, after the checks of PEAKS and DE: the controls of the
        peak calling have to resolve
    engine : str
        'smk' or 'nf'

    Returns
    -------
    list
        the warnings that were logged: an entry for a tool the step does not run,
        and comparisons of groups that differ in read layout or strandedness, in
        a run that can count them

    Raises
    ------
    ConfigError
        one line per problem: conditions of a run that differ in what its tool
        takes once (TOOL_KEYS), a SEQUENCING that is no text or has a word the
        tool does not know, a condition without OPTIONS for a tool, an empty
        COUNTTOOL, an unknown BAM of salmon, tools of QC or DEDUP that cannot run
        (_tool_problems), and any other exception: a run that cannot be resolved
        would be generated with values nobody compared
    """
    logid = mp.scriptname + ".Resolve_check_runs: "
    problems = {x: dict() for x in _sequencing_problems(config)}  # message: its tools
    warnings = list()
    for step in [] if problems else dict.fromkeys(mp.workflow_steps(config)):
        tool, compared = None, dict()
        try:
            for tool in STRANDED_TOOLS.get(step, ()):
                layouts = _tool_layouts(config, step, tool)
                for text in _strand_problems(step, engine, tool, layouts):
                    problems.setdefault(text, dict())[tool] = None
            unfit = _tool_problems(config, step)
            problems.update((x, dict()) for x in unfit)
            for run in [] if unfit else _pre_runs(config, step):
                for text in _entry_problems(config, run, run.conditions):
                    problems.setdefault(text, dict())[run.tool] = None
            warnings += _unused_entries(config, step)
            mappers = post_mappers(config, step)
            for run in post_runs(config, step) if mappers else []:
                tool, key = run.tool, (run.setname, run.conditions)
                if key not in compared:  # the same for every tool of the step
                    compared[key] = _compared(config, run)
                found = _entry_problems(config, run, compared[key])
                for mapper in [] if found else mappers:
                    layouts = _run_layouts(config, run, mapper, engine, compared[key])
                    found += _strand_problems(step, engine, tool, layouts)
                found = found or _refusals(config, run, engine, compared[key])
                for text in found:
                    problems.setdefault(text, dict())[tool] = None
                if not found:
                    warnings += _library_warnings(config, run, compared[key])
        except mu.ConfigError as err:
            problems[str(err)] = dict()
        except Exception as err:
            mp.log.error(logid + tb.format_exc())
            problems[
                f"{step}{' with ' + tool if tool else ''}: what a run takes for its conditions "
                + f"cannot be resolved ({type(err).__name__}: {err}). Please check the entries of "
                + f"{step}, and report it to MONSDA if they are right."
            ] = dict()
    if problems:
        problems = [x.replace("{tools}", " or ".join(tools)) for x, tools in problems.items()]
        for text in problems:
            mp.log.error(logid + text)
        raise mu.ConfigError("\n".join(problems))
    warnings = list(dict.fromkeys(warnings))
    for text in warnings:
        mp.log.warning(logid + text)
    return warnings
