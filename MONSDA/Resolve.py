"""What a post-processing run takes for each of its conditions

A post-processing step is generated once per analysis set and tool (and once
per combination of pre-processing tools) for several conditions. ``post_runs``
lists these runs from the whole config, ``resolve_run`` says for one of them
what every condition gets and what the run takes once, and ``TOOL_KEYS`` which
of the two holds for a key, per tool and engine.
"""

import json
import os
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


def post_runs(config: dict, step: str, conditions: list = None) -> list:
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
    conditions : list, optional
        the conditions, by default all conditions with read data in the order
        the generators use (mp.get_conditions)

    Returns
    -------
    list
        Run tuples, empty for a step without a section in the config

    Raises
    ------
    ConfigError
        see mp.step_sets
    """
    section = config.get(step)
    if step not in mp.SET_STEPS or not mu.dict_inst(section):
        return []
    if conditions is None:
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
    takes nothing from MAPPING.
    """
    mapping = config.get("MAPPING")
    tools = mapping.get("TOOLS") if mu.dict_inst(mapping) else None
    mappers = [str(x) for x in tools] if mu.dict_inst(tools) else []
    return mappers if mappers and step != "DTU" else [None]


ENGINES = {"smk": "Snakemake", "nf": "Nextflow"}
# every key of a condition
ALL = "*"
LAYOUT = ("paired", "stranded")
RAWLAYOUT = ("rawpaired", "rawstranded")
_FIELDS = LAYOUT + RAWLAYOUT + ("ip",)
_INDEX = ("decoy", "index")
# tools that read of the strandedness only whether the reads are flipped, and the values that do
_FLIPPING = ("ucsc", "peaks", "piranha", "scyphy")
_FLIPPED = ("rf", "ISR")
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
        # the header of Snakemake looks for no INDEX for simpleaf, see _index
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
    """the keys a run resolves per sample and those it does not read

    The row of the tool in TOOL_KEYS and what depends on the options of the run:

    - DE, DEU and DAS read no layout when no condition counts with
      featureCounts, DTU no layout, DECOY, INDEX and TERMINUS when none
      counts with salmon. With salmon it reads no DTU_IMPORT.
    - salmon of COUNTING reads no layout and no index when it quantifies from
      the BAM files of the mapper (BAM in OPTIONS). Without TRIMMING in
      WORKFLOWS Snakemake takes salmon_trim.smk, which counts the FASTQ files
      whatever BAM says.
    - STAR-Fusion reads the layout of the FASTQ files in FASTQ mode only.
    - ucsc reads the read layout only for an rf library, to flip the reads by
      mate.
    - DE on consensus peaks takes the read layout per sample from the PEAKS
      run, in both engines also QUANT, and reads no annotation.

    Parameters
    ----------
    cond : dict
        the conditions of the run as resolve_run resolves them

    Returns
    -------
    tuple
        (keys per sample, keys that are not read), two sets
    """
    if engine not in ENGINES:
        raise ValueError(f"engine has to be one of {', '.join(ENGINES)}, got {engine!r}")
    row = TOOL_KEYS.get(run.step, {}).get(run.tool) or _row(index=_INDEX)
    per_sample, unread = set(row[engine]), set(row["unread"])
    options = [x["options"] for x in cond.values()]
    if _on_peaks(config, run):
        # DEPEAKS of Nextflow (nf_de_peaks) holds both per sample
        per_sample.update(LAYOUT + _QUANT)
        unread.add("annotation")
    elif run.step in _COUNTTOOL and all(
        x.get("COUNTTOOL") not in (None, "", _COUNTTOOL[run.step]) for x in options
    ):
        unread.update(LAYOUT + _INDEX)
        if run.step == "DTU":
            unread.update(("options.INDEX", "options.TERMINUS"))
    elif run.step == "DTU":
        unread.add("options.DTU_IMPORT")
    on_bam = engine == "nf" or "TRIMMING" in str(config.get("WORKFLOWS"))
    if (run.step, run.tool, on_bam) == ("COUNTING", "salmon", True) and all(
        str(x.get("BAM") or "").lower() in ("transcriptome", "genome") for x in options
    ):
        unread.update(RAWLAYOUT + _INDEX + ("options.INDEX",))
    if (run.step, run.tool) == ("FUSIONS", "starfusion") and not any(
        _effective(run, engine, "options.FASTQ", x.get("FASTQ")) for x in options
    ):
        unread.add("rawpaired")
    if (run.step, run.tool) == ("TRACKS", "ucsc") and not any(
        x["stranded"] in _FLIPPED for x in cond.values()
    ):
        unread.add("paired")
    return per_sample, unread


def _node(config: dict, section: str, keys) -> dict:
    """the dict below the keys in a section of the config, {} if there is none"""
    node = config.get(section)
    for key in keys:
        node = node.get(key) if mu.dict_inst(node) else None
    return node if mu.dict_inst(node) else {}


def _strand(value) -> str:
    """strandedness as the map holds it: '' for none, also when it is spelled 'unstranded'"""
    return "" if value in (None, "unstranded") else str(value)


def _options(config: dict, step: str, condition, tool) -> dict:
    """OPTIONS of the entry of a tool for a condition as mp.tool_params returns them, {} without"""
    options = _node(config, step, list(condition) + [tool]).get("OPTIONS")
    if not mu.dict_inst(options):
        return {}
    return dict(mp.normalize_count_options(options) if step in mp.COUNT_STAGES else options)


def _ip(config: dict, condition) -> str:
    """IP of a condition: SETTINGS, then the level of the condition in PEAKS, '' without"""
    for section in ("SETTINGS", "PEAKS"):
        value = _node(config, section, condition).get("IP")
        if value:
            return str(value)
    return ""


def featurecounts_args(paired: str, stranded: str, saf: bool = False) -> dict:
    """arguments of featureCounts for a library, the text both engines insert

    ``fc_paired`` counts the fragments of a paired-end library, ``fc_stranded``
    says on which strand of a feature its reads lie (fr and rf, or as salmon
    spells them ISF and ISR). ``saf``: the features are consensus peaks, a SAF
    file without strand.
    """
    strands = {"fr": "-s 1", "ISF": "-s 1", "rf": "-s 2", "ISR": "-s 2"}
    return {
        "fc_paired": "-p --countReadPairs" if paired == "paired" else "",
        "fc_stranded": "-s 0 -F SAF" if saf else strands.get(stranded, ""),
    }


def _counts_with_featurecounts(run: Run, options: dict) -> bool:
    """True if the run counts the reads of a condition with featureCounts"""
    if run.step == "COUNTING":
        return run.tool == "countreads"
    return (
        run.step in ("DE", "DEU", "DAS")
        and (options.get("COUNTTOOL") or "featureCounts") == "featureCounts"
    )


def _check_sequencing(config: dict, step: str, condition, tool) -> None:
    """ConfigError for a SEQUENCING that is no text: a list is read as none or as '['paired''"""
    tools = [tool] + post_mappers(config, step)
    for section in ("SETTINGS", "MAPPING", step):
        for keys in [(), tuple(condition)] + [(*condition, x) for x in tools]:
            value = _node(config, section, keys).get("SEQUENCING")
            if value and not isinstance(value, str):
                raise mu.ConfigError(
                    f"{section}: SEQUENCING of the condition {condition_name(condition)} "
                    + f"has to be text, e.g. 'paired,rf', got {value!r}"
                )


def _condition(config: dict, run: Run, condition, mapper) -> dict:
    """what a run takes for one of its conditions, see resolve_run for the keys"""
    step, tool = run.step, run.tool
    onpeaks = _on_peaks(config, run)
    if onpeaks:
        # the BAM files of the PEAKS run are counted: single-end or paired-end
        # is what PEAKS resolves for the condition, not what DE says
        step, tool = "PEAKS", mp.resolve_peak_env(config)
    _check_sequencing(config, step, condition, tool)
    paired, stranded = mp.step_layout(config, step, condition, tool, mapper)
    paired, stranded = paired or "", _strand(stranded)
    rawpaired, rawstranded = mp._settings_layout(config, condition)
    options = _options(config, run.step, condition, run.tool)
    args = {}
    if _counts_with_featurecounts(run, options):
        args = featurecounts_args(paired, stranded, saf=onpeaks)
    return {
        "paired": paired,
        "stranded": stranded,
        "rawpaired": rawpaired or "",
        "rawstranded": _strand(rawstranded),
        "ip": _ip(config, condition),
        "options": options,
        "args": args,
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
    """DECOY of the entry of the tool, else of the condition, else of SETTINGS for the tool"""
    value, _ = mp._step_level(
        config, run.step, condition, run.tool, "DECOY", ("tool", "condition")
    )
    if value and not mu.dict_inst(value):
        return value
    return _node(config, "SETTINGS", list(condition) + ["DECOY"]).get(run.tool)


def _index(config: dict, run: Run, condition, engine: str):
    """INDEX, a finished index: that of the condition in the step, else of SETTINGS

    As the generators look it up: for COUNTING Nextflow leaves the one of
    SETTINGS to the mapper, and Snakemake reads none for simpleaf.
    """
    sections = [run.step, "SETTINGS"]
    if run.step == "COUNTING" and engine == "nf":
        sections = [run.step]
    elif run.tool == "simpleaf":
        sections = []
    values = [_node(config, x, condition).get("INDEX") for x in sections]
    return next((x for x in values if x), None)


def _differing(run: Run, engine: str, once: dict) -> dict:
    """the keys of _once in which the conditions differ"""
    layouts = [x for k in ("paired", "rawpaired") for x in once.get(k, {}).values()]
    paired = all(x == "paired" for x in layouts)
    return {
        k: v
        for k, v in once.items()
        if len({_effective(run, engine, k, x, paired) for x in v.values()}) > 1
    }


def _once(config: dict, run: Run, cond: dict, engine: str) -> dict:
    """{key: {condition: value}} of what the run takes once, for the conditions it compares"""
    per_sample, unread = tool_keys(config, run, engine, cond)
    values = dict()
    compared = {condition_name(x): x for x in _compared(config, run)}
    for name, condition in compared.items():
        ref, anno = mp.step_reference(config, run.step, condition, run.tool)
        got = {"reference": ref, "annotation": anno}
        got["decoy"] = _decoy(config, run, condition)
        got["index"] = _index(config, run, condition, engine)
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


def _effective(run: Run, engine: str, key: str, value, paired: bool = False):
    """a value as the tool sees it, for the comparison only: what gives the same commands is equal

    An option without a value is the default of the tool, whether the key is
    missing or empty, and white space in an option is collapsed. Snakemake
    tells missing from empty in three options: INDEX of simpleaf (empty: not
    the default), TERMINUS (empty: terminus runs) and COUNTTOOL. An empty
    COUNTTOOL is the default here all the same: its templates look for a tool
    without a name then, also when all conditions agree.
    """
    if key in ("stranded", "rawstranded"):
        if run.tool in _FLIPPING:
            return value in _FLIPPED
        # ISF is fr and ISR is rf for salmon and kallisto, not for featureCounts under Snakemake
        if paired and (run.tool in ("salmon", "kallisto") or run.step == "DTU"):
            return {"ISF": "fr", "ISR": "rf"}.get(value, value)
        return value
    if key == "ip" and run.tool in _FLIPPING:
        # the protocols with a rule of their own, scyphy has one for iCLIP and CLIP
        value = "iCLIP" if (run.tool, value) == ("scyphy", "CLIP") else value
        return value if value in ("iCLIP", "revCLIP") else None
    if not key.startswith("options.") or isinstance(value, (dict, list)):
        return json.dumps(value or None, sort_keys=True)
    key = key.split(".", 1)[1]
    text = " ".join(str("" if value is None else value).split())
    if key == "FASTQ":
        return text.lower() in ("1", "true", "yes")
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


def _differences(run: Run, mapper, engine: str, differing: dict) -> str:
    """the message for the keys a run takes once and its conditions differ in"""
    parts = list()
    for key, values in differing.items():
        seen = dict()
        for name, value in values.items():
            if value is None:
                shown = "not set"
            elif value == "":
                shown = "unstranded" if key.endswith("stranded") else "''"
            else:
                shown = value if isinstance(value, str) else json.dumps(value, sort_keys=True)
            seen.setdefault(shown, list()).append(name)
        detail = "; ".join(f"{', '.join(names)}: {shown}" for shown, names in seen.items())
        parts.append(f"{_KEY_NAMES.get(key, key.replace('options.', 'OPTIONS.'))} ({detail})")
    return (
        f"{run.step}: {mp._set_label(run.setname)} "
        + ("differ" if run.setname is None else "mixes conditions that differ")
        + f" in {' and in '.join(parts)}"
        + (f" with the mapper {mapper}" if mapper else "")
        + f". {run.tool} takes "
        + ("this value" if len(parts) == 1 else "these values")
        + f" once for all conditions of a run under {ENGINES[engine]}."
    )


def resolve_run(config: dict, run: Run, mapper: str = None, engine: str = "smk") -> dict:
    """the resolved map of one post-processing run

    Always from the whole config: the sub-config of a run holds values of one
    condition at the level of the step. A sample has different values in
    different runs (SEQUENCING of a step or of the entry of a mapper), so the
    map is built per run.

    Parameters
    ----------
    config : dict
        the whole config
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
        ``run``: what holds for the whole run, written after all its
        conditions agree. ``reference`` and ``annotation`` (mp.step_reference,
        the values of the config, not made absolute; no ``annotation`` where
        the step reads none), ``features`` (COUNTING), ``decoy`` and ``index``
        (salmon, kallisto, simpleaf, DTU), each where the tool reads it, and
        ``options``, the keys of OPTIONS the tool takes once, as the first
        condition that sets a key writes it: an option without a value or with
        other white space is no difference.

        The values are those of Snakemake. Nextflow (nf_fetch_params) still
        takes another one in two cases: for CIRCS and FUSIONS it ignores
        REFERENCE in the entry of the tool, and with an empty GTF next to a
        GFF in SETTINGS a step other than PEAKS gets no annotation.

        ``cond``: per condition (condition_name)

        - ``paired``, ``stranded``: read layout and strandedness the step
          resolves (mp.step_layout: SEQUENCING of the entry of the tool, of
          the condition and of the level of the step, then of MAPPING for the
          mapper, then of SETTINGS). ``stranded`` is '' for none.
        - ``rawpaired``, ``rawstranded``: the same of SETTINGS alone, the
          layout of the FASTQ files.
        - ``ip``: IP of SETTINGS, else of the condition in PEAKS, '' without.
        - ``options``: OPTIONS of the entry of the tool for the condition.
        - ``args``: tool arguments derived from the values above, written
          here once for both engines. ``fc_paired`` and ``fc_stranded``
          (featurecounts_args) where the run counts the condition with
          featureCounts: countreads, and DE, DEU and DAS unless COUNTTOOL
          names another tool. DE on consensus peaks takes the read layout of
          the PEAKS run it counts on, and no strand.

        ``sample``: values of single samples, empty.

    Raises
    ------
    ConfigError
        if the conditions of the run differ in a key that the tool takes once
        (tool_keys), naming step, tool, keys, conditions and values, and for a
        SEQUENCING that is no text. What DE does not count is not compared,
        see _compared
    """
    cond = resolve_conditions(config, run, mapper)
    once = _once(config, run, cond, engine)
    differing = _differing(run, engine, once)
    if differing:
        # the mapper is named only if the runs of the mappers do not all differ in the same
        others = [resolve_conditions(config, run, x) for x in post_mappers(config, run.step)]
        others = [_differing(run, engine, _once(config, run, x, engine)) for x in others]
        mapper = None if all(x == differing for x in others) else mapper
        raise mu.ConfigError(_differences(run, mapper, engine, differing))
    # as written by the first condition that sets the key
    once = {k: max(v.values(), key=lambda x: (x is not None, bool(x))) for k, v in once.items()}
    keys = ("reference", "annotation", "features") + _INDEX
    whole = {k: once[k] for k in keys if k in once}
    whole["options"] = {
        k.split(".", 1)[1]: v for k, v in once.items() if k.startswith("options.")
    }
    return {"run": whole, "cond": cond, "sample": {}}
