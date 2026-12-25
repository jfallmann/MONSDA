"""What a post-processing run takes for each of its conditions

A post-processing step is generated once per analysis set and tool (and once
per combination of pre-processing tools) for several conditions. ``post_runs``
lists these runs from the whole config.
"""

import os
from typing import NamedTuple, Optional

import MONSDA.Params as mp
import MONSDA.Utils as mu


class Run(NamedTuple):
    """one run of a post-processing step: a tool over the conditions of an analysis set"""

    step: str
    tool: Optional[str]  # None for a step without TOOLS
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
    A tool that is left without a condition has no run.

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
    tools = [str(x) for x in (section.get("TOOLS") or {})] or [None]
    runs = []
    for setname, setconds in mp.step_sets(config, step, conditions).items():
        for tool in tools:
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
    says on which strand of a feature its reads lie. ``saf``: the features are
    consensus peaks, a SAF file without strand.
    """
    strand = "-s 0 -F SAF" if saf else {"fr": "-s 1", "rf": "-s 2"}.get(stranded, "")
    return {
        "fc_paired": "-p --countReadPairs" if paired == "paired" else "",
        "fc_stranded": strand,
    }


def _counts_with_featurecounts(run: Run, options: dict) -> bool:
    """True if the run counts the reads of a condition with featureCounts"""
    if run.step == "COUNTING":
        return run.tool == "countreads"
    return (
        run.step in ("DE", "DEU", "DAS")
        and options.get("COUNTTOOL", "featureCounts") == "featureCounts"
    )


def _condition(config: dict, run: Run, condition, mapper) -> dict:
    """what a run takes for one of its conditions, see resolve_run"""
    step, tool = run.step, run.tool
    onpeaks = step == "DE" and mp.de_counton(config) == "peaks"
    if onpeaks:
        # the BAM files of the PEAKS run are counted: single-end or paired-end
        # is what PEAKS resolves for the condition, not what DE says
        step, tool = "PEAKS", mp.resolve_peak_env(config)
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


def resolve_run(config: dict, run: Run, mapper: str = None) -> dict:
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

    Returns
    -------
    dict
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

        ``run`` and ``sample``: empty.
    """
    cond = {condition_name(x): _condition(config, run, x, mapper) for x in run.conditions}
    return {"run": {}, "cond": cond, "sample": {}}
