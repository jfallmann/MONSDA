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
