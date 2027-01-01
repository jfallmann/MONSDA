# Workflows.py ---

# Code:
# import os, sys, inspect
# # realpath() will make your script run, even if you symlink it :)
# cmd_folder = os.path.dirname(os.path.realpath(os.path.abspath( inspect.getfile( inspect.currentframe() )) ))
# if cmd_folder not in sys.path:
#     sys.path.insert(0, cmd_folder)

#
# # Use this if you want to include modules from a subfolder
# cmd_subfolder = os.path.join(os.path.dirname(os.path.realpath(os.path.abspath( inspect.getfile( inspect.currentframe() )) )),"lib")
# if cmd_subfolder not in sys.path:
#     sys.path.insert(0, cmd_subfolder)
#
# # Info:
# # cmd_folder = os.path.dirname(os.path.abspath(__file__)) # DO NOT USE __file__ !!!
# # __file__ fails if the script is called in different ways on Windows.
# # __file__ fails if someone does os.chdir() before.
# # sys.argv[0] also fails, because it doesn't not always contain the path.

import collections
import copy
import glob
import inspect
import itertools
import json
import logging
import os
import re
import shlex
import shutil
import subprocess
import sys
import traceback as tb
from collections import OrderedDict

from packaging.version import parse as parse_version
from snakemake.common.configfile import load_configfile

import MONSDA.Demux as mdx
import MONSDA.Params as mp
import MONSDA.Utils as mu
from MONSDA.Containers import normalize_container_version
from MONSDA.extras.DAP import dap_jobs
from MONSDA.extras.PostDE import prepare_postde
from MONSDA.Utils import check_run as check_run
from MONSDA.Utils import dump_if_different, write_if_different

try:
    pythonversion = f"python{str(sys.version_info.major)}.{str(sys.version_info.minor)}"
    installpath = os.path.dirname(__file__).replace(
        os.sep.join(["lib", pythonversion, "site-packages", "MONSDA"]), "share"
    )
except Exception:
    installpath = os.getcwd()

workflowpath = os.path.join(installpath, "MONSDA", "workflows")
envpath = os.path.join(installpath, "MONSDA", "envs") + os.sep
binpath = os.path.join(installpath, "MONSDA", "scripts")
condapath = re.compile(r'conda:\s+"')
logfix = re.compile(r'loglevel="INFO"')

# Alignment format a mapper writes. Everything not listed here emits SAM and
# goes through the sam2bam postprocessing in mapping.smk/mapping.nf.
MAPPER_OUTPUT_FORMAT = {
    "piscem": "rad",
}
# Formats that are not SAM, so sam2bam and the SAM based postprocessing do not
# apply. 'rad' has no BAM equivalent at all, 'cram' is written by the mapper.
NON_SAM_FORMATS = ("rad", "cram")


def mapper_output_format(tool: str) -> str:
    """Alignment format written by a mapper, 'sam' unless registered otherwise."""
    return MAPPER_OUTPUT_FORMAT.get(str(tool), "sam")


def needs_postmapping(tool: str) -> bool:
    """True if the mapper output has to be converted/sorted by mapping.smk|nf."""
    return mapper_output_format(tool) not in NON_SAM_FORMATS


def nf_rad_multiqc_input(flowlist: list[str]) -> str:
    channels = [
        f"{step}.out.qc"
        for step in ("QC_RAW", "QC_TRIMMING")
        if step in flowlist
    ]
    channels.append("MAPPING.out.logs")
    expression = channels[0]
    for channel in channels[1:]:
        expression += f".concat({channel})"
    return expression


def maps_single_cell(config: dict, tool: str) -> bool:
    """True if the mapper is configured for single-cell reads.

    piscem only runs 'map-sc' when the user supplies a read --geometry, bulk
    libraries use 'map-bulk'. The two write their output differently, so the
    targets in themall depend on it.
    """
    if config is None:
        return False
    return any(
        "--geometry" in str(opts.get("MAP", ""))
        for opts in mu.collect_tool_options(config, tool)
    )


def mapping_targets(tool: str, dedup: bool = False, config: dict = None) -> str:
    """Final MAPPED/ targets of a mapper, as an expand() call for themall."""
    mapfmt = mapper_output_format(tool)
    if mapfmt == "rad":
        if maps_single_cell(config, tool):  # map-sc writes into a directory
            return 'expand("MAPPED/{combo}/{file}/map.rad", combo=combo, file=samplecond(SAMPLES, config))'
        # map-bulk treats -o as a file stem
        return 'expand("MAPPED/{combo}/{file}.rad", combo=combo, file=samplecond(SAMPLES, config))'
    suffix = "_dedup." + mapfmt if dedup else "." + mapfmt
    if mapfmt == "sam":  # sam is converted to bam by sam2bam
        suffix = "_dedup.bam" if dedup else ".bam"
    return (
        'expand("MAPPED/{combo}/{file}_mapped_{type}'
        + suffix
        + '", combo=combo, file=samplecond(SAMPLES, config), type=["sorted", "sorted_unique"])'
    )


# Matches oras:// NOT already followed by a registry host (i.e. followed directly by a
# Docker Hub namespace like "jfallmann/" without dots before the first slash)
oraspath = re.compile(r'oras://(?![\w.-]+\.[\w.-]+/)')
oras_registry = "ghcr.io"
oras_default_namespace = "jfallmann/monsda"
oras_namespace = oras_default_namespace


def _version_oras_containers(content: str, version: str = None) -> str:
    """Append the MONSDA version to each generated ORAS container reference."""
    tag = normalize_container_version(version)
    lines = list()
    for line in content.splitlines(keepends=True):
        body = line.rstrip("\r\n")
        ending = line[len(body):]
        if "container" in body and "oras://" in body and f'-{tag}"' not in body:
            body += f'+"-{tag}"'
        lines.append(body + ending)
    return "".join(lines)


def set_oras_registry(registry: str):
    """Set the ORAS registry used for container image URIs."""
    global oras_registry
    oras_registry = registry.strip().rstrip("/")


def set_oras_namespace(namespace: str):
    """Set the ORAS namespace/repository used for container image URIs."""
    global oras_namespace
    oras_namespace = namespace.strip().strip("/")


def _rewrite_oras(content: str) -> str:
    """Version ORAS images and apply the configured namespace and registry."""
    content = _version_oras_containers(content)
    if oras_namespace != oras_default_namespace:
        content = content.replace(
            "oras://" + oras_default_namespace, "oras://" + oras_namespace
        )
    return re.sub(oraspath, "oras://" + oras_registry + "/", content)


def _fix_oras(line: str) -> str:
    """Insert oras_registry into unqualified oras:// URIs."""
    return _rewrite_oras(line)


_NF_KW = ("def ", "process", "workflow", "include", "params", "nextflow")

_NF_PFX = "g"


def _nf_is_channel(rhs_list):
    return any("Channel." in r for r in rhs_list)


_GA_LITERAL = re.compile(r"get_always\(\s*(['\"])((?:\\.|(?!\1)[^\\])*?)\1\s*\)")


def _nf_rw(text, scalars, channels, ex_s=None, ex_c=None):
    """Rewrite bare references to global names: scalars -> params.gNAME,
    channels -> NAME(). Interpolated forms handled as well. Literal
    get_always('KEY')/get_always("KEY") lookups are preserved byte-exact;
    dynamic get_always(KEY) and GString arguments are rewritten as usual."""
    s_active = set(scalars) - ({ex_s} if ex_s else set())
    c_active = set(channels) - ({ex_c} if ex_c else set())
    alln = s_active | c_active
    if not alln:
        return text

    ga = []

    def _mask_ga(m):
        if m.group(1) == '"' and "$" in m.group(2):
            return m.group(0)
        token = "\x00%d\x00" % len(ga)
        ga.append(m.group(0))
        return token

    text = _GA_LITERAL.sub(_mask_ga, text)

    def repl(name, interp):
        if name in c_active:
            return ("${" + name + "()}") if interp else (name + "()")
        return (
            ("${params." + _NF_PFX + name + "}")
            if interp
            else ("params." + _NF_PFX + name)
        )

    alt = "|".join(sorted(map(re.escape, alln), key=len, reverse=True))
    text = re.sub(r"\$\{(" + alt + r")\}", lambda m: repl(m.group(1), True), text)
    text = re.sub(r"\$(" + alt + r")(?![\w(])", lambda m: repl(m.group(1), True), text)
    text = re.sub(
        r"(?<![\w.$])(" + alt + r")\b(?!\s*=(?!=))(?!\s*\()",
        lambda m: repl(m.group(1), False),
        text,
    )
    for i, orig in enumerate(ga):
        text = text.replace("\x00%d\x00" % i, orig)
    return text


def _nf_rewrite_samples_ch(body, scalars, channels):
    """Rewrite the header global samples_ch to samples_ch(), but skip blocks
    that locally reassign samples_ch (process/workflow bodies)."""
    lines = body.split("\n")
    out = []
    i = 0
    n = len(lines)
    while i < n:
        ln = lines[i]
        if re.match(r"^(process|workflow)\b.*\{\s*$", ln):
            block = [ln]
            i += 1
            while i < n and not re.match(r"^\}", lines[i]):
                block.append(lines[i])
                i += 1
            if i < n:
                block.append(lines[i])
                i += 1
            btext = "\n".join(block)
            if not re.search(r"^\s+samples_ch\s*=", btext, re.M):
                btext = _nf_rw(btext, set(), {"samples_ch"})
            out.append(btext)
        else:
            out.append(_nf_rw(ln, set(), {"samples_ch"}))
            i += 1
    return "\n".join(out)


def nf_paramize(content):
    """Rewrite col-0 global scalar assignments to params.NAME definitions
    (folding multiple/derived assignments into a single definition) and
    channel globals to getter functions, so the generated Nextflow file
    parses and runs under the strict (default) Nextflow parser."""
    content = re.sub(r"(\})[ \t]+(process\b|workflow\b)", r"\1\n\2", content)
    lines = content.split("\n")
    n = len(lines)
    assign_re = re.compile(r"^([A-Za-z_]\w*)\s*=(?!=)\s*(.*)$")
    order = []
    assigns = {}
    drop = set()
    ifblocks = []
    ifnames = []
    guards = []
    guard_n = 0
    i = 0
    while i < n:
        ln = lines[i]
        if ln[:1] not in ("", " ", "\t"):
            if ln.startswith(_NF_KW) or ln[:1] in ("}", ")", "/", "#", "@"):
                i += 1
                continue
            m = assign_re.match(ln)
            if m:
                name, rhs = m.group(1), m.group(2)
                assigns.setdefault(name, [])
                if name not in order:
                    order.append(name)
                assigns[name].append(rhs)
                drop.add(i)
            elif re.match(r"^if\s*\(", ln):
                start = i
                buf = [ln]
                depth = ln.count("{") - ln.count("}")
                i += 1
                while i < n and depth > 0:
                    buf.append(lines[i])
                    depth += lines[i].count("{") - lines[i].count("}")
                    i += 1
                nm = None
                for bl in buf:
                    mm = re.match(r"^\s*([A-Za-z_]\w*)\s*=(?!=)", bl)
                    if mm:
                        nm = mm.group(1)
                        break
                for k in range(start, i):
                    drop.add(k)
                if nm:
                    ifblocks.append((nm, buf))
                    ifnames.append(nm)
                else:
                    # No assignment inside (e.g. a validation log.warn/error):
                    # still mixing a bare statement with process/workflow
                    # declarations is rejected by the strict nf parser, so
                    # wrap it in a synthetic params assignment instead of
                    # dropping it silently.
                    guard_n += 1
                    guards.append(("_nf_guard_%d" % guard_n, buf))
                continue
            else:
                drop.add(i)
        i += 1

    channels = set(nm for nm in order if _nf_is_channel(assigns[nm]))
    scalars = (set(order) - channels) | set(ifnames)

    defs = []
    for name in order:
        rhs_list = assigns[name]
        if name in channels:
            block_body = []
            for k, rhs in enumerate(rhs_list):
                r = _nf_rw(rhs, scalars, channels, ex_c=name)
                pre = "    def %s = %s" if k == 0 else "    %s = %s"
                block_body.append(pre % (name, r))
            block_body.append("    return %s" % name)
            defs.append("def %s(){\n%s\n}" % (name, "\n".join(block_body)))
        elif len(rhs_list) == 1:
            r = _nf_rw(rhs_list[0], scalars, channels, ex_s=name)
            defs.append("params.%s%s = %s" % (_NF_PFX, name, r))
        else:
            block_body = []
            for k, rhs in enumerate(rhs_list):
                r = _nf_rw(rhs, scalars, channels, ex_s=name)
                pre = "def %s = %s" if k == 0 else "%s = %s"
                block_body.append(pre % (name, r))
            block_body.append("return %s" % name)
            defs.append(
                "params.%s%s = { %s }()" % (_NF_PFX, name, "; ".join(block_body))
            )

    for nm, buf in ifblocks:
        tb = []
        for bl in buf:
            bl2 = re.sub(r"^(\s*)" + re.escape(nm) + r"\s*=\s*", r"\1return ", bl)
            tb.append(bl2)
        block = "\n".join(tb)
        block = _nf_rw(block, scalars, channels, ex_s=nm)
        defs.append("params.%s%s = {\n%s\n}()" % (_NF_PFX, nm, block))

    for nm, buf in guards:
        block = _nf_rw("\n".join(buf), scalars, channels)
        defs.append(
            "params.%s%s = {\n%s\nreturn true\n}()" % (_NF_PFX, nm, block)
        )

    kept = [ln for idx, ln in enumerate(lines) if idx not in drop]
    body = "\n".join(kept)

    body = _nf_rw(body, scalars, channels - {"samples_ch"})
    if "samples_ch" in channels:
        body = _nf_rewrite_samples_ch(body, scalars, channels)

    def_txt = "\n".join(defs)
    kl = body.split("\n")
    out_lines = []
    inserted = False
    j = 0
    while j < len(kl):
        out_lines.append(kl[j])
        if not inserted and kl[j].startswith("def get_always"):
            k = j
            while k < len(kl) and not kl[k].startswith("}"):
                k += 1
            for x in range(j + 1, k + 1):
                out_lines.append(kl[x])
            out_lines.append(def_txt)
            j = k + 1
            inserted = True
            continue
        j += 1
    if not inserted:
        out_lines = [def_txt] + kl
    return "\n".join(out_lines)


# the step a template of a tool is for, in its first lines: DEENV = get_always('DEENV')
_TEMPLATE_STEP = re.compile(r"""get_always\(['"]([A-Z]+)ENV['"]\)""")
# templates that name a step but belong to no tool
_SHARED_TEMPLATES = ("demux_common", "mapping", "multiqc", "multiqc_rustqc", "premultiqc")
# DEDUP tools that run before the mapping, QC then has templates of its own
_UMI_TOOLS = ("umitools", "fgumi", "umicollapse")


def tool_templates(config, step, tool, binary="", nextflow=False):
    """Names of the templates the generators of an engine read for a tool of a step.

    The names make_pre, make_sub, make_post, make_demux and their Nextflow
    counterparts build, for the steps WORKFLOWS lists.

    Returns
    -------
    list
        file names, empty where the generators leave the tool out (rustqc without
        MAPPING)
    """
    steps = mp.workflow_steps(config)
    names = [tool]
    if step == "QC":
        processed = [x for x in ("TRIMMING", "MAPPING", "DEDUP") if x in steps]
        if tool == "rustqc":
            names = [tool] if "MAPPING" in steps else []
        elif not processed:
            names = [tool + "_raw"]
        elif not nextflow and "MAPPING" not in steps:
            # per DEDUP tool, a combination holds one of them
            dedup = {x in _UMI_TOOLS for x, _ in step_tools(config, "DEDUP")}
            if "DEDUP" not in steps or not dedup:
                dedup = {False}
            trim = "TRIMMING" in steps
            names = [tool + "_dedup" * x + ("_trim" if trim else "_raw" * (not x)) for x in dedup]
    elif step == "MAPPING" and "segemehl" in tool:
        names = [tool.replace("bisulfite", "_bisulfite")]
    elif step == "DEDUP" and nextflow:
        names = ([tool] if tool in _UMI_TOOLS else []) + [tool + "_dedup"]
    elif step == "DEDUP" and tool == "picard":
        names = [tool + "_dedup"]
    elif step in ("DE", "DEU", "DAS", "DTU") and binary not in ("deseq", "diego"):
        peaks = nextflow and step == "DE" and mp.de_counton(config) == "peaks"
        names = [f"{tool}_{step}" + ("_peaks" if peaks else "")]
    elif step in mp.POST_STEPS and binary in ("salmon", "kallisto"):
        if not nextflow and "TRIMMING" not in steps:
            names = [tool + "_trim"]
    return [x + (".nf" if nextflow else ".smk") for x in names]


def step_tools(config, step):
    """(tool, binary) pairs the generators run for the conditions with an entry for a step.

    Those of TOOLS, for a post-processing step also the POSTENV and POSTBIN of a
    condition, which overrule TOOLS. For DEMUX the tools of the pools.
    """
    section = config.get(step)
    tools = section.get("TOOLS") if mu.dict_inst(section) else None
    tools = list(tools.items()) if mu.dict_inst(tools) else list()
    if step == "DEMUX":
        pools = ((section or {}).get("POOLS") or {}).values()
        used = [(x or {}).get("TOOL") or (len(tools) == 1 and tools[0][0]) for x in pools]
        return [(str(x), str(y)) for x, y in tools if x in used]
    pairs = list()
    for condition in mp.get_conditions(config):
        entry = mu.get_from_dict(section, condition) if mu.dict_inst(section) else []
        if not entry:
            continue
        own = (entry[0].get("POSTENV"), entry[0].get("POSTBIN")) if mu.dict_inst(entry[0]) else ()
        pairs.extend([own] if step in mp.POST_STEPS and all(own) and own else tools)
    return list(dict.fromkeys((str(x), str(y)) for x, y in pairs if x != "None"))


def _missing_templates(config, step, tool, binary, nextflow):
    """The templates of a tool that are not in the template directory"""
    names = tool_templates(config, step, tool, binary, nextflow)
    return [x for x in names if not os.path.isfile(os.path.join(workflowpath, x))]


def _tools_with_template(config, step, nextflow):
    """Tools a step can use with an engine, read from the templates"""
    found = set()
    for path in glob.glob(os.path.join(glob.escape(workflowpath), "*.nf")):
        name = os.path.basename(path)[:-3]
        with open(path, "r") as fh:
            text = fh.read()
        steps = [x.replace("PREQC", "QC").replace("POSTQC", "QC") for x in _TEMPLATE_STEP.findall(text)]
        if '"demux_common.nf"' in text:
            steps = ["DEMUX"]
        if step in steps and name not in _SHARED_TEMPLATES:
            name = re.sub(f"(_{step}(_peaks)?|_raw|_dedup|_trim|_dedup_trim)$", "", name)
            found.add(name.replace("_bisulfite", "bisulfite"))
    return sorted(x for x in found if not _missing_templates(config, step, x, "", nextflow))


def _first_stage_done(config, step):
    """True if the generators skip FETCH or DEMUX because its FASTQ files are there"""
    try:
        if step == "DEMUX":
            return mdx.demux_done(config)
        return step == "FETCH" and mp.check_samples(config)
    except (OSError, ValueError):  # a mistake in the pools, reported when the step starts
        return False


def check_tool_templates(config, nextflow=False):
    """a tool without a template for the chosen engine stops MONSDA at startup

    Without this check the generator of the sub-workflows would stop at the
    missing file, with a traceback that names neither the step nor the key. Only
    tools the generators would read a template for are looked at: those of the
    steps in WORKFLOWS that have an entry for a condition. DAP checks its tools
    itself (dap_jobs). FETCH and DEMUX are left out when their files are there,
    the generators then skip the step.

    Raises
    ------
    ConfigError
        names the step, the tool, the engine and the tools the step can use
    """
    logid = scriptname + ".Workflows_check_tool_templates: "
    engine = "Nextflow" if nextflow else "Snakemake"
    problems = list()
    for step in mp.workflow_steps(config):
        if step in mp.TABLE_STEPS:
            continue
        missing = list()
        for tool, binary in step_tools(config, step):
            files = _missing_templates(config, step, tool, binary, nextflow)
            if files:
                missing.append(f"{tool} (no template {', '.join(files)})")
        if not missing or _first_stage_done(config, step):
            continue
        problems.append(
            f"{step} uses {', '.join(missing)}, which MONSDA cannot run with {engine}. "
            f"Tools for {step} with {engine}: "
            + ", ".join(_tools_with_template(config, step, nextflow))
        )
    if problems:
        msg = "; ".join(problems)
        log.error(logid + msg)
        raise mu.ConfigError(msg)


# files of a sample below the working directory, one of them is enough. Conservative:
# what a mapper writes next to the BAM file counts as well
_TRIMMED_FILES = tuple(
    "TRIMMED_FASTQ/{combo}/{sample}" + x
    for x in ("_trimmed.fastq.gz", "_R1_trimmed.fastq.gz", "_R2_trimmed.fastq.gz")
)
_MAPPED_FILES = tuple("MAPPED/{combo}/{sample}" + x for x in ("_mapped_*", ".*", "/*"))
_DEDUP_FILES = ("MAPPED/{combo}/{sample}_mapped_*dedup.bam",)
_JUNCTION_FILES = ("MAPPED/{combo}/{sample}.Chimeric.out.junction",)  # of STAR
# post-processing tools that read the trimmed reads, always or in one of their modes
_FASTQ_TOOLS = {
    "COUNTING": ("salmon", "kallisto", "simpleaf"),
    "DTU": ("drimseq", "dexseq", "spit"),
    "FUSIONS": ("starfusion",),
}
# of these, the tools whose Snakemake rules link the raw reads in a run without TRIMMING. For
# all others, and with Nextflow, the mapping does that for the conditions it is generated for
_RAW_READ_TOOLS = ("salmon", "kallisto", "drimseq", "dexseq", "spit")


def _condition_tools(config, step, condition):
    """the tools the generators run a step with for a condition

    All of the step, only those of SKIP_UNCONFIGURED are left out of a
    condition without an entry for them (tool_conditions).
    """
    left_out = SKIP_UNCONFIGURED.get(step, ())
    return [
        x
        for x in dict(step_tools(config, step))
        if x not in left_out or _has_tool_entry(config, step, condition, x)
    ]


def _step_input(config, step, condition, nextflow=False):
    """name patterns of what a step reads of the steps before it, per sample

    One of the files is enough, a message names the first. Empty if it reads
    nothing that a step of WORKFLOWS writes.
    """
    steps = mp.workflow_steps(config)
    if step in ("QC", "TRIMMING"):
        return ()
    trimmed = _TRIMMED_FILES
    if mp._settings_layout(config, condition)[0] in ("paired", "singlecell"):
        trimmed = trimmed[1:] + trimmed[:1]
    if step == "MAPPING":
        return trimmed + _MAPPED_FILES if "TRIMMING" in steps else ()
    tools = _condition_tools(config, step, condition)
    if tools == ["starfusion"]:
        entry = mu.get_from_dict(config[step], list(condition) + ["starfusion", "OPTIONS", "FASTQ"])
        if str(entry[0] if entry else "").lower() not in ("1", "true", "yes"):
            return _JUNCTION_FILES if "MAPPING" in steps else ()
        if "MAPPING" in steps or "TRIMMING" in steps:
            return trimmed
    if tools and all(x in _FASTQ_TOOLS.get(step, ()) for x in tools):
        linked = not nextflow and all(x in _RAW_READ_TOOLS for x in tools)
        if "TRIMMING" in steps or ("MAPPING" in steps and not linked):
            return trimmed + _MAPPED_FILES
        return ()
    if "MAPPING" not in steps:
        return ()
    if "DEDUP" in steps and step in ("TRACKS", "PEAKS", "DE", "DEU", "DAS"):
        return _DEDUP_FILES
    return _MAPPED_FILES


def check_preprocessing_entries(config, run=True, workdir=None, nextflow=False):
    """a condition without an entry in a pre-processing step of WORKFLOWS

    The sub-workflows of QC, TRIMMING, MAPPING and DEDUP are generated per
    condition and combination of their tools. A condition without an entry in
    one of them has no combination, so none of these steps is generated for
    it, while the later steps still expect its files. They can be there from
    elsewhere: only files that are missing below workdir stop a run. QC next
    to other steps counts, its tool is part of the combination.

    Parameters
    ----------
    config : dict
        the whole config
    run : bool, optional
        True for a run: missing files are an error. False with --save, the
        files can still be put in place: a warning
    workdir : str, optional
        the directory given with -d, by default the working directory
    nextflow : bool, optional
        the engine of the run, a few tools read other files with Nextflow

    Returns
    -------
    dict
        {condition as path: {later step: the first file it misses}}

    Raises
    ------
    ConfigError
        with run, if a later step needs a file that is not there
    """
    logid = scriptname + ".Workflows_check_preprocessing_entries: "
    steps = mp.workflow_steps(config)
    subs = [x for x in steps if x in mp.SUB_STEPS]
    if not [x for x in subs if x != "QC"]:
        return dict()  # QC alone runs before the other steps, no step needs its files
    conditions = [tuple(x) for x in mp.sequencing_keysets(config)]
    without = {
        x: [y for y in subs if not mp._step_has_entry(config, y, x)] for x in conditions
    }
    lacking = {x: y for x, y in without.items() if y}
    if not lacking:
        return dict()
    # every condition with all entries has the same combinations (create_subworkflow)
    complete = next((x for x in conditions if x not in lacking), None)
    combos = ["*"]
    if complete:
        combos = mp.get_combo_name(get_combo(subs, config, [complete]))[complete]["envs"]

    def runs(step, condition):
        """True if the step is generated for the condition"""
        return mp._step_has_entry(config, step, condition) and (
            step != "PEAKS" or bool(_condition_tools(config, step, condition))
        )

    controls = set()
    if "PEAKS" in steps:
        called = [x for x in conditions if runs("PEAKS", x)]
        called = set(mp._settings_samples(config, called, "PEAKS"))
        users = mp._peak_control_use(config)[0]
        controls = {x for x, ips in users.items() if called.intersection(ips)}

    def missing(step, condition):
        """the first file the step misses for the condition"""
        samples = mp._settings_samples(config, [condition], step)
        if not runs(step, condition):
            # no peaks are called for it, but its samples can be the control of others
            samples = [x for x in samples if step == "PEAKS" and x in controls]
        patterns = _step_input(config, step, condition, nextflow)

        def there(combo, sample):
            return any(
                glob.glob(
                    os.path.join(
                        glob.escape(workdir or ""),
                        x.format(combo=combo, sample=glob.escape(sample)),
                    )
                )
                for x in patterns
            )

        # ciri2 and starfusion are left out of the combinations without their mapper
        mapper = {"CIRCS": "bwa", "FUSIONS": "star"}.get(step)
        read = [x for x in combos if not mapper or x == "*" or mapper in x.split("-")]
        absent = [
            next((x for x in samples if not there(combo, x)), None)
            for combo in (read if patterns else ())
        ]
        return next(
            (patterns[0].format(combo=x, sample=y) for x, y in zip(read, absent) if y), None
        )

    ret, problems = dict(), list()
    for condition, lacks in lacking.items():
        name = os.sep.join(condition)
        later = subs[subs.index(lacks[0]) + 1 :] + [x for x in steps if x in mp.POST_STEPS]
        files = {x: missing(x, condition) for x in later}
        ret[name] = {x: y for x, y in files.items() if y}
        msg = (
            f"The condition {name} has no entry in {', '.join(lacks)}: none of the steps "
            + f"{', '.join(subs)} is generated for it."
        )
        if not ret[name]:
            log.warning(logid + msg)
            continue
        # file -> the steps that read it, of the post-processing if it misses any: what
        # the pre-processing reads does not help, it is not generated for the condition
        post = any(x in mp.POST_STEPS for x in ret[name])
        read = dict()
        for step, path in ret[name].items():
            if step in mp.POST_STEPS or not post:
                read.setdefault(path, list()).append(step)
        problems.append(
            msg
            + " Later steps read files of it that are not there: "
            + "; ".join(f"{x} (read by {', '.join(y)})" for x, y in read.items())
            + f". Please give it an entry in {', '.join(lacks)}"
            + (", or put the files in place (relative to the working directory)." if post else ".")
        )
    if problems and run:
        msg = " ".join(problems)
        log.error(logid + msg)
        raise mu.ConfigError(msg)
    for msg in problems:
        log.warning(logid + msg + " Nothing runs with --save, this can still be done.")
    return ret


def _combo_condition(combname, conditions):
    """the condition whose combinations a run of a post-processing step takes

    The first one that has any: a condition without an entry in a
    pre-processing step has none (check_preprocessing_entries), the step
    still runs for it and the others.
    """
    return next(
        (x for x in list(conditions) + list(combname) if combname[x].get("envs")),
        conditions[0],
    )


def _write_workflow(filepath, content):
    """Write workflow file with ORAS registry fix applied."""
    if str(filepath).endswith(".nf"):
        content = nf_paramize(content)
    content = _rewrite_oras(content)
    write_if_different(filepath, content)


def _fill_template(path, loglevel, logfix, condapath, conda_repl, nfmode=False):
    """Read a workflow template file, strip comments, and apply the standard
    loglevel/conda/include substitutions. Returns the processed lines as a list."""
    marker = "include {" if nfmode else "include: "
    out = list()
    with open(path, "r") as fh:
        for line in mu.comment_remover(fh.readlines()):
            line = re.sub(logfix, "loglevel='" + loglevel + "'", line)
            line = re.sub(condapath, conda_repl, line)
            if marker in line:
                if nfmode:
                    line = fixinclude(
                        line, loglevel, condapath, envpath, workflowpath, logfix, "nfmode"
                    )
                else:
                    line = fixinclude(
                        line, loglevel, condapath, envpath, workflowpath, logfix
                    )
            out.append(line)
    return out

try:
    scriptname = (
        os.path.basename(inspect.stack()[-1].filename)
        .replace("Run", "")
        .replace(".py", "")
    )
    log = logging.getLogger(scriptname)

    lvl = log.level if log.level else "INFO"
    for handler in log.handlers[:]:
        handler.close()
        log.removeHandler(handler)
    handler = logging.FileHandler("LOGS/MONSDA.log", mode="a")
    handler.setFormatter(
        logging.Formatter(
            fmt="%(asctime)s %(levelname)-8s %(name)-12s %(message)s",
            datefmt="%m-%d %H:%M",
        )
    )
    log.addHandler(handler)
    handler = logging.StreamHandler()
    handler.setFormatter(
        logging.Formatter(
            fmt="%(asctime)s %(levelname)-8s %(name)-12s %(message)s",
            datefmt="%m-%d %H:%M",
        )
    )
    log.addHandler(handler)
    log.setLevel(lvl)

except Exception:
    exc_type, exc_value, exc_tb = sys.exc_info()
    tbe = tb.TracebackException(
        exc_type,
        exc_value,
        exc_tb,
    )
    sys.exit("".join(tbe.format()), file=sys.stderr)


# Code:All subs from here on


###Check MONSDA version
@check_run
def monsda_check_version(v, r):
    logid = scriptname + ".MONSDA_check_version: "

    if parse_version(str(v)) == parse_version(str(r)):
        return True
    else:
        log.debug(f"Mismatch in installed version {v} and required version {r}")
        return shutil.which("MONSDA")


##############################
########Snakemake Subs########
##############################


@check_run
def get_combo(wfs, config, conditions):
    logid = scriptname + ".Params_get_combo: "
    log.debug(logid + str(wfs) + str(conditions))
    combos = mu.NestedDefaultDict()

    if wfs is None or len(wfs) < 1:
        return None

    for condition in list(dict.fromkeys(conditions)):
        ret = list()
        for subwork in wfs:
            listoftools, listofconfigs = create_subworkflow(
                config, subwork, [condition]
            )
            if listoftools is None:
                log.warning(
                    logid
                    + "No entry fits condition "
                    + str(condition)
                    + " for processing step "
                    + str(subwork)
                )
                return None

            tools = list()
            for k, v in [toolenvs for toolenvs in listoftools]:
                tools.append({subwork: k})
                log.debug(
                    logid
                    + "Preparing "
                    + str(subwork)
                    + " for condition "
                    + str(condition)
                    + " with Tool: "
                    + str(tools)
                )
            # Group all QC tools into a single combo position so pre-QC
            # (fastqc) and post-QC (rustqc) both appear in one combo name.
            if subwork == "QC" and len(tools) > 1:
                qc_prio = {"fastqc": 0, "rastqc": 0, "rustqc": 1}
                tools = sorted(
                    tools,
                    key=lambda item: (
                        qc_prio.get(list(item.values())[0], 99),
                        list(item.values())[0],
                    ),
                )
                ret.append([tools])  # one option = the entire list of QC tools
            else:
                ret.append(tools)

        log.debug(f"{logid} Itertools {ret}")
        # materialise: a bare itertools.product is one-shot and would be
        # drained by the first consumer, leaving later calls with no combos
        combos[condition] = list(itertools.product(*ret))

    return combos


@check_run
def get_processes(config):
    logid = scriptname + ".Params_get_processes: "

    preprocess = subworkflows = postprocess = []

    # Define workflow stages
    pre = mp.PRE_STEPS
    sub = mp.SUB_STEPS
    post = mp.POST_STEPS + mp.TABLE_STEPS  # table based steps: make_dap/nf_make_dap

    wfs = mp.workflow_steps(config)

    if "WORKFLOWS" in config:
        log.debug(
            logid
            + "CONFIG-WORKFLOWS: "
            + str(wfs)
            + "\t"
            + str(pre)
            + "\t"
            + str(sub)
            + "\t"
            + str(post)
        )
        subworkflows = [str(x) for x in wfs if x in sub]
        if len(subworkflows) == 0 or subworkflows[0] == "":
            subworkflows = []
        preprocess = [x for x in wfs if x in pre]
        if "DEMUX" in preprocess and any(x in preprocess for x in ("FETCH", "BASECALL")):
            raise mu.ConfigError("DEMUX cannot be combined with FETCH or BASECALL")
        if len(preprocess) == 0 or preprocess[0] == "":
            preprocess = None
        log.debug(
            logid
            + "Intermediate-WORKFLOWS: "
            + str([preprocess, subworkflows, postprocess])
        )

        if (
            subworkflows
            and any(w in subworkflows for w in ["TRIMMING", "MAPPING", "DEDUP"])
            and preprocess
            and "QC" in preprocess
        ):
            preprocess.remove("QC")

        if (
            preprocess
            and "QC" in preprocess
            and not any(w in subworkflows for w in ["TRIMMING", "MAPPING", "DEDUP"])
        ):
            subworkflows.remove("QC")

        postprocess = [x for x in wfs if x in post]
        if len(postprocess) == 0 or postprocess[0] == "":
            postprocess = []
    else:
        log.error("NO WORKFLOWS DEFINED, NOTHING TO DO!")
        sys.exit(1)

    if preprocess:
        try:
            all([config[x] or x == "" for x in preprocess])
        except KeyError:
            log.warning(
                logid
                + "Not all required preprocessing steps have configuration in the config file"
            )

    if subworkflows:
        try:
            all([config[x] or x == "TRIMMING" or x == "" for x in subworkflows])
        except KeyError:
            log.warning(
                logid
                + "Not all required subworkflows have configuration in the config file"
            )

    if postprocess:
        try:
            all([config[x] or x == "" for x in postprocess])
        except KeyError:
            log.warning(
                logid
                + "Not all required postprocessing steps have configuration in the config file"
            )

    log.debug(logid + "WORKFLOWS: " + str([preprocess, subworkflows, postprocess]))

    return [preprocess, subworkflows, postprocess]


@check_run
def create_subworkflow(
    config, subwork, conditions, envs=None, stage=None, mapper=None
):
    logid = scriptname + ".Workflows_create_subworkflow: "
    log.debug(
        logid
        + f"config:{config}, subwork:{subwork}, condition:{conditions}, stage:{stage}, envs:{envs}"
    )
    toollist = list()
    configs = list()

    for condition in list(dict.fromkeys(conditions)):
        try:
            env = str(mu.sub_dict(config[subwork], condition)[stage + "ENV"])
        except (KeyError, TypeError):
            if "TOOLS" not in config[subwork]:
                log.error(
                    "No tool environment found for "
                    + subwork
                    + "! Either key ENV or TOOLS must be set for "
                    + str(condition)
                    + "!"
                )
            env = ""
        try:
            exe = str(mu.sub_dict(config[subwork], condition)[stage + "BIN"])
        except (KeyError, TypeError):
            if "TOOLS" not in config[subwork]:
                log.error(
                    "No tool binary found for "
                    + subwork
                    + "! Either key BIN or TOOLS must be set for "
                    + str(condition)
                    + "!"
                )
            exe = ""

        tempconf = mu.NestedDefaultDict()
        if env != "" and exe != "":
            toollist.append([env, exe])
            tempconf[subwork + "ENV"] = env
            tempconf[subwork + "BIN"] = exe
        try:
            tempconf["MAXTHREADS"] = config["MAXTHREADS"]
            BINS = config.get("BINS")
            if not BINS:
                BINS = binpath
            tempconf["BINS"] = BINS
        except KeyError:
            exc_type, exc_value, exc_tb = sys.exc_info()
            tbe = tb.TracebackException(
                exc_type,
                exc_value,
                exc_tb,
            )
            log.error("".join(tbe.format()))
        try:
            for key in ["SETTINGS", subwork]:
                if len(mu.get_from_dict(config[subwork], condition)) < 1:
                    if any(
                        [subwork == x for x in ["QC", "DEDUP", "TRIMMING", "MAPPING"]]
                    ):
                        log.error(
                            logid
                            + "Keys "
                            + str(condition)
                            + " not defined for "
                            + str(key)
                        )
                    else:
                        log.warning(
                            logid
                            + "Keys "
                            + str(condition)
                            + " not defined for "
                            + str(key)
                            + ", will be removed from SAMPLES for this analysis"
                        )
                        toollist.append([None, None])
                        configs.append(None)
                else:
                    if key == "SETTINGS":
                        tempconf[key] = mu.subset_dict(config[key], condition)
                        if (
                            config.get("DEDUP") and "DEDUP" in config["WORKFLOWS"]
                        ) or config.get("RUNDEDUP"):
                            tempconf["RUNDEDUP"] = "enabled"
                        continue
                    if mu.sub_dict(config[subwork], condition).get("ANNOTATION"):
                        subwork_annotation = mu.sub_dict(
                            config[subwork], condition
                        )["ANNOTATION"]
                    elif config[subwork].get("ANNOTATION"):
                        subwork_annotation = config[subwork]["ANNOTATION"]
                    else:
                        subwork_annotation = None
                    # per-step SEQUENCING override (e.g. 'single,rf'), same
                    # condition-level lookup as ANNOTATION above; a tool-nested
                    # override (alongside a tool's OPTIONS) is already carried
                    # through via the per-tool subset_dict merge below.
                    if mu.sub_dict(config[subwork], condition).get("SEQUENCING"):
                        subwork_sequencing = mu.sub_dict(
                            config[subwork], condition
                        )["SEQUENCING"]
                    elif config[subwork].get("SEQUENCING"):
                        subwork_sequencing = config[subwork]["SEQUENCING"]
                    else:
                        subwork_sequencing = None
                    if ("TOOLS" in config[key] and env == "" and exe == "") and len(
                        mu.get_from_dict(config[key], condition)
                    ) != 0:  # env and exe overrule TOOLS
                        for k, v in config[key][
                            "TOOLS"
                        ].items():  # each tool will be added to the config
                            if envs and k in envs and k != "None":
                                toollist.append([k, v])
                                tempconf[key]["TOOLS"][k] = config[key]["TOOLS"][k]
                                tc = list(condition)
                                tc.append(k)
                                tempconf[key].merge(mu.subset_dict(config[key], tc))
                            elif not envs:
                                toollist.append([k, v])
                                tempconf[key] = mu.subset_dict(config[key], condition)
                    else:
                        tempconf[key] = mu.subset_dict(config[key], condition)
                    # (Re-)apply the ANNOTATION/SEQUENCING overrides: the TOOLS
                    # handling above can replace tempconf[key] wholesale (e.g.
                    # when no envs filter is given, as for DE/DEU/DAS/DTU),
                    # which would otherwise silently drop them again.
                    if subwork_annotation:
                        tempconf[subwork]["ANNOTATION"] = subwork_annotation
                    if subwork_sequencing:
                        tempconf[subwork]["SEQUENCING"] = subwork_sequencing
                    if (
                        subwork == "MAPPING"
                        and mp.mapping_uniquepairs(config, condition) == "off"
                    ):
                        # resolved for the condition (its level before the step
                        # level): with TOOLS the sub-config holds the tool entry
                        # of the condition only
                        tempconf[subwork]["UNIQUEPAIRS"] = "off"

                    if stage and stage == "POST":
                        tempconf["SAMPLES"] = mp.get_samples_postprocess(config, key)
                    else:
                        tempconf["SAMPLES"] = mu.sub_dict(
                            config["SETTINGS"], condition
                        )["SAMPLES"]

                    if any(
                        [
                            subwork == x
                            for x in [
                                "PEAKS",
                                "DE",
                                "DEU",
                                "DAS",
                                "DTU",
                                "COUNTING",
                                "TRACKS",
                                "CIRCS",
                                "FUSIONS",
                            ]
                        ]
                    ):
                        if not config[subwork].get("TOOLS"):
                            tempconf[subwork] = mu.subset_dict(
                                config[subwork], condition
                            )
                            # replaced the section again, keep the step level
                            # ANNOTATION/SEQUENCING overrides (see above)
                            if subwork_annotation:
                                tempconf[subwork]["ANNOTATION"] = subwork_annotation
                            if subwork_sequencing:
                                tempconf[subwork]["SEQUENCING"] = subwork_sequencing
                        if config[subwork].get("CUTOFFS"):
                            tempconf[subwork]["CUTOFFS"] = config[subwork]["CUTOFFS"]
                        if subwork == "COUNTING":
                            tempconf["COUNTING"]["FEATURES"] = (
                                config["COUNTING"]["FEATURES"]
                                if config["COUNTING"].get("FEATURES")
                                else (
                                    mu.subset_dict(config[subwork], condition)[
                                        "FEATURES"
                                    ]
                                    if mu.subset_dict(config[subwork], condition).get(
                                        "FEATURES"
                                    )
                                    else ""
                                )
                            )
                        if "COMPARABLE" in config[
                            subwork
                        ] or "COMPARABLE" in mu.subset_dict(config[subwork], condition):
                            tempconf[subwork]["COMPARABLE"] = config[subwork][
                                "COMPARABLE"
                            ]
                        if subwork == "DE" and config[subwork].get("EXCLUDE"):
                            # samples that are no DE samples: the Snakemake
                            # templates take them out of the samples the header
                            # finds for SETTINGS (mp.without_excluded)
                            tempconf[subwork]["EXCLUDE"] = config[subwork]["EXCLUDE"]
                        if subwork == "PEAKS" and config[subwork].get("BLACKLIST"):
                            # step level blacklist of the filtered BAMs, the one of
                            # a condition comes with the entry of that condition
                            tempconf[subwork]["BLACKLIST"] = config[subwork][
                                "BLACKLIST"
                            ]
                        if subwork == "PEAKS":
                            # and the one of a level above the condition in a
                            # nested condition tree
                            _carry_blacklist(
                                config[subwork], tempconf[subwork], condition
                            )
                        if (
                            subwork == "PEAKS"
                            and config[subwork].get("IDR") is not None
                        ):
                            # step level switch of the IDR between replicates
                            tempconf[subwork]["IDR"] = config[subwork]["IDR"]
                        if (
                            subwork == "PEAKS"
                            and config[subwork].get("CHIPQC") is not None
                        ):
                            # step level switch of the ChIP QC
                            tempconf[subwork]["CHIPQC"] = config[subwork]["CHIPQC"]

        except KeyError:
            exc_type, exc_value, exc_tb = sys.exc_info()
            tbe = tb.TracebackException(
                exc_type,
                exc_value,
                exc_tb,
            )
            log.error("".join(tbe.format()))

        if subwork == "DE" and (config.get("DE", {}).get("POSTDE") or {}).get(
            "enabled"
        ):
            tempconf["DE"]["POSTDE"] = config["DE"]["POSTDE"]

        if subwork == "DE" and mp.de_counton(config) == "peaks":
            # DE on the consensus peaks of a PEAKS run: the mode and the MACS
            # tool of that run, resolved here where the whole config is known.
            # The PEAKS section itself is not carried, header.smk would take
            # the sub-workflow for a peak calling one. What depends on it is
            # resolved here: SAMPLES above comes without the controls of the
            # peak calling (get_samples_postprocess).
            tempconf["DE"]["COUNTON"] = "peaks"
            tempconf["DE"]["PEAKTOOL"] = mp.resolve_peak_env(config)
            # The filtered BAMs are files of the PEAKS run: single-end or
            # paired-end is what PEAKS resolved for the sample, not what the DE
            # step says. SEQUENCING of PEAKS for the tool of that run (tool
            # before condition before step level) is carried per condition,
            # mp.peak_sequencing reads it with MAPPING_SEQUENCING and SETTINGS
            # as fallback, as in the PEAKS sub-workflow.
            peak_seq = mp.step_sequencing(
                config, "PEAKS", condition, tempconf["DE"]["PEAKTOOL"]
            )
            if peak_seq and tempconf.get("SETTINGS", False):
                carry = tempconf["PEAKS_SEQUENCING"]
                for key in condition[:-1]:
                    carry = carry[key]
                carry[condition[-1]] = peak_seq

        if subwork in MAPPING_DOWNSTREAM and tempconf.get("SETTINGS", False):
            # the sub-config has no MAPPING section, carry its SEQUENCING under
            # its own key, it is the fallback of every step downstream of MAPPING
            # of the mapper of this combination, nested by condition so that the
            # sub-configs of several conditions merge
            mapping_seq = mp.mapping_sequencing(config, condition, mapper)
            if mapping_seq:
                carry = tempconf["MAPPING_SEQUENCING"]
                for key in condition[:-1]:
                    carry = carry[key]
                carry[condition[-1]] = mapping_seq

        if subwork == "PEAKS" and tempconf.get("SETTINGS", False):
            # SEQUENCING of PEAKS at the condition or step level, carried per
            # condition like the one of MAPPING: at the step level of the merged
            # sub-config the conditions overwrite each other. The rules of the
            # Snakemake templates resolve the read layout per sample from it
            # (mp.peak_sequencing), the tool level value stays in the tool entry.
            peak_seq = mp.step_sequencing(config, subwork, condition, None)
            if peak_seq:
                carry = tempconf["PEAKS_SEQUENCING"]
                for key in condition[:-1]:
                    carry = carry[key]
                carry[condition[-1]] = peak_seq

        (
            configs.append(tempconf)
            if tempconf.get("SETTINGS", False)
            else configs.append(None)
        )

    log.debug(logid + str([toollist, configs]))

    # each tool once, in the order of the config: a set would order the
    # sub-workflows of a step by the hash seed of the interpreter
    return [list(x) for x in dict.fromkeys(tuple(x) for x in toollist)], configs


@check_run
def make_pre(
    subwork,
    config,
    samples,
    conditions,
    subdir,
    loglevel,
    state="",
    subname=None,
    combinations=None,
):
    logid = scriptname + ".Workflows_make_pre: "
    log.debug(logid + "WORK: " + str(subwork))

    subjobs = list()
    jobs = list()
    condapath = re.compile(r'conda:\s+"')
    logfix = re.compile(r'loglevel="INFO"')

    if combinations:
        combname = mp.get_combo_name(combinations)
        for condition in combname:
            worklist = combname[condition].get("works")
            envlist = combname[condition].get("envs")
            subconf = mu.NestedDefaultDict()
            add = list()

            smkf = os.path.abspath(os.path.join(workflowpath, "header.smk"))
            add.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda:  "' + envpath, nfmode=False))

            for i in range(len(worklist)):
                log.debug(
                    logid + " SUBLISTS: " + str(worklist[i]) + "\t" + str(envlist[i])
                )
                works = worklist[i].split("-")
                envs = envlist[i].split("-")
                subjobs = list()

                # Add variable for combination string
                subjobs.append(
                    "\ncombo = '"
                    + str(envlist[i])
                    + "'\n\nwildcard_constraints:\n    combo = combo,\n    rawfile = '|'.join(list(SAMPLES)),\n    file = '|'.join(list(samplecond(SAMPLES, config))),\n    read = \"R1|R2\"\n"
                )
                subjobs.append("\n\n")

                # Add rulethemall based on chosen workflows
                subjobs.append(
                    "".join(
                        rulethemall(
                            subwork,
                            config,
                            loglevel,
                            condapath,
                            logfix,
                            envlist[i],
                            envs[works.index("MAPPING")] if "MAPPING" in works else None,
                        )
                    )
                )

                for j in range(len(works)):
                    listoftools, listofconfigs = create_subworkflow(
                        config, works[j], [condition], envs
                    )

                    if listoftools is None:
                        log.warning(
                            logid
                            + "No entry fits condition "
                            + str(condition)
                            + " for processing step "
                            + str(works[j])
                        )
                        return None

                    sconf = listofconfigs[0]
                    sconf.pop("RUNDEDUP", None)  # cleanup
                    sconf.pop("PREDEDUP", None)  # cleanup

                    for a in range(0, len(listoftools)):
                        toolenv, toolbin = map(str, listoftools[a])
                        if toolenv != envs[j] or toolbin is None:
                            continue
                        if works[j] == "QC":
                            _qc_prefix = "POSTQC" if toolenv == "rustqc" else "PREQC"
                            sconf[_qc_prefix + "ENV"] = toolenv
                            sconf[_qc_prefix + "BIN"] = toolbin
                            sconf.pop("QCENV", None)
                            sconf.pop("QCBIN", None)
                        else:
                            sconf[works[j] + "ENV"] = toolenv
                            sconf[works[j] + "BIN"] = toolbin
                        subconf.update(sconf)
                        subname = toolenv + ".smk"

                        if works[j] == "QC":
                            if toolenv == "rustqc":
                                log.warning(
                                    logid
                                    + "RustQC is post-alignment QC and requires MAPPING in the workflow, skipping preprocess QC"
                                )
                                continue
                            subname = toolenv + "_raw.smk"

                        smkf = os.path.abspath(os.path.join(workflowpath, subname))
                        subjobs.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))
                        subjobs.append("\n\n")

                smkf = os.path.abspath(os.path.join(workflowpath, "footer.smk"))
                subjobs.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))
                subjobs.append("\n\n")

                smko = os.path.abspath(
                    os.path.join(
                        subdir,
                        "_".join(
                            [
                                "_".join(condition),
                                state + works[j],
                                toolenv,
                                "subsnake.smk",
                            ]
                        ),
                    )
                )
                _write_workflow(smko, "".join(add) + "".join(subjobs))

                confo = os.path.abspath(
                    os.path.join(
                        subdir,
                        "_".join(
                            [
                                "_".join(condition),
                                state + subwork,
                                toolenv,
                                "subconfig.json",
                            ]
                        ),
                    )
                )
                dump_if_different(confo, subconf)

                jobs.append([smko, confo])

    else:
        for condition in conditions:
            add = list()
            smkf = os.path.abspath(os.path.join(workflowpath, "header.smk"))
            add.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))
            add.append("\n\n")

            # Add variable for combination string
            add.append(
                'combo="'
                + os.sep
                + "\"\n\nwildcard_constraints:\n    combo = combo,\n    rawfile = '|'.join(list(SAMPLES)),\n    file = '|'.join(list(samplecond(SAMPLES, config))),\n    read = \"R1|R2\"\n"
            )
            add.append("\n\n")

            listoftools, listofconfigs = create_subworkflow(
                config, subwork, [condition]
            )
            if listoftools is None:
                log.warning(
                    logid
                    + "No entry fits condition "
                    + str(condition)
                    + " for processing step "
                    + str(subwork)
                )
                return None

            sconf = listofconfigs[0]
            sconf.pop("RUNDEDUP", None)  # cleanup
            sconf.pop("PREDEDUP", None)  # cleanup

            if sconf is None:
                continue
            for i in range(0, len(listoftools)):
                subjobs = list()
                toolenv, toolbin = map(str, listoftools[i])
                log.debug(logid + f"Env:{toolenv}, Bin:{toolbin}")
                if toolenv is None or toolbin is None:
                    continue
                subconf = mu.NestedDefaultDict()
                if subwork == "QC":
                    _qc_prefix = "POSTQC" if toolenv == "rustqc" else "PREQC"
                    sconf[_qc_prefix + "ENV"] = toolenv
                    sconf[_qc_prefix + "BIN"] = toolbin
                    sconf.pop("QCENV", None)
                    sconf.pop("QCBIN", None)
                else:
                    sconf[subwork + "ENV"] = toolenv
                    sconf[subwork + "BIN"] = toolbin
                subconf.update(sconf)
                subname = toolenv + ".smk"

                if subwork == "QC":
                    if toolenv == "rustqc":
                        log.warning(
                            logid
                            + "RustQC is post-alignment QC and requires MAPPING in the workflow, skipping preprocess QC"
                        )
                        continue
                    subname = toolenv + "_raw.smk"

                # Add rulethemall based on chosen workflows
                subjobs.append(
                    "".join(
                        rulethemall(
                            subwork,
                            config,
                            loglevel,
                            condapath,
                            logfix,
                            subname.replace(".smk", ""),
                            toolenv if subwork == "MAPPING" else None,
                        )
                    )
                )  # RuleThemAll for snakemake depending on chosen workflows

                smkf = os.path.abspath(os.path.join(workflowpath, subname))
                subjobs.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))
                subjobs.append("\n\n")

                smkf = os.path.abspath(os.path.join(workflowpath, "footer.smk"))
                subjobs.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))
                subjobs.append("\n\n")

                smko = os.path.abspath(
                    os.path.join(
                        subdir,
                        "_".join(
                            [
                                "_".join(condition),
                                state + subwork,
                                toolenv,
                                "subsnake.smk",
                            ]
                        ),
                    )
                )

                _write_workflow(smko, str.join("", add) + str.join("", subjobs))

                confo = os.path.abspath(
                    os.path.join(
                        subdir,
                        "_".join(
                            [
                                "_".join(condition),
                                state + subwork,
                                toolenv,
                                "subconfig.json",
                            ]
                        ),
                    )
                )

                dump_if_different(confo, subconf)

                jobs.append([smko, confo])

    log.debug(logid + "JOBS: " + str(jobs))
    return jobs


# Steps that consume the MAPPING output and fall back to its SEQUENCING. DTU is
# not one of them: its default quantification works from the trimmed reads.
MAPPING_DOWNSTREAM = (
    "PEAKS", "TRACKS", "COUNTING", "CIRCS", "FUSIONS", "DE", "DEU", "DAS",
)


def combo_mapper(combname, condition, i):
    """Mapper of the i-th combination of a condition, None if it has no MAPPING"""
    works = combname[condition]["works"][i].split("-")
    envs = combname[condition]["envs"][i].split("-")
    if "MAPPING" in works and len(works) == len(envs):
        return envs[works.index("MAPPING")]
    return None


# Config blocks of the other workflow steps, a DEMUX subconfig does not carry them
DEMUX_FOREIGN_KEYS = (
    "QC", "FETCH", "BASECALL", "TRIMMING", "MAPPING", "DEDUP", "COUNTING", "TRACKS",
    "PEAKS", "DE", "DEU", "DAS", "DTU", "CIRCS", "FUSIONS", "RUNDEDUP", "PREDEDUP",
    "MAPPING_SEQUENCING",
) + tuple(mp.TABLE_STEPS)


def _demux_job(config, tool, subdir):
    """Manifest and subconfig of the DEMUX job of one tool, shared by make_demux
    and nf_make_demux. Writes `PreDEMUX_<tool>.manifest.json` and, for run folder
    pools, `PreDEMUX_<pool>_SampleSheet.csv` to subdir; returns (manifest, path, subconfig)."""
    manifest = mdx.demux_job_manifest(config, tool)
    for name, pool in manifest.items():
        if pool["input_type"] != "runfolder":
            continue
        sheet = os.path.abspath(os.path.join(subdir, f"PreDEMUX_{name}_SampleSheet.csv"))
        writer = (
            mdx.write_bcl2fastq_samplesheet
            if tool == "bcl2fastq"
            else mdx.write_bclconvert_samplesheet
        )
        writer(pool, sheet + ".new")
        with open(sheet + ".new", newline="") as fh:
            text = fh.read()
        os.remove(sheet + ".new")
        # unchanged sheets keep their mtime, so a finished demux is not redone
        write_if_different(sheet, text)
        pool["samplesheet"] = sheet
    mfile = os.path.abspath(os.path.join(subdir, f"PreDEMUX_{tool}.manifest.json"))
    dump_if_different(mfile, manifest)

    tools = config["DEMUX"].get("TOOLS") or {}
    subconf = {k: v for k, v in config.items() if k not in DEMUX_FOREIGN_KEYS}
    subconf["BINS"] = config.get("BINS") or binpath
    subconf["DEMUXENV"] = tool
    subconf["DEMUXBIN"] = (tools.get(tool) if isinstance(tools, dict) else None) or tool
    subconf["DEMUX_MANIFEST"] = mfile
    return manifest, mfile, subconf


@check_run
def make_demux(config, subdir, loglevel):
    """Snakemake DEMUX jobs, one per tool of `pool_tools(config)`: [[smko, confo], ...].

    Unlike make_pre this is not split by condition, a pool can hold samples of
    several conditions. The template contract is described in workflows/demux_common.smk.
    """
    logid = scriptname + ".Workflows_make_demux: "
    condapath = re.compile(r'conda:\s+"')
    logfix = re.compile(r'loglevel="INFO"')
    jobs = list()

    for tool in mdx.pool_tools(config):
        manifest, mfile, subconf = _demux_job(config, tool, subdir)
        log.debug(logid + f"{tool}: pools {list(manifest)}")

        add = list()
        smkf = os.path.abspath(os.path.join(workflowpath, "header.smk"))
        add.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))
        add.append("\n\n")
        # same combination block as make_pre without combinations
        add.append(
            'combo="'
            + os.sep
            + "\"\n\nwildcard_constraints:\n    combo = combo,\n    rawfile = '|'.join(list(SAMPLES)),\n    file = '|'.join(list(samplecond(SAMPLES, config))),\n    read = \"R1|R2\"\n"
        )
        add.append("\n\n")
        for name in (tool + ".smk", "footer.smk"):
            smkf = os.path.abspath(os.path.join(workflowpath, name))
            add.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))
            add.append("\n\n")

        smko = os.path.abspath(os.path.join(subdir, f"PreDEMUX_{tool}_subsnake.smk"))
        _write_workflow(smko, "".join(add))
        confo = os.path.abspath(os.path.join(subdir, f"PreDEMUX_{tool}_subconfig.json"))
        dump_if_different(confo, subconf)
        jobs.append([smko, confo])

    log.debug(logid + "JOBS: " + str(jobs))
    return jobs


@check_run
def make_sub(
    subworkflows,
    config,
    samples,
    conditions,
    subdir,
    loglevel,
    subname=None,
    combinations=None,
):
    logid = scriptname + ".Workflows_make_sub: "

    log.info(logid + f"STARTING PROCESSING FOR {conditions}")

    jobs = list()
    condapath = re.compile(r'conda:\s+"')
    logfix = re.compile(r'loglevel="INFO"')

    if combinations:
        combname = mp.get_combo_name(combinations)
        for condition in combname:
            worklist = combname[condition].get("works")
            envlist = combname[condition].get("envs")
            subconf = mu.NestedDefaultDict()
            add = list()

            smkf = os.path.abspath(os.path.join(workflowpath, "header.smk"))
            add.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))

            for i in range(len(worklist)):
                log.debug(
                    logid + " SUBLISTS: " + str(worklist[i]) + "\t" + str(envlist[i])
                )
                works = worklist[i].split("-")
                envs = envlist[i].split("-")
                subjobs = list()
                use_rustqc_multiqc = any(
                    works[j] == "QC" and envs[j] == "rustqc" for j in range(len(works))
                )

                # Add variable for combination string
                subjobs.append(
                    "\ncombo = '"
                    + str(envlist[i])
                    + "'\n\nwildcard_constraints:\n    combo = combo,\n    rawfile = '|'.join(list(SAMPLES)),\n    file = '|'.join(list(samplecond(SAMPLES, config))),\n    read = \"R1|R2\"\n"
                )
                subjobs.append("\n\n")

                # Add rulethemall based on chosen workflows
                subjobs.append(
                    "".join(
                        rulethemall(
                            subworkflows,
                            config,
                            loglevel,
                            condapath,
                            logfix,
                            envlist[i],
                            envs[works.index("MAPPING")] if "MAPPING" in works else None,
                        )
                    )
                )

                for j in range(len(works)):
                    listoftools, listofconfigs = create_subworkflow(
                        config, works[j], [condition], envs
                    )

                    if listoftools is None:
                        log.warning(
                            logid
                            + "No entry fits condition "
                            + str(condition)
                            + " for processing step "
                            + str(works[j])
                        )
                        return None

                    sconf = listofconfigs[0]
                    for a in range(0, len(listoftools)):
                        toolenv, toolbin = map(str, listoftools[a])
                        if toolenv != envs[j] or toolbin is None:
                            continue
                        subname = toolenv + ".smk"
                        if (
                            "segemehl" in toolenv and "bisulfite" in toolenv
                        ):  # Here we can add tool specific extra cases, like e.g segehmehl bisulfite mode
                            subname = (
                                toolenv.replace("bisulfite", "_bisulfite") + ".smk"
                            )

                        if works[j] == "QC":
                            _qc_prefix = "POSTQC" if toolenv == "rustqc" else "PREQC"
                            sconf[_qc_prefix + "ENV"] = toolenv
                            sconf[_qc_prefix + "BIN"] = toolbin
                            sconf.pop("QCENV", None)
                            sconf.pop("QCBIN", None)
                        else:
                            sconf[works[j] + "ENV"] = toolenv
                            sconf[works[j] + "BIN"] = toolbin

                        subconf.update(sconf)
                        log.debug(logid + f"SCONF:{sconf}, SUBCONF:{subconf}")
                        # RustQC is post-alignment QC only; skip if no MAPPING
                        if (
                            works[j] == "QC"
                            and toolenv == "rustqc"
                            and "MAPPING" not in works
                        ):
                            log.warning(
                                logid
                                + "RustQC requires mapped BAM files, skipping QC step as MAPPING is not in the workflow"
                            )
                            continue
                        if (
                            works[j] == "QC"
                            and "TRIMMING" in works
                            and "MAPPING" not in works
                            and toolenv != "rustqc"
                        ):
                            if "DEDUP" in works and any(
                                x in envs for x in ["umitools", "fgumi", "umicollapse"]
                            ):
                                subname = toolenv + "_dedup_trim.smk"
                            else:
                                subname = toolenv + "_trim.smk"

                        if (
                            works[j] == "QC"
                            and "TRIMMING" not in works
                            and "MAPPING" not in works
                            and toolenv != "rustqc"
                        ):
                            if "DEDUP" in subworkflows and any(
                                x in envs for x in ["umitools", "fgumi", "umicollapse"]
                            ):
                                subname = toolenv + "_dedup.smk"
                            else:
                                subname = toolenv + "_raw.smk"

                        # Dedup tools can be extended here
                        if works[j] == "DEDUP" and toolenv == "picard":
                            subname = toolenv + "_dedup.smk"
                            subconf.pop("PREDEDUP", None)
                        elif works[j] == "DEDUP" and toolenv in ["umitools", "fgumi", "umicollapse"]:
                            subconf["PREDEDUP"] = "enabled"

                        smkf = os.path.abspath(os.path.join(workflowpath, subname))
                        subjobs.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))
                        subjobs.append("\n\n")

                if "MAPPING" in works and needs_postmapping(
                    envs[works.index("MAPPING")]
                ):
                    smkf = os.path.abspath(os.path.join(workflowpath, "mapping.smk"))
                    subjobs.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))
                    subjobs.append("\n\n")
                if "QC" in subworkflows:
                    # Use rustqc-specific multiqc whenever rustqc is part of this combo
                    qc_mqc = (
                        "multiqc_rustqc.smk"
                        if use_rustqc_multiqc
                        else "multiqc.smk"
                    )
                    smkf = os.path.abspath(os.path.join(workflowpath, qc_mqc))
                    subjobs.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))
                    subjobs.append("\n\n")

                # Append footer and write out subsnake and subconf per condition
                smkf = os.path.abspath(os.path.join(workflowpath, "footer.smk"))
                subjobs.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))
                subjobs.append("\n\n")

                smko = os.path.abspath(
                    os.path.join(
                        subdir,
                        "_".join(["_".join(condition), envlist[i], "subsnake.smk"]),
                    )
                )

                _write_workflow(smko, "".join(add) + "".join(subjobs))

                confo = os.path.abspath(
                    os.path.join(
                        subdir,
                        "_".join(["_".join(condition), envlist[i], "subconfig.json"]),
                    )
                )

                dump_if_different(confo, subconf)

                jobs.append([smko, confo])

    else:
        for condition in conditions:
            subjobs = list()
            add = list()

            smkf = os.path.abspath(os.path.join(workflowpath, "header.smk"))
            add.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))
            add.append("\n\n")

            # Add variable for combination string
            add.append(
                "wildcard_constraints:\n    combo = combo,\n    rawfile = '|'.join(list(SAMPLES)),\n    file = '|'.join(list(samplecond(SAMPLES, config))),\n    read = \"R1|R2\"\n"
            )
            add.append("\n\n")

            for subwork in subworkflows:
                log.debug(logid + "PREPARING " + str(subwork) + " " + str(condition))
                listoftools, listofconfigs = create_subworkflow(
                    config, subwork, [condition]
                )
                if listoftools is None:
                    log.warning(
                        logid
                        + "No entry fits condition "
                        + str(condition)
                        + " for processing step "
                        + str(subwork)
                    )
                    return None

                sconf = listofconfigs[0]
                # if any("umitools" in x for x in listoftools):
                #    sconf["PREDEDUP"] = "enabled"
                for i in range(0, len(listoftools)):
                    toolenv, toolbin = map(str, listoftools[i])
                    if toolenv is None or toolbin is None:
                        continue
                    subname = toolenv + ".smk"
                    if (
                        "segemehl" in toolenv and "bisulfite" in toolenv
                    ):  # Here we can add tool specific extra cases, like e.g segehmehl bisulfite mode
                        subname = toolenv.replace("bisulfite", "_bisulfite") + ".smk"
                    subconf = mu.NestedDefaultDict()
                    if subwork == "QC":
                        _qc_prefix = "POSTQC" if toolenv == "rustqc" else "PREQC"
                        sconf[_qc_prefix + "ENV"] = toolenv
                        sconf[_qc_prefix + "BIN"] = toolbin
                        sconf.pop("QCENV", None)
                        sconf.pop("QCBIN", None)
                    else:
                        sconf[subwork + "ENV"] = toolenv
                        sconf[subwork + "BIN"] = toolbin
                    subconf.update(sconf)

                    # RustQC is post-alignment QC only; skip if no MAPPING
                    if (
                        subwork == "QC"
                        and toolenv == "rustqc"
                        and "MAPPING" not in subworkflows
                    ):
                        log.warning(
                            logid
                            + "RustQC requires mapped BAM files, skipping QC step as MAPPING is not in the workflow"
                        )
                        continue
                    if (
                        subwork == "QC"
                        and "TRIMMING" in subworkflows
                        and "MAPPING" not in subworkflows
                        and toolenv != "rustqc"
                    ):
                        if "DEDUP" in subworkflows and "picard" not in any(
                            [x for x in listoftools]
                        ):
                            subname = toolenv + "_dedup_trim.smk"
                        else:
                            subname = toolenv + "_trim.smk"

                    # Dedup tools can be extended here
                    if subwork == "DEDUP" and toolenv == "picard":
                        subname = toolenv + "_dedup.smk"
                        subconf.pop("PREDEDUP", None)
                    elif subwork == "DEDUP" and toolenv in ["umitools", "fgumi", "umicollapse"]:
                        subconf["PREDEDUP"] = "enabled"
                    # Add rulethemall based on chosen workflows
                    add.append(
                        "".join(
                            rulethemall(
                                subwork,
                                config,
                                loglevel,
                                condapath,
                                logfix,
                                subname.replace(".smk", ""),
                                toolenv if subwork == "MAPPING" else None,
                            )
                        )
                    )

                    smkf = os.path.abspath(os.path.join(workflowpath, subname))
                    subjobs.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))
                    subjobs.append("\n\n")

            if "MAPPING" in subworkflows:
                _map_tools, _ = create_subworkflow(config, "MAPPING", [condition])
                _skip_postmap = _map_tools is not None and any(
                    not needs_postmapping(t[0]) for t in _map_tools
                )
                if not _skip_postmap:
                    smkf = os.path.abspath(os.path.join(workflowpath, "mapping.smk"))
                    subjobs.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))
                    subjobs.append("\n\n")
                if "QC" in subworkflows:
                    # Use rustqc-specific multiqc whenever rustqc is part of this combo
                    _qc_tools, _ = create_subworkflow(config, "QC", [condition])
                    qc_mqc = (
                        "multiqc_rustqc.smk"
                        if _qc_tools is not None
                        and any(str(t[0]) == "rustqc" for t in _qc_tools)
                        else "multiqc.smk"
                    )
                    smkf = os.path.abspath(os.path.join(workflowpath, qc_mqc))
                    subjobs.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))
                    subjobs.append("\n\n")

            smkf = os.path.abspath(os.path.join(workflowpath, "footer.smk"))
            subjobs.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))
            subjobs.append("\n\n")

            smko = os.path.abspath(
                os.path.join(subdir, "_".join(["_".join(condition), "subsnake.smk"]))
            )

            _write_workflow(smko, str.join("", add) + str.join("", subjobs))
            confo = os.path.abspath(
                os.path.join(subdir, "_".join(["_".join(condition), "subconfig.json"]))
            )

            dump_if_different(confo, subconf)

            jobs.append([smko, confo])

    return jobs


# Every post-processing step is left out for a condition without any entry in its
# section (step_conditions). Here are the tools for which a condition with an entry
# for another tool of the step only is skipped as well (tool_conditions), and whose
# controls can come from a skipped condition. To add a step or tool its templates
# have to take their samples from SAMPLES of the sub-config (see macs3.smk and
# the PEAKS part of nf_fetch_params).
SKIP_UNCONFIGURED = {"PEAKS": ("macs2", "macs3")}


def _has_tool_entry(config, subwork, condition, tool):
    """True if the condition has a key for the tool in the config of the step.

    An empty entry counts, it runs the tool without options.
    """
    node = config.get(subwork)
    for key in list(condition) + [tool]:
        if not mu.dict_inst(node) or key not in node:
            return False
        node = node[key]
    return True


def _warn_skipped(logid, subwork, condition, tools=(), warned=None):
    """warned: set of the warnings already given, one step is generated once per analysis set"""
    if warned is not None:
        key = (subwork, tuple(condition), tuple(tools))
        if key in warned:
            return
        warned.add(key)
    log.warning(
        logid
        + f"Condition {os.sep.join(condition)} has no entry for {subwork}"
        + (f" with {','.join(tools)}" if tools else "")
        + f", skipping {subwork} for its samples"
    )


def step_conditions(config, subwork, conditions, warned=None):
    """Conditions of a post-processing step without those that have no entry at all.

    A condition without an entry in the section of the step would stop the
    generation of the sub-workflows, the step runs without it. If all tools of
    the step are in SKIP_UNCONFIGURED it needs an entry for one of them;
    conditions that lack only some of the tools are handled per tool by
    tool_conditions. Nothing is left out here of other steps, and of DE on
    consensus peaks: mp.de_peak_conditions decides there whether the condition
    holds samples to count.

    Returns
    -------
    tuple
        (conditions to run, skipped conditions), both in the given order
    """
    logid = scriptname + ".Workflows_step_conditions: "
    conditions = list(conditions)
    if subwork not in mp.POST_STEPS or (subwork == "DE" and mp.de_counton(config) == "peaks"):
        return conditions, list()
    tools = list((config.get(subwork) or {}).get("TOOLS") or [])
    if any(x not in SKIP_UNCONFIGURED.get(subwork, ()) for x in tools):
        tools = list()
    run, skipped = list(), list()
    for condition in conditions:
        if (
            any(_has_tool_entry(config, subwork, condition, x) for x in tools)
            if tools
            else mp._step_has_entry(config, subwork, condition)
        ):
            run.append(condition)
        else:
            skipped.append(condition)
            _warn_skipped(logid, subwork, condition, tools, warned)
    return run, skipped


def tool_conditions(config, subwork, toolenv, conditions, warned=None):
    """Split the conditions of the sub-workflow of one tool into those to run and to skip.

    A condition without an entry for the tool is skipped, which can be intended:
    the tool then does not run for its samples. Only for the steps and tools in
    SKIP_UNCONFIGURED, all conditions of the step are kept otherwise.

    Returns
    -------
    tuple
        (conditions to run, skipped conditions), both in the given order
    """
    logid = scriptname + ".Workflows_tool_conditions: "
    conditions = list(conditions)
    tool = str(toolenv).split("_")[0]
    if tool not in SKIP_UNCONFIGURED.get(subwork, ()):
        return conditions, list()
    run, skipped = list(), list()
    for condition in conditions:
        if _has_tool_entry(config, subwork, condition, tool):
            run.append(condition)
        else:
            skipped.append(condition)
            _warn_skipped(logid, subwork, condition, [tool], warned)
    return run, skipped


def _drop_condition(node, condition):
    """Remove the sub-tree of a condition from a nested dict, with emptied parents."""
    if not mu.dict_inst(node) or not condition or condition[0] not in node:
        return
    if len(condition) > 1:
        _drop_condition(node[condition[0]], condition[1:])
        if mu.dict_inst(node[condition[0]]) and len(node[condition[0]]) > 0:
            return
    del node[condition[0]]


def _carry_blacklist(source, target, condition):
    """Copy the BLACKLIST of every level of a condition path of PEAKS into a sub-config.

    source is the PEAKS section of the config, target the one of the sub-config.
    The levels of the path are created in target where they are missing (a
    skipped condition has no entry there), nothing else is copied.
    """
    node = source
    for depth, key in enumerate(condition, 1):
        node = node.get(key) if mu.dict_inst(node) else None
        if not mu.dict_inst(node):
            return
        if not node.get("BLACKLIST"):
            continue
        level = target
        for k in condition[:depth]:
            if not mu.dict_inst(level.get(k)):
                level[k] = dict()
            level = level[k]
        level["BLACKLIST"] = node["BLACKLIST"]


def _skip_conditions(config, sconf, subwork, skipped, dropped=None):
    """Sub-config without the samples of skipped conditions.

    The samples are taken out of SAMPLES and listed as CONTROLSAMPLES, a sample
    of a skipped condition can be the control of a sample of another condition.
    For the conditions in dropped (skipped for one tool only, so still part of
    the merged sub-config) a copy without their SETTINGS and their entry of the
    step is returned, sconf itself otherwise. Of the PEAKS entry of a skipped
    condition only its BLACKLIST is kept, a control is filtered with it.

    The conditions of the other analysis sets are skipped conditions of the run
    of a set. CONTROLSAMPLES is written for the steps in SKIP_UNCONFIGURED only,
    no other step reads it.
    """
    if not skipped:
        return sconf
    if dropped:
        sconf = copy.deepcopy(sconf)
        for condition in dropped:
            for key in ("SETTINGS", subwork, "MAPPING_SEQUENCING", "PEAKS_SEQUENCING"):
                if key in sconf:
                    _drop_condition(sconf[key], list(condition))
    if subwork == "PEAKS" and mu.dict_inst(sconf.get(subwork)):
        for condition in skipped:
            _carry_blacklist(config.get(subwork), sconf[subwork], condition)
    prefixes = tuple(os.sep.join(x) + os.sep for x in skipped)
    if sconf.get("SAMPLES"):
        sconf["SAMPLES"] = [x for x in sconf["SAMPLES"] if not x.startswith(prefixes)]
    if subwork in SKIP_UNCONFIGURED:
        sconf["CONTROLSAMPLES"] = mp.get_condition_samples(config, skipped, subwork)
    return sconf


def _in_set(conditions, skipped, setconds):
    """Conditions of a step for the run of one analysis set.

    The conditions of the set stay, all others join the skipped ones: they are
    not analysed in this run, their samples can be the controls of its samples
    (PEAKS). Nothing changes without a set (setconds None).

    Returns
    -------
    tuple
        (conditions to run, skipped conditions)
    """
    if setconds is None:
        return conditions, skipped
    wanted = {tuple(x) for x in setconds}
    return (
        [x for x in conditions if tuple(x) in wanted],
        skipped + [x for x in conditions if tuple(x) not in wanted],
    )


def _name_set(config, sconf, setname, conditions):
    """Write the analysis set of a run into its sub-config, for both engines.

    ANALYSISSET is the name of the set. SHAREDCONDITIONS are the conditions of
    the run without SET (mp.shared_conditions): a condition that only holds
    controls and is part of the TRACKS run of every set that uses them. The
    key is only written if there is such a condition. Nothing is written for
    the one run of a config without sets.
    """
    if not setname:
        return
    sconf[mp.SET_CONFIG_KEY] = setname
    shared = mp.shared_conditions(config, conditions)
    if shared:
        sconf[mp.SHARED_CONFIG_KEY] = shared


def _carry_control_filter(config, sconf, subwork, toolenv):
    """Write CONTROLFILTER into the sub-config of the PEAKS run of a MACS tool.

    The FILTER of every control the run takes from a condition that is not part
    of it (skipped for the tool, or of another analysis set): such a sample has
    no SETTINGS and no PEAKS entry in the sub-config. Resolved here on the
    whole config (mp.peak_control_filters), read by mp.peak_filter. For both
    engines, to be called after _skip_conditions for each tool. The key is
    only written if there is such a control.
    """
    sconf.pop("CONTROLFILTER", None)
    tool = str(toolenv).split("_")[0]
    if tool not in SKIP_UNCONFIGURED.get(subwork, ()) or not sconf.get("CONTROLSAMPLES"):
        return
    called = list(sconf.get("SAMPLES") or [])
    filters = mp.peak_control_filters(
        config,
        tool,
        called,
        called + list(sconf["CONTROLSAMPLES"]),
        sconf.get(mp.SET_CONFIG_KEY),
    )
    if filters:
        sconf["CONTROLFILTER"] = {tool: filters}


@check_run
def make_post(
    postworkflow,
    config,
    samples,
    conditions,
    subdir,
    loglevel,
    subname=None,
    combinations=None,
):
    """Sub-workflows of a post-processing step, one run of the step per analysis set.

    Without SET in SETTINGS that is one run over all conditions
    (allconditions_*). With analysis sets the conditions of each set that take
    part in the step are a run of their own (set-<name>_*), see
    mp.analysis_sets and _make_post_set.
    """
    logid = scriptname + ".Workflows_make_post: "

    log.debug(logid + f"STARTING POSTPROCESSING {postworkflow} FOR {conditions}")

    if postworkflow == "DE":
        postde_inputs = prepare_postde(config, subdir)
        if postde_inputs:
            config = dict(config)
            config["DE"] = dict(config["DE"])
            config["DE"]["POSTDE"] = {"enabled": True, "inputs": postde_inputs}

    every = list(mp.get_combo_name(combinations).keys()) if combinations else conditions
    jobs = list()
    warned = set()
    for setname, setconds in mp.analysis_sets(config, postworkflow, every):
        ret = _make_post_set(
            postworkflow,
            config,
            samples,
            conditions,
            subdir,
            loglevel,
            subname=subname,
            combinations=combinations,
            setname=setname,
            setconds=setconds,
            warned=None if setname is None else warned,
        )
        if ret is None:  # check_run logged an error
            return None
        jobs.extend(ret)
    return jobs


@check_run
def _make_post_set(
    postworkflow,
    config,
    samples,
    conditions,
    subdir,
    loglevel,
    subname=None,
    combinations=None,
    setname=None,
    setconds=None,
    warned=None,
):
    """Sub-workflows of a post-processing step for one run of it.

    setname and setconds are the analysis set of the run and its conditions,
    None for the one run of a config without sets. The run of a set covers its
    conditions only, writes below <STEP>/<combination>/<tool>-<set>
    (mp.set_tool_dir) and names its files set-<name>_* (mp.set_file_prefix);
    its sub-config carries the name of the set as ANALYSISSET.
    """
    logid = scriptname + ".Workflows_make_post: "
    fileprefix = mp.set_file_prefix(setname)
    ofset = f" of the analysis set '{setname}'" if setname else ""

    jobs = list()
    condapath = re.compile(r'conda:\s+"')
    logfix = re.compile(r'loglevel="INFO"')
    summary_tools_set = set()
    summary_tools_dict = dict()

    if combinations:
        combname = mp.get_combo_name(combinations)
        # Postprocessing runs across all conditions - collect all conditions at once
        all_conditions, skipped = step_conditions(
            config, postworkflow, list(combname.keys()), warned
        )
        if postworkflow == "DE" and mp.de_counton(config) == "peaks":
            # DE on consensus peaks: a condition that holds only controls of the
            # peak calling needs no entry in DE, nothing of it is counted
            all_conditions = mp.de_peak_conditions(config, all_conditions)
        all_conditions, skipped = _in_set(all_conditions, skipped, setconds)
        if not all_conditions:
            log.warning(
                logid + f"No condition left for {postworkflow}{ofset}, nothing to do"
            )
            return jobs
        # Use the envlist of the first condition with one; all conditions are expected to share
        # the same upstream tool chain (e.g. same aligner) for cross-condition analysis
        first_condition = _combo_condition(combname, all_conditions)
        envlist = list(combname[first_condition].get("envs"))
        log.debug(
            logid
            + f"POSTLISTS (all conditions):{all_conditions}, {postworkflow}, {envlist}"
        )

        subconf = mu.NestedDefaultDict()
        add = list()

        smkf = os.path.abspath(os.path.join(workflowpath, "header.smk"))
        add.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))

        for i in range(len(envlist)):
            envs = envlist[i].split("-")
            # Collect configs from ALL conditions at once for cross-condition postprocessing
            listoftools, listofconfigs = create_subworkflow(
                config,
                postworkflow,
                all_conditions,
                stage="POST",
                mapper=combo_mapper(combname, first_condition, i),
            )

            if listoftools is None:
                log.warning(
                    logid
                    + "No entry fits conditions "
                    + str(all_conditions)
                    + " for processing step "
                    + str(postworkflow)
                )
                continue

            sconf = listofconfigs[0]
            sconf.pop("PREDEDUP", None)  # cleanup

            # Merge configs from all conditions
            for c in range(1, len(listofconfigs)):
                if listofconfigs[c] is not None:
                    sconf = mu.merge_dicts(sconf, listofconfigs[c])
            sconf = _skip_conditions(config, sconf, postworkflow, skipped)
            _name_set(config, sconf, setname, all_conditions)
            allconf = sconf

            for a in range(0, len(listoftools)):
                subjobs = list()
                toolenv, toolbin = map(str, listoftools[a])
                sconf = allconf

                log.debug(logid + "toolenv: " + str(toolenv))
                if postworkflow == "CIRCS":
                    if toolenv == "ciri2" and "bwa" not in envs:
                        log.warning(
                            "CIRI2 needs BWA mapped files, will skip input produced otherwise"
                        )
                        continue
                if postworkflow == "FUSIONS":
                    if toolenv == "starfusion" and "star" not in envs:
                        log.warning(
                            "STAR-Fusion needs STAR chimeric output, will skip input produced otherwise"
                        )
                        continue

                # conditions without an entry for this tool are left out of its sub-workflow
                toolconds, toolskip = tool_conditions(
                    config, postworkflow, toolenv, all_conditions, warned
                )
                if not toolconds:
                    continue
                sconf = _skip_conditions(
                    config, sconf, postworkflow, skipped + toolskip, toolskip
                )
                _carry_control_filter(config, sconf, postworkflow, toolenv)

                # Deep-merge postworkflow config from all conditions (preserves all condition paths)
                for cond in toolconds:
                    tc = list(cond)
                    tc.append(toolenv)
                    sconf[postworkflow] = mu.merge_dicts(
                        sconf[postworkflow], mu.subset_dict(config[postworkflow], tc)
                    )

                if sconf[postworkflow].get("TOOLS"):
                    sconf[postworkflow]["TOOLS"] = mu.sub_dict(
                        sconf[postworkflow]["TOOLS"], [toolenv]
                    )

                if postworkflow in ["DE", "DEU", "DAS", "DTU"] and toolbin not in [
                    "deseq",
                    "diego",
                ]:  # for all other postprocessing tools we have more than one defined subworkflow
                    toolenv = toolenv + "_" + postworkflow

                sconf[postworkflow + "ENV"] = toolenv
                sconf[postworkflow + "BIN"] = toolbin

                log.debug(
                    logid
                    + "POSTPROCESS: "
                    + str(postworkflow)
                    + " ALL CONDITIONS: "
                    + str(all_conditions)
                    + " TOOL: "
                    + str(toolenv)
                )

                scombo = str(envlist[i]) if envlist[i] != "" else ""
                # the results of a named set lie below <tool>-<set>
                tooldir = mp.set_tool_dir(toolenv, setname)
                combo = (
                    str.join(os.sep, [str(envlist[i]), tooldir])
                    if envlist[i] != ""
                    else tooldir
                )

                # Add variable for combination string
                subjobs.append(
                    "\ncombo = '"
                    + combo
                    + "'\n"
                    + "\nscombo = '"
                    + scombo
                    + "'\n"
                    + '\nwildcard_constraints:\n    combo = combo,\n    scombo = scombo,\n    read = "R1|R2",\n    type = "sorted|sorted_unique" if not rundedup else "sorted|sorted_unique|sorted_dedup|sorted_unique_dedup"'
                )
                subjobs.append("\n\n")
                # subconf is shared by the combinations, do not keep the carried value of
                # the previous one
                subconf.pop("MAPPING_SEQUENCING", None)
                subconf.pop("PEAKS_SEQUENCING", None)
                subconf.pop("CONTROLSAMPLES", None)
                subconf.pop("CONTROLFILTER", None)
                subconf.update(sconf)

                subname = toolenv + ".smk"
                smkf = os.path.abspath(os.path.join(workflowpath, subname))

                if (
                    toolbin in ["salmon", "kallisto"]
                    and "TRIMMING" not in config["WORKFLOWS"]
                ):
                    log.debug(logid + "Simulated read trimming only!")
                    mu.makeoutdir("TRIMMED_FASTQ")
                    smkf = (
                        os.path.abspath(os.path.join(workflowpath, toolenv))
                        + "_trim.smk"
                    )
                subjobs.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda:  "' + envpath, nfmode=False))
                subjobs.append("\n\n")

                # Append footer and write out subsnake and subconf for all conditions
                smkf = os.path.abspath(os.path.join(workflowpath, "footer.smk"))
                subjobs.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "../', nfmode=False))
                subjobs.append("\n\n")

                te = (
                    toolenv.split("_")[0] if "_" in toolenv else toolenv
                )  # shorten toolenv if subwork is already added
                smko = os.path.abspath(
                    os.path.join(
                        subdir,
                        "_".join(
                            [
                                fileprefix,
                                envlist[i],
                                postworkflow,
                                te,
                                "subsnake.smk",
                            ]
                        ),
                    )
                )

                _write_workflow(smko, "".join(add) + "".join(subjobs))

                confo = os.path.abspath(
                    os.path.join(
                        subdir,
                        "_".join(
                            [
                                fileprefix,
                                envlist[i],
                                postworkflow,
                                te,
                                "subconfig.json",
                            ]
                        ),
                    )
                )

                dump_if_different(confo, subconf)

                jobs.append([smko, confo])

    else:
        subwork = postworkflow
        add = list()
        subconf = mu.NestedDefaultDict()
        smkf = os.path.abspath(os.path.join(workflowpath, "header.smk"))
        add.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))

        # Postprocessing runs across all conditions - collect configs from all conditions at once
        conditions, skipped = step_conditions(config, subwork, conditions, warned)
        if subwork == "DE" and mp.de_counton(config) == "peaks":
            # see above: conditions that hold only controls of the peak calling
            conditions = mp.de_peak_conditions(config, conditions)
        conditions, skipped = _in_set(conditions, skipped, setconds)
        if not conditions:
            log.warning(logid + f"No condition left for {subwork}{ofset}, nothing to do")
            return jobs
        listoftools, listofconfigs = create_subworkflow(
            config, subwork, conditions, stage="POST"
        )

        if listoftools is None:
            log.warning(
                logid
                + "No entry fits any condition for processing step "
                + str(subwork)
            )
            return jobs

        sconf = listofconfigs[0]
        sconf.pop("PREDEDUP", None)  # cleanup

        # Merge configs from all conditions
        for c in range(1, len(listofconfigs)):
            if listofconfigs[c] is not None:
                sconf = mu.merge_dicts(sconf, listofconfigs[c])
        sconf = _skip_conditions(config, sconf, subwork, skipped)
        _name_set(config, sconf, setname, conditions)

        subconf.update(sconf)
        allconf = subconf
        toollist = [list(x) for x in dict.fromkeys(tuple(x) for x in listoftools)]

        for a in range(0, len(toollist)):
            subjobs = list()

            toolenv, toolbin = map(str, toollist[a])
            # conditions without an entry for this tool are left out of its sub-workflow
            toolconds, toolskip = tool_conditions(
                config, subwork, toolenv, conditions, warned
            )
            if not toolconds:
                continue
            subconf = allconf
            if toolskip:
                subconf = mu.NestedDefaultDict()
                subconf.update(
                    _skip_conditions(config, allconf, subwork, skipped + toolskip, toolskip)
                )
            _carry_control_filter(config, subconf, subwork, toolenv)
            if subwork in ["DE", "DEU", "DAS", "DTU"] and toolbin not in [
                "deseq",
                "diego",
            ]:  # for all other postprocessing tools we have more than one defined subworkflow
                toolenv = toolenv + "_" + subwork
                log.debug(logid + "toolenv: " + str(toolenv))

            subconf[subwork + "ENV"] = toolenv
            subconf[subwork + "BIN"] = toolbin

            scombo = ""
            # the results of a named set lie below <tool>-<set>
            combo = mp.set_tool_dir(toolenv, setname)

            # Add variable for combination string
            subjobs.append(
                "\ncombo = '"
                + combo
                + "'\n"
                + "\nscombo = '"
                + scombo
                + "'\n"
                + '\nwildcard_constraints:\n    combo = combo,\n    scombo = scombo,\n    read = "R1|R2",\n    type = "sorted|sorted_unique" if not rundedup else "sorted|sorted_unique|sorted_dedup|sorted_unique_dedup"'
            )
            subjobs.append("\n\n")

            subname = toolenv + ".smk"
            smkf = os.path.abspath(os.path.join(workflowpath, subname))

            if (
                toolbin in ["salmon", "kallisto"]
                and "TRIMMING" not in config["WORKFLOWS"]
            ):
                log.debug(logid + "Simulated read trimming only!")
                mu.makeoutdir("TRIMMED_FASTQ")
                smkf = (
                    os.path.abspath(os.path.join(workflowpath, toolenv)) + "_trim.smk"
                )
            subjobs.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))
            subjobs.append("\n\n")

            # Append footer and write out subsnake and subconf for all conditions
            smkf = os.path.abspath(os.path.join(workflowpath, "footer.smk"))
            subjobs.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))
            subjobs.append("\n\n")

            te = (
                toolenv.split("_")[0] if "_" in toolenv else toolenv
            )  # shorten toolenv if subwork is already added
            smko = os.path.abspath(
                os.path.join(
                    subdir,
                    "_".join([fileprefix, subwork, te, "subsnake.smk"]),
                )
            )

            _write_workflow(smko, "".join(add) + "".join(subjobs))

            confo = os.path.abspath(
                os.path.join(
                    subdir,
                    "_".join([fileprefix, subwork, te, "subconfig.json"]),
                )
            )

            dump_if_different(confo, subconf)

            jobs.append([smko, confo])

    return jobs


# a line of a snippet that names a figure or table without its directory
_RESULT_NAME = re.compile(r"(fig\.\d+ <- ')?([^/'\s]+_(figure|table)_[^/'\s]+)('?\s*)")


def _summary_snippets(lines, envlist):
    """lines of the summary report with the snippets of all combinations

    A snippet starts with the heading of its step (``# ...``). The snippets of
    one step stand below one such heading, sorted by the name of the snippet
    (tool and analysis set) and then by the combination: the tabs of the
    report are grouped and the same for every run of a config. The steps come
    in the order of their first snippet.

    The snippets of the Nextflow templates name their files as they are called
    in the directory of a task. They get the path where the files are published,
    which the snippets of Snakemake have: <step>/<path of the snippet>/Figures or
    Tables.

    Parameters
    ----------
    lines : list
        lines of the report so far (its header)
    envlist : list
        combinations (directories below REPORTS/SUMMARY/RmdSnippets) whose
        snippets are collected, empty for the snippets of that directory itself

    Returns
    -------
    list
        the lines with those of the snippets added
    """
    logid = scriptname + ".Workflows_summary_snippets: "
    snippets = set()
    for scombo in sorted(set(str(x) for x in envlist)) or [""]:
        snippath = str.join(os.sep, ["REPORTS", "SUMMARY", "RmdSnippets", scombo + os.sep + "*"])
        snippets.update(x for x in glob.glob(snippath) if os.path.isfile(x))
    snippets = sorted(snippets, key=lambda x: (os.path.basename(x), x))
    log.debug(f"{logid} snippets found: {snippets}")

    lines = list(lines)
    sections = dict()
    for snippet in snippets:
        body = lines
        run = os.path.splitext(os.path.relpath(snippet, "REPORTS/SUMMARY/RmdSnippets"))[0]
        step = re.search(r"_(DE|DEU|DAS|DTU)(-[^/]*)?$", run)
        with open(snippet, "r") as read_file:
            for line in read_file.readlines():
                named = _RESULT_NAME.fullmatch(line) if step else None
                if named:
                    path = os.path.abspath(
                        os.path.join(step.group(1), run, named.group(3).capitalize() + "s", named.group(2))
                    )
                    line = (named.group(1) or "") + path + named.group(4)
                if line.startswith("# "):
                    body = sections.setdefault(line, list())
                else:
                    body.append(line)
        if body and not body[-1].endswith("\n"):
            body.append("\n")
    for heading, body in sections.items():
        lines.append(heading)
        lines.extend(body)
    return lines


@check_run
def make_summary(config, subdir, loglevel, combinations=None):
    logid = scriptname + ".Workflows_make_summary: "

    output = "REPORTS/SUMMARY/summary.Rmd"
    jobs = list()
    lines = list()
    condapath = re.compile(r'conda:\s+"')
    logfix = re.compile(r'loglevel="INFO"')

    envlist = list()
    if combinations:
        combname = mp.get_combo_name(combinations)
        for condition in combname:
            envlist.extend(combname[condition]["envs"])
    envlist = list(set(envlist))
    # Add Header
    sum_path = os.path.join(binpath, "Analysis", "SUMMARY")
    rmd_header = os.path.abspath(os.path.join(sum_path, "header_summary.Rmd"))

    with open(rmd_header, "r") as read_file:
        for line in read_file.readlines():
            lines.append(line)
        lines.append("\n\n")

    # Add rMarkdown snippets
    lines = _summary_snippets(lines, envlist)

    if os.path.exists(output):
        os.rename(output, output + ".bak")
    with open(output, "a") as writefile:
        for line in lines:
            writefile.write(line)
        writefile.write("\n\n")

    subjobs = list()

    smkf = os.path.abspath(os.path.join(workflowpath, "header.smk"))
    with open(smkf, "r") as smk:
        for line in mu.comment_remover(smk.readlines()):
            subjobs.append(line)
        subjobs.append("\n\n")

    smkf = os.path.abspath(os.path.join(workflowpath, "summary.smk"))
    subjobs.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False))
    subjobs.append("\n\n")

    smkf = os.path.abspath(os.path.join(workflowpath, "footer.smk"))
    with open(smkf, "r") as smk:
        for line in mu.comment_remover(smk.readlines()):
            subjobs.append(line)
        subjobs.append("\n\n")

    smko = os.path.abspath(os.path.join(subdir, "summary_subsnake.smk"))
    _write_workflow(smko, "".join(subjobs))

    subconf = mu.NestedDefaultDict()
    for key in ["BINS", "MAXTHREADS", "SETTINGS"]:
        subconf[key] = config[key]

    confo = os.path.abspath(os.path.join(subdir, "summary_subconfig.json"))
    dump_if_different(confo, subconf)

    jobs.append([smko, confo])

    return jobs


def _dap_subconf(config, job):
    """Snakemake subconfig of one DAP job: only what the DAP templates read."""
    subconf = mu.NestedDefaultDict()
    subconf["BINS"] = config.get("BINS") or binpath
    subconf["MAXTHREADS"] = config["MAXTHREADS"]
    if config.get("DEFAULT_RULE_RESOURCES"):
        subconf["DEFAULT_RULE_RESOURCES"] = config["DEFAULT_RULE_RESOURCES"]
    subconf["DAP"] = {
        "CONFIG": job["config"],
        "TOOL": job["toolenv"],
        "ENV": job["toolenv"] + "_DAP",
        "OUTDIR": job["outdir"],
        "LOGDIR": job["logdir"],
        "ARMS": job["arms"],
        "SITE_ARMS": job["site_arms"],
        "ENRICH": job["enrich"],
        "CLUSTER_ARMS": job["cluster_arms"],
        "KINASE_ARMS": job["kinase_arms"],
    }
    return subconf


def _dap_name(job):
    return "_".join(list(job["condition"]) + ["DAP", job["toolenv"]])


@check_run
def make_dap(config, subdir, loglevel):
    """Snakemake sub-workflows for the table based DAP step, one per table
    leaf and tool. Independent of FASTQ samples and mapping combinations."""
    logid = scriptname + ".Workflows_make_dap: "
    condapath = re.compile(r'conda:\s+"')
    logfix = re.compile(r'loglevel="INFO"')
    jobs = list()
    for job in dap_jobs(config, subdir):
        log.debug(logid + f"DAP job {job}")
        content = list()
        for part in ["header_table.smk", job["toolenv"] + "_DAP.smk", "footer.smk"]:
            smkf = os.path.abspath(os.path.join(workflowpath, part))
            content.extend(
                _fill_template(smkf, loglevel, logfix, condapath, 'conda: "' + envpath, nfmode=False)
            )
            content.append("\n\n")
        smko = os.path.abspath(os.path.join(subdir, _dap_name(job) + "_subsnake.smk"))
        _write_workflow(smko, "".join(content))
        confo = os.path.abspath(os.path.join(subdir, _dap_name(job) + "_subconfig.json"))
        dump_if_different(confo, _dap_subconf(config, job))
        jobs.append([smko, confo])
    return jobs


@check_run
def nf_make_dap(config, subdir, loglevel, writeout=True):
    """Nextflow sub-workflows for the table based DAP step, see make_dap."""
    logid = scriptname + ".Workflows_nf_make_dap: "
    condapath = re.compile(r'conda\s+"')
    logfix = re.compile(r'loglevel="INFO"')
    jobs = list()
    for job in dap_jobs(config, subdir):
        log.debug(logid + f"DAP job {job}")
        content = list()
        for part in ["header_table.nf", job["toolenv"] + "_DAP.nf"]:
            nfi = os.path.abspath(os.path.join(workflowpath, part))
            content.extend(
                _fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True)
            )
            content.append("\n\n")
        # no footer.nf, like the other sub-workflows (workflow.onComplete is a
        # statement the strict Nextflow parser rejects next to declarations)
        content.append("workflow {\n    DAP(dummy)\n}\n\n")
        nfo = os.path.abspath(os.path.join(subdir, _dap_name(job) + "_subflow.nf"))
        confo = os.path.abspath(os.path.join(subdir, _dap_name(job) + "_subconfig.json"))
        subconf = _dap_subconf(config, job)
        if writeout:
            _write_workflow(nfo, "".join(content))
            dump_if_different(confo, subconf)

        def _lst(x):
            return ",".join(x) if x else "none"

        para = {
            "BINS": subconf["BINS"],
            "MAXTHREAD": subconf["MAXTHREADS"],
            "DAPCONFIG": job["config"],
            "DAPTOOL": job["toolenv"],
            "DAPENV": job["toolenv"] + "_DAP",
            "DAPOUT": job["outdir"],
            "DAPLOG": job["logdir"],
            "DAPARMS": _lst(job["arms"]),
            "DAPSITEARMS": _lst(job["site_arms"]),
            "DAPENRICH": "true" if job["enrich"] else "false",
            "DAPCLUSTERARMS": _lst(job["cluster_arms"]),
            "DAPKINASEARMS": _lst(job["kinase_arms"]),
        }
        jobs.append([nfo, confo, "", para])
    return jobs


@check_run
def rulethemall(subworkflows, config, loglevel, condapath, logfix, combo="", mapper=None):
    logid = scriptname + ".Workflows_rulethemall: "

    allmap = "rule themall:\n\tinput:\t" + mapping_targets(
        mapper, dedup="DEDUP" in subworkflows, config=config
    )
    allqc = 'expand("QC/Multi/{combo}/{condition}/multiqc_report.html", condition=str.join(os.sep, conditiononly(SAMPLES[0], config)), combo=combo)'
    allrawqc = 'rule themall:\n\tinput:\texpand("QC/Multi/{combo}/{condition}/multiqc_report.html", condition=str.join(os.sep, conditiononly(SAMPLES[0], config)), combo=combo)'
    alltrimqc = 'rule themall:\n\tinput:\texpand("QC/Multi/{combo}/{condition}/multiqc_report.html", condition=str.join(os.sep, conditiononly(SAMPLES[0], config)), combo=combo)'
    alltrim = 'rule themall:\n\tinput: expand("TRIMMED_FASTQ/{combo}/{file}_{read}_trimmed.fastq.gz", combo=combo, file=samplecond(SAMPLES, config), read=["R1","R2"]) if paired == \'paired\' else expand("TRIMMED_FASTQ/{combo}/{file}_trimmed.fastq.gz", combo=combo, file=samplecond(SAMPLES, config))'
    alldedupqc = 'rule themall:\n\tinput:\texpand("QC/Multi/{combo}/{condition}/multiqc_report.html", combo=combo, condition=str.join(os.sep, conditiononly(SAMPLES[0], config)))'
    alldedup = 'rule themall:\n\tinput: expand("DEDUP_FASTQ/{combo}/{file}_{read}_dedup.fastq.gz", combo=combo, file=samplecond(SAMPLES, config), read=["R1","R2"]) if paired == \'paired\' else expand("DEDUP_FASTQ/{combo}/{file}_dedup.fastq.gz", combo=combo, file=samplecond(SAMPLES, config))'
    alltrimdedupqc = 'rule themall:\n\tinput:\texpand("QC/Multi/{combo}/{condition}/multiqc_report.html", condition=str.join(os.sep, conditiononly(SAMPLES[0], config)), combo=combo)'

    todos = list()

    if "QC" in subworkflows and "QC" in config:
        mu.makeoutdir("QC")
        if "MAPPING" in subworkflows:
            todos.append(allmap + ",\n\t\t" + allqc + "\n\n")
        else:
            if "TRIMMING" in subworkflows and "DEDUP" not in subworkflows:
                todos.append(alltrimqc + "\n\n")
            elif "TRIMMING" in subworkflows and "DEDUP" in subworkflows:
                todos.append(alltrimdedupqc + "\n\n")
            elif "DEDUP" in subworkflows and "TRIMMING" not in subworkflows:
                todos.append(alldedupqc + "\n\n")
            else:
                todos.append(allrawqc + "\n\n")

    if "MAPPING" in subworkflows and "QC" not in subworkflows:
        log.debug(logid + "Mapping without QC!")
        todos.append(allmap + "\n\n")

    if "MAPPING" in subworkflows and "TRIMMING" not in subworkflows:
        log.debug(logid + "Simulated read trimming only!")
        mu.makeoutdir("TRIMMED_FASTQ")
        smkf = os.path.abspath(os.path.join(workflowpath, "simulatetrim.smk"))
        todos.extend(_fill_template(smkf, loglevel, logfix, condapath, 'conda:  "' + envpath, nfmode=False))
        todos.append("\n\n")

    if (
        "TRIMMING" in subworkflows
        and "QC" not in subworkflows
        and "MAPPING" not in subworkflows
    ):
        log.debug(logid + "Trimming without QC!")
        todos.append(alltrim + "\n\n")

    if (
        "DEDUP" in subworkflows
        and "QC" not in subworkflows
        and "TRIMMING" not in subworkflows
        and "MAPPING" not in subworkflows
    ):
        log.debug(logid + "DEDUP without QC!")
        todos.append(alldedup + "\n\n")

    return todos


@check_run
def fixinclude(
    line,
    loglevel,
    condapath=condapath,
    envpath=envpath,
    workflowpath=workflowpath,
    logfix=logfix,
    nfmode=None,
):
    logid = scriptname + ".Workflows_fixinclude: "

    linelist = list()
    includeline = "include: " if not nfmode else "include {"
    condaline = 'conda:  "' if not nfmode else 'conda "'
    if not any(x in line for x in ["//", "#", "/*", "*/"]):
        toinclude = str.split(line)[-1].replace('"', "")
        toinclude = str.join(os.sep, [workflowpath, toinclude])
        with open(toinclude, "r") as incl:
            for line in mu.comment_remover(incl.readlines()):
                line = re.sub(logfix, "loglevel='" + loglevel + "'", line)
                line = re.sub(condapath, condaline + envpath, line)
                line = _fix_oras(line)
                if includeline in line:
                    line = fixinclude(
                        line, loglevel, condapath, envpath, workflowpath, logfix
                    )
                linelist.append(line)

    toinclude = str.join("", linelist)
    return toinclude


##############################
########Nextflow Subs########
##############################


@check_run
def nf_check_version(v):
    logid = scriptname + ".nf_check_version: "

    if shutil.which("nextflow"):
        jobtorun = ["nextflow", "-v"]
        out = subprocess.run(jobtorun, stdout=subprocess.PIPE)
        check = out.stdout.decode("utf-8").split(" ")[-1]
        if parse_version(v) < parse_version(check):
            log.debug(logid + check)
            return True
    else:
        return shutil.which("nextflow")


@check_run
def sm_check_version(v):
    logid = scriptname + ".sm_check_version: "

    if shutil.which("snakemake"):
        jobtorun = ["snakemake", "-v"]
        out = subprocess.run(jobtorun, stdout=subprocess.PIPE)
        check = out.stdout.decode("utf-8").split(" ")[-1]
        if parse_version(v) < parse_version(check):
            log.debug(logid + check)
            return True
    else:
        return shutil.which("snakemake")


@check_run
def nf_fetch_params(
    configfile, condition=None, combi=None
):  # replaces header.smk for nextflow workflows
    logid = scriptname + ".nf_fetch_params: "
    log.debug(logid + str(configfile) + " " + str(condition) + " " + str(combi))

    config = load_configfile(configfile)
    retconf = collections.defaultdict()

    BINS = config["BINS"]
    if not BINS:
        BINS = binpath

    MAXTHREAD = int(config["MAXTHREADS"])
    # same precedence as header.smk: DEMUX wins over BASECALL over FETCH over plain
    # FASTQ; demultiplexed samples do not exist on disk yet, so they are not checked
    if config.get("DEMUX", False):
        SAMPLES = [os.path.join(x) for x in mdx.demux_samples(config)]
    elif config.get("BASECALL", False):
        SAMPLES = [os.path.join(x) for x in mp.basecall_samples(config)]
    elif config.get("FETCH", False):
        SAMPLES = [os.path.join(x) for x in mp.download_samples(config)]
    else:
        # a pending DEMUX/BASECALL/FETCH (--save) has not written the FASTQ yet,
        # take the names from the config
        SAMPLES = [
            os.path.join(x)
            for x in mp.sampleslong(config, nocheck=config.get("SAMPLES_PENDING") or None)
        ]
    if len(SAMPLES) < 1:
        log.error(logid + "No samples found, please check config file")
        sys.exit(logid + "ERROR: No samples found, please check config file")

    SETUP = (
        tuple(condition)
        if condition
        else mu.keysets_from_dict(config["SETTINGS"], "SAMPLES")[0]
    )
    SETS = os.sep.join(SETUP)
    SETTINGS = mu.sub_dict(config["SETTINGS"], SETUP)

    # Parse SETTINGS
    REFERENCE = SETTINGS.get("REFERENCE")
    REFDIR = str(os.path.dirname(REFERENCE)) if REFERENCE else ""
    INDEX = SETTINGS.get("INDEX")
    INDEX2 = SETTINGS.get("INDEX2")
    UIDX = SETTINGS.get("UIDX")
    PREFIX = SETTINGS.get("PREFIX")
    # SETTINGS without the key ANNOTATION is an annotation with empty GTF and
    # GFF, as in header.smk: the steps below look into ANNO
    ANNO = SETTINGS.get("ANNOTATION") or {}
    ANNOTATION = ANNO.get("GTF") if ANNO else ""
    DECOY = SETTINGS.get("DECOY")
    IP = SETTINGS.get("IP")

    rundedup = config.get("RUNDEDUP")
    prededup = config.get("PREDEDUP")

    if rundedup:
        if prededup:
            log.debug("(PRE)DEDUPLICATION ENABLED")
        else:
            log.debug("DEDUPLICATION ENABLED")

    paired = mp.checkpaired([SAMPLES[0]], config)
    if paired == "paired":
        log.debug("RUNNING NEXTFLOW IN PAIRED READ MODE")
    elif paired == "singlecell":
        log.debug("RUNNING NEXTFLOW IN Singlecell MODE")

    stranded = mp.checkstranded([SAMPLES[0]], config)
    if stranded != "":
        log.debug("RUNNING NEXTFLOW WITH STRANDEDNESS " + str(stranded))

    # save in return dict
    retconf["BINS"] = BINS
    retconf["MAXTHREAD"] = MAXTHREAD
    retconf["SAMPLES"] = str.join(",", SAMPLES)
    retconf["SETS"] = SETS
    LONGSAMPLES = mp.samplecond(SAMPLES, config)
    retconf["LONGSAMPLES"] = str.join(",", LONGSAMPLES)
    SHORTSAMPLES = [os.path.basename(x) for x in SAMPLES]
    retconf["SHORTSAMPLES"] = str.join(",", SHORTSAMPLES)
    retconf["CONDITION"] = os.sep.join(condition) if condition else SETS
    if combi:
        retconf["COMBO"] = (
            combi[0] if combi[0] != "" else None
        )  # + os.sep if combi[0] != "" else None
        retconf["SCOMBO"] = (
            combi[0] + os.sep + combi[1] if combi[0] and combi[1] else None
        )
        if config.get(mp.SET_CONFIG_KEY) and combi[1] and not combi[0]:
            # the run of an analysis set without an upstream combination: its
            # results still lie below <tool>-<set>, {combo} of the Snakemake
            # sub-workflow. There is no combination to name
            retconf["SCOMBO"] = combi[1]
            del retconf["COMBO"]

    sample = SAMPLES[0]
    lsample = LONGSAMPLES[0]
    if paired:
        retconf["PAIRED"] = paired
    if stranded:
        retconf["STRANDED"] = stranded
    for step, prefix in (
        ("QC", "QC"),
        ("TRIMMING", "TRIMMING"),
        ("DEDUP", "DEDUP"),
    ):
        if step not in config:
            continue
        if step == "QC":
            stepenv = config.get("POSTQCENV") or config.get("PREQCENV")
        else:
            _, stepenv = mp.env_bin_from_config(config, step)
        if not stepenv:
            continue
        stepenv = stepenv.split("_")[0]
        step_paired, step_stranded = mp.resolve_sequencing(
            mp.step_sequencing(config, step, SETUP, stepenv), paired, stranded
        )
        retconf[prefix + "PAIRED"] = step_paired
        retconf[prefix + "STRANDED"] = step_stranded
    # Per-step pairedness/strandedness, default to the global values above and
    # overridden below wherever a workflow step defines its own SEQUENCING key.
    MAPPING_PAIRED, MAPPING_STRANDED = paired, stranded
    carried_mseq = mp.carried_mapping_sequencing(config, SETUP)
    if carried_mseq:
        # post sub-configs have no MAPPING section, the value is carried in
        MAPPING_PAIRED, MAPPING_STRANDED = mp.resolve_sequencing(
            carried_mseq, paired, stranded
        )
    if rundedup:
        retconf["RUNDEDUP"] = rundedup
    if prededup:
        retconf["PREDEDUP"] = prededup

    # MAPPING Variables
    if "MAPPING" in config:
        MAPCONF = mu.sub_dict(config["MAPPING"], SETUP)
        MAPPERBIN, MAPPERENV = mp.env_bin_from_config(config, "MAPPING")
        MAPPERENV = MAPPERENV.split("_")[0]
        # Subconfigs (from nf_make_sub) have the toolenv key stripped out;
        # fall back to MAPCONF itself when the toolenv key is absent.
        mapper_dict = MAPCONF.get(MAPPERENV) or MAPCONF
        MAPOPT = mapper_dict.get("OPTIONS", {})
        log.debug(logid + "MAPPINGCONFIG: " + str(SETUP) + "\t" + str(MAPCONF))
        REF = mapper_dict.get("REFERENCE", MAPCONF.get("REFERENCE"))
        MANNO = mapper_dict.get("ANNOTATION", MAPCONF.get("ANNOTATION"))
        MDECOY = mapper_dict.get("DECOY", MAPCONF.get("DECOY"))
        MSEQ = mp.step_sequencing(config, "MAPPING", SETUP, MAPPERENV)
        MAPPING_PAIRED, MAPPING_STRANDED = mp.resolve_sequencing(
            MSEQ, MAPPING_PAIRED, MAPPING_STRANDED
        )
        if REF:
            REFERENCE = REF
            REFDIR = str(os.path.dirname(REFERENCE))
        if MANNO:
            ANNOTATION = MANNO
        else:
            ANNOTATION = (
                ANNO.get("GTF")
                if "GTF" in ANNO and ANNO.get("GTF") != ""
                else ANNO.get("GFF")
            )  # by default GTF format will be used
        if MDECOY and not mu.dict_inst(MDECOY):
            DECOY = os.path.abspath(MDECOY)
        elif mu.dict_inst(DECOY) and DECOY.get(MAPPERENV):
            DECOY = os.path.abspath(DECOY.get(MAPPERENV))
        else:
            DECOY = None
        PRE = MAPCONF.get(
            "PREFIX",
            MAPCONF.get("EXTENSION", MAPOPT.get("PREFIX", MAPOPT.get("EXTENSION"))),
        )
        if PRE and PRE is not None:
            PREFIX = PRE
        if not PREFIX or PREFIX is None:
            PREFIX = MAPPERENV
        IDX = MAPCONF.get("INDEX", mapper_dict.get("INDEX"))
        if IDX:
            INDEX = IDX
        if not INDEX:
            INDEX = str.join(os.sep, [REFDIR, "INDICES", MAPPERENV]) + ".idx"
        keydict = mu.sub_dict(
            MAPOPT,
            ["INDEX"],
        )
        keydict["REF"] = REFERENCE
        keydict["DECOY"] = DECOY
        keydict["ENV"] = MAPPERENV
        unikey = mu.get_dict_hash(keydict)
        UIDX = f"{REFDIR}/INDICES/{MAPPERENV}_{unikey}"
        UIDXNAME = f"{MAPPERENV}_{unikey}"
        INDICES = INDEX.split(",") if INDEX else list(UIDX)
        INDEX = (
            str(os.path.abspath(INDICES[0]))
            if str(os.path.abspath(INDICES[0])) not in UIDX
            else str(os.path.abspath(INDICES[0])) + "_idx"
        )
        INDEX2 = None
        UIDX2 = None
        UIDX2NAME = None
        IDX2 = MAPCONF.get("INDEX2", mapper_dict.get("INDEX2"))
        if IDX2:
            INDEX2 = IDX2
            UIDX2 = f"{REFDIR}/INDICES/{MAPPERENV}_{unikey}_bs"
            UIDX2NAME = f"{MAPPERENV}_{unikey}_bs"
        if not INDEX2 and ("segemehl" in MAPPERENV and "bisulfite" in MAPPERENV):
            if len(INDICES) > 1:
                UIDX2 = expand(
                    "{refd}/INDICES/{mape}/{unikey}.idx2",
                    refd=REFDIR,
                    mape=MAPPERENV,
                    unikey=unik,
                )
                UIDX2NAME = f"{MAPPERENV}_{unikey}_bs"
                INDEX2 = (
                    str(os.path.abspath(INDICES[1]))
                    if str(os.path.abspath(INDICES[1])) not in UIDX2
                    else str(os.path.abspath(INDICES[1])) + "_idx2"
                )
            else:
                UIDX2 = f"{REFDIR}/INDICES/{MAPPERENV}_{unikey}_bs"
                UIDX2NAME = f"{MAPPERENV}_{unikey}_bs"
                INDEX2 = str.join(os.sep, [REFDIR, "INDICES", MAPPERENV]) + ".idx2"

        retconf["MAPPINGREF"] = REFERENCE
        retconf["MAPPINGREFDIR"] = REFDIR
        retconf["MAPPINGANNO"] = ANNOTATION
        retconf["MAPPINGDECOY"] = DECOY
        retconf["MAPPINGIDX"] = INDEX
        retconf["MAPPINGIDX2"] = INDEX2
        retconf["MAPPINGUIDX"] = UIDX
        retconf["MAPPINGUIDX2"] = UIDX2
        retconf["MAPPINGUIDXNAME"] = UIDXNAME
        retconf["MAPPINGUIDX2NAME"] = UIDX2NAME
        retconf["MAPPINGPREFIX"] = PREFIX
        retconf["MAPPINGPAIRED"] = MAPPING_PAIRED
        retconf["MAPPINGSTRANDED"] = MAPPING_STRANDED
        # unique reads, UNIQUEMODE of mapping.smk: complete pairs for paired-end
        # data unless UNIQUEPAIRS of MAPPING is off for the condition
        retconf["MAPPINGUNIQUEMODE"] = (
            "pairs"
            if MAPPING_PAIRED == "paired"
            and mp.mapping_uniquepairs(config, SETUP) == "on"
            else "reads"
        )

    # Peak Calling Variables
    if "PEAKS" in config:
        PEAKCONF = mu.sub_dict(config["PEAKS"], SETUP)
        # same lookup as header.smk, for REFERENCE and ANNOTATION: condition,
        # tool, step level. The sub-config of a post-processing step carries the
        # override of ANNOTATION on step level
        PEAKTOOLCONF = PEAKCONF.get(mp.env_bin_from_config(config, "PEAKS")[1]) or {}
        REF = PEAKCONF.get(
            "REFERENCE",
            PEAKTOOLCONF.get("REFERENCE", config["PEAKS"].get("REFERENCE")),
        )
        if REF:
            REFERENCE = REF
            REFDIR = str(os.path.dirname(REFERENCE))
        ANNOPEAK = PEAKCONF.get(
            "ANNOTATION",
            PEAKTOOLCONF.get("ANNOTATION", config["PEAKS"].get("ANNOTATION")),
        )
        if ANNOPEAK is not None:
            # peaks get annotated only if PEAKS has its own ANNOTATION
            retconf["PEAKANNOTATE"] = "enabled"
        if ANNOPEAK:
            ANNOTATION = ANNOPEAK
        else:
            # by default GTF format will be used, GFF if GTF is empty as in header.smk
            ANNOTATION = (
                ANNO.get("GTF")
                if "GTF" in ANNO and ANNO.get("GTF") != ""
                else ANNO.get("GFF")
            )
        # downstream steps consume the MAPPING output, so default to its pairedness
        PSEQ = mp.step_sequencing(
            config, "PEAKS", SETUP, mp.env_bin_from_config(config, "PEAKS")[1]
        )
        PEAKS_PAIRED, PEAKS_STRANDED = mp.resolve_sequencing(
            PSEQ, MAPPING_PAIRED, MAPPING_STRANDED
        )
        retconf["PEAKPAIRED"] = PEAKS_PAIRED
        retconf["PEAKSTRANDED"] = PEAKS_STRANDED
        if not IP:
            IP = mp.check_IP(SAMPLES, config)
        log.debug(logid + "Running Peak finding for " + IP + " protocol")

        retconf["PEAKREF"] = REFERENCE
        retconf["PEAKREFDIR"] = REFDIR
        retconf["PEAKANNO"] = ANNOTATION
        retconf["PEAKIP"] = IP
        PEAKSBIN, PEAKSENV = mp.env_bin_from_config(config, "PEAKS")
        if "macs" in PEAKSENV:
            # one sample pool decides who is a control and which control an IP gets
            postsamples = mp.get_samples_postprocess(config, "PEAKS")
            pairsamples = config.get("SAMPLES", postsamples)
            # samples of conditions skipped for the step are not called, but can
            # be the control of a sample of another condition
            controlpool = list(pairsamples) + list(config.get("CONTROLSAMPLES") or [])
            PEAKSAMPLES = mp.set_pairing(pairsamples, config, controlpool)

            # one entry per IP sample, "ip" or "ip:control" for samples with an
            # input control, the templates build (bam, control bam) tuples from it
            pairing = list()
            for y in mp.samplecond(PEAKSAMPLES, config):
                control = mp.resolve_peak_control(y, config, controlpool)
                pairing.append(f"{y}:{control}" if control else y)
            log.debug(
                f"{logid} PEAKSAMPLES: {PEAKSAMPLES} \tPAIRING: {pairing} \tpostsamples: {postsamples} \tpairsamples: {pairsamples}"
            )
            retconf["PEAKSAMPLES"] = ",".join(pairing)
            # one track hub for all conditions, same ID as in the Snakemake template
            retconf["PEAKHUB"] = mp.peak_hub_id(pairsamples, config)
            # ChIP QC, opt-in as in peakqc.smk: without the switch neither
            # parameter is set and the template runs no QC
            qcmeta = nf_peak_qc(
                pairsamples,
                mp.samplecond(PEAKSAMPLES, config),
                config,
                PEAKSENV,
                controlpool,
                rundedup,
                ANNOTATION,
            )
            if qcmeta is not None:
                retconf["PEAKCHIPQC"] = "enabled"
                retconf["PEAKQCMETA"] = shlex.quote(json.dumps(qcmeta))
            # FILTER, BLACKLIST, read layout and MACS format of the BAMs of the
            # run, resolved per sample as in the rules of the Snakemake templates
            retconf["PEAKBAMS"] = shlex.quote(
                json.dumps(
                    nf_peak_bams(
                        mp.samplecond(PEAKSAMPLES, config),
                        config,
                        PEAKSENV,
                        controlpool,
                        NF_PEAKTYPES_DEDUP if rundedup else NF_PEAKTYPES,
                        qcmeta["filteronly"] if qcmeta else (),
                    )
                )
            )
            # consensus peak set: samples, labels, groups and minreps as
            # peakconsensus.smk works them out when the sub-workflow starts
            retconf["PEAKCONSENSUS"] = shlex.quote(
                json.dumps(
                    nf_peak_consensus(
                        mp.samplecond(PEAKSAMPLES, config), config, PEAKSENV
                    )
                )
            )
            # summary of the peak calls, part of every run: the IP samples, the
            # control of each and the MACS format of each call as peaksummary.smk
            # works them out
            retconf["PEAKSUMMARY"] = shlex.quote(
                json.dumps(
                    nf_peak_summary(
                        mp.samplecond(PEAKSAMPLES, config),
                        config,
                        PEAKSENV,
                        controlpool,
                        NF_PEAKTYPES_DEDUP if rundedup else NF_PEAKTYPES,
                    )
                )
            )
            # IDR between the replicates, opt-in as in peakidr.smk: without the
            # switch neither parameter is set and the template runs no IDR
            idrpairs = nf_peak_idr(pairsamples, config, PEAKSENV, controlpool)
            if idrpairs is not None:
                retconf["PEAKIDR"] = "enabled"
                retconf["PEAKIDRPAIRS"] = shlex.quote(json.dumps(idrpairs))

    # TRACKS/COUNTING Variables
    for x in ["TRACKS", "COUNTING"]:
        if x in config:
            XBIN, XENV = mp.env_bin_from_config(config, x)
            XCONF = mu.sub_dict(config[x], SETUP)
            XENV = XENV.split("_")[0]
            log.debug(logid + "XCONFIG: " + str(SETUP) + "\t" + str(XCONF))
            # Subconfigs from the non-combo nf_make_sub path have the toolenv
            # key stripped out (same as MAPPING above); fall back to XCONF
            # itself when the toolenv key is absent, otherwise REFERENCE/
            # ANNOTATION/DECOY/SEQUENCING would silently raise KeyError/be lost.
            x_dict = XCONF.get(XENV) if mu.dict_inst(XCONF) else None
            if not mu.dict_inst(x_dict):
                x_dict = XCONF
            REF = x_dict.get(
                "REFERENCE", XCONF.get("REFERENCE", config[x].get("REFERENCE"))
            )
            XANNO = x_dict.get(
                "ANNOTATION", XCONF.get("ANNOTATION", config[x].get("ANNOTATION"))
            )
            XDECOY = x_dict.get("DECOY", XCONF.get("DECOY", config[x].get("DECOY")))
            XSEQ = mp.step_sequencing(config, x, SETUP, XENV)
            # TRACKS/COUNTING consume the MAPPING output, so default to its pairedness
            x_paired, x_stranded = mp.resolve_sequencing(
                XSEQ, MAPPING_PAIRED, MAPPING_STRANDED
            )
            retconf[x + "PAIRED"] = x_paired
            retconf[x + "STRANDED"] = x_stranded
            if x == "TRACKS":
                # the hub of the run as GenerateTrack of ucsc.smk gets it (uid and
                # options): the prefix of the hub files, published below TRACKS,
                # and for an analysis set the name and the labels of its hub,
                # which come before the options of the tool
                retconf["TRACKSHUB"] = os.path.basename(mp.track_hub_uid(config, SETS))
                hubopts = mp.track_hub_options(config, "")
                if hubopts:
                    retconf["TRACKSHUBOPTS"] = shlex.quote(hubopts)
                if XENV == "ucsc":
                    # what GenerateTrack of ucsc.smk resolves per sample: the tool
                    # options of the condition of the sample for the hub call, and
                    # the file that marks its tracks as listed in the hub of the
                    # run (another one for a sample that several sets share)
                    retconf["TRACKMETA"] = shlex.quote(
                        json.dumps(
                            {
                                sample: {
                                    "options": mp.track_options(config, sample),
                                    "done": mp.track_done_flag(config, sample),
                                }
                                for sample in LONGSAMPLES
                            }
                        )
                    )
            if XANNO:
                ANNOTATION = XANNO
            else:
                ANNOTATION = (
                    ANNO.get("GTF") if "GTF" in ANNO else ANNO.get("GFF")
                )  # by default GTF format
            if XDECOY and not mu.dict_inst(XDECOY):
                DECOY = os.path.abspath(XDECOY)
            elif mu.dict_inst(DECOY) and DECOY.get(XENV):
                DECOY = os.path.abspath(DECOY.get(XENV))
            else:
                DECOY = None
            if REF:
                REFERENCE = REF
                REFDIR = str(os.path.dirname(REFERENCE))
            if XENV in ["salmon", "kallisto", "simpleaf"]:
                IDX = XCONF.get("INDEX")
                if IDX:
                    INDEX = IDX
                else:
                    INDEX = str.join(os.sep, [REFDIR, "INDICES", XENV]) + ".idx"
                    keydict = mu.sub_dict(
                        mp.tool_params(SAMPLES[0], None, config, x, XENV)["OPTIONS"],
                        ["INDEX"],
                    )
                    keydict["REF"] = REFERENCE
                    keydict["DECOY"] = DECOY
                    keydict["ENV"] = XENV
                    unikey = mu.get_dict_hash(keydict)
                    UIDX = f"{REFDIR}/INDICES/{XENV}_{unikey}.idx"
                    UIDXNAME = f"{XENV}_{unikey}"
                INDICES = INDEX.split(",") if INDEX else list(UIDX)
                INDEX = (
                    str(os.path.abspath(INDICES[0]))
                    if str(os.path.abspath(INDICES[0])) not in UIDX
                    else str(os.path.abspath(INDICES[0])) + "_idx"
                )
                retconf[x + "IDX"] = INDEX
                retconf[x + "UIDX"] = UIDX
                retconf[x + "UIDXNAME"] = UIDXNAME
            elif XBIN == "featureCounts":
                fdict = config[x].get("FEATURES")
                # flist = [f"-t {k} -g {v}" for k, v in fdict.items()]
                retconf[x + "FEATLIST"] = ",".join(fdict.keys())
                retconf[x + "IDLIST"] = ",".join(fdict.values())

            retconf[x + "REF"] = REFERENCE
            retconf[x + "REFDIR"] = REFDIR
            retconf[x + "ANNO"] = ANNOTATION
            retconf[x + "DECOY"] = DECOY

    # DE/DEU/DAS/DTU Variables
    for x in ["DE", "DEU", "DAS", "DTU"]:
        if x in config:
            XCONF = mu.sub_dict(config[x], SETUP)
            XBIN, XENV = mp.env_bin_from_config(config, x)
            XENV = XENV.split("_")[0]
            log.debug(logid + "XCONFIG: " + str(SETUP) + "\t" + str(XCONF))
            # Subconfigs from the non-combo nf_make_sub path have the toolenv
            # key stripped out (same as MAPPING/TRACKS/COUNTING above); fall
            # back to XCONF itself when the toolenv key is absent, otherwise
            # REFERENCE/ANNOTATION/DECOY/SEQUENCING would silently raise
            # KeyError/be lost.
            x_dict = XCONF.get(XENV) if mu.dict_inst(XCONF) else None
            if not mu.dict_inst(x_dict):
                x_dict = XCONF
            REF = x_dict.get(
                "REFERENCE", XCONF.get("REFERENCE", config[x].get("REFERENCE"))
            )
            XANNO = x_dict.get(
                "ANNOTATION", XCONF.get("ANNOTATION", config[x].get("ANNOTATION"))
            )
            XDECOY = x_dict.get("DECOY", XCONF.get("DECOY", config[x].get("DECOY")))
            XSEQ = mp.step_sequencing(config, x, SETUP, XENV)
            if x == "DTU":
                # DTU's default salmon path quantifies directly from
                # TRIMMED_FASTQ, independent of the MAPPING step, so fall
                # back to the global layout
                x_paired, x_stranded = mp.resolve_sequencing(XSEQ, paired, stranded)
            else:
                # DE/DEU/DAS consume the MAPPING output, so default to its pairedness
                x_paired, x_stranded = mp.resolve_sequencing(
                    XSEQ, MAPPING_PAIRED, MAPPING_STRANDED
                )
            retconf[x + "PAIRED"] = x_paired
            retconf[x + "STRANDED"] = x_stranded
            if XANNO:
                ANNOTATION = XANNO
            else:
                ANNOTATION = (
                    ANNO.get("GTF") if "GTF" in ANNO else ANNO.get("GFF")
                )  # by default GTF format
            if XDECOY and not mu.dict_inst(XDECOY):
                DECOY = os.path.abspath(XDECOY)
            elif mu.dict_inst(DECOY) and DECOY.get(XENV):
                DECOY = os.path.abspath(DECOY.get(XENV))
            else:
                DECOY = None
            log.debug(
                logid
                + f"SETUP: {SETUP}\tREF: {REF}\tXANNO: {XANNO}\tXDECOY: {XDECOY}\tDECOY: {DECOY}"
            )
            if REF:
                REFERENCE = REF
                REFDIR = str(os.path.dirname(REFERENCE))
            counted = None
            if x == "DE" and mp.de_counton(config) == "peaks":
                # DE on consensus peaks: samples, read layouts, tool options,
                # replicates, comparisons and cutoffs as the Snakemake template
                # resolves them, for the templates <tool>_DE_peaks.nf. The
                # replicates are the DE samples, not all samples of the run
                retconf["DEPEAKS"] = shlex.quote(
                    json.dumps(
                        nf_de_peaks(
                            config,
                            mp.env_bin_from_config(config, x)[1],
                            combi[0] if combi and combi[0] else "",
                        )
                    )
                )
            else:
                # DESAMPLES of deseq2_DE.smk and edger_DE.smk: the samples in
                # DE.EXCLUDE are no DE samples, they are neither counted nor a
                # replicate, and a comparison of all groups is one of the groups
                # that are left. The templates read the samples as the
                # parameter DESAMPLES. The other steps do not read EXCLUDE here,
                # as their Snakemake templates
                counted = LONGSAMPLES
                if x == "DE":
                    counted = mp.without_excluded(LONGSAMPLES, config, x)
                    retconf["DESAMPLES"] = str.join(",", counted)
                REPS = mp.get_reps(
                    [s + "_mapped_sorted_unique.counts.gz" for s in counted],
                    config,
                    x,
                    "nf",
                )
                retconf[x + "REPS"] = f"'{REPS}'"
            comparison = mp.comparable_as_string(
                config, x, counted if x == "DE" else None
            )
            compstr = ",".join([i.split(":")[0] for i in comparison.split(",")])
            retconf[x + "COMP"] = comparison
            retconf[x + "COMPS"] = compstr
            pval = mp.get_cutoff_as_string(config, x, "padj")
            lfc = mp.get_cutoff_as_string(config, x, "lfc")
            retconf[x + "PVAL"] = pval
            retconf[x + "LFC"] = lfc
            if x == "DTU":
                COUNTTOOL = mp.tool_params(SAMPLES[0], None, config, x, XENV)[
                    "OPTIONS"
                ].get("COUNTTOOL", "salmon")
                retconf[x + "COUNTTOOL"] = COUNTTOOL
                if COUNTTOOL == "salmon":
                    IDX = XCONF.get("INDEX")
                    if IDX:
                        INDEX = IDX
                    if not INDEX:
                        INDEX = str.join(os.sep, [REFDIR, "INDICES", XENV]) + ".idx"
                        keydict = mu.sub_dict(
                            mp.tool_params(SAMPLES[0], None, config, x, XENV)[
                                "OPTIONS"
                            ],
                            ["INDEX"],
                        )
                        keydict["REF"] = REFERENCE
                        keydict["DECOY"] = DECOY
                        keydict["ENV"] = XENV
                        unikey = mu.get_dict_hash(keydict)
                        UIDX = f"{REFDIR}/INDICES/{XENV}_{unikey}.idx"
                        UIDXNAME = f"{XENV}_{unikey}"
                    INDICES = INDEX.split(",") if INDEX else list(UIDX)
                    INDEX = (
                        str(os.path.abspath(INDICES[0]))
                        if str(os.path.abspath(INDICES[0])) not in UIDX
                        else str(os.path.abspath(INDICES[0])) + "_idx"
                    )
                    retconf[x + "IDX"] = INDEX
                    retconf[x + "UIDX"] = UIDX
                    retconf[x + "UIDXNAME"] = UIDXNAME
                else:
                    # Long-read quantifiers (e.g. oarfish) quantify directly
                    # from the genome-mapped BAM, no transcript index needed.
                    retconf[x + "IDX"] = ""
                    retconf[x + "UIDX"] = ""
                    retconf[x + "UIDXNAME"] = ""
            elif x == "DE":
                retconf[x + "COUNTTOOL"] = mp.tool_params(
                    SAMPLES[0], None, config, x, XENV
                )["OPTIONS"].get("COUNTTOOL", "featureCounts")
            elif x in ("DEU", "DAS"):
                retconf[x + "COUNTTOOL"] = mp.tool_params(
                    SAMPLES[0], None, config, x, XENV
                )["OPTIONS"].get("COUNTTOOL", "featureCounts")
                if x == "DAS" and XBIN == "DIEGO.py":
                    cnd = [
                        os.path.join(os.sep.join(["Just", "A", "Placeholder", "Here"]), x)
                        + "_mapped_sorted_unique.counts.gz"
                        for x in LONGSAMPLES
                    ]
                    retconf[x + "SAMPLES"] = (
                        "'"
                        + mp.get_diego_samples(cnd, config, x)
                        .replace(os.linesep, "|")
                        .replace("\t", ":")
                        + "'"
                    )
                    retconf[x + "GROUPS"] = (
                        "'"
                        + mp.get_diego_groups(cnd, config, x)
                        .replace(os.linesep, "|")
                        .replace("\t", ":")
                        + "'"
                    )
            retconf[x + "REF"] = REFERENCE
            retconf[x + "REFDIR"] = REFDIR
            retconf[x + "ANNO"] = ANNOTATION
            retconf[x + "DECOY"] = DECOY

    # CIRCS Variables
    if "CIRCS" in config:
        CIRCCONF = mu.sub_dict(config["CIRCS"], SETUP)
        CIRCBIN, CIRCENV = mp.env_bin_from_config(config, "CIRCS")
        log.debug(logid + "CIRCCONFIG: " + str(SETUP) + "\t" + str(CIRCCONF))
        REF = CIRCCONF.get("REFERENCE")
        if REF:
            REFERENCE = REF
            REFDIR = str(os.path.dirname(REFERENCE))
        CANNO = CIRCCONF.get("ANNOTATION")
        if CANNO:
            ANNOTATION = CANNO
        else:
            ANNOTATION = (
                ANNO.get("GTF") if "GTF" in ANNO else ANNO.get("GFF")
            )  # by default GTF format will be used

        CSEQ = mp.step_sequencing(config, "CIRCS", SETUP, CIRCENV)
        CIRCS_PAIRED, CIRCS_STRANDED = mp.resolve_sequencing(
            CSEQ, MAPPING_PAIRED, MAPPING_STRANDED
        )

        retconf["CIRCSREF"] = REFERENCE
        retconf["CIRCSREFDIR"] = REFDIR
        retconf["CIRCSANNO"] = ANNOTATION
        retconf["CIRCSPAIRED"] = CIRCS_PAIRED
        retconf["CIRCSSTRANDED"] = CIRCS_STRANDED

    # FUSIONS Variables
    if "FUSIONS" in config:
        FUSCONF = mu.sub_dict(config["FUSIONS"], SETUP)
        FUSBIN, FUSENV = mp.env_bin_from_config(config, "FUSIONS")
        log.debug(logid + "FUSIONSCONFIG: " + str(SETUP) + "\t" + str(FUSCONF))
        REF = FUSCONF.get("REFERENCE")
        if REF:
            REFERENCE = REF
            REFDIR = str(os.path.dirname(REFERENCE))
        FANNO = FUSCONF.get("ANNOTATION")
        if FANNO:
            ANNOTATION = FANNO
        else:
            ANNOTATION = (
                ANNO.get("GTF") if "GTF" in ANNO else ANNO.get("GFF")
            )  # by default GTF format will be used

        FSEQ = mp.step_sequencing(config, "FUSIONS", SETUP, FUSENV)
        FUSIONS_PAIRED, FUSIONS_STRANDED = mp.resolve_sequencing(
            FSEQ, MAPPING_PAIRED, MAPPING_STRANDED
        )

        retconf["FUSIONSREF"] = REFERENCE
        retconf["FUSIONSREFDIR"] = REFDIR
        retconf["FUSIONSANNO"] = ANNOTATION
        retconf["FUSIONSPAIRED"] = FUSIONS_PAIRED
        retconf["FUSIONSSTRANDED"] = FUSIONS_STRANDED
        retconf["FUSIONSLIB"] = FUSCONF.get(FUSENV, {}).get("OPTIONS", {}).get(
            "INDEX", ""
        ) or os.path.join(REFDIR, "CTAT", FUSENV)

    postde = (config.get("DE") or {}).get("POSTDE")
    if postde and postde.get("enabled"):
        retconf["POSTDE_ENABLED"] = True
        retconf["POSTDE_INPUTS"] = postde.get("inputs", "")

    retconf["REFERENCE"] = REFERENCE
    retconf["REFDIR"] = REFDIR
    retconf["IP"] = IP

    # Resolve all annotation paths to absolute paths once, so every nf
    # process can read them reliably regardless of its own work directory
    # (mirrors the equivalent hardening in workflows/header.smk).
    for key in list(retconf.keys()):
        if key.endswith("ANNO") and isinstance(retconf[key], str) and retconf[key]:
            retconf[key] = os.path.abspath(retconf[key])

    return retconf


@check_run
def nf_tool_params(
    sample: str,
    runstate: str,
    config: dict,
    subwork: str,
    toolenv: str,
    toolbin: str,
    workflows: str | None = None,
    condition: str | None = None,
):
    logid = scriptname + ".nf_tool_params: "
    log.debug(
        logid
        + "Samples: "
        + str(sample)
        + ", "
        + str.join(
            ",",
            map(
                str, [runstate, config, subwork, toolenv, toolbin, workflows, condition]
            ),
        )
    )

    if " " in toolbin:
        toolbin = toolbin.replace(" ", "_")
    # if "_" in toolenv:
    #    toolenv = toolenv.split("_")[0]

    np = OrderedDict()
    x = sample.split(os.sep)[:-1]
    if runstate is None:
        runstate = mp.runstate_from_sample([sample], config)[0]
    if runstate not in x:
        x.append(runstate)

    tp = list()

    if not workflows:
        if toolenv:
            toolentry = mu.sub_dict(config[subwork], x)[toolenv.split("_")[0]]
            if toolenv.split("_")[0] in SKIP_UNCONFIGURED.get(subwork, ()):
                # as in the Snakemake templates of these tools, an entry
                # without OPTIONS runs the tool without options
                np = toolentry.get("OPTIONS") or OrderedDict()
            else:
                np = toolentry["OPTIONS"]
        else:
            np = mu.sub_dict(config[subwork], x)["OPTIONS"]
        if subwork in mp.COUNT_STAGES:
            np = mp.normalize_count_options(np)
        if subwork == "QC":
            qcprefix = "POSTQC" if toolenv == "rustqc" else "PREQC"
            tp.append(
                "--"
                + qcprefix
                + "ENV "
                + toolenv
                + " --"
                + qcprefix
                + "BIN "
                + toolbin
                + " "
            )
        else:
            tp.append(
                "--"
                + subwork
                + "ENV "
                + toolenv
                + " --"
                + subwork
                + "BIN "
                + toolbin
                + " "
            )

        toolpar = list()
        if subwork == "MAPPING" and any(t in ["star", "rustar"] for t in [toolenv, toolbin]):
            np['INDEX'] = mp.fixRunParameters(config, toolenv, sample, None, 'MAPPING', 'INDEX', "--sjdbGTFfile", "--sjdbGTFfile tmp_anno")
        for key, val in np.items():
            pars = val if val and val != "" else None
            if pars:
                # quoted for the shell that runs the call, an option value can
                # hold quotes itself (-e 'mapq >= 30')
                tp.append(
                    "--" + toolenv + "_params_" + str(key) + " " + shlex.quote(pars + " ")
                )
    else:
        for subwork in workflows:
            sd = mu.sub_dict(config[subwork], condition)
            log.debug(logid + "SD: " + str(sd))
            if sd.get("ENV") and sd.get("BIN"):
                toolenv, toolbin = map(str, [sd["ENV"], sd["BIN"]])

            np = sd[toolenv.split("_")[0]]["OPTIONS"] if toolenv else sd["OPTIONS"]
            if subwork in mp.COUNT_STAGES:
                np = mp.normalize_count_options(np)
            if subwork == "QC":
                qcprefix = "POSTQC" if toolenv == "rustqc" else "PREQC"
                tp.append(
                    "--"
                    + qcprefix
                    + "ENV "
                    + toolenv
                    + " --"
                    + qcprefix
                    + "BIN "
                    + toolbin
                    + " "
                )
            else:
                tp.append(
                    "--"
                    + subwork
                    + "ENV "
                    + toolenv
                    + " --"
                    + subwork
                    + "BIN "
                    + toolbin
                    + " "
                )

            toolpar = list()
            for key, val in np.items():
                pars = val if val and val != "" else None
                if pars:
                    tp.append(
                        "--"
                        + toolenv
                        + "_params_"
                        + str(key)
                        + " "
                        + shlex.quote(pars + " ")
                    )

    log.debug(logid + "DONE: " + str(tp))
    return " ".join(tp)


# Post-processing tools whose Nextflow template reads the OPTIONS of each
# sample's own condition with sample_params() of header.nf
NF_CONDPARAMS_TOOLS = ("macs2", "macs3")


@check_run
def nf_cond_tool_params(samples: list, config: dict, subwork: str, toolenv: str) -> str:
    """OPTIONS of every condition of a post-processing step as one parameter.

    A post-processing sub-workflow runs once for all conditions, nf_tool_params
    only passes the options of the first sample. Snakemake looks them up per
    sample with tool_params(wildcards.file, ...), the same lookup is used here.
    Returns "--<toolenv>_condparams '<json>'" with the JSON mapping the condition
    path to its OPTIONS, or "" for tools not in NF_CONDPARAMS_TOOLS.
    """
    if toolenv.split("_")[0] not in NF_CONDPARAMS_TOOLS:
        return ""
    bycond = OrderedDict()
    for sample in samples:
        cond = os.sep.join(sample.split(os.sep)[:-1])
        if cond in bycond:
            continue
        options = mp.tool_params(sample, None, config, subwork, toolenv).get("OPTIONS")
        bycond[cond] = {str(k): str(v) for k, v in (options or {}).items() if v}
    return "--" + toolenv + "_condparams " + shlex.quote(json.dumps(bycond))


# BAM types the MACS templates call peaks on, PEAKTYPES of both engines
NF_PEAKTYPES = ("sorted", "sorted_unique")
NF_PEAKTYPES_DEDUP = NF_PEAKTYPES + ("sorted_dedup", "sorted_unique_dedup")


@check_run
def nf_peak_bams(
    ips: list, config: dict, toolenv: str, pool: list, types, others=()
) -> dict:
    """What the Nextflow MACS templates need to know about the BAMs of a PEAKS run.

    The rules FilterPeakBam and FindPeaks of the Snakemake templates ask
    MONSDA.Params per sample (wildcards.file), a run covers all conditions.
    The same functions are called here at generation time, the templates read
    the result with sample_meta('PEAKBAMS', sample) of header.nf when they
    build the input channels, so the values are inputs of the tasks and a
    changed value runs them again with -resume.

    Parameters
    ----------
    ips : list
        samples peaks are called for, in samplecond form
    config : dict
        sub-config of the PEAKS run
    toolenv : str
        peak caller the options are read for
    pool : list
        samples of the run with the samples that are only searched for controls
    types : iterable
        BAM types of the run
    others : iterable, optional
        samples whose BAMs are filtered although they are neither an IP nor
        the control of one, see nf_peak_qc

    Returns
    -------
    dict
        sample key -> filter (FILTER, arguments of samtools view), blacklist
        (BLACKLIST, path of a BED file), layout (paired, single, ...), for
        every IP and every control; IPs also get format (BAM type -> BAM or
        BAMPE). Empty values are left out.
    """
    bams = OrderedDict()

    def add(sample):
        if not sample or sample in bams:
            return
        entry = OrderedDict(
            filter=mp.peak_filter(sample, config, toolenv),
            blacklist=mp.peak_blacklist(sample, config),
            layout=mp.peak_sequencing(sample, config, toolenv, pool),
        )
        bams[sample] = OrderedDict((k, v) for k, v in entry.items() if v)

    for ip in ips:
        add(ip)
        add(mp.resolve_peak_control(ip, config, pool))
        bams[ip]["format"] = OrderedDict(
            (bamtype, mp.peak_bam_format(ip, bamtype, config, toolenv, pool))
            for bamtype in types
        )
    for sample in others:
        add(sample)
    return bams


@check_run
def nf_peak_consensus(ips: list, config: dict, toolenv: str) -> dict:
    """What the Nextflow process PeakConsensus needs to know about the run.

    peakconsensus.smk works this out with MONSDA.Params when the Snakemake
    sub-workflow starts (PEAKIPS, PEAKLABELS, PEAKGROUPS, PEAKMINREPS). The
    same calls are made here at generation time, the template reads the
    result as the parameter PEAKCONSENSUS and hands it to the process as an
    input, so a changed value runs the task again with -resume.

    Parameters
    ----------
    ips : list
        samples peaks are called for, in samplecond form
    config : dict
        sub-config of the PEAKS run
    toolenv : str
        peak caller the options are read for

    Returns
    -------
    dict
        samples (sorted, the order of the peak files and of the columns of
        the boolean table), labels and groups (one per sample, a comma in a
        group label is written as ``_``) and minreps

    Raises
    ------
    ConfigError
        if two samples get the same label or CONSENSUS cannot be read
    """
    samples = sorted(set(ips))
    labels = mp.peak_labels(samples)
    groups = [x.replace(",", "_") for x in mp.peak_groups(samples, config)]
    minreps = mp.peak_minreps(samples, config, toolenv)
    log.info(
        "PEAKCONSENSUS: minreps "
        + str(minreps)
        + ", samples and groups: "
        + str(list(zip(labels, groups)))
    )
    return OrderedDict(samples=samples, labels=labels, groups=groups, minreps=minreps)


@check_run
def nf_peak_summary(ips: list, config: dict, toolenv: str, pool: list, types) -> dict:
    """What the Nextflow process PeakSummary needs to know about the run.

    peaksummary.smk works this out with MONSDA.Params when the Snakemake
    sub-workflow starts (PEAKIPS, PEAKSUMMARYCONTROLS, PEAKSUMMARYTYPES,
    PEAKSUMMARYFORMATS). The same calls are made here at generation time, the
    template reads the result as the parameter PEAKSUMMARY and hands it to the
    process as an input.

    Parameters
    ----------
    ips : list
        samples peaks are called for, in samplecond form
    config : dict
        sub-config of the PEAKS run
    toolenv : str
        peak caller the options are read for
    pool : list
        samples of the run with the samples that are only searched for controls
    types : iterable
        BAM types of the run

    Returns
    -------
    dict
        samples (sorted, PEAKIPS), controls (the control FindPeaks gets for
        each sample in their order, ``-`` without one), controlbams (the
        controls, each once and sorted: the BAMs the rule waits for), types
        and formats (BAM or BAMPE, the format FindPeaks gives MACS for each
        call, sample by sample and type by type: reads are counted for BAM,
        fragments for BAMPE)
    """
    samples = sorted(set(ips))
    controls = mp.peak_summary_controls(samples, config, pool)
    return OrderedDict(
        samples=samples,
        controls=controls,
        controlbams=sorted(set(controls) - {"-"}),
        types=list(types),
        formats=mp.peak_summary_formats(samples, list(types), config, toolenv, pool),
    )


@check_run
def nf_peak_idr(samples: list, config: dict, toolenv: str, pool: list):
    """Replicate pairs of a PEAKS run for the Nextflow processes PeakIDR and PeakIDRSummary.

    peakidr.smk asks MONSDA.Params for the pairs when the Snakemake
    sub-workflow starts and for the file type and the idr arguments of a pair
    in the rule. The same calls are made here at generation time, the template
    reads the result as the parameter PEAKIDRPAIRS.

    Parameters
    ----------
    samples : list
        samples of the PEAKS step, IP samples and controls, as for set_pairing
    config : dict
        sub-config of the PEAKS run
    toolenv : str
        peak caller the options are read for
    pool : list
        samples of the run with the samples that are only searched for controls

    Returns
    -------
    dict or None
        None if IDR is not switched on. Otherwise ``pairs``, a list in the
        order of the names with name (``<group>/<a>_vs_<b>``, the path of the
        result below the IDR directory), a and b (the two samples in
        samplecond form), ptype (narrowPeak, broadPeak, or empty for a pair of
        one narrow and one broad sample) and opts (the tool option IDR). The
        list is empty if no group has two IP samples

    Raises
    ------
    ConfigError
        if IDR is neither true nor false, two pairs get the same name or the
        tool option IDR differs within a pair
    """
    if not mp.peak_idr(config):
        return None
    names = mp.peak_idr_names(mp.get_idr_pairs(samples, config, pool))
    pairs = list()
    for name in sorted(names):
        pairs.append(
            OrderedDict(
                name=name,
                a=names[name][0],
                b=names[name][1],
                ptype=mp.peak_idr_filetype(names[name], config, toolenv),
                opts=mp.peak_idr_options(names[name], config, toolenv),
            )
        )
    if pairs:
        log.info("PEAKIDR: pairs: " + str(sorted(names)))
    else:
        log.warning(mp.peak_idr_no_pairs(config))
    return OrderedDict(pairs=pairs)


# tool options of the ChIP QC that are used in one call for all samples of the
# QC (peak_qc_run_option) and the ones that follow the condition of a sample
# (peak_qc_option), as the rules of peakqc.smk read them
NF_PEAKQC_RUN_OPTIONS = ("FINGERPRINT", "CORRELATION", "CORRPLOT", "MULTI")
NF_PEAKQC_SAMPLE_OPTIONS = ("PRESEQ", "CROSSCORR")


@check_run
def nf_peak_qc(
    samples: list,
    ips: list,
    config: dict,
    toolenv: str,
    pool: list,
    rundedup,
    annotation,
):
    """What the Nextflow processes of the ChIP QC need to know about a PEAKS run.

    peakqc.smk works this out with MONSDA.Params when the Snakemake
    sub-workflow starts (PEAKQCTYPE, PEAKQCSAMPLES, PEAKQCLABELS, PEAKQCANNO,
    PEAKQCANNOFMT, PEAKQCEXTEND and the tool options of the rules that run
    once) and in the rules that run per sample (read layout and tool options
    of the condition of the sample). The same calls are made here at
    generation time, the template reads the result as the parameter
    PEAKQCMETA. The IP samples and their labels (PEAKIPS, PEAKLABELS) are
    those of the consensus peak set, see nf_peak_consensus.

    Parameters
    ----------
    samples : list
        samples of the PEAKS step, IP samples and controls, as for set_pairing
    ips : list
        samples peaks are called for, in samplecond form
    config : dict
        sub-config of the PEAKS run
    toolenv : str
        peak caller the options are read for
    pool : list
        samples of the run with the samples that are only searched for controls
    rundedup
        true if the run has deduplicated BAMs
    annotation
        annotation of the PEAKS step as nf_fetch_params resolved it

    Returns
    -------
    dict or None
        None if the QC is not switched on. Otherwise type (BAM type of the
        QC), samples (IP samples and controls, sorted) and labels (one per
        sample), extend (--extendReads if every sample is paired-end), anno
        (absolute path of the annotation) and annofmt (-gtf or -gff3) if the
        run has an annotation, run (tool options of the calls for all
        samples; PROFILE and ANNOTATE only with an annotation), sample
        (sample key -> paired and the tool options PRESEQ, CROSSCORR and, for
        an IP sample of a run with annotation, ANNOTATE) and filteronly
        (samples of the QC that are neither an IP nor the control of one,
        their BAMs are filtered for the QC only). Empty values are left out
        of run and sample.

    Raises
    ------
    ConfigError
        if CHIPQC is neither true nor false, two samples get the same label,
        a tool option is not a string or an option of a call for all samples
        differs between conditions
    """
    if not mp.peak_chipqc(config):
        return None
    qctype = "sorted_unique_dedup" if rundedup else "sorted_unique"
    ips = sorted(set(ips))
    qcsamples = sorted(set(ips) | set(mp.get_peak_controls(config, samples, pool)))
    labels = mp.peak_labels(qcsamples)
    anno = (
        os.path.abspath(annotation)
        if annotation and isinstance(annotation, str)
        else None
    )
    log.info(
        "PEAKQC: BAM type "
        + qctype
        + ", samples: "
        + str(labels)
        + ", annotation: "
        + str(anno)
    )
    meta = OrderedDict(type=qctype, samples=qcsamples, labels=labels)
    meta["extend"] = (
        "--extendReads" if mp.peak_all_paired(qcsamples, config, toolenv, pool) else ""
    )
    run = OrderedDict(
        (key, mp.peak_qc_run_option(qcsamples, config, toolenv, key))
        for key in NF_PEAKQC_RUN_OPTIONS
    )
    if anno:
        meta["anno"] = anno
        meta["annofmt"] = (
            "-gff3"
            if re.search(r"\.gff3?(\.gz)?$", anno, flags=re.IGNORECASE)
            else "-gtf"
        )
        run["PROFILE"] = mp.peak_qc_run_option(qcsamples, config, toolenv, "PROFILE")
        run["ANNOTATE"] = mp.peak_qc_run_option(ips, config, toolenv, "ANNOTATE")
    else:
        log.warning(
            "PEAKQC: no annotation, the profile over genes and the annotation of "
            "the peaks are left out"
        )
    meta["run"] = OrderedDict((k, v) for k, v in run.items() if v)
    persample = OrderedDict()
    for sample in qcsamples:
        entry = OrderedDict()
        if mp.peak_sequencing(sample, config, toolenv, pool) == "paired":
            entry["paired"] = True
        for key in NF_PEAKQC_SAMPLE_OPTIONS:
            entry[key] = mp.peak_qc_option(sample, config, toolenv, key)
        if anno and sample in ips:
            entry["ANNOTATE"] = mp.peak_qc_option(sample, config, toolenv, "ANNOTATE")
        entry = OrderedDict((k, v) for k, v in entry.items() if v)
        if entry:
            persample[sample] = entry
    meta["sample"] = persample
    called = set(ips) | {mp.resolve_peak_control(x, config, pool) for x in ips}
    meta["filteronly"] = [x for x in qcsamples if x not in called]
    return meta


@check_run
def nf_de_peaks(config: dict, toolenv: str, scombo: str) -> dict:
    """What the Nextflow templates of DE on consensus peaks need to know about the run.

    deseq2_DE.smk and edger_DE.smk work this out with MONSDA.Params when the
    Snakemake sub-workflow starts and in their rules (DE.COUNTON "peaks"). The
    same calls are made here at generation time, the templates
    <tool>_DE_peaks.nf read the result as the parameter DEPEAKS and hand a
    process what it needs as an input, so a changed value runs the task again
    with -resume.

    Parameters
    ----------
    config : dict
        sub-config of the DE run, with DE.COUNTON, DE.PEAKTOOL and SAMPLES
        without the controls of the peak calling (create_subworkflow)
    toolenv : str
        DEENV of the run, e.g. deseq2_DE
    scombo : str
        mapping combination of the run, "" without one

    Returns
    -------
    dict
        dir: directory of the PEAKS run the files are read from (for the DE run
        of an analysis set the PEAKS run of the same set, mp.de_peak_dir), type: BAM type
        of the filtered BAMs and of the consensus set, samples: the DE samples
        in samplecond form, sample: sample -> quant (tool option QUANT of its
        condition) and paired (its filtered BAM holds read pairs), reps: file
        (the arguments file get_reps_file names for build_count_table.py) and
        args (its lines), compare and comps: the comparisons and their names,
        spike: control genes are named in the tool option DE, depara: that
        option, pv and lfc: the cutoffs. Empty values are left out per sample.
    """
    tool = toolenv.split("_")[0]
    usededup = config.get("RUNDEDUP", False)
    peaktool = mp.resolve_peak_env(config)
    peakdir = mp.de_peak_dir(config, scombo)
    peaktype = "sorted_unique_dedup" if usededup else "sorted_unique"
    # DESAMPLES of the Snakemake templates: the samples in DE.EXCLUDE are no DE samples
    samples = mp.without_excluded(mp.samplecond(config["SAMPLES"], config), config, "DE")
    # {combo} of the Snakemake template and SCOMBO of the Nextflow one, for an
    # analysis set the tool with the set
    combo = os.sep.join(
        [x for x in [scombo, mp.set_tool_dir(toolenv, config.get(mp.SET_CONFIG_KEY))] if x]
    )
    counts = [
        f"DE/{combo}/Featurecounts/{x}_mapped_{peaktype}.counts.gz" for x in samples
    ]
    persample = OrderedDict()
    for sample in samples:
        entry = OrderedDict()
        quant = mp.tool_params(sample, None, config, "DE", tool)["OPTIONS"].get("QUANT", "")
        if quant:
            entry["quant"] = quant
        if mp.peak_sequencing(sample, config, peaktool) == "paired":
            entry["paired"] = True
        persample[sample] = entry
    # the file of the rule prepare_count_table; it is written below the current
    # directory as for Snakemake, the task writes its own copy from the lines
    repsfile = mp.get_reps_file(counts, config, "DE")[1:]
    with open(repsfile) as fh:
        repsargs = fh.read().splitlines()
    comparison = mp.comparable_as_string(config, "DE", samples)
    depara = mp.tool_params(samples[0], None, config, "DE", tool)["OPTIONS"].get("DE", "")
    meta = OrderedDict()
    meta["dir"] = peakdir
    meta["type"] = peaktype
    meta["samples"] = samples
    meta["sample"] = persample
    meta["reps"] = OrderedDict(file=repsfile, args=repsargs)
    meta["compare"] = comparison
    meta["comps"] = [i.split(":")[0] for i in comparison.split(",")]
    meta["spike"] = True if "controlgenes=" in depara else False
    meta["depara"] = depara
    meta["pv"] = mp.get_cutoff_as_string(config, "DE", "padj")
    meta["lfc"] = mp.get_cutoff_as_string(config, "DE", "lfc")
    return meta


@check_run
def nf_get_processes(config):
    return get_processes(config)


def _pending_first_stage_samples(config):
    """Samples a first stage step that has not run yet will write, [] if none is pending.

    DEMUX is pending until all its outputs exist, BASECALL and FETCH until every
    configured sample has its FASTQ (the test the FETCH stage uses to skip the download).
    """
    steps = [x.strip() for x in str(config.get("WORKFLOWS", "")).split(",")]
    if config.get("DEMUX") and "DEMUX" in steps:
        return [] if mdx.demux_done(config) else mdx.demux_samples(config)
    for step, samples in (
        ("BASECALL", mp.basecall_samples),
        ("FETCH", mp.download_samples),
    ):
        if config.get(step) and step in steps:
            return [] if mp.check_samples(config) else samples(config)
    return []


def _nf_condition_samples(config, sconf, subconf, condition):
    """Samples of one condition for nf_tool_params, collected from disk.

    While a DEMUX, BASECALL or FETCH is pending (--save before it ran) its FASTQ do
    not exist yet: the samples it will write for this condition are returned instead
    and the subconfig gets SAMPLES_PENDING, so nf_fetch_params takes the names from
    the config. Conditions without pending samples are collected from disk as usual.
    """
    prefix = os.sep.join(condition) + os.sep
    pending = [s for s in _pending_first_stage_samples(config) if s.startswith(prefix)]
    if pending:
        subconf["SAMPLES_PENDING"] = True
        return pending
    return mp.get_samples(sconf)


@check_run
def nf_make_pre(
    subwork,
    config,
    samples,
    conditions,
    subdir,
    loglevel,
    state="",
    subname=None,
    combinations=None,
    writeout=True,
):
    logid = scriptname + ".Workflows_nf_make_pre: "
    log.info(
        logid
        + f"PREPROCESSING: {subwork} and SAMPLES: {samples} for COMBINATIONS:{combinations}"
    )

    jobs = list()
    state = "pre_"
    condapath = re.compile(r'conda\s+"')
    includepath = re.compile(r'include:\s+"')
    logfix = re.compile(r'loglevel="INFO"')

    if combinations:
        combname = mp.get_combo_name(combinations)

        for condition in combname:
            worklist = combname[condition].get("works")
            envlist = combname[condition].get("envs")
            add = list()

            nfi = os.path.abspath(os.path.join(workflowpath, "header.nf"))
            add.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
            add.append("\n\n")

            for i in range(len(worklist)):
                log.debug(
                    logid + " SUBLISTS: " + str(worklist[i]) + "\t" + str(envlist[i])
                )
                works = worklist[i].split("-")
                envs = envlist[i].split("-")
                flowlist = list()
                subjobs = list()
                subconf = mu.NestedDefaultDict()

                for j in range(len(works)):
                    listoftools, listofconfigs = create_subworkflow(
                        config, works[j], [condition], envs
                    )

                    if listoftools is None:
                        log.warning(
                            logid
                            + "No entry fits condition "
                            + str(condition)
                            + " for processing step "
                            + str(works[j])
                        )
                        return None

                    sconf = listofconfigs[0]
                    for a in range(0, len(listoftools)):
                        tp = list()
                        toolenv, toolbin = map(str, listoftools[a])

                        if toolenv != envs[j] or toolbin is None:
                            continue

                        subsamples = _nf_condition_samples(config, sconf, subconf, condition)
                        if works[j] == "QC":
                            _qc_prefix = "POSTQC" if toolenv == "rustqc" else "PREQC"
                            sconf[_qc_prefix + "ENV"] = toolenv
                            sconf[_qc_prefix + "BIN"] = toolbin
                            sconf.pop("QCENV", None)
                            sconf.pop("QCBIN", None)
                        else:
                            sconf[works[j] + "ENV"] = toolenv
                            sconf[works[j] + "BIN"] = toolbin
                        subconf.merge(sconf)

                        subconf[works[j]] = mu.add_to_innermost_key_by_list(
                            subconf[works[j]],
                            mu.sub_dict(config[works[j]], condition)[toolenv],
                            condition,
                        )

                        subname = toolenv + ".nf"
                        log.debug(
                            logid
                            + str(works[j])
                            + ": "
                            + str([toolenv, subname, condition, subconf])
                        )

                        if works[j] == "QC":
                            if toolenv == "rustqc":
                                log.warning(
                                    logid
                                    + "RustQC is post-alignment QC and requires MAPPING in the workflow, skipping preprocess QC"
                                )
                                continue
                            subname = toolenv + "_raw.nf"
                            flowlist.append("QC_RAW")
                            flowlist.append("MULTIQC")

                        nfi = os.path.abspath(os.path.join(workflowpath, subname))
                        subjobs.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
                        subjobs.append("\n\n")

                        if works[j] == "QC":
                            nfi = os.path.abspath(
                                os.path.join(workflowpath, "multiqc.nf")
                            )
                            subjobs.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
                            subjobs.append("\n\n")

                        # workflow merger
                        subjobs.append("\n\n" + "workflow {\n")
                        if "MULTIQC" in flowlist:
                            subjobs.append(" " * 4 + "QC_RAW(dummy)\n")
                            subjobs.append(
                                " " * 4 + "MULTIQC(QC_RAW.out.qc.collect())\n"
                            )
                        subjobs.append("\n}\n")

                        # nfi = os.path.abspath(os.path.join('MONSDA', 'workflows', 'footer.nf'))
                        # with open(nfi, 'r') as nf:
                        #    for line in mu.comment_remover(nf.readlines()):
                        #        line = re.sub(logfix, 'loglevel=\''+loglevel+'\'', line)
                        #        line = re.sub(condapath, 'conda: "' + envpath, line)
                        #        subjobs.append(line)
                        #    subjobs.append('\n\n')

                        nfo = os.path.abspath(
                            os.path.join(
                                subdir,
                                "_".join(
                                    [
                                        "_".join(condition),
                                        state + works[j],
                                        toolenv,
                                        "subflow.nf",
                                    ]
                                ),
                            )
                        )
                        if writeout:
                            _write_workflow(nfo, "".join(subjobs))

                        confo = os.path.abspath(
                            os.path.join(
                                subdir,
                                "_".join(
                                    [
                                        "_".join(condition),
                                        state + works[j],
                                        toolenv,
                                        "subconfig.json",
                                    ]
                                ),
                            )
                        )
                        if writeout:
                            dump_if_different(confo, subconf)

                        tp = nf_tool_params(
                            subsamples[0],
                            None,
                            subconf,
                            works[j],
                            toolenv,
                            toolbin,
                            None,
                            condition,
                        )

                        tpl = " ".join(tp)
                        combi = list((str(envlist[i]), ""))
                        para = nf_fetch_params(confo, condition, combi)

                        jobs.append([nfo, confo, tpl, para])

    else:
        works = [subwork]  # no combinations, this branch handles a single preprocessing step
        for condition in conditions:
            flowlist = list()
            subjobs = list()
            subconf = mu.NestedDefaultDict()

            log.debug(logid + "PREPARING " + str(subwork) + " " + str(condition))

            nfi = os.path.abspath(os.path.join(workflowpath, "header.nf"))
            subjobs.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
            subjobs.append("\n\n")

            listoftools, listofconfigs = create_subworkflow(
                config, subwork, [condition]
            )
            if listoftools is None:
                log.warning(
                    logid
                    + "No entry fits condition "
                    + str(condition)
                    + " for processing step "
                    + str(subwork)
                )
                return None

            sconf = listofconfigs[0]
            if subwork == "QC":
                subsamples = _nf_condition_samples(config, sconf, subconf, condition)
            elif subwork == "FETCH":
                subsamples = mp.download_samples(sconf)
            elif subwork == "BASECALL":
                subsamples = mp.basecall_samples(sconf)
            log.debug(logid + f"Running {subwork} for SAMPLES {subsamples}")

            for i in range(0, len(listoftools)):
                tp = list()
                toolenv, toolbin = map(str, listoftools[i])
                if toolenv is None or toolbin is None:
                    continue
                if subwork == "QC":
                    _qc_prefix = "POSTQC" if toolenv == "rustqc" else "PREQC"
                    sconf[_qc_prefix + "ENV"] = toolenv
                    sconf[_qc_prefix + "BIN"] = toolbin
                    sconf.pop("QCENV", None)
                    sconf.pop("QCBIN", None)
                else:
                    sconf[subwork + "ENV"] = toolenv
                    sconf[subwork + "BIN"] = toolbin
                subconf.merge(sconf)

                subconf[subwork] = mu.add_to_innermost_key_by_list(
                    subconf[subwork],
                    mu.sub_dict(config[subwork], condition)[toolenv],
                    condition,
                )

                subname = toolenv + ".nf"
                log.debug(
                    logid
                    + str(subwork)
                    + ": "
                    + str([toolenv, subname, condition, subconf])
                )

                if subwork == "QC":
                    if toolenv == "rustqc":
                        log.warning(
                            logid
                            + "RustQC is post-alignment QC and requires MAPPING in the workflow, skipping preprocess QC"
                        )
                        continue
                    subname = toolenv + "_raw.nf"
                    flowlist.append("QC_RAW")
                elif subwork == "FETCH":
                    subname = toolenv + ".nf"
                    flowlist.append("FETCH")
                elif subwork == "BASECALL":
                    subname = toolenv + ".nf"
                    flowlist.append("BASECALL")

                nfi = os.path.abspath(os.path.join(workflowpath, subname))
                subjobs.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
                subjobs.append("\n\n")

                if "DEDUP" in works:
                    flowlist.append("DEDUPBAM")

                tp.append(
                    nf_tool_params(
                        subsamples[0],
                        None,
                        sconf,
                        subwork,
                        toolenv,
                        toolbin,
                        None,
                        condition,
                    )
                )
                if subwork == "QC":
                    flowlist.append("MULTIQC")
                    # no combo here, premultiqc.nf builds its paths without one
                    nfi = os.path.abspath(os.path.join(workflowpath, "premultiqc.nf"))
                    subjobs.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
                    subjobs.append("\n\n")

                # workflow merger
                log.debug("FLOWLIST: " + str(flowlist))

                subjobs.append("\n\n" + "workflow {\n")
                for w in ["QC_RAW", "FETCH", "BASECALL"]:
                    if w in flowlist:
                        subjobs.append(" " * 4 + w + "(dummy)\n")
                if "MULTIQC" in flowlist:
                    subjobs.append(" " * 4 + "MULTIQC(QC_RAW.out.qc.collect())\n")
                subjobs.append("}\n\n")

                nfo = os.path.abspath(
                    os.path.join(
                        subdir,
                        "_".join(
                            [
                                "_".join(condition),
                                state + subwork,
                                toolenv,
                                "subflow.nf",
                            ]
                        ),
                    )
                )
                if writeout:
                    _write_workflow(nfo, "".join(subjobs))

                confo = os.path.abspath(
                    os.path.join(
                        subdir,
                        "_".join(
                            [
                                "_".join(condition),
                                state + subwork,
                                toolenv,
                                "subconfig.json",
                            ]
                        ),
                    )
                )
                if writeout:
                    dump_if_different(confo, subconf)

                tpl = " ".join(tp)
                combi = None
                para = nf_fetch_params(confo, condition, combi)
                if subwork == "BASECALL":
                    manifest = os.path.splitext(nfo)[0] + ".signals.json"
                    if writeout:
                        dump_if_different(
                            manifest,
                            mp.basecall_signal_map(
                                sconf, sconf.get("BASECALLENV") or toolenv
                            ),
                        )
                    para["BASECALL_MANIFEST"] = shlex.quote(manifest)

                jobs.append([nfo, confo, tpl, para])

    return jobs


@check_run
def nf_make_demux(config, subdir, loglevel):
    """Nextflow DEMUX jobs, one per tool of `pool_tools(config)`:
    [[nfo, confo, "", params], ...]. The template contract is described in
    workflows/demux_common.nf."""
    logid = scriptname + ".Workflows_nf_make_demux: "
    condapath = re.compile(r'conda\s+"')
    logfix = re.compile(r'loglevel="INFO"')
    jobs = list()

    for tool in mdx.pool_tools(config):
        manifest, mfile, subconf = _demux_job(config, tool, subdir)
        log.debug(logid + f"{tool}: pools {list(manifest)}")

        subjobs = list()
        for name in ("header.nf", tool + ".nf"):
            nfi = os.path.abspath(os.path.join(workflowpath, name))
            subjobs.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
            subjobs.append("\n\n")
        subjobs.append("workflow {\n" + " " * 4 + "DEMUX(dummy)\n}\n")

        nfo = os.path.abspath(os.path.join(subdir, f"PreDEMUX_{tool}_subflow.nf"))
        _write_workflow(nfo, "".join(subjobs))
        confo = os.path.abspath(os.path.join(subdir, f"PreDEMUX_{tool}_subconfig.json"))
        dump_if_different(confo, subconf)
        publish = os.path.abspath(os.path.join(subdir, f"PreDEMUX_{tool}.publish.json"))
        dump_if_different(publish, mdx.demux_outputs(manifest))

        params = nf_fetch_params(confo, None, None)
        params["DEMUXENV"] = tool
        params["DEMUXBIN"] = shlex.quote(subconf["DEMUXBIN"])
        params["DEMUX_MANIFEST"] = shlex.quote(mfile)
        params["DEMUX_PUBLISH"] = shlex.quote(publish)
        jobs.append([nfo, confo, "", params])

    log.debug(logid + "JOBS: " + str(jobs))
    return jobs


@check_run
def nf_make_sub(
    subworkflows,
    config,
    samples,
    conditions,
    subdir,
    loglevel,
    subname=None,
    combinations=None,
    writeout=True,
):
    logid = scriptname + ".Workflows_nf_make_sub: "

    log.info(logid + f"STARTING PROCESSING FOR {conditions} and SAMPLES: {samples}")
    jobs = list()
    condapath = re.compile(r'conda\s+"')
    includepath = re.compile(r'include:\s+"')
    logfix = re.compile(r'loglevel="INFO"')

    if combinations:
        combname = mp.get_combo_name(combinations)

        for condition in combname:
            worklist = combname[condition].get("works")
            envlist = combname[condition].get("envs")
            add = list()

            nfi = os.path.abspath(os.path.join(workflowpath, "header.nf"))
            add.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
            add.append("\n\n")

            for i in range(len(worklist)):
                log.debug(
                    logid + " SUBLISTS: " + str(worklist[i]) + "\t" + str(envlist[i])
                )
                works = worklist[i].split("-")
                envs = envlist[i].split("-")
                flowlist = list()
                tp = list()
                subjobs = list()
                subconf = mu.NestedDefaultDict()
                deduptool = None

                for j in range(len(works)):
                    listoftools, listofconfigs = create_subworkflow(
                        config, works[j], [condition], envs
                    )

                    if listoftools is None:
                        log.warning(
                            logid
                            + "No entry fits condition "
                            + str(condition)
                            + " for processing step "
                            + str(works[j])
                        )
                        return None

                    sconf = listofconfigs[0]
                    for a in range(0, len(listoftools)):
                        toolenv, toolbin = map(str, listoftools[a])

                        if toolenv != envs[j] or toolbin is None:
                            continue
                        subname = toolenv + ".nf"
                        if (
                            "segemehl" in toolenv and "bisulfite" in toolenv
                        ):  # Here we can add tool specific extra cases, like e.g segehmehl bisulfite mode
                            subname = toolenv.replace("bisulfite", "_bisulfite") + ".nf"
                        subsamples = _nf_condition_samples(config, sconf, subconf, condition)
                        if works[j] == "QC":
                            _qc_prefix = "POSTQC" if toolenv == "rustqc" else "PREQC"
                            sconf[_qc_prefix + "ENV"] = toolenv
                            sconf[_qc_prefix + "BIN"] = toolbin
                            sconf.pop("QCENV", None)
                            sconf.pop("QCBIN", None)
                        else:
                            sconf[works[j] + "ENV"] = toolenv
                            sconf[works[j] + "BIN"] = toolbin
                        subconf.merge(sconf)

                        subconf[works[j]] = mu.add_to_innermost_key_by_list(
                            subconf[works[j]],
                            mu.sub_dict(config[works[j]], condition)[toolenv],
                            condition,
                        )

                        log.debug(
                            logid
                            + str(works[j])
                            + ": "
                            + str([toolenv, subname, condition, subconf])
                        )

                        if works[j] == "QC":
                            if toolenv == "rustqc":
                                # RustQC is post-alignment QC only
                                if "MAPPING" in works:
                                    flowlist.append("RUSTQC_MAPPING")
                                else:
                                    log.warning(
                                        logid
                                        + "RustQC requires mapped BAM files, skipping QC step as MAPPING is not in the workflow"
                                    )
                                    continue
                            elif "TRIMMING" in works:
                                flowlist.append("QC_RAW")
                                flowlist.append("TRIMMING")
                                flowlist.append("QC_TRIMMING")
                                if "MAPPING" in works:
                                    flowlist.append("QC_MAPPING")
                            else:
                                if "DEDUP" in subworkflows:
                                    flowlist.append("QC_RAW")
                                    if toolenv in ["umitools", "fgumi", "umicollapse"]:
                                        flowlist.append("DEDUPEXTRACT")
                                    if "MAPPING" in works:
                                        flowlist.append("QC_MAPPING")
                                else:
                                    flowlist.append("QC_RAW")
                                    if "MAPPING" in works:
                                        flowlist.append("QC_MAPPING")
                            subname = toolenv + ".nf"

                        if works[j] == "TRIMMING" and "TRIMMING" not in flowlist:
                            subname = toolenv + ".nf"
                            flowlist.append("TRIMMING")

                        if works[j] == "DEDUP":
                            deduptool = toolenv
                            if toolenv in ["umitools", "fgumi", "umicollapse"]:
                                flowlist.append("PREDEDUP")
                                subconf["PREDEDUP"] = "enabled"
                                if "QC" in flowlist:
                                    flowlist.append("QC_DEDUP")
                                subname = toolenv + ".nf"
                                nfi = os.path.abspath(
                                    os.path.join(workflowpath, subname)
                                )
                                with open(nfi, "r") as nf:
                                    for line in mu.comment_remover(nf.readlines()):
                                        line = re.sub(
                                            condapath, 'conda "' + envpath, line
                                        )
                                        if "include {" in line:
                                            line = fixinclude(
                                                line,
                                                loglevel,
                                                condapath,
                                                envpath,
                                                workflowpath,
                                                logfix,
                                                "nfmode",
                                            )
                                        subjobs.append(line)
                                    subjobs.append("\n\n")

                            subname = toolenv + "_dedup.nf"

                        nfi = os.path.abspath(os.path.join(workflowpath, subname))
                        subjobs.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
                        subjobs.append("\n\n")

                        tp.append(
                            nf_tool_params(
                                subsamples[0],
                                None,
                                sconf,
                                works[j],
                                toolenv,
                                toolbin,
                                None,
                                condition,
                            )
                        )

                if "MAPPING" in works:
                    if "QC" not in works:
                        log.debug(logid + "Mapping without QC!")
                    if "TRIMMING" not in works:
                        log.debug(logid + "Simulated read trimming only!")
                        flowlist.append("TRIMMING")
                        nfi = os.path.abspath(os.path.join(workflowpath, "simulatetrim.nf"))
                        subjobs.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
                        subjobs.append("\n\n")

                    flowlist.append("MAPPING")

                    maprad = not needs_postmapping(envs[works.index("MAPPING")])
                    if maprad:
                        flowlist = [
                            step
                            for step in flowlist
                            if step not in ("QC_MAPPING", "RUSTQC_MAPPING")
                        ]
                    nfi = os.path.abspath(os.path.join(workflowpath, "mapping.nf"))
                    subjobs.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
                    subjobs.append("\n\n")

                    if "DEDUP" in works:
                        flowlist.append("DEDUPBAM")

                if "QC" in works:
                    flowlist.append("MULTIQC")
                    _mqc_nf = (
                        "multiqc_rustqc.nf"
                        if (
                            ("QC_MAPPING" in flowlist or "RUSTQC_MAPPING" in flowlist)
                            and "QC_RAW" not in flowlist
                        )
                        else "multiqc.nf"
                    )
                    nfi = os.path.abspath(os.path.join(workflowpath, _mqc_nf))
                    subjobs.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
                    subjobs.append("\n\n")

                # workflow merger
                log.debug("FLOWLIST: " + str(flowlist))

                map_qc_chan = "QC_MAPPING.out.qc"
                if "RUSTQC_MAPPING" in flowlist:
                    map_qc_chan = (
                        "QC_MAPPING.out.qc.concat(RUSTQC_MAPPING.out.qc)"
                        if "QC_MAPPING" in flowlist
                        else "RUSTQC_MAPPING.out.qc"
                    )

                subjobs.append("\n\n" + "workflow {\n")
                for w in [
                    "QC_RAW",
                    "PREDEDUP",
                    "QC_DEDUP",
                    "TRIMMING",
                    "QC_TRIMMING",
                    "MAPPING",
                    "DEDUPBAM",
                    "QC_MAPPING",
                    "RUSTQC_MAPPING",
                    "MULTIQC",
                ]:
                    if w in flowlist:
                        if w == "QC_RAW":
                            subjobs.append(" " * 4 + w + "(dummy)\n")
                        elif w == "PREDEDUP":
                            subjobs.append(" " * 4 + "DEDUPEXTRACT" + "(dummy)\n")
                        elif w == "QC_DEDUP":
                            subjobs.append(" " * 4 + w + "(DEDUPEXTRACT.out.extract)\n")
                        elif w == "TRIMMING":
                            if "PREDEDUP" in flowlist:
                                subjobs.append(
                                    " " * 4
                                    + "TRIMMING"
                                    + "(DEDUPEXTRACT.out.extract)\n"
                                )
                            else:
                                subjobs.append(" " * 4 + "TRIMMING" + "(dummy)\n")
                        elif w == "QC_TRIMMING":
                            subjobs.append(" " * 4 + w + "(TRIMMING.out.trimmed)\n")
                        elif w == "MAPPING":
                            subjobs.append(" " * 4 + w + "(TRIMMING.out.trimmed)\n")
                            if not maprad:
                                subjobs.append(
                                    " " * 4 + "POSTMAPPING(MAPPING.out.mapped)\n"
                                )
                        elif w == "DEDUPBAM":
                            if deduptool == "fgumi":
                                subjobs.append(
                                    " " * 4
                                    + w
                                    + "(POSTMAPPING.out.postmap, POSTMAPPING.out.postbai, POSTMAPPING.out.postmapuni, POSTMAPPING.out.postunibai, DEDUPEXTRACT.out.ubam)\n"
                                )
                            else:
                                subjobs.append(
                                    " " * 4
                                    + w
                                    + "(POSTMAPPING.out.postmap, POSTMAPPING.out.postbai, POSTMAPPING.out.postmapuni, POSTMAPPING.out.postunibai)\n"
                                )
                        elif w == "QC_MAPPING":
                            if "DEDUPBAM" in flowlist:
                                subjobs.append(
                                    " " * 4
                                    + w
                                    + "(POSTMAPPING.out.postmap.concat(POSTMAPPING.out.postmapuni.concat(DEDUPBAM.out.dedup)))\n"
                                )
                            else:
                                subjobs.append(
                                    " " * 4
                                    + w
                                    + "(POSTMAPPING.out.postmap.concat(POSTMAPPING.out.postmapuni))\n"
                                )
                        elif w == "RUSTQC_MAPPING":
                            rustqc_mapping_channel = (
                                "POSTMAPPING.out.postmap.concat(POSTMAPPING.out.postmapuni)"
                            )
                            if "DEDUPBAM" in flowlist:
                                rustqc_mapping_channel += ".concat(DEDUPBAM.out.dedup)"
                            subjobs.append(
                                " " * 4
                                + w
                                + f"({rustqc_mapping_channel})\n"
                            )
                        elif w == "MULTIQC":
                            if "QC_RAW" not in flowlist and (
                                "QC_MAPPING" in flowlist
                                or "RUSTQC_MAPPING" in flowlist
                            ):
                                # RustQC: only BAM-level QC, no FASTQ QC
                                subjobs.append(
                                    " " * 4 + w + f"({map_qc_chan}.collect())\n"
                                )
                            elif "MAPPING" in flowlist and maprad:
                                subjobs.append(
                                    " " * 4
                                    + w
                                    + f"({nf_rad_multiqc_input(flowlist)}.collect())\n"
                                )
                            elif "DEDUPBAM" in flowlist and "QC_TRIMMING" in flowlist:
                                subjobs.append(
                                    " " * 4
                                    + w
                                    + f"(QC_RAW.out.qc.concat(QC_TRIMMING.out.qc.concat({map_qc_chan}.concat(MAPPING.out.logs))).collect())\n"
                                )
                            elif (
                                "DEDUPBAM" in flowlist and "QC_TRIMMING" not in flowlist
                            ):
                                subjobs.append(
                                    " " * 4
                                    + w
                                    + f"(QC_RAW.out.qc.concat({map_qc_chan}.concat(MAPPING.out.logs)).collect())\n"
                                )
                            elif "MAPPING" in flowlist and "QC_TRIMMING" in flowlist:
                                subjobs.append(
                                    " " * 4
                                    + w
                                    + f"(QC_RAW.out.qc.concat(QC_TRIMMING.out.qc.concat({map_qc_chan}.concat(POSTMAPPING.out.postmapuni))).collect())\n"
                                )
                            elif (
                                "MAPPING" in flowlist and "QC_TRIMMING" not in flowlist
                            ):
                                subjobs.append(
                                    " " * 4
                                    + w
                                    + f"(QC_RAW.out.qc.concat({map_qc_chan}.concat(POSTMAPPING.out.postmapuni)).collect())\n"
                                )
                            elif "TRIMMING" in flowlist and "QC_TRIMMING" in flowlist:
                                subjobs.append(
                                    " " * 4
                                    + w
                                    + "(QC_RAW.out.qc.concat(QC_TRIMMING.out.qc).collect())\n"
                                )
                            else:
                                subjobs.append(
                                    " " * 4 + w + "(QC_RAW.out.qc.collect())\n"
                                )
                        else:
                            subjobs.append(" " * 4 + w + "(dummy)\n")
                subjobs.append("}\n\n")

                # Append footer and write out subflow and subconf per condition
                # nfi = os.path.abspath(os.path.join(installpath, 'MONSDA', 'workflows', 'footer.nf'))
                # with open(nfi,'r') as nf:
                #    for line in mu.comment_remover(nf.readlines()):
                #        line = re.sub(condapath,'conda  "../', line)
                #        subjobs.append(line)
                #    subjobs.append('\n\n')

                nfo = os.path.abspath(
                    os.path.join(
                        subdir,
                        "_".join(["_".join(condition), envlist[i], "subflow.nf"]),
                    )
                )
                if writeout:
                    _write_workflow(nfo, "".join(add) + "".join(subjobs))

                confo = os.path.abspath(
                    os.path.join(
                        subdir,
                        "_".join(["_".join(condition), envlist[i], "subconfig.json"]),
                    )
                )
                if writeout:
                    dump_if_different(confo, subconf)

                tpl = " ".join(tp)
                combi = list((str(envlist[i]), ""))
                para = nf_fetch_params(confo, condition, combi)

                jobs.append([nfo, confo, tpl, para])

    else:
        for condition in conditions:
            flowlist = list()
            subjobs = list()
            subconf = mu.NestedDefaultDict()
            tp = list()
            deduptool = None

            for subwork in subworkflows:
                log.debug(logid + "PREPARING " + str(subwork) + " " + str(condition))
                listoftools, listofconfigs = create_subworkflow(
                    config, subwork, [condition]
                )
                if listoftools is None:
                    log.warning(
                        logid
                        + "No entry fits condition "
                        + str(condition)
                        + " for processing step "
                        + str(subwork)
                    )
                    return None

                sconf = listofconfigs[0]
                subsamples = _nf_condition_samples(config, sconf, subconf, condition)
                for i in range(0, len(listoftools)):
                    toolenv, toolbin = map(str, listoftools[i])
                    if toolenv is None or toolbin is None:
                        continue
                    subname = toolenv + ".nf"
                    if (
                        "segemehl" in toolenv and "bisulfite" in toolenv
                    ):  # Here we can add tool specific extra cases, like e.g segehmehl bisulfite mode
                        subname = toolenv.replace("bisulfite", "_bisulfite") + ".nf"

                    if subwork == "QC":
                        _qc_prefix = "POSTQC" if toolenv == "rustqc" else "PREQC"
                        sconf[_qc_prefix + "ENV"] = toolenv
                        sconf[_qc_prefix + "BIN"] = toolbin
                        sconf.pop("QCENV", None)
                        sconf.pop("QCBIN", None)
                    else:
                        sconf[subwork + "ENV"] = toolenv
                        sconf[subwork + "BIN"] = toolbin
                    subconf.merge(sconf)

                    subconf[subwork] = mu.add_to_innermost_key_by_list(
                        subconf[subwork],
                        mu.sub_dict(config[subwork], condition)[toolenv],
                        condition,
                    )

                    log.debug(
                        logid
                        + str(subwork)
                        + ": "
                        + str([toolenv, subname, condition, subconf])
                    )

                    if subwork == "QC":
                        if toolenv == "rustqc":
                            # RustQC is post-alignment QC only
                            if "MAPPING" in subworkflows:
                                flowlist.append("RUSTQC_MAPPING")
                            else:
                                log.warning(
                                    logid
                                    + "RustQC requires mapped BAM files, skipping QC step as MAPPING is not in the workflow"
                                )
                                continue
                        elif "TRIMMING" in subworkflows:
                            if "DEDUP" in subworkflows:
                                flowlist.append("QC_RAW")
                                flowlist.append("DEDUP_TRIM")
                                flowlist.append("QC_DEDUP_TRIM")
                                if "MAPPING" in subworkflows:
                                    flowlist.append("QC_MAPPING")
                            else:
                                flowlist.append("QC_RAW")
                                flowlist.append("TRIMMING")
                                flowlist.append("QC_TRIMMING")
                                if "MAPPING" in subworkflows:
                                    flowlist.append("QC_MAPPING")
                        else:
                            if "DEDUP" in subworkflows:
                                flowlist.append("QC_RAW")
                                flowlist.append("DEDUP")
                                flowlist.append("QC_DEDUP")
                                if "MAPPING" in subworkflows:
                                    flowlist.append("QC_MAPPING")
                            else:
                                flowlist.append("QC_RAW")
                                if "MAPPING" in subworkflows:
                                    flowlist.append("QC_MAPPING")

                        subname = toolenv + ".nf"

                    # Dedup tools can be extended here
                    if subwork == "DEDUP" and toolenv == "picard":
                        subname = toolenv + "_dedup.nf"
                    elif subwork == "DEDUP" and toolenv in ["umitools", "fgumi", "umicollapse"]:
                        deduptool = toolenv
                        flowlist.append("PREDEDUP")
                        subconf["PREDEDUP"] = "enabled"
                        if "QC" in flowlist:
                            flowlist.append("QC_DEDUP")
                        subname = toolenv + ".nf"
                        nfi = os.path.abspath(os.path.join(workflowpath, subname))
                        subjobs.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
                        subjobs.append("\n\n")
                        subname = toolenv + "_dedup.nf"

                    nfi = os.path.abspath(os.path.join(workflowpath, subname))
                    subjobs.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
                    subjobs.append("\n\n")

                    tp.append(
                        nf_tool_params(
                            samples[0],
                            None,
                            sconf,
                            subwork,
                            toolenv,
                            toolbin,
                            None,
                            condition,
                        )
                    )

            if "MAPPING" in subworkflows:
                _map_tools, _ = create_subworkflow(config, "MAPPING", [condition])
                maprad = _map_tools is not None and any(
                    not needs_postmapping(t[0]) for t in _map_tools
                )
                if maprad:
                    flowlist = [
                        step
                        for step in flowlist
                        if step not in ("QC_MAPPING", "RUSTQC_MAPPING")
                    ]
                if "QC" not in subworkflows:
                    log.debug(logid + "Mapping without QC!")
                if "TRIMMING" not in subworkflows:
                    log.debug(logid + "Simulated read trimming only!")
                    flowlist.append("TRIMMING")
                    nfi = os.path.abspath(os.path.join(workflowpath, "simulatetrim.nf"))
                    subjobs.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
                    subjobs.append("\n\n")
                flowlist.append("MAPPING")

                nfi = os.path.abspath(os.path.join(workflowpath, "mapping.nf"))
                subjobs.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
                subjobs.append("\n\n")

            if "QC" in subworkflows:
                flowlist.append("MULTIQC")
                _mqc_nf = (
                    "multiqc_rustqc.nf"
                    if (
                        ("QC_MAPPING" in flowlist or "RUSTQC_MAPPING" in flowlist)
                        and "QC_RAW" not in flowlist
                    )
                    else "multiqc.nf"
                )
                nfi = os.path.abspath(os.path.join(workflowpath, _mqc_nf))
                subjobs.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
                subjobs.append("\n\n")

            # workflow merger
            log.debug("FLOWLIST: " + str(flowlist))

            map_qc_chan = "QC_MAPPING.out.qc"
            if "RUSTQC_MAPPING" in flowlist:
                map_qc_chan = (
                    "QC_MAPPING.out.qc.concat(RUSTQC_MAPPING.out.qc)"
                    if "QC_MAPPING" in flowlist
                    else "RUSTQC_MAPPING.out.qc"
                )

            subjobs.append("\n\n" + "workflow {\n")
            for w in [
                "QC_RAW",
                "PREDEDUP",
                "QC_DEDUP",
                "TRIMMING",
                "QC_TRIMMING",
                "MAPPING",
                "DEDUPBAM",
                "QC_MAPPING",
                "RUSTQC_MAPPING",
                "MULTIQC",
            ]:
                if w in flowlist:
                    if w == "QC_RAW":
                        subjobs.append(" " * 4 + w + "(dummy)\n")
                    elif w == "PREDEDUP":
                        subjobs.append(" " * 4 + "DEDUPEXTRACT" + "(dummy)\n")
                    elif w == "QC_DEDUP":
                        subjobs.append(" " * 4 + w + "(DEDUPEXTRACT.out.extract)\n")
                    elif w == "TRIMMING":
                        if "PREDEDUP" in flowlist:
                            subjobs.append(
                                " " * 4 + "TRIMMING" + "(DEDUPEXTRACT.out.extract)\n"
                            )
                        else:
                            subjobs.append(" " * 4 + "TRIMMING" + "(dummy)\n")
                    elif w == "QC_TRIMMING":
                        subjobs.append(" " * 4 + w + "(TRIMMING.out.trimmed)\n")
                    elif w == "MAPPING":
                        subjobs.append(" " * 4 + w + "(TRIMMING.out.trimmed)\n")
                        if not maprad:
                            subjobs.append(" " * 4 + "POSTMAPPING(MAPPING.out.mapped)\n")
                    elif w == "DEDUPBAM":
                        if deduptool == "fgumi":
                            subjobs.append(
                                " " * 4
                                + w
                                + "(POSTMAPPING.out.postmap, POSTMAPPING.out.postbai, POSTMAPPING.out.postmapuni, POSTMAPPING.out.postunibai, DEDUPEXTRACT.out.ubam)\n"
                            )
                        else:
                            subjobs.append(
                                " " * 4
                                + w
                                + "(POSTMAPPING.out.postmap, POSTMAPPING.out.postbai, POSTMAPPING.out.postmapuni, POSTMAPPING.out.postunibai)\n"
                            )
                    elif w == "QC_MAPPING":
                        if "DEDUPBAM" in flowlist:
                            subjobs.append(
                                " " * 4
                                + w
                                + "(POSTMAPPING.out.postmap.concat(POSTMAPPING.out.postmapuni.concat(DEDUPBAM.out.dedup)))\n"
                            )
                        else:
                            subjobs.append(
                                " " * 4
                                + w
                                + "(POSTMAPPING.out.postmap.concat(POSTMAPPING.out.postmapuni))\n"
                            )
                    elif w == "RUSTQC_MAPPING":
                        rustqc_mapping_channel = (
                            "POSTMAPPING.out.postmap.concat(POSTMAPPING.out.postmapuni)"
                        )
                        if "DEDUPBAM" in flowlist:
                            rustqc_mapping_channel += ".concat(DEDUPBAM.out.dedup)"
                        subjobs.append(
                            " " * 4
                            + w
                            + f"({rustqc_mapping_channel})\n"
                        )
                    elif w == "MULTIQC":
                        if "QC_RAW" not in flowlist and (
                            "QC_MAPPING" in flowlist or "RUSTQC_MAPPING" in flowlist
                        ):
                            # RustQC: only BAM-level QC, no FASTQ QC
                            subjobs.append(
                                " " * 4 + w + f"({map_qc_chan}.collect())\n"
                            )
                        elif "MAPPING" in flowlist and maprad:
                            subjobs.append(
                                " " * 4
                                + w
                                + f"({nf_rad_multiqc_input(flowlist)}.collect())\n"
                            )
                        elif "DEDUPBAM" in flowlist and "QC_TRIMMING" in flowlist:
                            subjobs.append(
                                " " * 4
                                + w
                                + f"(QC_RAW.out.qc.concat(QC_TRIMMING.out.qc.concat({map_qc_chan}.concat(MAPPING.out.logs))).collect())\n"
                            )
                        elif "DEDUPBAM" in flowlist and "QC_TRIMMING" not in flowlist:
                            subjobs.append(
                                " " * 4
                                + w
                                + f"(QC_RAW.out.qc.concat({map_qc_chan}.concat(MAPPING.out.logs)).collect())\n"
                            )
                        elif "MAPPING" in flowlist and "QC_TRIMMING" in flowlist:
                            subjobs.append(
                                " " * 4
                                + w
                                + f"(QC_RAW.out.qc.concat(QC_TRIMMING.out.qc.concat({map_qc_chan}.concat(POSTMAPPING.out.postmapuni))).collect())\n"
                            )
                        elif "MAPPING" in flowlist and "QC_TRIMMING" not in flowlist:
                            subjobs.append(
                                " " * 4
                                + w
                                + f"(QC_RAW.out.qc.concat({map_qc_chan}.concat(POSTMAPPING.out.postmapuni)).collect())\n"
                            )
                        elif "TRIMMING" in flowlist and "QC_TRIMMING" in flowlist:
                            subjobs.append(
                                " " * 4
                                + w
                                + "(QC_RAW.out.qc.concat(QC_TRIMMING.out.qc).collect())\n"
                            )
                        else:
                            subjobs.append(" " * 4 + w + "(QC_RAW.out.qc.collect())\n")
                    else:
                        subjobs.append(" " * 4 + w + "(dummy)\n")
            subjobs.append("}\n\n")

            # SKIP as nextflow exits too soon otherwise: Append footer and write out subflow and subconf per condition
            # nfi = os.path.abspath(os.path.join(installpath, 'MONSDA', 'workflows', 'footer.nf'))
            # with open(nfi,'r') as nf:
            #    for line in mu.comment_remover(nf.readlines()):
            #        line = re.sub(condapath,'conda  "../', line)
            #        subjobs.append(line)
            #    subjobs.append('\n\n')

            nfo = os.path.abspath(
                os.path.join(subdir, "_".join(["_".join(condition), "subflow.nf"]))
            )
            if writeout:
                _write_workflow(nfo, "".join(subjobs))

            confo = os.path.abspath(
                os.path.join(subdir, "_".join(["_".join(condition), "subconfig.json"]))
            )
            if writeout:
                dump_if_different(confo, subconf)

            tpl = " ".join(tp)
            # combi = list((str(envlist[i]), ""))
            combi = None
            para = nf_fetch_params(confo, condition, combi)

            jobs.append([nfo, confo, tpl, para])

    return jobs


def _nf_feature_calls(nfo, confo, tpl, para):
    """Calls of a Nextflow sub-workflow, one per feature of COUNTING.FEATURES.

    A Nextflow process cannot loop over the features as the Snakemake rules do
    with the wildcard {feat}, so the countreads sub-workflow is called once per
    feature. Every call has parameters of its own: COUNTINGFEAT, the feature
    (the results go to COUNTS/Featurecounts_<feature>s), and COUNTINGMAP, the
    featureCounts arguments -t <feature> -g <id>. The sub-workflow and the
    sub-config are the same for all features, their names stay those of the
    Snakemake run. Without a feature list in the parameters (every other tool
    and step) it is one call.
    """
    if not para.get("COUNTINGFEATLIST"):
        return [[nfo, confo, tpl, para]]
    features = para.pop("COUNTINGFEATLIST").split(",")
    ids = para.pop("COUNTINGIDLIST").split(",")
    calls = list()
    for feature, featureid in zip(features, ids):
        fpara = para.copy()
        fpara["COUNTINGFEAT"] = feature
        fpara["COUNTINGMAP"] = f"'-t {feature} -g {featureid}'"
        calls.append([nfo, confo, tpl, fpara])
    return calls


@check_run
def nf_make_post(
    postworkflow,
    config,
    samples,
    conditions,
    subdir,
    loglevel,
    subname=None,
    combinations=None,
    writeout=True,
):
    """Sub-workflows of a post-processing step, one run of the step per analysis set.

    The Nextflow side of make_post, with the same grouping (mp.analysis_sets):
    without SET in SETTINGS one run over all conditions (allconditions_*), with
    analysis sets one run per set over its conditions (set-<name>_*), see
    _nf_make_post_set.
    """
    logid = scriptname + ".Workflows_nf_make_post: "

    log.debug(logid + f"STARTING POSTPROCESSING {postworkflow} FOR {conditions}")

    if postworkflow == "DE":
        postde_inputs = prepare_postde(config, subdir)
        if postde_inputs:
            config = dict(config)
            config["DE"] = dict(config["DE"])
            config["DE"]["POSTDE"] = {"enabled": True, "inputs": postde_inputs}

    every = list(mp.get_combo_name(combinations).keys()) if combinations else conditions
    jobs = list()
    warned = set()
    for setname, setconds in mp.analysis_sets(config, postworkflow, every):
        ret = _nf_make_post_set(
            postworkflow,
            config,
            samples,
            conditions,
            subdir,
            loglevel,
            subname=subname,
            combinations=combinations,
            writeout=writeout,
            setname=setname,
            setconds=setconds,
            warned=None if setname is None else warned,
        )
        if ret is None:  # check_run logged an error
            return None
        jobs.extend(ret)
    return jobs


@check_run
def _nf_make_post_set(
    postworkflow,
    config,
    samples,
    conditions,
    subdir,
    loglevel,
    subname=None,
    combinations=None,
    writeout=True,
    setname=None,
    setconds=None,
    warned=None,
):
    """Sub-workflows of a post-processing step for one run of it.

    setname and setconds are the analysis set of the run and its conditions,
    None for the one run of a config without sets, as in _make_post_set. The
    run of a set covers its conditions only. Its parameter SCOMBO, the
    directory of its results, is <combination>/<tool>-<set> (mp.set_tool_dir):
    {combo} of the Snakemake sub-workflow of the set, the templates build
    every path of a result from it. COMBO stays the combination. Its files are
    named set-<name>_* (mp.set_file_prefix), its sub-config carries the name of
    the set as ANALYSISSET; nf_fetch_params resolves the parameters from that
    sub-config, so samples, controls, labels, hub and comparisons are those of
    the set.
    """
    logid = scriptname + ".Workflows_nf_make_post: "
    fileprefix = mp.set_file_prefix(setname)
    ofset = f" of the analysis set '{setname}'" if setname else ""

    jobs = list()
    condapath = re.compile(r'conda\s+"')
    includepath = re.compile(r'include:\s+"')
    logfix = re.compile(r'loglevel="INFO"')
    summary_tools_set = set()
    summary_tools_dict = dict()

    if combinations:
        combname = mp.get_combo_name(combinations)
        log.debug(f"{logid} COMBINATIONS: {combname}")
        subwork = postworkflow

        # Postprocessing runs across all conditions regardless of workflow type
        all_conditions, skipped = step_conditions(
            config, subwork, list(combname.keys()), warned
        )
        # DE on consensus peaks, as in make_post: a condition that holds only
        # controls of the peak calling needs no entry in DE, nothing of it is
        # counted. The templates of peak mode are <tool>_DE_peaks.nf
        depeaks = subwork == "DE" and mp.de_counton(config) == "peaks"
        if depeaks:
            all_conditions = mp.de_peak_conditions(config, all_conditions)
        all_conditions, skipped = _in_set(all_conditions, skipped, setconds)
        if not all_conditions:
            log.warning(logid + f"No condition left for {subwork}{ofset}, nothing to do")
            return jobs
        first_condition = _combo_condition(combname, all_conditions)
        envlist = combname[first_condition].get("envs")
        log.debug(
            logid + f"POSTLISTS (all conditions):{all_conditions}, {subwork}, {envlist}"
        )
        subconf = mu.NestedDefaultDict()
        add = list()

        nfi = os.path.abspath(os.path.join(workflowpath, "header.nf"))
        add.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
        add.append("\n\n")

        for i in range(len(envlist)):
            envs = envlist[i].split("-")
            flowlist = list()
            # Collect configs from ALL conditions at once
            listoftools, listofconfigs = create_subworkflow(
                config,
                subwork,
                all_conditions,
                stage="POST",
                mapper=combo_mapper(combname, first_condition, i),
            )

            if listoftools is None:
                log.error(
                    logid + "No entry in config fits processing step" + str(subwork)
                )
                continue

            sconf = listofconfigs[0]
            sconf.pop("PREDEDUP", None)  # cleanup

            # Merge configs from all conditions
            for c in range(1, len(listofconfigs)):
                if listofconfigs[c] is not None:
                    sconf = mu.merge_dicts(sconf, listofconfigs[c])
            sconf = _skip_conditions(config, sconf, subwork, skipped)
            _name_set(config, sconf, setname, all_conditions)
            allconf = sconf
            flowlist.append(subwork)

            for a in range(0, len(listoftools)):
                tp = list()
                subjobs = list()
                toolenv, toolbin = map(str, listoftools[a])
                sconf = allconf

                if subwork == "CIRCS":
                    if toolenv == "ciri2" and "bwa" not in envs:
                        log.warning(
                            "CIRI2 needs BWA mapped files, will skip input produced otherwise"
                        )
                        continue
                if subwork == "FUSIONS":
                    if toolenv == "starfusion" and "star" not in envs:
                        log.warning(
                            "STAR-Fusion needs STAR chimeric output, will skip input produced otherwise"
                        )
                        continue

                # conditions without an entry for this tool are left out of its sub-workflow
                toolconds, toolskip = tool_conditions(
                    config, subwork, toolenv, all_conditions, warned
                )
                if not toolconds:
                    continue
                sconf = _skip_conditions(config, sconf, subwork, skipped + toolskip, toolskip)
                # FILTER of the controls from conditions outside the run, as for Snakemake
                _carry_control_filter(config, sconf, subwork, toolenv)
                toolfirst = first_condition if first_condition in toolconds else toolconds[0]

                # Merge subwork config from all conditions
                for cond in toolconds:
                    tc = list(cond)
                    tc.append(toolenv)
                    sconf[subwork] = mu.merge_dicts(
                        sconf[subwork], mu.subset_dict(config[subwork], tc)
                    )

                if sconf[subwork].get("TOOLS"):
                    sconf[subwork]["TOOLS"] = mu.sub_dict(
                        sconf[subwork]["TOOLS"], [toolenv]
                    )

                # Append subwork suffix for all applicable postprocess workflows
                toolenv_orig = toolenv
                if subwork in ["DE", "DEU", "DAS", "DTU"] and toolbin not in ["deseq", "diego"]:
                    toolenv = toolenv + "_" + subwork
                sconf[subwork + "ENV"] = toolenv
                sconf[subwork + "BIN"] = toolbin
                subsamples = mp.get_samples(sconf)

                log.debug(
                    logid
                    + "POSTPROCESS: "
                    + str(subwork)
                    + " ALL CONDITIONS: "
                    + str(all_conditions)
                    + " TOOL: "
                    + str(toolenv)
                )

                scombo = str(envlist[i]) if envlist[i] != "" else ""
                # the results of a named set lie below <tool>-<set>
                tooldir = mp.set_tool_dir(toolenv, setname)
                combo = (
                    str.join(os.sep, [str(envlist[i]), tooldir])
                    if envlist[i] != ""
                    else tooldir
                )

                # subconf is shared by the combinations, do not keep the carried value of
                # the previous one
                subconf.pop("MAPPING_SEQUENCING", None)
                subconf.pop("PEAKS_SEQUENCING", None)
                subconf.pop("CONTROLSAMPLES", None)
                subconf.pop("CONTROLFILTER", None)
                subconf.update(sconf)

                subname = toolenv + ("_peaks.nf" if depeaks else ".nf")
                nfi = os.path.abspath(os.path.join(workflowpath, subname))
                subjobs.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
                subjobs.append("\n\n")

                tp.append(
                    nf_tool_params(
                        subsamples[0],
                        None,
                        sconf,
                        subwork,
                        toolenv,
                        toolbin,
                        None,
                        toolfirst,
                    )
                )
                tp.append(nf_cond_tool_params(subsamples, sconf, subwork, toolenv))

                subjobs.append("\n\n" + "workflow {\n")
                for w in flowlist:
                    subjobs.append(" " * 4 + w + "(dummy)\n")
                subjobs.append("}\n\n")

                te = toolenv_orig  # use original (pre-suffix) name for filename
                nfo = os.path.abspath(
                    os.path.join(
                        subdir,
                        "_".join(
                            [
                                fileprefix,
                                envlist[i],
                                subwork,
                                te,
                                "subflow.nf",
                            ]
                        ),
                    )
                )
                if writeout:
                    _write_workflow(nfo, "".join(add) + "".join(subjobs))

                confo = os.path.abspath(
                    os.path.join(
                        subdir,
                        "_".join(
                            [
                                fileprefix,
                                envlist[i],
                                subwork,
                                te,
                                "subconfig.json",
                            ]
                        ),
                    )
                )
                if writeout:
                    dump_if_different(confo, subconf)

                tpl = " ".join(tp)
                # SCOMBO of the run: the combination and the directory of the tool
                combi = list((str(envlist[i]), tooldir))
                para = nf_fetch_params(confo, toolfirst, combi)
                log.debug(logid + f"PARAMS: {para}")
                jobs.extend(_nf_feature_calls(nfo, confo, tpl, para))
    else:
        subwork = postworkflow
        add = list()
        nfi = os.path.abspath(os.path.join(workflowpath, "header.nf"))
        add.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
        add.append("\n\n")

        # Postprocessing runs across all conditions - collect configs from all conditions at once
        flowlist = list()
        subjobs = list()
        subconf = mu.NestedDefaultDict()

        conditions, skipped = step_conditions(config, subwork, conditions, warned)
        # see above: DE on consensus peaks
        depeaks = subwork == "DE" and mp.de_counton(config) == "peaks"
        if depeaks:
            conditions = mp.de_peak_conditions(config, conditions)
        conditions, skipped = _in_set(conditions, skipped, setconds)
        if not conditions:
            log.warning(logid + f"No condition left for {subwork}{ofset}, nothing to do")
            return jobs
        listoftools, listofconfigs = create_subworkflow(
            config, subwork, conditions, stage="POST"
        )

        if listoftools is None:
            log.error(logid + "No entry in config fits processing step" + str(subwork))
            return jobs

        sconf = listofconfigs[0]
        sconf.pop("PREDEDUP", None)  # cleanup

        # Merge configs from all conditions
        for c in range(1, len(listofconfigs)):
            if listofconfigs[c] is not None:
                sconf = mu.merge_dicts(sconf, listofconfigs[c])
        sconf = _skip_conditions(config, sconf, subwork, skipped)
        _name_set(config, sconf, setname, conditions)
        allconf = sconf
        flowlist.append(subwork)

        for a in range(0, len(listoftools)):
            tp = list()
            subjobs = list()

            toolenv, toolbin = map(str, listoftools[a])
            # conditions without an entry for this tool are left out of its sub-workflow
            toolconds, toolskip = tool_conditions(
                config, subwork, toolenv, conditions, warned
            )
            if not toolconds:
                continue
            sconf = _skip_conditions(config, allconf, subwork, skipped + toolskip, toolskip)
            # FILTER of the controls from conditions outside the run, as for Snakemake
            _carry_control_filter(config, sconf, subwork, toolenv)
            # Append subwork suffix for all applicable postprocess workflows
            if subwork in ["DE", "DEU", "DAS", "DTU"] and toolbin not in ["deseq", "diego"]:
                toolenv = toolenv + "_" + subwork

            log.debug(logid + "toolenv: " + str(toolenv))
            sconf[subwork + "ENV"] = toolenv
            sconf[subwork + "BIN"] = toolbin
            subsamples = mp.get_samples(sconf)

            scombo = ""
            # the results of a named set lie below <tool>-<set>
            combo = mp.set_tool_dir(toolenv, setname)
            subconf.pop("CONTROLSAMPLES", None)
            subconf.pop("CONTROLFILTER", None)
            subconf.update(sconf)
            subname = toolenv + ("_peaks.nf" if depeaks else ".nf")
            nfi = os.path.abspath(os.path.join(workflowpath, subname))
            subjobs.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
            subjobs.append("\n\n")

            tp.append(
                nf_tool_params(
                    subsamples[0],
                    None,
                    sconf,
                    subwork,
                    toolenv,
                    toolbin,
                    None,
                    toolconds[0],
                )
            )
            tp.append(nf_cond_tool_params(subsamples, sconf, subwork, toolenv))

            subjobs.append("\n\n" + "workflow {\n")
            for w in flowlist:
                subjobs.append(" " * 4 + w + "(dummy)\n")
            subjobs.append("}\n\n")

            te = toolenv.split("_")[0] if "_" in toolenv else toolenv
            nfo = os.path.abspath(
                os.path.join(
                    subdir,
                    "_".join(
                        [
                            fileprefix,
                            subwork,
                            te,
                            "subflow.nf",
                        ]
                    ),
                )
            )
            if writeout:
                _write_workflow(nfo, "".join(add) + "".join(subjobs))

            confo = os.path.abspath(
                os.path.join(
                    subdir,
                    "_".join(
                        [
                            fileprefix,
                            subwork,
                            te,
                            "subconfig.json",
                        ]
                    ),
                )
            )
            if writeout:
                dump_if_different(confo, subconf)

            tpl = " ".join(tp)
            # there is no combination; a named set still has its directory (SCOMBO)
            para = nf_fetch_params(
                confo, toolconds[0], ["", combo] if setname else None
            )
            log.debug(logid + f"PARAMS: {para}")
            jobs.extend(_nf_feature_calls(nfo, confo, tpl, para))

    return jobs


@check_run
def nf_make_summary(config, subdir, loglevel, combinations=None):
    logid = scriptname + ".nf_make_summary: "

    output = "REPORTS/SUMMARY/summary.Rmd"
    jobs = list()
    lines = list()
    condapath = re.compile(r'conda\s+"')
    includepath = re.compile(r'include:\s+"')
    logfix = re.compile(r'loglevel="INFO"')

    envlist = list()
    if combinations:
        combname = mp.get_combo_name(combinations)
        log.debug(f"{logid} COMBIS: {combname}")
        for condition in combname:
            envlist.extend(combname[condition]["envs"])
    envlist = list(set(envlist))
    log.debug(f"{logid} ENVS: {envlist}")

    # Add Header
    sum_path = os.path.join(binpath, "Analysis", "SUMMARY")
    rmd_header = os.path.abspath(os.path.join(sum_path, "header_summary.Rmd"))

    with open(rmd_header, "r") as read_file:
        for line in read_file.readlines():
            lines.append(line)
        lines.append("\n\n")

    # Add rMarkdown snippets
    lines = _summary_snippets(lines, envlist)

    if os.path.exists(output):
        os.rename(output, output + ".bak")
    with open(output, "a") as writefile:
        for line in lines:
            writefile.write(line)
        writefile.write("\n\n")

    subjobs = list()

    nfi = os.path.abspath(os.path.join(workflowpath, "header.nf"))
    subjobs.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
    subjobs.append("\n\n")

    nfi = os.path.abspath(os.path.join(workflowpath, "summary.nf"))
    subjobs.extend(_fill_template(nfi, loglevel, logfix, condapath, 'conda "' + envpath, nfmode=True))
    subjobs.append("\n\n")

    nfo = os.path.abspath(os.path.join(subdir, "summary_subflow.nf"))
    _write_workflow(nfo, "".join(subjobs))

    subconf = mu.NestedDefaultDict()
    for key in ["BINS", "MAXTHREADS", "SETTINGS"]:
        subconf[key] = config[key]

    confo = os.path.abspath(os.path.join(subdir, "summary_subconfig.json"))
    dump_if_different(confo, subconf)

    para = nf_fetch_params(confo)

    jobs.append([nfo, confo, str(), para])

    return jobs


#
# Workflows.py ends here
