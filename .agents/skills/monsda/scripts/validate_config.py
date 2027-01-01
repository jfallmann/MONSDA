#!/usr/bin/env python3
"""Cheap, offline sanity checks for a MONSDA config.json.

This does NOT replace MONSDA's own validation (``monsda --save`` + a
Snakemake/Nextflow dry run, see reference/cli.md) — it only catches obvious
mistakes (a file MONSDA cannot read, missing step blocks, a stale VERSION,
sample/reference files that don't exist) before you spend time on a real
generate/run.

Usage:
    python validate_config.py CONFIG.json [--base DIR]

``--base`` is the run/project directory paths in the config are resolved
against (defaults to the config file's own directory). ``--nextflow`` is
accepted and changes nothing: MONSDA's startup checks are the same for both
engines.
"""
import argparse
import json
import os
import re
import shlex
import sys

# as in MONSDA/Params.py (KNOWN_STEPS)
KNOWN_WORKFLOW_STEPS = (
    "FETCH", "BASECALL", "DEMUX", "QC", "TRIMMING", "MAPPING", "DEDUP", "COUNTING",
    "TRACKS", "PEAKS", "DE", "DEU", "DAS", "DTU", "CIRCS", "FUSIONS", "DAP",
)


def fail(msg, errors):
    errors.append(msg)


def stop(msg):
    """The config cannot be checked at all"""
    print(f"ERROR: {msg}", file=sys.stderr)
    sys.exit(2)


def read_config(path):
    """The config as MONSDA reads it: as JSON, else as YAML. Returns (config, note).

    JSON with trailing ``# comments`` is no valid JSON, but YAML reads it. A file
    that neither reads, or Python without PyYAML, ends the script (exit code 2).
    """
    try:
        with open(path, encoding="utf-8") as fh:
            text = fh.read()
    except OSError as exc:
        stop(f"could not read {path}: {exc}")
    try:
        return json.loads(text), None
    except ValueError as exc:
        problem = f"{path} is not valid JSON: {exc}"
    try:
        import yaml
    except ImportError:
        stop(
            f"{problem}\nMONSDA reads such a file as YAML, for example JSON with "
            "'# comments'. This Python has no PyYAML, so the config was not checked: "
            "please run the script with the Python of the MONSDA environment, or take "
            "the comments out."
        )
    try:
        config = yaml.safe_load(text)
    except yaml.YAMLError as exc:
        stop(
            f"{problem}\nIt is no valid YAML either, MONSDA cannot read it: {exc}\n"
            "configs/template.json is for reading only, start from "
            "configs/template_clean.json."
        )
    return config, (
        "the file is not valid JSON, it was read as YAML, as MONSDA does (JSON with "
        "'# comments'). Other programs that read JSON will refuse it."
    )


def walk_settings_leaves(node, path=()):
    """Yield (path, leaf_dict) for every SETTINGS leaf that has a SAMPLES key."""
    if not isinstance(node, dict):
        return
    if "SAMPLES" in node:
        yield path, node
        return
    for key, val in node.items():
        if isinstance(val, dict):
            yield from walk_settings_leaves(val, path + (key,))


def check_installed_version(declared_version, errors, warnings):
    try:
        import MONSDA
        installed = getattr(MONSDA, "__version__", None)
    except Exception:
        warnings.append(
            "Could not import MONSDA to check VERSION against the installed "
            f"release (declared VERSION={declared_version!r}); verify manually "
            "with: python -c \"import MONSDA; print(MONSDA.__version__)\""
        )
        return
    if installed and declared_version != installed:
        fail(
            f"VERSION in config ({declared_version!r}) does not match the "
            f"installed MONSDA ({installed!r}). MONSDA refuses to run on a "
            "mismatch.",
            errors,
        )


# Binary names that are known to be wrong, {tool: {wrong: right}}, as in
# MONSDA/Params.py (WRONG_BINARIES): the env of the tool has no such program.
# The config templates up to 1.6.3 named bwa2-mem for bwa2.
WRONG_BINARIES = {"bwa2": {"bwa2-mem": "bwa-mem2"}}


def check_tool_binaries(config, steps, errors):
    """TOOLS of a step in WORKFLOWS names a binary that is known to be wrong"""
    for step in steps:
        section = config.get(step)
        tools = section.get("TOOLS") if isinstance(section, dict) else None
        if not isinstance(tools, dict):
            continue
        for tool, binary in tools.items():
            words = str(binary).split()
            right = WRONG_BINARIES.get(str(tool), {}).get(words[0]) if words else None
            if right:
                fail(
                    f'{step}.TOOLS has "{tool}": "{binary}", but the environment of '
                    f"{tool} has no program {words[0]}, the run would stop with "
                    f'"command not found". Please write "{tool}": '
                    f'"{" ".join([right] + words[1:])}"',
                    errors,
                )


def resolve(base, path):
    if not path:
        return None
    expanded = os.path.expandvars(os.path.expanduser(path))
    return expanded if os.path.isabs(expanded) else os.path.join(base, expanded)


def check_leaf_paths(leaf, base, label, errors, warnings):
    for key in ("REFERENCE", "INDEX"):
        val = leaf.get(key)
        if isinstance(val, str) and val:
            full = resolve(base, val)
            if not os.path.exists(full):
                warnings.append(f"{label}: {key} path not found: {val}")
    ann = leaf.get("ANNOTATION")
    if isinstance(ann, dict):
        for key, val in ann.items():
            if isinstance(val, str) and val:
                full = resolve(base, val)
                if not os.path.exists(full):
                    warnings.append(f"{label}: ANNOTATION.{key} path not found: {val}")
    samples = leaf.get("SAMPLES")
    if not isinstance(samples, list) or not samples:
        fail(f"{label}: SAMPLES is missing or empty", errors)
    # MONSDA reads the three lists by the position of the sample and stops for
    # no difference in length: a sample behind the end of the list has no label
    for extra_key, unlabelled in (
        (
            "GROUPS",
            "have no group: fine for the controls of a PEAKS run, a sample that "
            "DE, DEU, DAS or DTU counts on genes needs one",
        ),
        ("BATCHES", "get the batch 1"),
        ("TYPES", "get the type std"),
    ):
        extra = leaf.get(extra_key)
        if not isinstance(extra, list) or not isinstance(samples, list):
            continue
        if len(extra) < len(samples):
            rest = ", ".join(str(name) for name in samples[len(extra):])
            warnings.append(
                f"{label}: {extra_key} has {len(extra)} entries but SAMPLES "
                f"has {len(samples)}; {rest} {unlabelled}"
            )
        elif len(extra) > len(samples):
            warnings.append(
                f"{label}: {extra_key} has {len(extra)} entries but SAMPLES "
                f"has {len(samples)}; the entries behind the last sample are not read"
            )


def find_comparables(node, path=()):
    """Yield (path, value) for every COMPARABLE key below a PEAKS block."""
    if not isinstance(node, dict):
        return
    for key, val in node.items():
        if key == "COMPARABLE":
            yield path, val
        elif isinstance(val, dict):
            yield from find_comparables(val, path + (key,))


def check_peaks_comparable(config, leaves, errors, unmatched):
    """PEAKS COMPARABLE (macs2/macs3) is a dict IP -> control, values are strings.

    A name that matches no sample of SETTINGS goes to unmatched as (name,
    warning): main() prints the warning only if no error names the same name,
    for a MACS tool check_peak_control_assignment reports it as MONSDA does.
    """
    known = set()
    for path, leaf in leaves:
        for sample in leaf.get("SAMPLES") or []:
            known.add(str(sample))
            known.add("/".join(path + (str(sample),)))
    for path, comp in find_comparables(config.get("PEAKS")):
        label = "PEAKS" + "".join("." + p for p in path) + ".COMPARABLE"
        if not isinstance(comp, dict):
            fail(f"{label}: must be a dict of IP sample -> control sample", errors)
            continue
        for ip, control in comp.items():
            if not isinstance(control, str):
                fail(
                    f"{label}: control of {ip!r} must be one sample name "
                    "(a string), lists are not supported",
                    errors,
                )
                continue
            for name in (ip, control):
                if known and name not in known:
                    unmatched.append(
                        (str(name), f"{label}: {name!r} matches no sample in SETTINGS")
                    )


# ---------------------------------------------------------------------------
# The checks below follow MONSDA's own startup checks (MONSDA/Params.py:
# check_mapping_options, check_analysis_sets, check_de_counton,
# check_de_exclude, check_peak_options). They are the same for Snakemake and
# Nextflow. An error here is an error of MONSDA; where MONSDA only checks an
# option for the samples that use it and this script cannot tell, it warns.
# Left to `monsda --save`: what needs the samples found in FASTQ, what
# compares options between conditions, equal sample labels, the samples and
# groups of a DE on peaks, and what the conditions of one run have to share but
# for SEQUENCING (REFERENCE, ANNOTATION, the groups of a comparison per set).
# ---------------------------------------------------------------------------

MACS_TOOLS = ("macs2", "macs3")
# tool options of the MACS tools that are read in OPTIONS of the tool and nowhere else
PEAK_TOOL_OPTIONS = (
    "FILTER", "CONSENSUS", "FINGERPRINT", "CORRELATION", "CORRPLOT", "PROFILE",
    "MULTI", "CROSSCORR", "PRESEQ", "ANNOTATE",
)
# of these the ones that carry arguments for a QC command
PEAK_QC_OPTIONS = (
    "PRESEQ", "CROSSCORR", "FINGERPRINT", "CORRELATION", "CORRPLOT", "PROFILE",
    "ANNOTATE", "MULTI",
)
TRUE_WORDS = ("true", "yes", "on", "1")
FALSE_WORDS = ("", "false", "no", "off", "0")
# short flags of samtools view and of macs callpeak that take no value
SAMTOOLS_VIEW_SWITCHES = "bC1uhHcpPXMBS?"
MACS_SWITCHES = "Bh"
# arguments of samtools view that change what it writes instead of selecting reads
PEAK_FILTER_RESERVED = (
    ("-c", "-o", "-U"),
    ("--count", "--output", "--unoutput", "--output-unselected"),
)
# arguments of macs callpeak that the rule of the peak calling sets itself, and what sets them
FINDPEAKS_RESERVED = (
    (
        ("-t",),
        ("--treatment",),
        "the BAM of the sample is given by MONSDA, peaks are called for every "
        "sample of SETTINGS that is no control",
    ),
    (("-c",), ("--control",), "the control of a sample is set with PEAKS.COMPARABLE"),
    (
        ("-n",),
        ("--name", "--outdir"),
        "name and directory of the output are fixed by MONSDA, the rules after "
        "the peak calling read these files",
    ),
    (
        ("-f",),
        ("--format",),
        "the format follows SEQUENCING of the sample (BAMPE for paired-end "
        "reads, BAM for single-end reads)",
    ),
)

# post-processing steps that are generated once per analysis set
SET_STEPS = ("COUNTING", "TRACKS", "PEAKS", "DE", "DEU", "DAS", "DTU", "CIRCS", "FUSIONS")
SET_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9-]*$")


def sub_node(node, path):
    """Follow a key path through nested dicts, None if it breaks off."""
    for key in path:
        if not isinstance(node, dict):
            return None
        node = node.get(key)
    return node


def has_entry(section, path):
    """True if a condition has an entry in the section of a step, as MONSDA reads it."""
    node = section
    for key in path:
        if not isinstance(node, dict) or not node.get(key):
            return False
        node = node[key]
    return bool(path)


def read_leaves(config, leaves):
    """SETTINGS leaves with read data: all but the table leaves (MASSSPEC, entry in DAP)."""
    dap = config.get("DAP")
    return [
        (path, leaf)
        for path, leaf in leaves
        if not leaf.get("MASSSPEC") and not has_entry(dap, path)
    ]


def leaf_samples(path, leaf):
    """(name, name with condition path) of the samples of a SETTINGS leaf."""
    names = leaf.get("SAMPLES")
    ret = []
    for sample in names if isinstance(names, (list, tuple)) else []:
        name = str(sample).replace(" ", "")
        ret.append((name, "/".join(tuple(path) + (name,))))
    return ret


def is_excluded(section, name, qualified):
    """EXCLUDE of a step lists the sample, by its name or by name with condition path."""
    exclude = section.get("EXCLUDE") if isinstance(section, dict) else None
    if not exclude:
        return False
    return name in exclude or qualified in exclude


def check_mapping_uniquepairs(config, leaves, errors):
    """MAPPING.UNIQUEPAIRS: "on" or "off", at the level of the step or of a condition."""
    mapping = config.get("MAPPING")
    if not isinstance(mapping, dict):
        return
    levels = {tuple(path[:i]) for path, _leaf in leaves for i in range(len(path) + 1)}
    levels.add(())

    def walk(node, path):
        found = []
        for key, val in node.items():
            if key == "UNIQUEPAIRS":
                found.append((path, val))
            elif isinstance(val, dict):
                found.extend(walk(val, path + (str(key),)))
        return found

    misplaced = []
    for path, value in walk(mapping, ()):
        where = ".".join(("MAPPING",) + path + ("UNIQUEPAIRS",))
        if path not in levels:
            misplaced.append(where)
        elif not isinstance(value, str) or value not in ("on", "off"):
            fail(
                f'{where} has to be "on" or "off", got {type(value).__name__}: {value!r}',
                errors,
            )
    if misplaced:
        fail(
            ", ".join(sorted(misplaced))
            + ": UNIQUEPAIRS is not read there, it belongs to the level of a "
            "condition (MAPPING.<condition>.UNIQUEPAIRS) or of the step "
            "(MAPPING.UNIQUEPAIRS)",
            errors,
        )


def condition_sets(config, leaves, errors):
    """Analysis set of every condition: {path: name or None}, None after an error.

    SET is read at the level of an ID and at every level of the condition path,
    the deepest one wins. The name is a string of letters, digits and '-'.
    """
    settings = config.get("SETTINGS")
    if "SET" in settings:
        fail(
            "SETTINGS.SET is not read: the analysis set is a key of an ID or of a "
            "condition (SETTINGS.<ID>.SET, SETTINGS.<ID>.<condition>.SET)",
            errors,
        )
        return None
    names, bad = {}, False
    for path, _leaf in leaves:
        node, name, where = settings, None, None
        for depth, key in enumerate(path, 1):
            node = node.get(key) if isinstance(node, dict) else None
            if not isinstance(node, dict):
                break
            if "SET" in node:
                name = node["SET"]
                where = ".".join(("SETTINGS",) + tuple(path[:depth]) + ("SET",))
        if where is not None and not (isinstance(name, str) and SET_NAME.fullmatch(name)):
            msg = (
                f"{where} is {name!r}: the name of an analysis set has to be a string "
                "of letters, digits and '-' that starts with a letter or a digit"
            )
            if msg not in errors:
                fail(msg, errors)
            bad = True
            continue
        names[tuple(path)] = name
    if bad:
        return None
    spelled = {}
    for name in dict.fromkeys(x for x in names.values() if x is not None):
        spelled.setdefault(name.lower(), []).append(name)
    clash = [" and ".join(v) for v in spelled.values() if len(v) > 1]
    if clash:
        fail(
            f"SETTINGS: the analysis sets {'; '.join(clash)} differ only in case, "
            "please give them one spelling or different names",
            errors,
        )
        return None
    return names


def peak_samples(peaks, leaves):
    """{condition path: its samples with their path} without those in PEAKS.EXCLUDE."""
    exclude = {str(x) for x in (peaks.get("EXCLUDE") or []) if isinstance(x, str)}
    samples = {}
    for path, leaf in leaves:
        for sample in leaf.get("SAMPLES") or []:
            name = str(sample).replace(" ", "")
            qualified = "/".join(tuple(path) + (name,))
            if name not in exclude and qualified not in exclude:
                samples.setdefault(tuple(path), []).append(qualified)
    return samples


def peak_control_use(peaks, leaves):
    """Which samples PEAKS.COMPARABLE makes controls: ({control: its IP samples}, resolved).

    As MONSDA resolves a control with the samples of SETTINGS: a name with its
    condition path as given, a bare name in the condition of the IP, else the
    only sample of that name in another condition. resolved is False if a
    control does not resolve to one sample (MONSDA then asks for its path).
    """
    samples = peak_samples(peaks, leaves)
    pool = [x for group in samples.values() for x in group]
    users, resolved = {}, True
    for path, _leaf in leaves:
        comp = effective_comparable(peaks, path)
        if not has_entry(peaks, path) or not isinstance(comp, dict):
            continue
        for ip in samples.get(tuple(path), []):
            entry = None
            for key, value in comp.items():
                if str(key) == ip:
                    entry = value
                    break
                if "/" not in str(key) and str(key) == ip.rsplit("/", 1)[-1]:
                    entry = value
            if entry is None:
                continue
            entry = str(entry)
            found = [
                x
                for x in pool
                if x != ip
                and (x == entry or ("/" not in entry and x.rsplit("/", 1)[-1] == entry))
            ]
            own = [x for x in found if x.rsplit("/", 1)[0] == ip.rsplit("/", 1)[0]]
            if "/" not in entry and own:
                found = own[:1]
            if len(found) != 1:
                resolved = False
                continue
            users.setdefault(found[0], []).append(ip)
    return users, resolved


# What of SEQUENCING a tool takes once for all conditions of a run, and if from the
# step or from SETTINGS, as in MONSDA/Params.py (_LAYOUT_PARTS, _layout_reads)
LAYOUT_DEFAULT = ((("paired", "stranded"), "step"),)
LAYOUT_PARTS = {
    "piranha": ((("stranded",), "settings"),),
    "peaks": ((("stranded",), "settings"),),
    "scyphy": ((("stranded",), "settings"),),
    "countreads": LAYOUT_DEFAULT + ((("paired",), "settings"),),
    "salmon": ((("paired", "stranded"), "settings"),),
    "kallisto": ((("paired", "stranded"), "settings"),),
    "simpleaf": ((("paired",), "settings"),),
    "oarfish": (),
    "ciri2": (),
    "starfusion": ((("paired",), "settings"),),
}


def tool_option(config, step, path, tool, key):
    options = sub_node(config.get(step), tuple(path) + (tool, "OPTIONS"))
    return options.get(key) if isinstance(options, dict) else None


def sequencing(config, step, path, tool, mapper):
    """(paired, stranded) of a condition: step, then MAPPING (not for DTU), then SETTINGS.

    In a step the entry of the tool wins over the condition, that over the step.
    step None: SEQUENCING of SETTINGS.
    """
    values = []
    for name, used in ((step, tool), ("MAPPING" if step and step != "DTU" else None, mapper)):
        section = config.get(name) if name else None
        for keys in (tuple(path) + (used,), tuple(path), ()):
            node = sub_node(section, keys)
            values.append(node.get("SEQUENCING") if isinstance(node, dict) else None)
    values.append(sub_node(config["SETTINGS"], tuple(path) + ("SEQUENCING",)))
    parts = (str(next((x for x in values if x), "")) + ",").split(",")
    return parts[0], "" if parts[1] == "unstranded" else parts[1]


def layout_detail(layouts, parts):
    """The conditions by their value of the parts of SEQUENCING, '' if all agree."""
    seen = {}
    for name, (paired, stranded) in layouts:
        value = [paired] if "paired" in parts else []
        value += [stranded or "unstranded"] if "stranded" in parts else []
        seen.setdefault(",".join(value), []).append(name)
    return "; ".join(f"{', '.join(v)}: {k}" for k, v in seen.items()) if len(seen) > 1 else ""


def check_read_layout(config, step, groups, errors, warnings):
    """SEQUENCING of the conditions a step analyses together, _check_set_layout of MONSDA.

    Conditions of one set that differ are an error. Without SET single-end next
    to paired-end conditions are one where the tool reads the layout (TRACKS: with
    an rf library only), another strandedness is a warning.
    """
    section = config[step]
    mappers = sub_node(config, ("MAPPING", "TOOLS"))
    mappers = list(mappers) if isinstance(mappers, dict) and step != "DTU" else []
    own = "Conditions that must not be analysed together need their own SET in SETTINGS."
    for tool in list(section.get("TOOLS") or {}) or [None]:
        tool = tool.split("_")[0] if tool else None
        if step == "PEAKS" and tool in MACS_TOOLS:
            continue
        for name, paths in groups.items():
            reads = LAYOUT_DEFAULT
            if step in ("PEAKS", "COUNTING", "CIRCS", "FUSIONS"):
                reads = LAYOUT_PARTS.get(tool, LAYOUT_DEFAULT)
            if tool == "starfusion" and not any(
                str(tool_option(config, step, x, tool, "FASTQ") or "").lower() in ("1", "true", "yes")
                for x in paths
            ):
                reads = ()
            if step in ("DE", "DEU", "DAS") and tool:
                counttools = [tool_option(config, step, x, tool, "COUNTTOOL") for x in paths]
                if all(x and x != "featureCounts" for x in counttools):
                    reads = ()
            if name is not None:
                reads = LAYOUT_DEFAULT + tuple(x for x in reads if x not in LAYOUT_DEFAULT)
            for parts, source in reads:
                runs = {}
                for mapper in (mappers if source == "step" else None) or [None]:
                    at = step if source == "step" else None
                    layouts = tuple(
                        ("/".join(x), sequencing(config, at, x, tool, mapper)) for x in paths
                    )
                    runs.setdefault(layouts, []).append(mapper)
                for layouts, used in runs.items():
                    mapped = f" with the mapper {', '.join(used)}" if len(runs) > 1 else ""
                    if name is not None:
                        detail = layout_detail(layouts, parts)
                        what = {("paired",): "the read layout", ("stranded",): "the strandedness"}
                        where = "SEQUENCING of SETTINGS" if source == "settings" else "SEQUENCING"
                        msg = (
                            f"{step}: the analysis set '{name}' mixes conditions that differ in "
                            f"{where} ({detail}){mapped}. {step} reads "
                            f"{what.get(parts, 'read layout and strandedness')} from one "
                            f"condition for all of them. {own}"
                        )
                        if detail and msg not in errors:
                            fail(msg, errors)
                        continue
                    only = (
                        f" {tool or step} reads SEQUENCING of SETTINGS, the one of {step} or of "
                        "MAPPING does not change it."
                        if source == "settings"
                        else ""
                    )
                    start = f"{step}: the conditions without SET (they are analysed together) differ in"
                    detail = layout_detail(layouts, ("stranded",)) if "stranded" in parts else ""
                    msg = (
                        f"{start} strandedness ({detail}){mapped}. {tool or step} takes the "
                        "strandedness once for all conditions of a run: the conditions with "
                        "another value than the run takes are processed with a strandedness "
                        f"that is not theirs.{only} {own}"
                    )
                    if detail and msg not in warnings:
                        warnings.append(msg)
                    detail = layout_detail(layouts, ("paired",)) if "paired" in parts else ""
                    if step != "TRACKS":
                        why = "single-end and paired-end data cannot be processed in one run"
                    elif any(x[1][1] in ("rf", "ISR") for x in layouts):
                        why = (
                            "the reads of an rf library are flipped by mate, the samples of "
                            "the other read layout would get the wrong strand"
                        )
                    else:
                        continue
                    msg = (
                        f"{start} the read layout ({detail}){mapped}. {tool or step} takes the "
                        f"read layout once for all conditions of a run: {why}.{only} {own}"
                    )
                    if detail and msg not in errors:
                        fail(msg, errors)


def check_analysis_sets(config, steps, leaves, errors, warnings):
    """SET in SETTINGS: names, and per step conditions with a SET either all or none.

    PEAKS: a condition without SET whose samples are all controls of IP samples
    of other conditions is in no set, also with an entry in PEAKS. TRACKS: such
    a condition is part of the run of every set that uses one of its samples as
    a control, its tracks are listed in the hub of each of these sets.
    """
    names = condition_sets(config, leaves, errors)
    if names is None:
        return None
    for step in steps:
        section = config.get(step)
        if step not in SET_STEPS or not isinstance(section, dict):
            continue
        groups = {}
        for path, _leaf in leaves:
            if has_entry(section, path):
                groups.setdefault(names[tuple(path)], []).append(path)
        if not groups:
            continue
        others, resolved, unused = {}, True, []
        peaks = config.get("PEAKS")
        exempt = step == "PEAKS" or (step == "TRACKS" and isinstance(peaks, dict))
        if exempt and None in groups and len(groups) > 1:
            users, resolved = peak_control_use(peaks, leaves)
            ips = {x for group in users.values() for x in group}
            samples = peak_samples(peaks, leaves)
            for path in groups.pop(None):
                mine = samples.get(tuple(path), [])
                rest = [x for x in mine if x not in users or x in ips]
                if not mine or rest:
                    others[tuple(path)] = rest
                    groups.setdefault(None, []).append(path)
                elif step == "TRACKS":
                    # part of the run of every set of the step that uses its controls
                    using = {
                        names.get(tuple(ip.split("/")[:-1]))
                        for x in mine
                        for ip in users[x]
                    }
                    using = [x for x in groups if x is not None and x in using]
                    for name in using:
                        groups[name].append(path)
                    if not using:
                        unused.append("/".join(path))
                        groups.setdefault(None, []).append(path)
        if None in groups and len(groups) > 1:
            without = ", ".join("/".join(x) for x in groups[None])
            having = ", ".join(
                f"{'/'.join(c)} ({name})"
                for name, conds in groups.items()
                if name is not None
                for c in conds
            )
            msg = (
                f"{step}: the condition(s) {without} have no SET in SETTINGS, the "
                f"condition(s) {having} have one. The conditions that take part in "
                "a step (have an entry for it) need a SET either all or none: "
                f"conditions without one would be analysed as one more run of {step}"
                ". Please give them a SET, or take their entry out of "
                f"{step} if they are not to be analysed."
            )
            if not resolved:
                msg += (
                    " A condition that only holds controls of the peak calling "
                    "needs no SET, but that cannot be decided here, a control of "
                    "PEAKS.COMPARABLE does not resolve to one sample"
                )
            elif step == "PEAKS":
                detail = "; ".join(
                    f"{'/'.join(x)}: {', '.join(others.get(tuple(x)) or ['none'])}"
                    for x in groups[None]
                )
                msg += (
                    " Only a condition whose samples are all controls of IP samples "
                    "of other conditions (PEAKS.COMPARABLE) needs no SET; samples "
                    f"that are no such control: {detail}"
                )
            elif exempt:
                detail = "; ".join(
                    f"{'/'.join(x)}: {', '.join(others.get(tuple(x)) or ['none'])}"
                    for x in groups[None]
                    if "/".join(x) not in unused
                )
                msg += (
                    " Only a condition whose samples are all controls of IP samples "
                    "of other conditions (PEAKS.COMPARABLE) needs no SET: its "
                    "tracks are listed in the hub of every analysis set that uses "
                    "one of them."
                )
                if unused:
                    msg += (
                        f" The controls of {', '.join(unused)} are used by no "
                        "analysis set that takes part in TRACKS."
                    )
                if detail:
                    msg += f" Samples that are no such control: {detail}"
            fail(msg, errors)
            return None
        verified = step in ("PEAKS", "TRACKS")
        if step == "DE":
            # DE is adapted to sets on consensus peaks; a COUNTON that cannot
            # be read is reported by the check of DE.COUNTON
            counton = section.get("COUNTON")
            word = counton.strip().lower() if isinstance(counton, str) else counton
            verified = word not in (None, "", "genes")
        if None not in groups and not verified:
            warnings.append(
                f"analysis sets are not yet verified for {step}: the step is "
                f"generated once per set ({', '.join(groups)}), but it is not "
                "adapted to sets and was not run with them"
            )
        if step != "DE" or not verified:
            check_read_layout(config, step, groups, errors, warnings)
    return names


def peak_switch(peaks, key):
    """Value of a true/false key of PEAKS as MONSDA reads it: (value, error)."""
    value = peaks.get(key)
    if value is None:
        return False, None
    if isinstance(value, bool):
        return value, None
    if isinstance(value, (int, str)):
        word = str(value).strip().lower()
        if word in TRUE_WORDS:
            return True, None
        if word in FALSE_WORDS:
            return False, None
    hint = (
        "Arguments for idr are set with the tool option IDR"
        if key == "IDR"
        else "Arguments for the QC tools are set with the tool options "
        "FINGERPRINT, PROFILE, CROSSCORR, PRESEQ and ANNOTATE"
    )
    return False, (
        f"PEAKS.{key} has to be true or false, got {type(value).__name__}: "
        f"{value!r}. {hint}"
    )


def peak_tool_entries(peaks, leaves, tool):
    """Yield (path, node, entry) for every SETTINGS leaf with an entry for the tool in PEAKS."""
    for path, _leaf in leaves:
        node = sub_node(peaks, path)
        if isinstance(node, dict) and tool in node:
            yield path, node, node[tool]


def effective_comparable(peaks, path):
    """COMPARABLE that applies below a condition path: the deepest level wins."""
    comp = peaks.get("COMPARABLE")
    node = peaks
    for key in path:
        node = node.get(key) if isinstance(node, dict) else None
        if not isinstance(node, dict):
            break
        if "COMPARABLE" in node:
            comp = node["COMPARABLE"]
    return comp


def check_peak_levels(peaks, leaves, macs, errors):
    """Keys of the ChIP part of PEAKS at a level where nothing reads them.

    MONSDA stops at startup on them: the tool options (FILTER, CONSENSUS, the
    options of the QC tools) outside OPTIONS of a MACS tool, the switches IDR
    and CHIPQC below the step level, BLACKLIST inside a tool entry.
    """
    problems, kinds = [], {}

    def found(where, key):
        problems.append(f"{where}.{key}")
        kinds.setdefault(key, None)

    for key in PEAK_TOOL_OPTIONS:
        if key in peaks:
            found("PEAKS", key)
    for path, _leaf in leaves:
        node = peaks
        for depth, key in enumerate(path, 1):
            node = node.get(key) if isinstance(node, dict) else None
            if not isinstance(node, dict):
                break
            where = ".".join(("PEAKS",) + tuple(path[:depth]))
            for key in PEAK_TOOL_OPTIONS + ("IDR", "CHIPQC"):
                if key in node:
                    found(where, key)
            if depth < len(path):
                continue
            for tool in macs:
                entry = node.get(tool)
                if not isinstance(entry, dict):
                    continue
                for key in PEAK_TOOL_OPTIONS + ("IDR", "CHIPQC", "BLACKLIST"):
                    if key in entry:
                        found(f"{where}.{tool}", key)
                options = entry.get("OPTIONS")
                for key in ("CHIPQC", "BLACKLIST"):
                    if isinstance(options, dict) and key in options:
                        found(f"{where}.{tool}.OPTIONS", key)
    problems = list(dict.fromkeys(problems))
    if not problems:
        return
    home = "PEAKS.<condition>.<tool>.OPTIONS."
    hints = []
    options = [x for x in kinds if x in PEAK_TOOL_OPTIONS]
    if options:
        hints.append(
            f"{', '.join(options)} "
            f"{'is a tool option' if len(options) == 1 else 'are tool options'} "
            f"({', '.join(home + x for x in options)})"
        )
    if "IDR" in kinds:
        hints.append(
            "IDR is the switch of the step (PEAKS.IDR, true or false) and the tool "
            f"option with the arguments of idr ({home}IDR)"
        )
    if "CHIPQC" in kinds:
        hints.append("CHIPQC is the switch of the step (PEAKS.CHIPQC, true or false)")
    if "BLACKLIST" in kinds:
        hints.append(
            "BLACKLIST belongs to the level of a condition (PEAKS.<condition>.BLACKLIST) "
            "or of the step (PEAKS.BLACKLIST)"
        )
    fail(f"PEAKS: {', '.join(problems)} would be ignored. {'; '.join(hints)}", errors)


def check_peak_blacklist(peaks, leaves, base, errors, warnings):
    """BLACKLIST is a string, the deepest condition level wins; warn if the file is missing."""
    seen = {}
    for path, _leaf in leaves:
        value = peaks.get("BLACKLIST")
        node = peaks
        for key in path:
            node = node.get(key) if isinstance(node, dict) else None
            if not isinstance(node, dict):
                break
            if node.get("BLACKLIST"):
                value = node["BLACKLIST"]
        if value and value not in seen.values():
            seen[".".join(path)] = value
    for where, value in seen.items():
        if not isinstance(value, str):
            fail(
                "PEAKS BLACKLIST has to be the path of one BED file, got "
                f"{type(value).__name__}: {value!r}",
                errors,
            )
        elif not os.path.exists(resolve(base, value)):
            warnings.append(
                f"PEAKS BLACKLIST file not found: {value} (condition {where}). If a "
                "MACS run filters samples with it, MONSDA stops at startup without "
                "the file (with --save it warns)"
            )


def option_flags(value, switches):
    """The flags a string of command line arguments sets, as the tool reads them.

    A long flag comes without its value (--name=value). A word with one dash is
    read letter by letter (-Bq 0.05 sets -B and -q): switches are the short
    flags without a value, the first other letter takes the rest of the word.
    A dash followed by a digit or a dot is a number (--shift -100).
    """
    try:
        words = shlex.split(value)
    except ValueError:
        words = value.split()
    flags = []
    for word in words:
        if word.startswith("--"):
            if len(word) > 2:
                flags.append(word.split("=", 1)[0])
        elif len(word) > 1 and word[0] == "-" and not (word[1].isdigit() or word[1] == "."):
            for letter in word[1:]:
                flags.append("-" + letter)
                if letter not in switches:
                    break
    return flags


def reserved_flag(flag, short, long):
    """A flag is one of the given ones, a long flag also in a shortened form (--out)."""
    if not flag.startswith("--"):
        return flag in short
    return any(name.startswith(flag) for name in long)


def peak_called(peaks, leaves, tool):
    """Samples peaks are called for with the tool: (path, name, qualified, COMPARABLE).

    The samples of the conditions with an entry for the tool, without those in
    PEAKS.EXCLUDE.
    """
    called = []
    for path, leaf in leaves:
        node = sub_node(peaks, path)
        if isinstance(node, dict) and tool in node:
            comp = effective_comparable(peaks, path)
            for name, qualified in leaf_samples(path, leaf):
                if not is_excluded(peaks, name, qualified):
                    called.append((tuple(path), name, qualified, comp))
    return called


def peak_ips(called):
    """The called samples that are no control: neither name is a value of COMPARABLE.

    A bare control name is matched against the bare names of all samples.
    MONSDA resolves it to one sample, so every sample found here is an IP
    sample for MONSDA too.
    """
    values = set()
    for _p, _n, _q, comp in called:
        if isinstance(comp, dict):
            values.update(str(v) for v in comp.values() if isinstance(v, str))
    return [x for x in called if x[1] not in values and x[2] not in values]


def sample_group(leaf, name):
    """Group of a sample: the entry of GROUPS at its position in SAMPLES, '' without one."""
    names, labels = leaf.get("SAMPLES"), leaf.get("GROUPS")
    if not isinstance(names, (list, tuple)) or not isinstance(labels, (list, tuple)):
        return ""
    names = [str(x).replace(" ", "") for x in names]
    if name not in names:
        return ""
    idx = names.index(name)
    if idx < len(labels) and labels[idx] is not None:
        return str(labels[idx]).strip()
    return ""


def idr_conditions(ips, leaves, names):
    """Conditions with a sample in a replicate pair: two IP samples of one group in one run."""
    leafof = {tuple(path): leaf for path, leaf in leaves}
    members = {}
    for path, name, _qualified, _comp in ips:
        group = sample_group(leafof[path], name)
        if group:
            run = names.get(path) if names else None
            members.setdefault((run, group), []).append(path)
    return {p for paths in members.values() if len(paths) > 1 for p in paths}


def peak_run_has_annotation(config, peaks, leaves, tool):
    """An annotation applies to the PEAKS run of the tool, the QC then has PROFILE and ANNOTATE."""
    if peaks.get("ANNOTATION"):
        return True
    for path, leaf in leaves:
        node = sub_node(peaks, path)
        if not isinstance(node, dict) or tool not in node:
            continue
        entry = node.get(tool)
        if node.get("ANNOTATION") or (isinstance(entry, dict) and entry.get("ANNOTATION")):
            return True
        anno = leaf.get("ANNOTATION")
        if isinstance(anno, dict) and (anno.get("GTF") or anno.get("GFF")):
            return True
    return False


def check_peak_tool_options(
    config, peaks, leaves, tool, idr, chipqc, names, errors, warnings
):
    """FILTER, CONSENSUS and, if switched on, the IDR and QC options are strings of the right form.

    MONSDA checks an option for the samples that use it. Where this script
    cannot be sure that a sample does, the finding is a warning.
    """
    called = peak_called(peaks, leaves, tool)
    ips = peak_ips(called)
    with_samples = {x[0] for x in called}
    with_ips = {x[0] for x in ips}
    paired = idr_conditions(ips, leaves, names)
    annotated = peak_run_has_annotation(config, peaks, leaves, tool)

    def report(sure, msg, why):
        if sure:
            fail(msg, errors)
        else:
            warnings.append(f"{msg} ({why})")

    for path, _node, entry in peak_tool_entries(peaks, leaves, tool):
        options = entry.get("OPTIONS") if isinstance(entry, dict) else None
        if not isinstance(options, dict) or tuple(path) not in with_samples:
            continue
        isip = tuple(path) in with_ips
        label = ".".join(("PEAKS",) + tuple(path) + (tool, "OPTIONS"))
        filt = options.get("FILTER")
        if filt not in (None, "") and not isinstance(filt, str):
            fail(
                f"{label}.FILTER has to be a string of samtools view arguments, "
                f"got {type(filt).__name__}: {filt!r}",
                errors,
            )
        elif isinstance(filt, str):
            first = next(x[2] for x in called if x[0] == tuple(path))
            for flag in option_flags(filt, SAMTOOLS_VIEW_SWITCHES):
                if reserved_flag(flag, *PEAK_FILTER_RESERVED):
                    fail(
                        f"PEAKS FILTER of {tool} for sample {first} holds {flag}: FILTER "
                        "selects reads with arguments of samtools view, the BAM is "
                        f"written by the filter rule. {flag} makes samtools view write "
                        "something else (a count, another file, a second file with the "
                        "reads that were not selected), please remove it.",
                        errors,
                    )
                    break
        find = options.get("FINDPEAKS")
        if isinstance(find, str):
            for flag in option_flags(find, MACS_SWITCHES):
                what = [w for short, long, w in FINDPEAKS_RESERVED if reserved_flag(flag, short, long)]
                if what:
                    fail(
                        f"PEAKS FINDPEAKS of {tool} for the condition {'/'.join(path)} sets "
                        f"{flag}, which the rule of the peak calling sets itself: "
                        f"{what[0]}. Please remove {flag} from FINDPEAKS.",
                        errors,
                    )
                    break
        cons = options.get("CONSENSUS")
        if cons is not None and not (isinstance(cons, str) and not cons.strip()):
            match = (
                re.fullmatch(r"\s*minreps\s*=\s*([0-9]+)\s*", cons, flags=re.IGNORECASE)
                if isinstance(cons, str)
                else None
            )
            if not match or int(match.group(1)) < 1:
                report(
                    isip,
                    f"{label}.CONSENSUS has to be a string of the form "
                    f"minreps=<number of replicates, at least 1>, e.g. minreps=2, "
                    f"got {type(cons).__name__}: {cons!r}",
                    "MONSDA reads it for IP samples, this condition seems to hold "
                    "controls only",
                )
        keys = list(PEAK_QC_OPTIONS) if chipqc else []
        if idr:
            keys.append("IDR")
        for key in keys:
            val = options.get(key)
            if val is None or isinstance(val, str):
                continue
            msg = (
                f"{label}.{key} has to be a string of arguments, got "
                f"{type(val).__name__}: {val!r}"
            )
            if key == "IDR":
                report(
                    tuple(path) in paired,
                    msg,
                    "MONSDA stops on it once two IP samples of one group form a "
                    "replicate pair",
                )
            elif key in ("PROFILE", "ANNOTATE") and not annotated:
                warnings.append(
                    f"{msg} (not read: the run has no annotation, so no profile "
                    "and no annotation of peaks)"
                )
            elif key == "ANNOTATE":
                report(isip, msg, "MONSDA reads it for IP samples")
            else:
                fail(msg, errors)


def resolve_control(ip, comp, pool):
    """Control of a sample as MONSDA resolves it: (control or None, error or None).

    A name with its condition path is taken as given. A bare name is the sample
    of that name in the condition of the IP, else the only sample of that name
    in another condition. The errors are those of MONSDA, in its words.
    """
    if not isinstance(comp, dict):
        return None, None
    bare = ip.rsplit("/", 1)[-1]
    entry = None
    for key, value in comp.items():
        if str(key) == ip:
            entry = value
            break
        if "/" not in str(key) and str(key) == bare:
            entry = value
    if entry is None or isinstance(entry, (list, tuple)):
        # a list is reported where the form of COMPARABLE is checked
        return None, None
    control = str(entry)
    if control == ip or ("/" not in control and control == bare):
        return None, (
            f"PEAKS COMPARABLE names {ip} as its own control ({control}). A "
            "sample is not the control of itself: please name its input sample. "
            "A sample of the same name in another condition has to be named "
            "with its condition path."
        )
    candidates = []
    for x in pool:
        if x == ip or x in candidates:
            continue
        if x == control or ("/" not in control and x.rsplit("/", 1)[-1] == control):
            candidates.append(x)
    missing = (
        f"PEAKS COMPARABLE sets control {control} for sample {ip}, but no such "
        "sample was found. Searched the samples of the PEAKS step (samples listed "
        f"in PEAKS EXCLUDE are not part of it): {', '.join(sorted(set(pool)))}. "
        "Please check the config."
    )
    if "/" in control:
        return (control, None) if control in candidates else (None, missing)
    own = [c for c in candidates if c.rsplit("/", 1)[0] == ip.rsplit("/", 1)[0]]
    if own:
        return own[0], None
    if len(candidates) == 1:
        return candidates[0], None
    if not candidates:
        return None, missing
    ipkeys = ip.split("/")
    example = max(
        candidates, key=lambda c: len(os.path.commonprefix([ipkeys, c.split("/")]))
    )
    conds = ", ".join(sorted(c.rsplit("/", 1)[0] for c in candidates))
    return None, (
        f"Control {control} of IP sample {ip} exists in several other "
        f"conditions ({conds}) but not in its own, please qualify it with "
        f"its condition path in PEAKS COMPARABLE, e.g. {example}"
    )


def check_peak_control_assignment(peaks, leaves, macs, errors):
    """PEAKS.COMPARABLE has to resolve with the samples of SETTINGS, MONSDA stops otherwise.

    For a MACS tool: every key matches a sample COMPARABLE applies to, every
    control is one sample, no sample is its own control and the controls form
    no cycle. Samples in PEAKS.EXCLUDE are not part of the step: the key of an
    excluded IP has to go as well.
    """
    samples = peak_samples(peaks, leaves)
    pool = [x for group in samples.values() for x in group]
    comps = {path: effective_comparable(peaks, path) for path in samples}
    found = []
    for tool in macs:
        called = [(q, comp) for _p, _n, q, comp in peak_called(peaks, leaves, tool)]
        if not any(isinstance(comp, dict) and comp for _q, comp in called):
            continue
        # every key of a COMPARABLE matches a sample it applies to
        groups = {}
        for path, group in samples.items():
            comp = comps[path]
            if isinstance(comp, dict) and comp:
                groups.setdefault(id(comp), (comp, []))[1].extend(group)
        for comp, members in groups.values():
            for key in comp:
                key = str(key)
                if not any(
                    key == m or ("/" not in key and key == m.rsplit("/", 1)[-1])
                    for m in members
                ):
                    found.append(
                        f"PEAKS COMPARABLE key {key} matches no sample. Searched the "
                        "samples of the PEAKS step it applies to (samples listed in "
                        f"PEAKS EXCLUDE are not part of it): {', '.join(sorted(members))}"
                    )
        bypath = {q: comps[path] for path, group in samples.items() for q in group}
        for ip, comp in called:
            _control, problem = resolve_control(ip, comp, pool)
            if problem:
                found.append(problem)
        for ip, _comp in called:
            chain = [ip]
            while True:
                control, problem = resolve_control(chain[-1], bypath.get(chain[-1]), pool)
                if problem or not control:
                    break
                if control in chain:
                    cycle = chain[chain.index(control):] + [control]
                    found.append(
                        f"PEAKS COMPARABLE holds a cycle of controls: {' -> '.join(cycle)} "
                        "(sample -> its control). A control is not called as an IP, "
                        "so peaks would be called for none of them: please check "
                        "which of these samples is the input."
                    )
                    break
                chain.append(control)
    for problem in dict.fromkeys(found):
        fail(problem, errors)


def check_peak_controls(peaks, leaves, macs, warnings):
    """IP samples without a control in COMPARABLE are called without background: a warning.

    A bare control name is matched against the bare names of all samples, which
    is what MONSDA resolves it to unless several other conditions hold the same
    name (MONSDA then asks for the qualified name at generation).
    """
    exclude = {str(x) for x in (peaks.get("EXCLUDE") or []) if isinstance(x, str)}
    for tool in macs:
        called = []
        for path, leaf in leaves:
            node = sub_node(peaks, path)
            if isinstance(node, dict) and tool in node:
                comp = effective_comparable(peaks, path)
                for sample in leaf.get("SAMPLES") or []:
                    name = str(sample).replace(" ", "")
                    qualified = "/".join(tuple(path) + (name,))
                    if name in exclude or qualified in exclude:
                        continue
                    called.append((name, qualified, comp))
        values = set()
        for _n, _q, comp in called:
            if isinstance(comp, dict):
                values.update(str(v) for v in comp.values() if isinstance(v, str))
        ips = [(n, q, c) for n, q, c in called if n not in values and q not in values]
        missing = []
        for name, qualified, comp in ips:
            keys = {str(k) for k in comp} if isinstance(comp, dict) else set()
            if name not in keys and qualified not in keys:
                missing.append(qualified)
        if missing:
            warnings.append(
                f"PEAKS ({tool}): no control in COMPARABLE for the IP sample(s) "
                f"{', '.join(missing)}; they are called without control, peaks "
                "then lack background correction. Samples that are not a value of "
                "COMPARABLE are called as IP, so input samples without an entry "
                "are called as IP too."
            )


def check_peaks_chipseq(config, steps, leaves, base, names, errors, warnings):
    """Keys of PEAKS for ChIP-seq with MACS, the same for Snakemake and Nextflow."""
    peaks = config.get("PEAKS")
    if "PEAKS" not in steps or not isinstance(peaks, dict):
        return
    tools = [str(x) for x in (peaks.get("TOOLS") or [])]
    macs = [x for x in tools if x in MACS_TOOLS]
    others = [x for x in tools if x not in MACS_TOOLS]
    idr, err = peak_switch(peaks, "IDR")
    if err:
        fail(err, errors)
        idr = False
    chipqc, err = peak_switch(peaks, "CHIPQC")
    if err:
        fail(err, errors)
        chipqc = False
    used = [
        key
        for key, on in (("BLACKLIST", peaks.get("BLACKLIST")), ("IDR", idr), ("CHIPQC", chipqc))
        if on
    ]
    if others and used:
        warnings.append(
            f"PEAKS {', '.join(used)} only applies to {', '.join(MACS_TOOLS)}, "
            f"it is ignored for {', '.join(others)}"
        )
    if not macs or not leaves:
        return
    before = len(errors)
    check_peak_levels(peaks, leaves, macs, errors)
    if len(errors) > before:
        # MONSDA stops here, the options are read once the keys are in place
        return
    check_peak_blacklist(peaks, leaves, base, errors, warnings)
    for tool in macs:
        check_peak_tool_options(
            config, peaks, leaves, tool, idr, chipqc, names, errors, warnings
        )
    check_peak_control_assignment(peaks, leaves, macs, errors)
    check_peak_controls(peaks, leaves, macs, warnings)


def de_misplaced_keys(node, path):
    """COUNTON and PEAKTOOL below the top level of DE, as dotted paths."""
    found = []
    for key, value in node.items():
        if len(path) > 1 and key in ("COUNTON", "PEAKTOOL"):
            found.append(".".join(path + [str(key)]))
        elif isinstance(value, dict) and not (
            len(path) == 1 and key in ("COMPARABLE", "CUTOFFS", "POSTDE", "TOOLS")
        ):
            found.extend(de_misplaced_keys(value, path + [str(key)]))
    return found


def check_de_exclude(config, steps, leaves, errors, warnings):
    """DE.EXCLUDE: both forms of an entry, and what is left to compare in gene mode.

    An entry is the name of a sample (every condition with a sample of that
    name) or the name with its condition path (one sample). An entry that
    matches no sample is a warning, nothing is excluded by it. In gene mode a
    comparison that names a group whose samples are all excluded is an error.
    """
    de = config.get("DE")
    if "DE" not in steps or not isinstance(de, dict) or not de.get("EXCLUDE"):
        return
    exclude = de["EXCLUDE"]
    every = [x for path, leaf in leaves for x in leaf_samples(path, leaf)]
    known = {name for pair in every for name in pair}
    if isinstance(exclude, (list, tuple)):
        for entry in exclude:
            if not isinstance(entry, str) or entry not in known:
                like = f", like {every[0][1]}" if every else ""
                warnings.append(
                    f"DE.EXCLUDE: {entry!r} matches no sample of SETTINGS, nothing is "
                    "excluded by it. An entry is the name of a sample, which applies "
                    "to every condition with a sample of that name, or the name with "
                    f"its condition path{like}."
                )
    counton = de.get("COUNTON")
    if isinstance(counton, str) and counton.strip().lower() == "peaks":
        return  # peak mode checks its comparisons with the samples of the PEAKS run
    counted, kept = set(), set()
    removed = False
    for path, leaf in leaves:
        if not has_entry(de, path):
            continue
        for name, qualified in leaf_samples(path, leaf):
            group = sample_group(leaf, name)
            gone = is_excluded(de, name, qualified)
            removed = removed or gone
            if group:
                counted.add(group)
                if not gone:
                    kept.add(group)
    if not removed:
        return
    lost = counted - kept
    comparable = de.get("COMPARABLE")
    if not comparable:
        if len(kept) < 2:
            have = f"are all of the group {sorted(kept)[0]}" if kept else "have no group"
            fail(
                "DE has no COMPARABLE and nothing is left to compare: the samples "
                f"that are not listed in DE.EXCLUDE {have}. Please check DE.EXCLUDE "
                "and GROUPS in SETTINGS or set DE.COMPARABLE.",
                errors,
            )
    elif isinstance(comparable, dict):
        problems = []
        for name, sides in comparable.items():
            for side in sides if isinstance(sides, (list, tuple)) else []:
                for group in side if isinstance(side, (list, tuple)) else [side]:
                    if str(group) in lost:
                        problems.append(
                            f"the comparison {name} of DE.COMPARABLE names the group {group}"
                        )
        if problems:
            fail(
                "; ".join(dict.fromkeys(problems))
                + ", whose samples are all listed in DE.EXCLUDE: the count table has "
                "no column of it. Groups with samples left: "
                f"{', '.join(sorted(kept)) if kept else 'none'}",
                errors,
            )


def check_de_counton(config, steps, errors):
    """DE.COUNTON and DE.PEAKTOOL, as MONSDA's startup check reads them."""
    de = config.get("DE")
    if "DE" not in steps or not isinstance(de, dict):
        return
    misplaced = de_misplaced_keys(de, ["DE"])
    if misplaced:
        fail(
            f"{', '.join(misplaced)} would be ignored: COUNTON and PEAKTOOL are keys "
            "of the top level of DE (DE.COUNTON, DE.PEAKTOOL), DE would count on genes",
            errors,
        )
        return
    value = de.get("COUNTON")
    if value is None or (isinstance(value, str) and not value.strip()):
        return
    if not (isinstance(value, str) and value.strip().lower() in ("peaks", "genes")):
        fail(f"DE.COUNTON has to be 'peaks' or 'genes' (default), got {value!r}", errors)
        return
    if value.strip().lower() != "peaks":
        return
    lead = "DE.COUNTON is 'peaks' but "
    if "PEAKS" not in steps:
        fail(lead + "PEAKS is not in WORKFLOWS, DE counts on the consensus peaks and "
             "in the filtered BAMs of the PEAKS run of this config", errors)
        return
    if steps.index("PEAKS") > steps.index("DE"):
        fail(lead + "DE runs first, please list PEAKS before DE in WORKFLOWS, DE "
             "reads the files of the PEAKS run", errors)
        return
    postde = de.get("POSTDE")
    if isinstance(postde, dict) and postde.get("enabled"):
        fail("DE.POSTDE is enabled and DE.COUNTON is 'peaks': POSTDE works on genes, "
             "consensus peaks have no gene IDs. Please set DE.POSTDE.enabled to false "
             "or remove DE.COUNTON.", errors)
        return
    peaks = config.get("PEAKS")
    tools = None
    if isinstance(peaks, dict) and isinstance(peaks.get("TOOLS"), dict):
        tools = [str(x) for x in peaks["TOOLS"]]
    known = ", ".join(MACS_TOOLS)
    peaktool = de.get("PEAKTOOL")
    if peaktool is not None and peaktool != "":
        if not isinstance(peaktool, str) or peaktool not in MACS_TOOLS:
            fail(lead + f"DE.PEAKTOOL is {peaktool!r}, the consensus peaks are only "
                 f"written by {known}", errors)
        elif tools is not None and peaktool not in tools:
            fail(lead + f"DE.PEAKTOOL {peaktool} is not a tool of the PEAKS step "
                 f"(PEAKS.TOOLS: {', '.join(tools)})", errors)
    elif not isinstance(peaks, dict):
        fail(lead + "the config has no PEAKS section, DE counts on the consensus "
             f"peaks of a PEAKS run with {known}", errors)
    else:
        macs = [x for x in (tools or []) if x in MACS_TOOLS]
        if len(macs) > 1:
            fail(lead + f"PEAKS.TOOLS has several MACS tools ({', '.join(macs)}), set "
                 "DE.PEAKTOOL to one of them", errors)
        elif not macs:
            fail(lead + f"PEAKS.TOOLS has no MACS tool ({known}), only these write the "
                 "consensus peaks", errors)


NO_REP_SCRIPT = "EDGER_no_rep.R"


def check_de_no_rep_script(config, steps, errors, warnings):
    """The DE script for data without replicates, as MONSDA's startup check reads it."""
    de = config.get("DE")
    if "DE" not in steps or not isinstance(de, dict) or not isinstance(de.get("TOOLS"), dict):
        return
    named = ", ".join(
        f'"{tool}": "{script}"'
        for tool, script in de["TOOLS"].items()
        if os.path.basename(str(script)) == NO_REP_SCRIPT
    )
    if not named:
        return
    postde = de.get("POSTDE")
    if isinstance(postde, dict) and postde.get("enabled"):
        fail(
            f"DE.POSTDE is enabled and DE.TOOLS has {named}: {NO_REP_SCRIPT} writes no "
            "input for PostDE, the DE step waits for that file and ends with an error "
            "after the script has run. Please set DE.POSTDE.enabled to false, or use "
            "Analysis/DE/EDGER.R if every compared group has replicates.",
            errors,
        )
        return
    warnings.append(
        f"DE.TOOLS has {named}: {NO_REP_SCRIPT} is a workaround for data without "
        "replicates. It tests every comparison with a fixed BCV (DE option bcv=, "
        "default 0.2), also for groups that have replicates, and its p-values and FDR "
        "are not valid statistics. If every compared group has replicates, use "
        "Analysis/DE/EDGER.R (reference/workflows.md, \"DE without replicates\")."
    )


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", help="Path to the MONSDA config JSON")
    parser.add_argument(
        "--base", default=None,
        help="Directory to resolve relative paths against (default: config's own directory)",
    )
    parser.add_argument(
        "--nextflow", action="store_true",
        help="Accepted for a config that is meant for a Nextflow run; the checks are "
        "the same for both engines",
    )
    args = parser.parse_args()

    errors, warnings = [], []

    config, note = read_config(args.config)
    if not isinstance(config, dict):
        stop(f"{args.config} holds no object with keys such as WORKFLOWS and SETTINGS")

    base = args.base or os.path.dirname(os.path.abspath(args.config)) or "."

    for required in ("WORKFLOWS", "VERSION", "SETTINGS"):
        if required not in config:
            hint = ", or fill it from a table with monsda --samplesheet FILE"
            fail(
                f"Missing top-level key: {required}{hint if required == 'SETTINGS' else ''}",
                errors,
            )

    workflows_raw = config.get("WORKFLOWS", "")
    steps = [s.strip() for s in str(workflows_raw).split(",") if s.strip()]
    if not steps:
        fail("WORKFLOWS is empty: no workflow step selected", errors)
    for step in steps:
        if step not in KNOWN_WORKFLOW_STEPS:
            fail(
                f"WORKFLOWS lists {step}, which is no step of MONSDA. Known steps: "
                f"{', '.join(KNOWN_WORKFLOW_STEPS)}; check reference/workflows.md",
                errors,
            )
        elif step not in config:
            fail(
                f"WORKFLOWS includes {step!r} but there is no top-level "
                f"{step!r} block with its TOOLS/OPTIONS",
                errors,
            )
    check_tool_binaries(config, steps, errors)
    if "POSTDE" in config:
        fail(
            "POSTDE at the top level of the config is not read, PostDE is configured as "
            "a key of DE. Please move the block to DE.POSTDE",
            errors,
        )

    version = config.get("VERSION")
    if version is not None:
        check_installed_version(version, errors, warnings)

    settings = config.get("SETTINGS")
    if isinstance(settings, dict):
        leaves = list(walk_settings_leaves(settings))
        if not leaves:
            fail("SETTINGS has no condition-tree leaf with a SAMPLES list", errors)
        for path, leaf in leaves:
            label = "SETTINGS." + ".".join(path) if path else "SETTINGS"
            check_leaf_paths(leaf, base, label, errors, warnings)
        unmatched, at = [], len(warnings)
        if "PEAKS" in steps:
            check_peaks_comparable(config, leaves, errors, unmatched)
        # MONSDA's order: MAPPING, analysis sets, DE, PEAKS. The checks look at
        # the conditions with read data, table conditions (MASSSPEC) are left out
        reads = read_leaves(config, leaves)
        check_mapping_uniquepairs(config, leaves, errors)
        names = check_analysis_sets(config, steps, reads, errors, warnings)
        check_de_counton(config, steps, errors)
        check_de_exclude(config, steps, reads, errors, warnings)
        check_de_no_rep_script(config, steps, errors, warnings)
        check_peaks_chipseq(config, steps, reads, base, names, errors, warnings)
        # a name of PEAKS.COMPARABLE that matches no sample: only the error, if
        # the control assignment already reports the name as MONSDA does
        warnings[at:at] = [
            msg
            for name, msg in unmatched
            if not any(
                f"COMPARABLE key {name} matches no sample" in problem
                or f"COMPARABLE sets control {name} for sample" in problem
                for problem in errors
            )
        ]
    else:
        check_de_counton(config, steps, errors)
        check_de_no_rep_script(config, steps, errors, warnings)

    print(f"Checked {args.config} (base dir: {base})")
    if note:
        print(f"Note: {note}")
    if warnings:
        print(f"\n{len(warnings)} warning(s):")
        for w in warnings:
            print(f"  - {w}")
    if errors:
        print(f"\n{len(errors)} error(s):")
        for e in errors:
            print(f"  - {e}")
        sys.exit(1)
    print("\nNo structural errors found. This does not replace a real "
          "`monsda --save` + dry-run (see reference/cli.md).")


if __name__ == "__main__":
    main()
