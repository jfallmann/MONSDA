#!/usr/bin/env python3
"""Cheap, offline sanity checks for a MONSDA config.json.

This does NOT replace MONSDA's own validation (``monsda --save`` + a
Snakemake/Nextflow dry run, see reference/cli.md) — it only catches obvious
mistakes (bad JSON, missing step blocks, a stale VERSION, sample/reference
files that don't exist) before you spend time on a real generate/run.

Usage:
    python validate_config.py CONFIG.json [--base DIR]

``--base`` is the run/project directory paths in the config are resolved
against (defaults to the config file's own directory). ``--nextflow`` says the
config is meant for a Nextflow run: the ChIP-seq keys of PEAKS are then not
checked (MONSDA ignores them there) and ``DE.COUNTON`` ``peaks`` is an error,
as at MONSDA's own startup.
"""
import argparse
import json
import os
import re
import sys

KNOWN_WORKFLOW_STEPS = {
    "FETCH", "BASECALL", "DEMUX", "QC", "TRIMMING", "MAPPING", "DEDUP", "COUNTING",
    "TRACKS", "PEAKS", "DE", "DEU", "DAS", "DTU", "CIRCS", "FUSIONS",
}


def fail(msg, errors):
    errors.append(msg)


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
    for extra_key in ("GROUPS", "BATCHES", "TYPES"):
        extra = leaf.get(extra_key)
        if extra is not None and isinstance(samples, list) and len(extra) != len(samples):
            fail(
                f"{label}: {extra_key} has {len(extra)} entries but SAMPLES "
                f"has {len(samples)}",
                errors,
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


def check_peaks_comparable(config, leaves, errors, warnings):
    """PEAKS COMPARABLE (macs2/macs3) is a dict IP -> control, values are strings."""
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
                    warnings.append(f"{label}: {name!r} matches no sample in SETTINGS")


# ---------------------------------------------------------------------------
# ChIP-seq keys of PEAKS and DE.COUNTON. The checks follow MONSDA's own startup
# checks (MONSDA/Params.py: check_peak_options, check_de_counton,
# resolve_peak_env, peak_blacklist, peak_minreps). They look at every tool
# entry, MONSDA only at the entries of the samples that use an option: a tool
# option IDR that is no string is an error here for every condition, in MONSDA
# only for the samples of a replicate pair. Left to `monsda --save`: what needs
# the samples found in FASTQ, what compares options between conditions, equal
# sample labels, and the samples and groups of a DE on peaks (a condition
# without DE entry, a comparison that names a group without a counted sample).
# ---------------------------------------------------------------------------

MACS_TOOLS = ("macs2", "macs3")
# tool options of the MACS tools that carry arguments for a command
PEAK_QC_OPTIONS = (
    "PRESEQ", "CROSSCORR", "FINGERPRINT", "CORRELATION", "CORRPLOT", "PROFILE",
    "ANNOTATE", "MULTI",
)
TRUE_WORDS = ("true", "yes", "on", "1")
FALSE_WORDS = ("", "false", "no", "off", "0")


def sub_node(node, path):
    """Follow a key path through nested dicts, None if it breaks off."""
    for key in path:
        if not isinstance(node, dict):
            return None
        node = node.get(key)
    return node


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
    """FILTER and BLACKLIST at a level where nothing reads them (MONSDA stops at startup)."""
    problems = []
    if "FILTER" in peaks:
        problems.append("PEAKS.FILTER")
    for path, _leaf in leaves:
        node = peaks
        for depth, key in enumerate(path, 1):
            node = node.get(key) if isinstance(node, dict) else None
            if not isinstance(node, dict):
                break
            where = ".".join(("PEAKS",) + tuple(path[:depth]))
            if "FILTER" in node:
                problems.append(where + ".FILTER")
            if depth < len(path):
                continue
            for tool in macs:
                entry = node.get(tool)
                if not isinstance(entry, dict):
                    continue
                if "BLACKLIST" in entry:
                    problems.append(f"{where}.{tool}.BLACKLIST")
                options = entry.get("OPTIONS")
                if isinstance(options, dict) and "BLACKLIST" in options:
                    problems.append(f"{where}.{tool}.OPTIONS.BLACKLIST")
    problems = list(dict.fromkeys(problems))
    if problems:
        fail(
            f"PEAKS: {', '.join(problems)} would be ignored. FILTER is a tool option "
            "(PEAKS.<condition>.<tool>.OPTIONS.FILTER), BLACKLIST belongs to the "
            "level of a condition (PEAKS.<condition>.BLACKLIST) or of the step "
            "(PEAKS.BLACKLIST)",
            errors,
        )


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
            warnings.append(f"PEAKS BLACKLIST file not found: {value} (condition {where})")


def check_peak_tool_options(peaks, leaves, tool, idr, chipqc, errors):
    """FILTER, CONSENSUS and, if switched on, the IDR and QC options are strings of the right form."""
    for path, _node, entry in peak_tool_entries(peaks, leaves, tool):
        options = entry.get("OPTIONS") if isinstance(entry, dict) else None
        if not isinstance(options, dict):
            continue
        label = ".".join(("PEAKS",) + tuple(path) + (tool, "OPTIONS"))
        filt = options.get("FILTER")
        if filt not in (None, "") and not isinstance(filt, str):
            fail(
                f"{label}.FILTER has to be a string of samtools view arguments, "
                f"got {type(filt).__name__}: {filt!r}",
                errors,
            )
        cons = options.get("CONSENSUS")
        if cons is not None and not (isinstance(cons, str) and not cons.strip()):
            match = (
                re.fullmatch(r"\s*minreps\s*=\s*([0-9]+)\s*", cons, flags=re.IGNORECASE)
                if isinstance(cons, str)
                else None
            )
            if not match or int(match.group(1)) < 1:
                fail(
                    f"{label}.CONSENSUS has to be a string of the form "
                    f"minreps=<number of replicates, at least 1>, e.g. minreps=2, "
                    f"got {type(cons).__name__}: {cons!r}",
                    errors,
                )
        keys = list(PEAK_QC_OPTIONS) if chipqc else []
        if idr:
            keys.append("IDR")
        for key in keys:
            val = options.get(key)
            if val is not None and not isinstance(val, str):
                fail(
                    f"{label}.{key} has to be a string of arguments, got "
                    f"{type(val).__name__}: {val!r}",
                    errors,
                )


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


def check_peaks_chipseq(config, steps, leaves, base, nextflow, errors, warnings):
    """Keys of PEAKS for ChIP-seq with MACS; MONSDA ignores them with --nextflow."""
    peaks = config.get("PEAKS")
    if nextflow or "PEAKS" not in steps or not isinstance(peaks, dict):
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
    check_peak_levels(peaks, leaves, macs, errors)
    check_peak_blacklist(peaks, leaves, base, errors, warnings)
    for tool in macs:
        check_peak_tool_options(peaks, leaves, tool, idr, chipqc, errors)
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


def check_de_counton(config, steps, nextflow, errors):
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
    if nextflow:
        fail(
            "DE.COUNTON 'peaks' is only available for Snakemake so far, the Nextflow "
            "workflows would count on genes. Please run without --nextflow.",
            errors,
        )
        return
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


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("config", help="Path to the MONSDA config JSON")
    parser.add_argument(
        "--base", default=None,
        help="Directory to resolve relative paths against (default: config's own directory)",
    )
    parser.add_argument(
        "--nextflow", action="store_true",
        help="Config is meant for a Nextflow run: skip the PEAKS keys MONSDA ignores "
        "there, DE.COUNTON 'peaks' is an error",
    )
    args = parser.parse_args()

    errors, warnings = [], []

    try:
        with open(args.config) as fh:
            config = json.load(fh)
    except json.JSONDecodeError as exc:
        print(f"ERROR: {args.config} is not valid JSON: {exc}", file=sys.stderr)
        print(
            "Hint: configs/template.json has trailing '#comments' for "
            "documentation and is NOT valid JSON on its own; start from "
            "configs/template_clean.json instead.",
            file=sys.stderr,
        )
        sys.exit(2)
    except OSError as exc:
        print(f"ERROR: could not read {args.config}: {exc}", file=sys.stderr)
        sys.exit(2)

    base = args.base or os.path.dirname(os.path.abspath(args.config)) or "."

    for required in ("WORKFLOWS", "VERSION", "SETTINGS"):
        if required not in config:
            fail(f"Missing top-level key: {required}", errors)

    workflows_raw = config.get("WORKFLOWS", "")
    steps = [s.strip() for s in str(workflows_raw).split(",") if s.strip()]
    if not steps:
        fail("WORKFLOWS is empty: no workflow step selected", errors)
    for step in steps:
        if step not in KNOWN_WORKFLOW_STEPS:
            warnings.append(
                f"WORKFLOWS lists {step!r}, which is not in the known step "
                f"list ({sorted(KNOWN_WORKFLOW_STEPS)}); check reference/workflows.md"
            )
        elif step not in config:
            fail(
                f"WORKFLOWS includes {step!r} but there is no top-level "
                f"{step!r} block with its TOOLS/OPTIONS",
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
        if "PEAKS" in steps:
            check_peaks_comparable(config, leaves, errors, warnings)
        check_peaks_chipseq(
            config, steps, leaves, base, args.nextflow, errors, warnings
        )
    check_de_counton(config, steps, args.nextflow, errors)

    print(f"Checked {args.config} (base dir: {base})")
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
