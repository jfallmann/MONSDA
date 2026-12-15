"""DAP: differential abundance of proteins/PTM sites from quantified tables.

This module validates the ``DAP`` section of a MONSDA config together with
the table based SETTINGS leaves it analyses, and stages one self-contained
``config.json`` per leaf and tool. Both the Snakemake and the Nextflow
templates only receive the path to that file, so nested options never have to
be flattened into command line parameters.

Layout of a table leaf (no FASTQ files, see Params.table_conditions)::

    "SETTINGS": {"<ID>": {"<COND>": {
        "MASSSPEC": "TMT",
        "SAMPLES": ["126", "127N", ...],     # channel ids inside the column headers
        "GROUPS":  ["ctrl", "ctrl", ...],    # condition per channel
        "BATCHES": ["1", "1", ...]}}}        # optional, e.g. plex

    "DAP": {"TOOLS": {"limma": "limma"},
            "COMPARABLE": {...},             # optional, same format as DE
            "CUTOFFS": {"padj": 0.05, "lfc": 1},
            "<ID>": {"<COND>": {"limma": {"OPTIONS": {...}}}}}
"""

import copy
import hashlib
import json
import os
import re

import MONSDA.Params as mp
import MONSDA.Utils as mu

DAP_STEP = "DAP"
DAP_TOOLS = {"limma": "limma", "dep2": "dep2"}
# Pinned DEP2 commit (GitHub only, no releases), installed by the dep2 tool.
DEP2_REF = "82cf4ea46c0505081c0b258d5012d33134aeddb1"

# Workflow steps that read FASTQ derived data; a table leaf must not be
# configured for any of them.
FASTQ_STEPS = (
    "FETCH",
    "BASECALL",
    "QC",
    "TRIMMING",
    "MAPPING",
    "DEDUP",
    "COUNTING",
    "TRACKS",
    "PEAKS",
    "DE",
    "DEU",
    "DAS",
    "DTU",
    "CIRCS",
    "FUSIONS",
)

TEST_TYPES = ("all", "control", "manual")
FDR_TYPES = ("BH",)
IMPUTE_FUNS = {
    "limma": ("knn", "MinProb", "QRILC", "MinDet", "zero", "none"),
    "dep2": (
        "knn",
        "MinProb",
        "QRILC",
        "MinDet",
        "bpca",
        "MLE",
        "man",
        "min",
        "zero",
        "mixed",
        "nbavg",
        "none",
    ),
}
DUPLICATE_POLICIES = ("flag", "best", "mean")
SITE_AGGREGATION = ("none", "mean", "best")
PROTEIN_CORRECTION = ("none", "subtract")
KINASE_METHODS = ("ulm", "wsum", "mlm", "viper", "norm_wmean")
ARM_NAME = re.compile(r"^[A-Za-z0-9]+$")
PLACEHOLDERS = ("{sample}", "{channel}")

OPTION_DEFAULTS = {
    "LEVELS": None,
    "TEST": "all",
    "CONTROL": None,
    "FDR": "BH",
    "FILTER": {"thr": 0, "fraction": 0.66},
    "IMPUTE": "knn",
    "ANNOTATION": None,
    "ARMS": {},
    "ENRICHMENT": {"enabled": False},
    "CLUSTER": {"enabled": False},
    "KINASE": {"enabled": False},
}
ARM_DEFAULTS = {
    "enabled": True,
    "table": None,
    "intensity_template": None,
    "accession_col": None,
    "accession_split": None,
    "gene_col": None,
    "peptide_id_col": None,
    "contaminant_col": None,
    "contaminant_value": "True",
    "require_min": {},
    "duplicate_policy": "flag",
    "sites": {"enabled": False},
    "protein_correction": "none",
}
SITES_DEFAULTS = {
    "enabled": False,
    "fasta": None,
    "mod_name": "Phospho",
    "allow_il": True,
    "aggregation": "none",
    "accession_col": None,
    "seq_col": "Annotated.Sequence",
    "mod_col": "Modifications",
    "ptmrs_col": "ptmRS.Best.Site.Probabilities",
}
ENRICHMENT_DEFAULTS = {
    "enabled": False,
    "organism": None,
    "gene_id_col": "ensembl_gene",
    "allow_network": True,
    "min_genes": 5,
}
CLUSTER_DEFAULTS = {"enabled": False, "arms": None, "k": 6, "seed": 42}
KINASE_DEFAULTS = {
    "enabled": False,
    "arms": None,
    "network": None,
    "organism": "human",
    "allow_network": False,
    "methods": ["ulm"],
    "minsize": 5,
}


class DAPConfigError(ValueError):
    """Invalid DAP configuration."""


def _merge(defaults, given):
    out = copy.deepcopy(defaults)
    for k, v in (given or {}).items():
        if isinstance(v, dict) and isinstance(out.get(k), dict):
            out[k] = _merge(out[k], v)
        else:
            out[k] = copy.deepcopy(v)
    return out


def _abspath(path, base):
    if path is None or str(path) == "":
        return None
    path = os.path.expanduser(str(path))
    return path if os.path.isabs(path) else os.path.normpath(os.path.join(base, path))


def _need_file(path, what, errors):
    if path is None:
        errors.append(f"{what}: no file configured")
    elif not os.path.isfile(path):
        errors.append(f"{what}: file not found: {path}")


def _table_header(path):
    """Column names of a tab separated table, quotes stripped."""
    opener = open
    if str(path).endswith(".gz"):
        import gzip

        opener = gzip.open
    with opener(path, "rt", encoding="utf-8", errors="replace") as fh:
        line = fh.readline().rstrip("\r\n")
    return [c.strip().strip('"') for c in line.split("\t")]


def _expand(template, sample):
    out = template
    for ph in PLACEHOLDERS:
        out = out.replace(ph, str(sample))
    return out


def dap_tools(config):
    """Tools configured under DAP.TOOLS as (toolenv, toolbin) pairs."""
    tools = (config.get(DAP_STEP) or {}).get("TOOLS") or {}
    return [(str(k), str(v)) for k, v in tools.items()]


def _design(leaf, condpath, errors):
    """Per sample design rows of a table leaf."""
    samples = [str(s) for s in (leaf.get("SAMPLES") or [])]
    groups = [str(g) for g in (leaf.get("GROUPS") or [])]
    batches = leaf.get("BATCHES") or []
    if not samples:
        errors.append(f"{condpath}: SAMPLES is empty")
        return []
    if len(set(samples)) != len(samples):
        dup = sorted({s for s in samples if samples.count(s) > 1})
        errors.append(f"{condpath}: SAMPLES must be unique, duplicated: {dup}")
    if len(groups) != len(samples):
        errors.append(
            f"{condpath}: GROUPS needs one entry per sample "
            f"({len(groups)} GROUPS for {len(samples)} SAMPLES)"
        )
        return []
    if batches and len(batches) != len(samples):
        errors.append(
            f"{condpath}: BATCHES needs one entry per sample "
            f"({len(batches)} BATCHES for {len(samples)} SAMPLES)"
        )
        return []
    rows = []
    seen = {}
    for i, (s, g) in enumerate(zip(samples, groups)):
        seen[g] = seen.get(g, 0) + 1
        rows.append(
            {
                "sample": s,
                "condition": g,
                "replicate": seen[g],
                "label": f"{g}_rep{seen[g]}",
                "batch": str(batches[i]) if batches and str(batches[i]) != "" else "1",
            }
        )
    return rows


def _contrasts(config, levels, opts, condpath, errors):
    """Contrasts as list of {name, A, B}; A and B are lists of groups."""
    comparable = (config.get(DAP_STEP) or {}).get("COMPARABLE") or {}
    out = []
    if comparable:
        for name, sides in comparable.items():
            if not isinstance(sides, (list, tuple)) or len(sides) != 2:
                errors.append(f"DAP.COMPARABLE.{name}: needs [[groups A], [groups B]]")
                continue
            A = [str(x) for x in (sides[0] if isinstance(sides[0], list) else [sides[0]])]
            B = [str(x) for x in (sides[1] if isinstance(sides[1], list) else [sides[1]])]
            missing = [x for x in A + B if x not in levels]
            if missing:
                errors.append(
                    f"DAP.COMPARABLE.{name}: groups {missing} not in GROUPS of {condpath}"
                )
            if not re.match(r"^[A-Za-z0-9_.-]+$", str(name)):
                errors.append(
                    f"DAP.COMPARABLE.{name}: contrast names may only contain letters, digits, '_', '.', '-'"
                )
            out.append({"name": str(name), "A": A, "B": B})
        return "manual", out
    test = opts.get("TEST") or "all"
    if test == "manual":
        errors.append(
            f"{condpath}: TEST 'manual' needs contrasts in DAP.COMPARABLE"
        )
        return test, out
    control = opts.get("CONTROL")
    if test == "control":
        if control is None or str(control) not in levels:
            errors.append(f"{condpath}: TEST 'control' needs CONTROL out of {levels}")
            return test, out
        for g in levels:
            if g != str(control):
                out.append({"name": f"{g}_vs_{control}", "A": [g], "B": [str(control)]})
        return test, out
    # all pairwise in LEVELS order as earlier_vs_later (= earlier - later),
    # like DEP2's combn() over the conditions; a CONTROL is always put second.
    for i in range(len(levels)):
        for j in range(i + 1, len(levels)):
            a, b = levels[i], levels[j]
            if control is not None and b == str(control):
                pass
            elif control is not None and a == str(control):
                a, b = b, a
            out.append({"name": f"{a}_vs_{b}", "A": [a], "B": [b]})
    return "all", out


def _validate_arm(name, arm, design, base, tool, errors):
    where = f"DAP arm '{name}'"
    if not ARM_NAME.match(name):
        errors.append(f"{where}: arm names may only contain letters and digits")
    arm["table"] = _abspath(arm.get("table"), base)
    _need_file(arm["table"], where + " table", errors)
    tmpl = arm.get("intensity_template")
    if not tmpl or not any(ph in str(tmpl) for ph in PLACEHOLDERS):
        errors.append(
            f"{where}: intensity_template must contain '{{sample}}', e.g. 'protAb.{{sample}}'"
        )
    else:
        arm["intensity_template"] = str(tmpl).replace("{channel}", "{sample}")
    if not arm.get("accession_col"):
        errors.append(f"{where}: accession_col is required")
    if arm.get("duplicate_policy") not in DUPLICATE_POLICIES:
        errors.append(
            f"{where}: duplicate_policy must be one of {DUPLICATE_POLICIES} (never sum)"
        )
    if arm.get("protein_correction") not in PROTEIN_CORRECTION:
        errors.append(f"{where}: protein_correction must be one of {PROTEIN_CORRECTION}")
    sites = _merge(SITES_DEFAULTS, arm.get("sites"))
    arm["sites"] = sites
    if sites.get("enabled"):
        sites["fasta"] = _abspath(sites.get("fasta"), base)
        _need_file(sites["fasta"], where + " sites.fasta", errors)
        if sites.get("aggregation") not in SITE_AGGREGATION:
            errors.append(f"{where}: sites.aggregation must be one of {SITE_AGGREGATION} (never sum)")
        if not arm.get("peptide_id_col"):
            errors.append(f"{where}: peptide_id_col is required when sites are enabled")
        if not sites.get("accession_col"):
            sites["accession_col"] = arm.get("accession_col")
    if not isinstance(arm.get("require_min") or {}, dict):
        errors.append(f"{where}: require_min must be a mapping column -> minimum")
    # header check: every expanded intensity column and every named column
    if arm["table"] and os.path.isfile(arm["table"]) and tmpl:
        header = set(_table_header(arm["table"]))
        cols = [_expand(arm["intensity_template"], r["sample"]) for r in design]
        missing = [c for c in cols if c not in header]
        if missing:
            errors.append(
                f"{where}: intensity columns missing from {arm['table']}: "
                f"{missing[:5]}{' ...' if len(missing) > 5 else ''} "
                f"(template '{tmpl}', SAMPLES must be the ids inside the column names)"
            )
        named = [
            arm.get(k)
            for k in ("accession_col", "peptide_id_col", "gene_col")
            if arm.get(k)
        ] + list((arm.get("require_min") or {}).keys())
        if sites.get("enabled"):
            named += [sites.get(k) for k in ("seq_col", "mod_col", "accession_col") if sites.get(k)]
        absent = [c for c in named if c not in header]
        if absent:
            errors.append(f"{where}: columns not found in {arm['table']}: {absent}")
    return arm


def build_leaf_config(config, condition, toolenv, base_dir=None):
    """Validated, staged DAP configuration of one table leaf and tool.

    Raises DAPConfigError listing every problem found.
    """
    base = base_dir or os.getcwd()
    errors = []
    condpath = os.sep.join(condition)
    leaf = mu.sub_dict(config["SETTINGS"], list(condition))
    if leaf.get("SEQUENCING"):
        errors.append(
            f"{condpath}: a table leaf declares MASSSPEC, not SEQUENCING, remove SEQUENCING"
        )
    try:
        chemistry, qualifiers = mp.resolve_massspec(leaf.get("MASSSPEC"))
    except ValueError as err:
        errors.append(f"{condpath}: {err}")
        chemistry, qualifiers = None, []
    for step in FASTQ_STEPS:
        if mu.dict_inst(config.get(step)) and len(
            mu.get_from_dict(config[step], list(condition))
        ):
            errors.append(
                f"{condpath} is a table (proteomics) leaf but is also configured for {step}, "
                f"use separate SETTINGS leaves for read data and tables"
            )
    stepconf = mu.sub_dict(config[DAP_STEP], list(condition))
    toolconf = stepconf.get(toolenv) if mu.dict_inst(stepconf) else None
    if not mu.dict_inst(toolconf):
        raise DAPConfigError(f"{condpath}: no DAP.{condpath}.{toolenv} section configured")
    opts = _merge(OPTION_DEFAULTS, toolconf.get("OPTIONS") or {})
    if stepconf.get("MASSSPEC"):  # step level override, like SEQUENCING
        try:
            chemistry, qualifiers = mp.resolve_massspec(stepconf["MASSSPEC"])
        except ValueError as err:
            errors.append(f"DAP.{condpath}: {err}")

    design = _design(leaf, condpath, errors)
    groups = []
    for r in design:
        if r["condition"] not in groups:
            groups.append(r["condition"])
    levels = [str(x) for x in (opts.get("LEVELS") or groups)]
    if design and sorted(set(levels)) != sorted(groups):
        errors.append(
            f"{condpath}: LEVELS {levels} must list every group in GROUPS {groups} exactly once"
        )
    if len(set(levels)) != len(levels):
        errors.append(f"{condpath}: LEVELS contains duplicates")
    if design and len(design) - len(groups) < 1:
        errors.append(
            f"{condpath}: no replicates, {len(design)} samples in {len(groups)} groups leave no residual degrees of freedom"
        )

    test, contrasts = _contrasts(config, levels, opts, condpath, errors)
    if opts.get("TEST") not in TEST_TYPES:
        errors.append(f"{condpath}: TEST must be one of {TEST_TYPES}")
    if opts.get("FDR") not in FDR_TYPES:
        errors.append(f"{condpath}: FDR must be one of {FDR_TYPES}")
    impute = str(opts.get("IMPUTE"))
    allowed = IMPUTE_FUNS.get(toolenv, IMPUTE_FUNS["limma"])
    if impute not in allowed:
        errors.append(f"{condpath}: IMPUTE for {toolenv} must be one of {allowed}")
    filt = opts.get("FILTER") or {}
    thr, frac = filt.get("thr"), filt.get("fraction")
    if thr is not None and (not isinstance(thr, int) or thr < 0):
        errors.append(f"{condpath}: FILTER.thr must be a non-negative integer")
    if frac is not None and not (isinstance(frac, (int, float)) and 0 <= frac <= 1):
        errors.append(f"{condpath}: FILTER.fraction must be between 0 and 1")

    annotation = _abspath(opts.get("ANNOTATION"), base)
    if annotation:
        _need_file(annotation, f"{condpath} ANNOTATION", errors)

    arms = {}
    for name, given in (opts.get("ARMS") or {}).items():
        arm = _merge(ARM_DEFAULTS, given)
        if not arm.get("enabled", True):
            continue
        arms[str(name)] = _validate_arm(str(name), arm, design, base, toolenv, errors)
    if not arms:
        errors.append(f"{condpath}: no enabled arm in DAP OPTIONS.ARMS")
    if toolenv == "dep2":
        pooled = [c["name"] for c in contrasts if len(c["A"]) > 1 or len(c["B"]) > 1]
        if pooled:
            errors.append(
                f"{condpath}: the dep2 tool supports single group contrasts only, {pooled} pool groups, use the limma tool"
            )
    for name, arm in arms.items():
        if arm.get("protein_correction") == "subtract" and toolenv == "dep2":
            errors.append(
                f"DAP arm '{name}': protein_correction 'subtract' is only implemented for the limma tool"
            )
        elif arm.get("protein_correction") == "subtract":
            src = [a for a, c in arms.items() if a != name and not c["sites"].get("enabled")]
            if not src:
                errors.append(
                    f"DAP arm '{name}': protein_correction 'subtract' needs a protein arm without sites"
                )
            else:
                arm["protein_arm"] = src[0]

    enrich = _merge(ENRICHMENT_DEFAULTS, opts.get("ENRICHMENT"))
    if enrich.get("enabled") and not enrich.get("organism"):
        errors.append(f"{condpath}: ENRICHMENT.organism (g:Profiler code, e.g. 'hsapiens') is required")
    cluster = _merge(CLUSTER_DEFAULTS, opts.get("CLUSTER"))
    if cluster.get("enabled"):
        cluster["arms"] = [str(a) for a in (cluster.get("arms") or list(arms))]
        bad = [a for a in cluster["arms"] if a not in arms]
        if bad:
            errors.append(f"{condpath}: CLUSTER.arms {bad} are not enabled arms")
        if not isinstance(cluster.get("k"), int) or cluster["k"] < 2:
            errors.append(f"{condpath}: CLUSTER.k must be an integer >= 2")
        if len(levels) < 3:
            errors.append(f"{condpath}: CLUSTER needs at least 3 groups (time points)")
    else:
        cluster["arms"] = []
    kinase = _merge(KINASE_DEFAULTS, opts.get("KINASE"))
    if kinase.get("enabled"):
        site_arms = [a for a, c in arms.items() if c["sites"].get("enabled")]
        kinase["arms"] = [str(a) for a in (kinase.get("arms") or site_arms)]
        bad = [a for a in kinase["arms"] if a not in site_arms]
        if bad or not kinase["arms"]:
            errors.append(f"{condpath}: KINASE needs arms with sites enabled, got {kinase['arms']}")
        net = kinase.get("network")
        if net == "omnipath":
            if not kinase.get("allow_network"):
                errors.append(
                    f"{condpath}: KINASE.network 'omnipath' downloads the network, set allow_network true or give a TSV"
                )
            if str(kinase.get("organism")).lower() not in ("human", "hsapiens", "9606"):
                errors.append(
                    f"{condpath}: KINASE.network 'omnipath' is the human kinase-substrate network, "
                    f"for organism '{kinase.get('organism')}' give a site level network TSV (source, target, mor)"
                )
        else:
            kinase["network"] = _abspath(net, base)
            _need_file(kinase["network"], f"{condpath} KINASE.network", errors)
        methods = [str(m) for m in (kinase.get("methods") or ["ulm"])]
        badm = [m for m in methods if m not in KINASE_METHODS]
        if badm:
            errors.append(f"{condpath}: KINASE.methods {badm} not in {KINASE_METHODS}")
        kinase["methods"] = methods
    else:
        kinase["arms"] = []

    cut = (config.get(DAP_STEP) or {}).get("CUTOFFS") or {}
    try:
        cutoffs = {"padj": float(cut.get("padj", 0.05)), "lfc": float(cut.get("lfc", 1))}
    except (TypeError, ValueError):
        errors.append("DAP.CUTOFFS: padj and lfc must be numbers")
        cutoffs = {"padj": 0.05, "lfc": 1.0}

    if errors:
        raise DAPConfigError("DAP configuration invalid:\n  - " + "\n  - ".join(errors))

    return {
        "schema_version": 1,
        "tool": toolenv,
        "condition": condpath,
        "massspec": {"chemistry": chemistry, "qualifiers": qualifiers},
        "design": design,
        "levels": levels,
        "test": {"type": test, "control": opts.get("CONTROL"), "contrasts": contrasts},
        "fdr": opts.get("FDR"),
        "cutoffs": cutoffs,
        "filter": {"thr": thr, "fraction": frac},
        "impute": impute,
        "annotation": annotation,
        "arms": arms,
        "enrichment": enrich,
        "cluster": cluster,
        "kinase": kinase,
        "dep2_ref": DEP2_REF,
    }


def _inputs_of(leafconf):
    files = [leafconf.get("annotation")]
    for arm in leafconf["arms"].values():
        files += [arm.get("table"), arm["sites"].get("fasta")]
    if leafconf["kinase"].get("enabled") and leafconf["kinase"].get("network") != "omnipath":
        files.append(leafconf["kinase"].get("network"))
    return sorted({f for f in files if f})


def stage_leaf_config(leafconf, subdir):
    """Write the leaf config to a hash addressed directory below subdir and
    return the path of config.json. Input files are referenced, not copied;
    their size and mtime enter the hash, so a changed input gets a new path."""
    text = json.dumps(leafconf, indent=2, sort_keys=True)
    digest = hashlib.sha256(text.encode("utf-8"))
    for f in _inputs_of(leafconf):
        st = os.stat(f)
        digest.update(f"{f}\t{st.st_size}\t{int(st.st_mtime)}".encode("utf-8"))
    staged = os.path.join(os.path.abspath(subdir), "DAP_" + digest.hexdigest()[:12])
    os.makedirs(staged, exist_ok=True)
    path = os.path.join(staged, "config.json")
    mu.write_if_different(path, text + "\n")
    return path


def dap_jobs(config, subdir=None, base_dir=None):
    """One entry per table leaf and configured DAP tool.

    With subdir None the configuration is only validated, nothing is staged.

    Returns
    -------
    list of dict
        condition (tuple), toolenv, toolbin, config (staged config.json),
        outdir, logdir and the arm lists the templates branch on.
    """
    if not mu.dict_inst(config.get(DAP_STEP)):
        raise DAPConfigError("DAP is listed in WORKFLOWS but the config has no DAP section")
    tools = dap_tools(config)
    if not tools:
        raise DAPConfigError("DAP.TOOLS is empty, configure e.g. {'limma': 'limma'}")
    unknown = [t for t, _ in tools if t not in DAP_TOOLS]
    if unknown:
        raise DAPConfigError(f"DAP.TOOLS: unknown tool(s) {unknown}, available: {sorted(DAP_TOOLS)}")
    conditions = mp.get_conditions(config, table=True)
    if not conditions:
        raise DAPConfigError("DAP: no SETTINGS leaf is configured for DAP")
    jobs = []
    errors = []
    for cond in conditions:
        stepconf = mu.sub_dict(config[DAP_STEP], list(cond))
        for toolenv, toolbin in tools:
            if not (mu.dict_inst(stepconf) and mu.dict_inst(stepconf.get(toolenv))):
                continue
            try:
                leafconf = build_leaf_config(config, cond, toolenv, base_dir)
            except DAPConfigError as err:
                errors.append(str(err))
                continue
            condpath = os.sep.join(cond)
            jobs.append(
                {
                    "condition": tuple(cond),
                    "toolenv": toolenv,
                    "toolbin": toolbin,
                    "config": stage_leaf_config(leafconf, subdir) if subdir else None,
                    "outdir": os.sep.join(["DAP", toolenv, condpath]),
                    "logdir": os.sep.join(["LOGS", "DAP", toolenv, condpath]),
                    "arms": list(leafconf["arms"]),
                    "site_arms": [
                        a for a, c in leafconf["arms"].items() if c["sites"].get("enabled")
                    ],
                    "enrich": bool(leafconf["enrichment"].get("enabled")),
                    "cluster_arms": list(leafconf["cluster"]["arms"]),
                    "kinase_arms": list(leafconf["kinase"]["arms"]),
                }
            )
    if errors:
        raise DAPConfigError("\n".join(errors))
    if not jobs:
        raise DAPConfigError(
            "DAP: no leaf has a section for any tool in DAP.TOOLS, nothing to do"
        )
    return jobs
