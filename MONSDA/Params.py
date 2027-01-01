# Params.py ---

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

import bisect
import csv
import datetime
import glob
import inspect
import itertools
import json
import os
import re
import shlex
import shutil
import sys
import traceback as tb
from collections import OrderedDict, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
from typing import NamedTuple, Optional

from natsort import natsorted
from snakemake.common.configfile import load_configfile as _load_configfile

import MONSDA.Utils as mu
from MONSDA.Utils import check_run as check_run
from MONSDA.Utils import get_dict_hash, makeoutdir, setup_logger

# cmd_subfolder = [os.path.join(os.path.dirname(os.path.realpath(os.path.abspath(inspect.getfile( inspect.currentframe() )) )),"../MONSDA/lib"), os.path.join(os.path.dirname(os.path.realpath(os.path.abspath(inspect.getfile( inspect.currentframe() )) )),"MONSDA/lib"), os.path.join(os.path.dirname(os.path.realpath(os.path.abspath(inspect.getfile( inspect.currentframe() )) )),"../lib"), os.path.join(os.path.dirname(os.path.realpath(os.path.abspath(inspect.getfile( inspect.currentframe() )) )),"lib")]
# for x in cmd_subfolder:
# if x not in sys.path:
#        sys.path.insert(0, x)


try:
    scriptname = (
        os.path.basename(inspect.stack()[-1].filename)
        .replace("Run", "")
        .replace(".py", "")
    )
    log = setup_logger(scriptname)
except Exception:
    exc_type, exc_value, exc_tb = sys.exc_info()
    tbe = tb.TracebackException(
        exc_type,
        exc_value,
        exc_tb,
    )
    print("".join(tbe.format()), file=sys.stderr)


_FASTQ_SUFFIX = (
    r"(?:_L(?P<lane1>\d{1,3}))?_[Rr](?P<read>[12])"
    r"(?:_L(?P<lane2>\d{1,3}))?(?:_(?P<chunk>\d+))?\.fastq\.gz$"
)

# Workflow steps that analyse a quantified table instead of reads. Their
# SETTINGS leaves carry no FASTQ files, so every FASTQ based step skips them.
TABLE_STEPS = ("DAP",)
# The steps WORKFLOWS can list, by the part of a run they belong to (get_processes of
# Workflows.py): before the samples are collected (QC also without one of the others),
# per condition, and across the conditions. The only list of the step names.
PRE_STEPS = ("FETCH", "BASECALL", "DEMUX", "QC")
SUB_STEPS = ("QC", "TRIMMING", "MAPPING", "DEDUP")
POST_STEPS = ("COUNTING", "TRACKS", "PEAKS", "DE", "DEU", "DAS", "DTU", "CIRCS", "FUSIONS")
KNOWN_STEPS = tuple(dict.fromkeys(PRE_STEPS + SUB_STEPS + POST_STEPS + TABLE_STEPS))
# Quantification chemistries a SETTINGS leaf may declare under MASSSPEC.
MASSSPEC_SUPPORTED = ("TMT",)
MASSSPEC_DEFAULT = "TMT"


def workflow_steps(config: dict) -> list:
    """the steps WORKFLOWS lists, in its order, without blanks and empty entries"""
    names = ["".join(x.split()) for x in str(config.get("WORKFLOWS") or "").split(",")]
    return [x for x in names if x]


def check_workflow_steps(config: dict) -> None:
    """a name in WORKFLOWS that is no step, or has no settings, stops MONSDA at startup

    The generators only look for the steps they know, a name that is none of them
    would be left out of the run, as would a post-processing step that no condition
    has an entry for.

    Parameters
    ----------
    config : dict
        the whole config

    Raises
    ------
    ConfigError
        for every name that is not in KNOWN_STEPS. Empty entries, e.g. of a comma
        at the end, are no names. For a step of SUB_STEPS or POST_STEPS without a
        section in the config, and one of POST_STEPS whose section has an entry for
        no condition
    """
    steps = list(dict.fromkeys(workflow_steps(config)))
    problems = list()
    unknown = [x for x in steps if x not in KNOWN_STEPS]
    if unknown:
        several = len(unknown) > 1
        problems.append(
            f"WORKFLOWS lists {', '.join(unknown)}, which {'are no steps' if several else 'is no step'} "
            + f"of MONSDA. Known steps: {', '.join(KNOWN_STEPS)}"
        )
    for step in [x for x in steps if x in SUB_STEPS + POST_STEPS]:
        if not mu.dict_inst(config.get(step)):
            lacks = f"the config has no section {step}"
        elif step in POST_STEPS and not any(
            _step_has_entry(config, step, x) for x in sequencing_keysets(config)
        ):
            lacks = f"the section {step} has an entry for no condition of SETTINGS"
        else:
            continue
        problems.append(
            f"WORKFLOWS lists {step}, but {lacks}. Please add it, or take the step out of WORKFLOWS"
        )
    if problems:
        msg = ". ".join(problems)
        log.error(scriptname + ".Params_check_workflow_steps: " + msg)
        raise mu.ConfigError(msg)


def check_settings(config: dict) -> None:
    """a config without SETTINGS stops MONSDA at startup, before anything reads them

    Raises
    ------
    ConfigError
        if SETTINGS is missing, empty or no object. With --samplesheet the section
        was filled from the table before
    """
    settings = config.get("SETTINGS")
    if mu.dict_inst(settings) and settings:
        return
    msg = (
        f"SETTINGS is {'empty or no object' if 'SETTINGS' in config else 'missing'}. It lists the "
        + "samples of every condition and what belongs to them. Please add it to the config, or "
        + "fill it from a table with --samplesheet FILE"
    )
    log.error(scriptname + ".Params_check_settings: " + msg)
    raise mu.ConfigError(msg)


def table_conditions(config: dict) -> list:
    """SETTINGS leaves analysed from a quantified table (e.g. proteomics).

    A leaf is table based if it declares MASSSPEC or if a step in TABLE_STEPS
    is configured for it. This only depends on the config, not on WORKFLOWS,
    so disabling DAP never turns a proteomics leaf into a FASTQ leaf.

    Parameters
    ----------
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    list
        list of key tuples, empty for every config without table leaves
    """
    ret = list()
    if not isinstance(config, dict) or not mu.dict_inst(config.get("SETTINGS")):
        return ret
    for k in mu.keysets_from_dict(config["SETTINGS"], "SAMPLES"):
        leaf = mu.sub_dict(config["SETTINGS"], list(k))
        covered = mu.dict_inst(leaf) and leaf.get("MASSSPEC")
        for step in TABLE_STEPS:
            if covered:
                break
            if mu.dict_inst(config.get(step)) and len(
                mu.get_from_dict(config[step], list(k))
            ):
                covered = True
        if covered and tuple(k) not in ret:
            ret.append(tuple(k))
    return ret


def sequencing_keysets(config: dict) -> list:
    """SETTINGS leaves holding read data, i.e. all leaves but table leaves.

    keysets_from_dict(config['SETTINGS'], 'SAMPLES') without the table leaves,
    each leaf once and in that order: keysets_from_dict builds the product of
    the keys per level and returns a leaf once per branch that has a leaf of
    that name (two IDs with the same condition names: every condition twice).
    """
    tables = set(table_conditions(config))
    keysets = dict.fromkeys(
        tuple(k) for k in mu.keysets_from_dict(config["SETTINGS"], "SAMPLES")
    )
    return [list(k) for k in keysets if k not in tables]


def resolve_massspec(massval: str = None) -> tuple:
    """Resolve a MASSSPEC value (e.g. 'TMT' or 'TMT,MS3') into
    (chemistry, qualifiers), the analogue of resolve_sequencing for table leaves.

    Raises
    ------
    ValueError
        if the chemistry is not supported (yet)
    """
    if massval is None or str(massval).strip() == "":
        massval = MASSSPEC_DEFAULT
    parts = [p.strip() for p in str(massval).split(",") if p.strip()]
    chemistry = parts[0].upper()
    if chemistry not in MASSSPEC_SUPPORTED:
        raise ValueError(
            f"MASSSPEC '{massval}': quantification chemistry '{parts[0]}' is not "
            f"yet supported, supported: {', '.join(MASSSPEC_SUPPORTED)}"
        )
    return chemistry, parts[1:]


class _FastqName(NamedTuple):
    """Parsed technical suffix of a FASTQ file name."""

    sample: str
    lane: Optional[int]
    read: Optional[int]
    chunk: Optional[int]


def _parse_fastq_name(
    filename: str, sample: Optional[str] = None
) -> Optional[_FastqName]:
    """Parse read/lane suffix from a FASTQ file name.

    Accepted examples (both orderings):
      Sample_L001_R1.fastq.gz
      Sample_R1_L001.fastq.gz
      Sample_R1_L001_001.fastq.gz

    When *sample* is given the pattern is anchored on that configured sample
    name and the plain ``Sample.fastq.gz`` stem is accepted as well.
    """
    base = os.path.basename(filename)
    if sample is not None and base == sample + ".fastq.gz":
        return _FastqName(sample, None, None, None)
    prefix = re.escape(sample) if sample is not None else r"(?P<sample>.+?)"
    match = re.match(rf"^{prefix}{_FASTQ_SUFFIX}", base)
    if not match:
        return None
    lane = match.group("lane1") or match.group("lane2")
    chunk = match.group("chunk")
    return _FastqName(
        sample if sample is not None else match.group("sample"),
        int(lane) if lane else None,
        int(match.group("read")),
        int(chunk) if chunk else None,
    )


def _is_lane_split_file(filename: str, sample: Optional[str] = None) -> bool:
    """Return True if filename matches lane split naming."""
    parsed = _parse_fastq_name(filename, sample)
    return bool(parsed and parsed.lane is not None)


def _split_index(filename: str) -> tuple:
    """Return the (lane, chunk) ordering key of a split FASTQ name."""
    parsed = _parse_fastq_name(filename)
    if not parsed:
        return (sys.maxsize, sys.maxsize)
    return (
        parsed.lane if parsed.lane is not None else sys.maxsize,
        parsed.chunk if parsed.chunk is not None else sys.maxsize,
    )


def _matches_sample_fastq(filename: str, sample: str) -> bool:
    """Match configured sample against accepted FASTQ naming schemes.

    Handles both lane orderings:
      - SAMPLE_L###_R[12] (standard Illumina)
      - SAMPLE_R[12]_L### (alternative)
    """
    return _parse_fastq_name(filename, sample) is not None


def _strip_fastq_sample_name(filename: str) -> str:
    """Strip read/lane suffix from FASTQ filename and return sample basename.

    Handles both orderings:
      - SAMPLE_L###_R[12][_###]
      - SAMPLE_R[12]_L###[_###]
    """
    parsed = _parse_fastq_name(filename)
    if parsed:
        return parsed.sample
    return re.sub(r"\.fastq\.gz$", "", os.path.basename(filename))


def _filter_lane_files_when_merged_exists(files: list) -> list:
    """Drop split or alias FASTQs if canonical merged FASTQ exists for same sample/read.

    Keeps existing behavior for non-split files and for samples without merged targets.
    Handles both lane orderings: SAMPLE_L###_R# and SAMPLE_R#_L###.
    """
    if not files:
        return files

    base_names = {os.path.basename(f) for f in files}
    keep = []

    for fp in files:
        parsed = _parse_fastq_name(fp)
        if not parsed or parsed.read is None:
            keep.append(fp)
            continue

        canonical_bn = f"{parsed.sample}_R{parsed.read}.fastq.gz"
        if os.path.basename(fp) == canonical_bn:
            keep.append(fp)
            continue
        canonical_fp = os.path.join(os.path.dirname(fp), canonical_bn)
        if canonical_bn in base_names or os.path.exists(canonical_fp):
            continue
        keep.append(fp)

    return keep


def _relative_fastq_paths(files: list) -> set:
    """Reduce FASTQ paths to paths relative to the FASTQ root."""
    return {str.join(os.sep, s.split(os.sep)[1:]) for s in files}


def _sample_ids_from_files(files: list, sample: str) -> set:
    """Reduce relative FASTQ paths to sample IDs, keeping configured names."""
    ids = set()
    for x in files:
        if _matches_sample_fastq(os.path.basename(x), os.path.basename(sample)):
            ids.add(sample)
        else:
            ids.add(
                os.path.join(
                    os.path.dirname(x),
                    _strip_fastq_sample_name(os.path.basename(x)),
                )
            )
    return ids


def _configured_samples(search: str, config: dict) -> list:
    """Return the configured sample names of one condition."""
    return natsorted(
        {
            x.replace(" ", "")
            for x in mu.get_from_dict(config["SETTINGS"], search)[0]["SAMPLES"]
        }
    )


def _fastq_paths(directory: str) -> list:
    """List all FASTQ files of one directory, sorted."""
    try:
        names = sorted(os.listdir(directory))
    except OSError:
        names = []
    return [os.path.join(directory, n) for n in names if n.endswith(".fastq.gz")]


def _fastq_dir_files(directory: str, cache: dict) -> list:
    """List the merged-preferring FASTQ files of one directory, cached per call."""
    if directory not in cache:
        cache[directory] = _filter_lane_files_when_merged_exists(_fastq_paths(directory))
    return cache[directory]


def _match_configured_samples(files: list, samples: list) -> dict:
    """Map FASTQ files to the most specific configured sample they belong to."""
    bases = [os.path.basename(f) for f in files]
    matched = {}
    for _, sample in sorted(enumerate(samples), key=lambda i: (-len(i[1]), i[0])):
        for index in range(bisect.bisect_left(bases, sample), len(bases)):
            if not bases[index].startswith(sample):
                break
            if files[index] in matched:
                continue
            if _matches_sample_fastq(bases[index], sample):
                matched[files[index]] = sample
    return matched


def _discover_condition(
    search: str, config: dict, nocheck: str = None, cache: dict = None
) -> tuple:
    """Return configured samples and matched FASTQ paths of one condition."""
    if cache is None:
        cache = {}
    samples = _configured_samples(search, config)
    if nocheck is not None:
        return samples, [os.sep.join([os.sep.join(search), s]) for s in samples]
    for depth in range(len(search), len(search) - 2, -1):
        directory = os.sep.join(["FASTQ"] + list(search[0:depth]))
        files = _fastq_dir_files(directory, cache)
        matched = _match_configured_samples(files, samples)
        if matched:
            return samples, matched
        if files:
            error_msg = (
                f"No sample files found for condition {os.sep.join(search)}. "
                f"Expected to find files matching samples {samples} "
                f"in directory: {os.sep.join(['FASTQ'] + list(search))}"
            )
            log.error(scriptname + ".Params_get_samples_from_dir: " + error_msg)
            raise ValueError(error_msg)
    return samples, {}


def _samplesheet_delimiter(samplesheet_path: str) -> str:
    """Detect the delimiter of a samplesheet (extension, sniffer, first line)."""
    with open(samplesheet_path, newline="") as fh:
        sample = fh.read(4096)

    delimiter = None
    # 1. trust the file extension
    ext = os.path.splitext(samplesheet_path)[1].lower()
    if ext in (".tsv", ".txt"):
        delimiter = "\t"
    elif ext == ".csv":
        delimiter = ","
    else:
        # 2. try the sniffer
        try:
            dialect = csv.Sniffer().sniff(sample, delimiters=",\t;")
            delimiter = dialect.delimiter
        except csv.Error:
            pass
        # 3. manual probe: whichever candidate appears more on the first line
        if delimiter is None:
            first_line = sample.splitlines()[0] if sample else ""
            delimiter = "\t" if first_line.count("\t") >= first_line.count(",") else ","
    return delimiter


def samplesheet_demux_barcodes(samplesheet_path: str) -> dict:
    """Return ``{pool: {"cond/sample": barcode}}`` from the POOL/BARCODE columns.

    Rows without a POOL are skipped; a row with a POOL but no BARCODE raises
    ``ValueError``. Barcodes are stripped and upper-cased.
    """
    delimiter = _samplesheet_delimiter(samplesheet_path)
    pools: dict = {}
    with open(samplesheet_path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        if reader.fieldnames is None:
            return pools
        reader.fieldnames = [f.strip().upper() for f in reader.fieldnames]
        for row in reader:
            row = {
                k.strip().upper(): (v.strip() if v is not None else "")
                for k, v in row.items()
                if k
            }
            pool = row.get("POOL", "")
            if not pool:
                continue
            cond = "/".join(
                p.strip() for p in row.get("CONDITION", "").split("/") if p.strip()
            )
            sample = row.get("SAMPLE", "")
            barcode = row.get("BARCODE", "").upper()
            if not cond or not sample:
                log.warning(
                    f"Samplesheet {samplesheet_path}, line {reader.line_num}: row has POOL "
                    f"{'and BARCODE ' if barcode else ''}but no CONDITION or SAMPLE, skipped"
                )
                continue
            if not barcode:
                raise ValueError(
                    f"Samplesheet row {cond}/{sample} has POOL {pool} but no BARCODE"
                )
            key = f"{cond}/{sample}"
            if key in pools.setdefault(pool, {}):
                raise ValueError(
                    f"Samplesheet lists {key} twice for POOL {pool}"
                )
            pools[pool][key] = barcode
    return pools


def _merge_samplesheet_barcodes(config: dict, sheet_barcodes: dict) -> bool:
    """Merge samplesheet barcodes into ``config["DEMUX"]["POOLS"]``; True if changed."""
    from MONSDA.Demux import load_barcodes, pool_errors, resolve_sample  # lazy: Demux imports Params

    demux = config.setdefault("DEMUX", {})
    pools = demux.setdefault("POOLS", {})
    for pool, bcs in sheet_barcodes.items():
        entry = pools.setdefault(pool, {})
        with pool_errors(pool):
            current = load_barcodes(entry.get("BARCODES", {}))
            resolved = {resolve_sample(k, config): v for k, v in current.items()}
            merged = dict(current)
            for key, bc in bcs.items():
                full = resolve_sample(key, config)
                if full in resolved:
                    if resolved[full] != bc:
                        raise ValueError(
                            f"sample {full} has barcode {resolved[full]} "
                            f"in the config but {bc} in the samplesheet"
                        )
                    continue
                merged[key] = bc
        entry["BARCODES"] = merged
    return bool(sheet_barcodes)


def samplesheet_to_settings(samplesheet_path: str) -> dict:
    """Read a CSV/TSV samplesheet and return a SETTINGS dict compatible with MONSDA config.

    Expected columns (case-insensitive header row):
      CONDITION  - slash-separated condition path, e.g. ``Ecoli/WT`` or ``Ecoli/WT/dummylevel``
      SAMPLE     - sample name / accession
      GROUP      - group label for differential analysis
      SEQUENCING - e.g. ``paired`` or ``single``
      REFERENCE  - path to genome FASTA (.fa, .fa.gz or .fa.bgz)
      GTF        - path to GTF annotation (.gtf, .gtf.gz or .gtf.bgz)  [optional]
      GFF        - path to GFF annotation (.gff, .gff.gz or .gff.bgz)  [optional]
      INDEX      - path to pre-built index            [optional]
      PREFIX     - mapper index prefix                [optional]
      DECOY      - path to decoy file                 [optional]
      TYPE       - sample type label                  [optional]
      BATCH      - batch label                        [optional]
      IP         - IP protocol info (for PEAKS)       [optional]
      MASSSPEC   - quantification chemistry of a proteomics (DAP) condition,
                   e.g. ``TMT``, instead of SEQUENCING [optional]
      POOL       - DEMUX pool the sample is demultiplexed from [optional]
      BARCODE    - barcode of the sample within POOL, required with POOL;
                   read by ``samplesheet_demux_barcodes``, not part of SETTINGS

    Per-condition metadata (SEQUENCING, REFERENCE, …) only needs to be present
    on the first row for that condition; subsequent rows may leave those cells
    empty (fill-down behaviour).

    A condition with MASSSPEC is a table leaf: its SAMPLES are channel ids
    (e.g. TMT ``126``, ``127N``), it gets only SAMPLES, GROUPS, BATCHES and
    MASSSPEC and no sequencing or genome keys.

    Parameters
    ----------
    samplesheet_path : str
        Absolute or relative path to the samplesheet file.

    Returns
    -------
    dict
        Nested dict suitable for assigning to ``config["SETTINGS"]``.
    """
    logid = scriptname + ".samplesheet_to_settings: "

    delimiter = _samplesheet_delimiter(samplesheet_path)

    settings: dict = {}

    # per-condition accumulator for fill-down metadata
    cond_meta: dict = {}

    with open(samplesheet_path, newline="") as fh:
        reader = csv.DictReader(fh, delimiter=delimiter)
        # normalise header keys to upper-case
        if reader.fieldnames is None:
            raise ValueError(
                "Samplesheet appears to be empty or has no header row: "
                + samplesheet_path
            )
        reader.fieldnames = [f.strip().upper() for f in reader.fieldnames]

        for row in reader:
            row = {
                k.strip().upper(): (v.strip() if v is not None else "")
                for k, v in row.items()
                if k
            }

            condition_str = row.get("CONDITION", "").strip()
            sample_name = row.get("SAMPLE", "").strip()
            if not condition_str or not sample_name:
                log.warning(
                    logid + "Skipping row with missing CONDITION or SAMPLE: " + str(row)
                )
                continue

            # fill-down: carry over non-empty metadata from previous rows of same condition
            if condition_str not in cond_meta:
                cond_meta[condition_str] = {}
            for key in (
                "SEQUENCING",
                "REFERENCE",
                "GTF",
                "GFF",
                "INDEX",
                "PREFIX",
                "DECOY",
                "IP",
                "MASSSPEC",
            ):
                val = row.get(key, "")
                if val:
                    cond_meta[condition_str][key] = val

            meta = cond_meta[condition_str]
            if meta.get("MASSSPEC") and meta.get("SEQUENCING"):
                raise ValueError(
                    f"Samplesheet condition '{condition_str}' sets SEQUENCING and MASSSPEC, "
                    "a condition is either sequencing or proteomics (table) data"
                )

            # --- navigate / create nested dict path ---
            path_parts = [p.strip() for p in condition_str.split("/") if p.strip()]
            node = settings
            for part in path_parts:
                node = node.setdefault(part, {})

            if meta.get("MASSSPEC"):
                if "SAMPLES" in node and "MASSSPEC" not in node:
                    raise ValueError(
                        f"Samplesheet condition '{condition_str}': MASSSPEC must be set on "
                        "its first row"
                    )
                if "SAMPLES" not in node:
                    resolve_massspec(meta["MASSSPEC"])  # unsupported chemistry fails here
                    node["SAMPLES"] = []
                    node["GROUPS"] = []
                    node["BATCHES"] = []
                    node["MASSSPEC"] = meta["MASSSPEC"]
                node["SAMPLES"].append(sample_name)
                node["GROUPS"].append(row.get("GROUP", ""))
                node["BATCHES"].append(row.get("BATCH", ""))
                continue

            # --- initialise leaf node on first encounter ---
            if "SAMPLES" not in node:
                node["SAMPLES"] = []
                node["GROUPS"] = []
                node["TYPES"] = []
                node["BATCHES"] = []
                node["SEQUENCING"] = meta.get("SEQUENCING", "")
                node["REFERENCE"] = meta.get("REFERENCE", "")
                node["INDEX"] = meta.get("INDEX", "")
                node["PREFIX"] = meta.get("PREFIX", "")
                node["IP"] = meta.get("IP", "")
                gtf = meta.get("GTF", "")
                gff = meta.get("GFF", "")
                node["ANNOTATION"] = {"GTF": gtf, "GFF": gff}
                decoy = meta.get("DECOY", "")
                node["DECOY"] = {decoy: ""} if decoy else {}

            node["SAMPLES"].append(sample_name)
            node["GROUPS"].append(row.get("GROUP", ""))
            node["TYPES"].append(row.get("TYPE", ""))
            node["BATCHES"].append(row.get("BATCH", ""))

    log.info(logid + "Built SETTINGS from samplesheet: " + str(list(settings.keys())))
    return settings


def inject_samplesheet_settings(configfile: str, samplesheet_path: str) -> str:
    """Load *configfile*, populate ``SETTINGS`` from *samplesheet_path* if absent,
    merge the samplesheet's POOL/BARCODE columns into ``DEMUX.POOLS``,
    write the augmented config (only if something changed) to ``<base>_with_settings.json`` and return that path.

    Parameters
    ----------
    configfile : str
        Path to the original MONSDA JSON config.
    samplesheet_path : str
        Path to the CSV/TSV samplesheet.

    Returns
    -------
    str
        Path to the written (augmented) config file.
    """
    logid = scriptname + ".inject_samplesheet_settings: "

    config = _load_configfile(configfile)

    existing = config.get("SETTINGS", {})
    # strip comment-only SETTINGS that have no SAMPLES anywhere
    has_samples = (
        any(
            isinstance(v, dict) and "SAMPLES" in v
            for cond in existing.values()
            if isinstance(cond, dict)
            for v in cond.values()
        )
        if existing
        else False
    )

    changed = False
    if has_samples:
        log.info(
            logid
            + "Config already contains SETTINGS with sample data; samplesheet SETTINGS will be ignored."
        )
    else:
        log.info(logid + "Populating SETTINGS from samplesheet: " + samplesheet_path)
        config["SETTINGS"] = samplesheet_to_settings(samplesheet_path)
        changed = True

    sheet_barcodes = samplesheet_demux_barcodes(samplesheet_path)
    if sheet_barcodes:
        changed = _merge_samplesheet_barcodes(config, sheet_barcodes) or changed

    if not changed:
        return configfile

    base, ext = os.path.splitext(configfile)
    out_path = base + "_with_settings" + (ext if ext else ".json")
    with open(out_path, "w") as fh:
        json.dump(config, fh, indent=4)
    log.info(logid + "Augmented config written to: " + out_path)
    return out_path


def _merge_lane_files(target: str, lane_candidates: list, logid: str) -> str:
    """Concatenate *lane_candidates* gzip files into *target*.

    Returns *target* on success; raises on any I/O error.
    """
    tmp = target + ".tmp"
    try:
        with open(tmp, "wb") as outfh:
            for lane_file in lane_candidates:
                with open(lane_file, "rb") as infh:
                    shutil.copyfileobj(infh, outfh)
        os.replace(tmp, target)
    except Exception:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise
    return target


def prepare_lane_split_fastqs(config: dict, max_workers: Optional[int] = None) -> int:
    """Concatenate split FASTQs into canonical files when needed.

    Paired and single-cell samples are merged into ``<id>_R1/_R2.fastq.gz``,
    single-end samples into ``<id>.fastq.gz``.

    Merges are executed in parallel using a ``ThreadPoolExecutor`` so that all
    samples/reads are processed concurrently (I/O-bound work, thread-safe).

    Parameters
    ----------
    config : dict
        Parsed MONSDA config.
    max_workers : int, optional
        Maximum number of parallel merge threads.  When ``None`` (default),
        the value is taken from ``config["MAXTHREADS"]``; if that is also
        absent the ``ThreadPoolExecutor`` built-in default is used.

    This is intentionally additive: existing canonical files are kept untouched.
    """
    logid = scriptname + ".Params_prepare_lane_split_fastqs: "
    merged_files = 0

    if max_workers is None:
        try:
            max_workers = int(config["MAXTHREADS"])
        except (KeyError, TypeError, ValueError):
            max_workers = None  # fall back to ThreadPoolExecutor default

    cache = {}
    merge_tasks: list = []
    targets = set()

    for search in sequencing_keysets(config):
        samples, matched = _discover_condition(search, config, None, cache)
        if not matched:
            continue
        sequencing = str(
            mu.sub_dict(config["SETTINGS"], search).get("SEQUENCING") or ""
        ).split(",")[0]
        reads = (
            ["1", "2"]
            if "paired" in sequencing or "singlecell" in sequencing
            else ["1"]
        )
        # matched does not name the lane files next to a merged file, the warning does
        sample_dir = os.path.dirname(next(iter(matched)))
        by_sample = defaultdict(list)
        for path, sample in _match_configured_samples(_fastq_paths(sample_dir), samples).items():
            by_sample[sample].append(path)
        for sample in samples:
            for read in reads:
                if "paired" in sequencing or "singlecell" in sequencing:
                    target = os.path.join(sample_dir, f"{sample}_R{read}.fastq.gz")
                else:
                    target = os.path.join(sample_dir, f"{sample}.fastq.gz")
                candidates = []
                for path in by_sample[sample]:
                    parsed = _parse_fastq_name(path, sample)
                    if parsed and parsed.read == int(read) and path != target:
                        candidates.append(path)
                if not candidates:
                    continue
                if target in targets:
                    continue
                targets.add(target)
                if os.path.exists(target):
                    # a merged file is as large as its parts together. After a paired-end run these
                    # are the file that run has merged and, once more, the lanes it is made of
                    candidates = list(filter(os.path.exists, candidates))
                    kept = _filter_lane_files_when_merged_exists(candidates)
                    size, every, merged, lanes = (
                        sum(map(os.path.getsize, x))
                        for x in ([target], candidates, kept, set(candidates) - set(kept))
                    )
                    if candidates and size != every and not size == merged == lanes:
                        log.warning(
                            logid
                            + f"{target} exists and is used as it is, these files are ignored: "
                            + ", ".join(sorted(map(os.path.basename, candidates)))
                        )
                    continue
                candidates = _filter_lane_files_when_merged_exists(candidates)
                log.info(
                    logid
                    + f"Concatenating {len(candidates)} split files into {target}"
                )
                merge_tasks.append(
                    (
                        target,
                        sorted(
                            candidates,
                            key=lambda f: (_split_index(f), os.path.basename(f)),
                        ),
                    )
                )

    if not merge_tasks:
        log.debug(logid + "No lane-split FASTQ files required concatenation")
        return 0

    # --- run all merges in parallel ---
    with ThreadPoolExecutor(max_workers=max_workers) as pool:
        futures = {
            pool.submit(_merge_lane_files, target, lanes, logid): target
            for target, lanes in merge_tasks
        }
        for future in as_completed(futures):
            target = futures[future]
            try:
                future.result()
                merged_files += 1
            except Exception:
                exc_type, exc_value, exc_tb = sys.exc_info()
                tbe = tb.TracebackException(exc_type, exc_value, exc_tb)
                log.error(
                    logid
                    + f"Failed to merge lane files into {target}: "
                    + "".join(tbe.format())
                )

    log.info(logid + f"Created {merged_files} concatenated lane-merged FASTQ files")
    return merged_files


@check_run
def get_samples(config: dict) -> list():
    """Check and return samples according to sample list on config.json

    Parameters
    ----------
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    list
        list of samples found and checked
    """
    logid = scriptname + ".Params_get_samples: "
    cache = {}
    RETSAMPLES = list()
    for search in sequencing_keysets(config):
        samples, matched = _discover_condition(search, config, None, cache)
        log.debug(logid + "SAMPLECHECK: " + str(matched))
        if not matched:
            continue
        sequencing = str(
            mu.sub_dict(config["SETTINGS"], search).get("SEQUENCING") or ""
        ).split(",")[0]
        log.debug(logid + "PAIRED: " + sequencing)
        by_sample = defaultdict(list)
        for path, sample in matched.items():
            by_sample[sample].append(path)
        for sample in samples:
            if sample not in by_sample:
                continue
            f = sorted(_relative_fastq_paths(by_sample[sample]))
            if "paired" not in sequencing:
                RETSAMPLES.extend(
                    sorted(
                        _sample_ids_from_files(
                            f, os.sep.join(list(search) + [sample])
                        )
                    )
                )
                log.debug(logid + "PAIREDSAMPLES: " + str(f))
            else:
                RETSAMPLES.extend([x.replace(".fastq.gz", "") for x in f])
    log.debug(logid + "SAMPLETEST: " + str(RETSAMPLES))
    if len(RETSAMPLES) < 1:
        log.error(logid + "No samples found, please check config file")
        sys.exit(1)

    log.debug(logid + "SAMPLES: " + str(RETSAMPLES))
    return RETSAMPLES


def _excluded(config: dict, subwork: str, sample: str, qualified: str) -> bool:
    """True if EXCLUDE of the step lists the sample

    The one rule for EXCLUDE of every step that reads it. An entry is the name
    of a sample and applies to every condition that holds a sample of that
    name, or the name with its condition path (``ID/condition/sample``), which
    names one sample: the sub-workflow of a post-processing step covers all
    conditions, and two of them can hold samples of the same name.
    """
    step = config.get(subwork) if subwork else None
    exclude = step.get("EXCLUDE") if mu.dict_inst(step) else None
    if not exclude:
        return False
    return sample in exclude or qualified in exclude


def without_excluded(samples: list, config: dict, subwork: str) -> list:
    """the samples that EXCLUDE of the step does not list

    For the templates: the header finds the samples of SETTINGS, a step with
    an EXCLUDE list takes its samples out with this.

    Parameters
    ----------
    samples : list
        samples in samplecond form (condition path plus name)
    config : dict
        config json file parsed by snakemake.common.configfile
    subwork : str
        step whose EXCLUDE list is applied

    Returns
    -------
    list
        the samples that are not excluded, order as given. All of them
        without EXCLUDE in the step
    """
    return [
        x
        for x in samples
        if not _excluded(config, subwork, str(x).split(os.sep)[-1], str(x))
    ]


def exclude_unmatched(config: dict, subwork: str) -> list:
    """entries of EXCLUDE of the step that name no sample of SETTINGS

    Parameters
    ----------
    config : dict
        the whole config
    subwork : str
        step whose EXCLUDE list is read

    Returns
    -------
    list
        the entries that are neither the name of a sample nor a name with its
        condition path, in the order of the list. Empty without a list
    """
    step = config.get(subwork) if subwork else None
    exclude = step.get("EXCLUDE") if mu.dict_inst(step) else None
    if not isinstance(exclude, (list, tuple)) or not mu.dict_inst(
        config.get("SETTINGS")
    ):
        return list()
    known = set()
    for qualified in _settings_samples(config, sequencing_keysets(config)):
        known.update((qualified, qualified.split(os.sep)[-1]))
    return [x for x in exclude if not isinstance(x, str) or x not in known]


@check_run
def get_samples_postprocess(config: dict, subwork: str) -> list:
    """Check and return samples according to sample list on config.json

    Parameters
    ----------
    config : dict
        config json file parsed by snakemake.common.configfile
    subwork : str
        subworkflow to check

    Returns
    -------
    list
        list of samples found and checked. For DE on consensus peaks
        (DE.COUNTON 'peaks') without the controls of the peak calling

    Raises
    ------
    ConfigError
        for DE on consensus peaks, see de_peak_samples
    """
    logid = scriptname + ".Params_get_samples_postprocess: "
    cache = {}
    RETSAMPLES = list()
    for search in sequencing_keysets(config):
        samples, matched = _discover_condition(search, config, None, cache)
        by_sample = defaultdict(list)
        for path, sample in matched.items():
            by_sample[sample].append(path)
        for sample in samples:
            qualified = os.sep.join(list(search) + [sample])
            if not len(
                mu.get_from_dict(config[subwork], conditiononly(qualified, config))
            ):
                continue
            if _excluded(config, subwork, sample, qualified):
                continue
            if sample not in by_sample:
                continue
            f = sorted(_relative_fastq_paths(by_sample[sample]))
            log.debug(logid + "SAMPLECHECK: " + str(f))
            RETSAMPLES.extend(sorted(_sample_ids_from_files(f, qualified)))
    if subwork == "DE" and RETSAMPLES and de_counton(config) == "peaks":
        RETSAMPLES = de_peak_samples(RETSAMPLES, config)
    log.debug(logid + "SAMPLETEST: " + str(RETSAMPLES))
    if len(RETSAMPLES) < 1:
        log.error(
            logid
            + "No samples found for "
            + str(subwork)
            + ", please check config file"
        )
        sys.exit(1)

    log.debug(logid + "SAMPLES: " + str(RETSAMPLES))
    return RETSAMPLES


def get_condition_samples(config: dict, conditions: list, subwork: str = None) -> list:
    """Samples of the given conditions, as get_samples_postprocess returns them

    Used for conditions that are skipped for a post-processing step, so no entry
    in the config of the step is required.

    Parameters
    ----------
    config : dict
        config json file parsed by snakemake.common.configfile
    conditions : list
        conditions (key tuples) to collect the samples of
    subwork : str, optional
        step whose EXCLUDE list is applied

    Returns
    -------
    list
        list of samples found
    """
    wanted = {tuple(c) for c in conditions}
    cache = {}
    ret = list()
    for search in sequencing_keysets(config):
        if tuple(search) not in wanted:
            continue
        samples, matched = _discover_condition(search, config, None, cache)
        by_sample = defaultdict(list)
        for path, sample in matched.items():
            by_sample[sample].append(path)
        for sample in samples:
            qualified = os.sep.join(list(search) + [sample])
            if _excluded(config, subwork, sample, qualified) or sample not in by_sample:
                continue
            f = sorted(_relative_fastq_paths(by_sample[sample]))
            ret.extend(sorted(_sample_ids_from_files(f, qualified)))
    return ret


@check_run
def check_samples(config: dict) -> bool:
    """Check if all samples are available in FASTQ folder, with both reads if they have two

    An empty file counts as missing.

    Parameters
    ----------
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    bool
    """
    logid = scriptname + ".Params_check_samples: "
    cache = {}
    for search in sequencing_keysets(config):
        samples = _configured_samples(search, config)
        directory = os.sep.join(["FASTQ"] + list(search))
        log.debug(logid + "SEARCHING: " + directory)
        matched = _match_configured_samples(_fastq_dir_files(directory, cache), samples)
        log.debug(logid + "SAMPLECHECK: " + str(matched))
        found = defaultdict(set)
        for path, sample in matched.items():
            if os.path.exists(path) and os.path.getsize(path):
                found[sample].add(_parse_fastq_name(path, sample).read)
        sequencing = str(mu.sub_dict(config["SETTINGS"], search).get("SEQUENCING") or "")
        mates = {1, 2} if sequencing.split(",")[0] in ("paired", "singlecell") else set()
        if any(not found[sample] or not mates <= found[sample] for sample in samples):
            return False
    return True


@check_run
def download_samples(config: dict) -> list:
    """Download samples from config file

    Parameters
    ----------
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    list
        list of samples found and checked
    """

    logid = scriptname + ".Params_download_samples: "
    SAMPLES = [os.path.join(x) for x in sampleslong(config, nocheck=True)]
    log.debug(logid + "DOWNLOAD_SAMPLES_LONG: " + str(SAMPLES))
    return SAMPLES


BASECALL_SIGNAL_SUFFIX = {"guppy": ".fast5", "dorado": ".pod5"}


def basecall_caller(config: dict) -> Optional[str]:
    """Return the basecaller env the config pins, None if it does not pin one."""
    basecall = config.get("BASECALL")
    basecall = basecall if isinstance(basecall, dict) else {}
    tools = [x for x in (basecall.get("TOOLS") or {}) if x in BASECALL_SIGNAL_SUFFIX]
    for env in (config.get("BASECALLENV"), basecall.get("ENV")):
        if env in BASECALL_SIGNAL_SUFFIX:
            return env
    return tools[0] if len(tools) == 1 else None


def _basecall_checked(path: str, sample: str, suffix: str) -> str:
    """Validate one resolved raw signal file and return its path."""
    where = "raw signal input " + path + " for sample " + sample + " "
    if not os.path.isfile(path):
        raise ValueError(where + "is not a regular file")
    if not path.endswith(suffix):
        raise ValueError(where + "does not end in " + suffix)
    if os.path.getsize(path) == 0:
        raise ValueError(where + "is empty")
    return path


def _basecall_list(source: str, sample: str, suffix: str, rawdir: str) -> list:
    """Resolve the loose raw signal files listed in an explicit sample list."""
    with open(source, "r") as fh:
        entries = [x.strip() for x in fh if x.strip()]
    files = list()
    for number, name in enumerate(entries, 1):
        where = "entry " + str(number) + " of " + source + " for sample " + sample
        if os.path.isabs(name):
            raise ValueError(where + " is absolute, list paths relative to " + rawdir)
        path = os.path.normpath(os.path.join(rawdir, name))
        if os.path.relpath(path, rawdir).startswith(os.pardir):
            raise ValueError(where + " points outside " + rawdir + ": " + name)
        if path in files:
            raise ValueError("duplicate entry " + name + " in " + source + " for sample " + sample)
        files.append(_basecall_checked(path, sample, suffix))
    if not files:
        raise ValueError("list " + source + " for sample " + sample + " names no raw signal file")
    return files


def _basecall_files(sample: str, suffix: str, strict: bool = True) -> Optional[list]:
    """Raw signal files of one configured sample, resolved from its single source."""
    condition, name = os.path.split(sample)
    rawdir = os.path.join("RAW", condition)
    sources = [
        ("file", os.path.join(rawdir, name + suffix)),
        ("directory", os.path.join(rawdir, name)),
        ("list", os.path.join(rawdir, name + suffix + ".list")),
    ]
    found = [
        (kind, path)
        for kind, path in sources
        if (os.path.isdir(path) if kind == "directory" else os.path.isfile(path))
    ]
    if not found:
        if not strict:
            return None
        raise ValueError(
            "no raw signal source for sample " + sample + ", expected exactly one of "
            + ", ".join(path for _, path in sources)
        )
    if len(found) > 1 and strict:
        raise ValueError(
            "ambiguous raw signal source for sample " + sample + ": "
            + ", ".join(path for _, path in found)
            + " all exist, keep exactly one of "
            + ", ".join(path for _, path in sources)
        )
    kind, source = found[0]
    if kind == "file":
        return [_basecall_checked(source, sample, suffix)]
    if kind == "list":
        return _basecall_list(source, sample, suffix, rawdir)
    files = [
        _basecall_checked(os.path.join(root, entry), sample, suffix)
        for root, _dirs, names in os.walk(source)
        for entry in names
        if entry.endswith(suffix)
    ]
    if not files:
        raise ValueError(
            "raw signal directory " + source + " for sample " + sample
            + " contains no " + suffix + " files"
        )
    return files


def basecall_signal_map(config: dict, caller: str = None) -> dict:
    """Map condition qualified sample IDs to their raw signal files."""
    caller = caller or basecall_caller(config)
    if caller not in BASECALL_SIGNAL_SUFFIX:
        raise ValueError(
            "no basecaller selected, set BASECALLENV or a single BASECALL TOOLS entry to one of "
            + ", ".join(sorted(BASECALL_SIGNAL_SUFFIX))
        )
    suffix = BASECALL_SIGNAL_SUFFIX[caller]
    samples = natsorted(os.path.join(x) for x in sampleslong(config, nocheck=True))
    if not samples:
        raise ValueError("no samples configured for BASECALL")
    signalmap = OrderedDict((x, natsorted(_basecall_files(x, suffix))) for x in samples)
    owner = dict()
    for sample, files in signalmap.items():
        for path in files:
            real = os.path.realpath(path)
            if owner.setdefault(real, sample) != sample:
                raise ValueError(
                    "raw signal input " + path + " is claimed by samples "
                    + owner[real] + " and " + sample
                )
    return dict(signalmap)


@check_run
def basecall_samples(config: dict) -> list:
    """Check and return samples according to sample list on config.json

    Parameters
    ----------
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    list
        list of samples found and checked
    """
    logid = scriptname + ".Params_basecall_samples: "
    caller = basecall_caller(config)
    try:
        RETSAMPLES = (
            list(basecall_signal_map(config, caller))
            if caller
            else [
                sample
                for sample in (
                    os.path.join(x) for x in sampleslong(config, nocheck=True)
                )
                if any(
                    _basecall_files(sample, suffix, strict=False)
                    for suffix in sorted(set(BASECALL_SIGNAL_SUFFIX.values()))
                )
            ]
        )
    except ValueError as err:
        log.error(logid + str(err))
        sys.exit(1)
    log.debug(logid + "SAMPLETEST: " + str(RETSAMPLES))
    if len(RETSAMPLES) < 1:
        log.error(logid + "No samples found, please check config file")
        sys.exit(1)

    log.debug(logid + "SAMPLES: " + str(RETSAMPLES))
    return natsorted(RETSAMPLES)


@check_run
def get_conditions(config: dict, stage: str = "SETTINGS", table: bool = False) -> list:
    """Get conditions from config file based on stage

    Parameters
    ----------
    config : dict
        config json file parsed by snakemake.common.configfile
    stage : str
        stage to check
    table : bool
        False (default): only conditions holding read data, True: only table
        based conditions (see table_conditions). For a config without table
        leaves the default returns every condition, as before.

    Returns
    -------
    list
        list of conditions configured in config file
    """

    logid = scriptname + ".Params_conditions: "
    ret = list()
    tables = set(table_conditions(config)) if stage == "SETTINGS" else set()
    for k in mu.keysets_from_dict(config[stage], "SAMPLES"):
        if (tuple(k) in tables) == table:
            ret.append(k)
    log.debug(logid + str(ret))
    return sorted(list(set(ret)))


@check_run
def get_samples_from_dir(search: str, config: dict, nocheck: str = None) -> list:  # type: ignore
    """Get samples from directory based on search string

    Parameters
    ----------
    search : str
        search string
    config : dict
        config json file parsed by snakemake.common.configfile
    nocheck : str, default=None
        nocheck string

    Returns
    -------
    list
        list of samples found
    """
    logid = scriptname + ".Params_get_samples_from_dir: "
    samples, matched = _discover_condition(search, config, nocheck, {})
    log.debug(logid + f"Samples: {samples}, Search: {search}, Check: {nocheck}")
    if nocheck is not None:
        return list(set(matched))
    if matched:
        sequencing = str(
            mu.sub_dict(config["SETTINGS"], search).get("SEQUENCING") or ""
        ).split(",")[0]
        paths = natsorted(matched, key=lambda y: y.lower())
        if "paired" in sequencing or "singlecell" in sequencing:
            ret = list(
                dict.fromkeys(
                    os.sep.join(
                        [
                            os.sep.join(os.path.dirname(s).split(os.sep)[1:]),
                            _strip_fastq_sample_name(os.path.basename(s)),
                        ]
                    )
                    for s in paths
                )
            )
        else:
            ret = list(
                dict.fromkeys(
                    os.sep.join(s.split(os.sep)[1:]).replace(".fastq.gz", "")
                    for s in paths
                )
            )
        log.debug(logid + "RETURN: " + str(ret))
        return ret
    log.error(logid + "NO SAMPLES FOUND")
    return list()


@check_run
def sampleslong(config: dict, nocheck: str = None) -> list:  # type: ignore
    """Get samples from config file with condition and sample name

    Parameters
    ----------
    config : dict, optional
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    list
        list of samples found
    """
    logid = scriptname + ".Params_sampleslong: "
    log.debug(logid + f"Check: {nocheck}")
    tosearch = list()
    ret = list()
    for k in sequencing_keysets(config):
        tosearch.append(list(k))
    log.debug(logid + "tosearch: " + str(tosearch))
    for search in tosearch:
        ret.extend(get_samples_from_dir(search, config, nocheck))
    log.debug(logid + str(ret))
    return ret


@check_run
def get_placeholder(config: dict) -> list:
    """Get placeholder from config file

    Parameters
    ----------
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    list
        list of placeholders found
    """
    ret = list()
    if "PH" in (config):
        for x in config["PH"]:
            ret.append(str(x))
    else:
        ret.append("_")
    return ret


@check_run
def get_cutoff_as_string(config: dict, subwork: str, cf: str) -> str:
    """Get cutoff as string from config file

    Parameters
    ----------
    config : dict
        config json file parsed by snakemake.common.configfile
    subwork : str
        workflow part
    cf : str
        cutoff, either 'padj' or 'lfc'

    Returns
    -------
    str
        configured cutoffs or defaults
    """
    logid = scriptname + ".get_cutoff: "
    defaults = {"padj": ".05", "lfc": "1.5"}
    deprecated = {"padj": ["pvalue", "pval"]}
    cutoffs = config[subwork].get("CUTOFFS") or dict()
    cutoff = cutoffs.get(cf)
    if cutoff is None:
        for alias in deprecated.get(cf, []):
            if cutoffs.get(alias) is not None:
                cutoff = cutoffs[alias]
                log.warning(
                    logid
                    + "CUTOFFS key '"
                    + alias
                    + "' in "
                    + str(subwork)
                    + " is deprecated, cutoffs are applied to adjusted p-values, please rename it to '"
                    + cf
                    + "'"
                )
                break
    if cutoff is None:
        if cf not in defaults:
            log.error(logid + "No default cutoff known for " + str(cf))
        cutoff = defaults.get(cf, "1.5")
    cutoff = str(cutoff)
    log.info(logid + "CUTOFFS: " + str(cf) + ":" + cutoff)
    return cutoff


@check_run
def get_summary_dirs(config: dict) -> list:
    """Get summary directories from config file

    Parameters
    ----------
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    list
        list of summary directories
    """
    logid = scriptname + ".get_summary_dirs: "
    ret = list()
    for work, tools in config["WORKFLOWS"].items():
        for tool in tools:
            ret.append(f"{work}/{tool.upper()}")
    log.debug(logid + str(ret))
    return ret


@check_run
def get_summary_files(config: dict) -> list:
    """Get summary files from config file

    Parameters
    ----------
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    list
        list of summary files
    """
    logid = scriptname + ".get_summary_files: "
    ret = list()
    for work, tools in config["WORKFLOWS"].items():
        for tool in tools:
            log.info(logid + "make summary of " + str(work) + " - " + str(tool))
            for f in glob.glob(f"{work}/{tool.upper()}/Sig*"):
                # for f in glob.glob(f"{work}/{tool.upper()}/*"):
                ret.append(f)
    log.debug(logid + str(ret))
    return ret


@check_run
def create_skeleton(runner: str, skeleton: str = None) -> None:
    """Create skeleton directories

    Parameters
    ----------
    runner : str
        workflow part
    skeleton : str, optional
        set to create skeleton directories, by default None
    """
    logid = scriptname + ".Params_create_skeleton: "
    if skeleton:
        for subdir in ["SubSnakes", "RAW", "FASTQ", "LOGS", "TMP", "JOB"]:
            mu.makeoutdir(subdir)
            sys.exit(
                "Skeleton directories created, please add files and rerun without --skeleton option"
            )
    else:
        for subdir in [runner, "LOGS", "TMP", "JOBS"]:
            mu.makeoutdir(subdir)
        if os.path.isfile(os.path.abspath("JOBS" + os.sep + scriptname + ".commands")):
            ts = str(
                datetime.datetime.fromtimestamp(
                    os.path.getmtime(
                        os.path.abspath("JOBS" + os.sep + scriptname + ".commands")
                    )
                ).strftime("%Y%m%d_%H_%M_%S")
            )
            shutil.copy2(
                "JOBS" + os.sep + scriptname + ".commands",
                "JOBS" + os.sep + scriptname + "_" + ts + ".commands",
            )
            open("JOBS" + os.sep + scriptname + ".commands", "w").close()


COUNT_STAGES = ("COUNTING", "DE", "DEU", "DAS", "DTU")


def normalize_count_options(options: dict, quiet: bool = False) -> dict:
    """Normalize the public OPTIONS.QUANT key, folding the legacy OPTIONS.COUNT into it

    Parameters
    ----------
    options : dict
        tool OPTIONS dict, not modified
    quiet : bool, optional
        no warning about the legacy key

    Returns
    -------
    dict
        copy of options with the public QUANT key
    """
    logid = scriptname + ".Params_normalize_count_options: "
    if not mu.dict_inst(options):
        return options
    opts = OrderedDict(options)
    quant_set = bool(str(opts.get("QUANT") or "").strip())
    count_set = bool(str(opts.get("COUNT") or "").strip())
    if count_set and not quant_set:
        opts["QUANT"] = opts["COUNT"]
    elif not quant_set and "QUANT" not in opts and "COUNT" in opts:
        opts["QUANT"] = opts["COUNT"]
    opts.pop("COUNT", None)
    if "COUNT" in options and count_set != quant_set and not quiet:
        used = "OPTIONS.QUANT" if quant_set else "OPTIONS.COUNT"
        log.warning(
            logid
            + "OPTIONS.QUANT is the documented key, OPTIONS.COUNT is the legacy fallback; using "
            + used
        )
    return opts


@check_run
def tool_params(sample: str, runstate: str, config: dict, subconf: dict, tool: str = None) -> dict:  # type: ignore
    """Get tool parameters from config file for a specific sample

    Parameters
    ----------
    sample : str
        sample name
    runstate : str
        part of workflow
    config : dict
        config json file parsed by snakemake.common.configfile
    subconf : dict
        subconfig
    tool : str, optional
        tool name, by default None

    Returns
    -------
    dict
        tool parameters
    """
    logid = scriptname + ".Params_tool_params: "
    log.debug(logid + "Samples: " + str(sample))
    mp = OrderedDict()
    x = sample.split(os.sep)[:-1]
    if runstate is None:
        runstate = runstate_from_sample([sample], config)[0]
    if runstate not in x:
        x.append(runstate)
    log.debug(logid + str([sample, runstate, subconf, x]))
    if "_" in tool:
        tool = tool.split("_")[0]
    mp = (
        mu.sub_dict(config[subconf], x)[tool]
        if tool
        else mu.sub_dict(config[subconf], x)
    )
    if tool and subconf in COUNT_STAGES and mu.dict_inst(mp) and "OPTIONS" in mp:
        mp = OrderedDict(mp)
        mp["OPTIONS"] = normalize_count_options(mp["OPTIONS"])
    log.debug(logid + "DONE: " + str(mp))
    return mp


@check_run
def setting_per_sample(sample: str, runstate: str, config: dict, setting: str, subconf: str = None) -> str:  # type: ignore
    """Set parameters per sample

    Parameters
    ----------
    sample : str
        sample name
    runstate : str
        condition tree part
    config : dict
        config json file parsed by snakemake.common.configfile
    setting : str
        workflow part
    subconf : str, optional
        subconfig, by default None

    Returns
    -------
    str
        setting per sample
    """
    logid = scriptname + ".Params_setting_per_sample: "
    log.debug(logid + "Samples: " + str(sample))
    sets = None
    x = sample.split(os.sep)[2:-1]
    if runstate is None:
        runstate = runstate_from_sample([sample], config)[0]
    if runstate not in x:
        x.append(runstate)
    subsetting = mu.sub_dict(config["SETTINGS"], x).get(setting)

    if setting == "ANNOTATION":  # Special case is annotation
        subsetting = subsetting.get(
            "GTF", subsetting.get("GFF")
        )  # by default GTF format will be used

    if subconf:  # check specific setting for workflow part
        subset = (
            config[subconf].get(setting)
            if config[subconf].get(setting)
            else mu.sub_dict(config[subconf], x).get(setting)
        )

    # Define which final setting is returned
    sets = subset if subset else setting

    return sets


@check_run
def get_reps(samples: list, config: dict, analysis: str, process: str = "smk") -> str:
    """get reps from samples

    Parameters
    ----------
    samples : list
        samples
    config : dict
        config json file parsed by snakemake.common.configfile
    analysis : str
        workflow part
    process : str, optional
        snakemake or nextflow process, by default "smk"

    Returns
    -------
    str
        condition string for differential analysis per sample
    """
    logid = scriptname + ".Params_get_reps: "
    log.debug(logid + "Samples: " + str(samples))
    ret = defaultdict(list)
    for sample in samples:
        if process == "smk":
            checkid = sample.split(os.sep)[4]
            scond = (
                sample.split(os.sep)[4:-1]
                if config["SETTINGS"].get(checkid, False)
                else sample.split(os.sep)[3:-1]
            )
        else:
            scond = sample.split(os.sep)[:-1]
        log.debug(logid + "WORKING ON: " + str(sample) + " CONDITION: " + str(scond))
        partconf = mu.sub_dict(config["SETTINGS"], scond)
        log.debug(logid + "CONF: " + str(partconf))

        Ex = config[analysis].get("EXCLUDE")
        if Ex and sample.split(os.sep)[-1] in Ex:
            continue
        if process == "smk":
            ret["reps"].append(sample)
        else:
            ret["reps"].append(os.path.basename(sample))
        wcfile = (
            sample.split(os.sep)[-1]
            .replace("_mapped_sorted_unique.counts.gz", "")
            .replace("_mapped_sorted_unique_dedup.counts.gz", "")
        )
        idx = partconf["SAMPLES"].index(wcfile)
        scond.append(sample.split(os.sep)[-1])
        ret["pairs"].append(checkpaired_rep([str.join(os.sep, scond)], config))
        ret["conds"].append(partconf["GROUPS"][idx])
        if (
            "BATCHES" in partconf
            and len(partconf["BATCHES"]) >= idx + 1
            and str(partconf["BATCHES"][idx]) != ""
        ):
            ret["batches"].append(str(partconf["BATCHES"][idx]).replace(",", "_"))
        else:
            ret["batches"].append("1")
        if (
            "TYPES" in partconf
            and len(partconf["TYPES"]) >= idx + 1
            and str(partconf["TYPES"][idx]) != ""
        ):
            ret["types"].append(str(partconf["TYPES"][idx]).replace(",", "_"))
        else:
            ret["types"].append("std")

    rets = "-r " + str.join(",", ret["reps"])
    rets += " -c " + str.join(",", ret["conds"])
    rets += " -t " + str.join(",", ret["types"])
    rets += " -b " + str.join(",", ret["batches"])
    rets += " --paired " + str.join(",", ret["pairs"]) if "pairs" in ret else ""

    log.debug(logid + "RETURN: " + str(rets))
    return rets


@check_run
def get_reps_file(
    samples: list, config: dict, analysis: str, process: str = "smk"
) -> str:
    """get reps from samples and write to file

    Parameters
    ----------
    samples : list
        samples
    config : dict
        config
    analysis : str
        workflow part
    process : str, optional
        , by default "smk"
        snakemake or nextflow process
    Returns
    -------
    str
        condition string for differential analysis per sample in file
    """
    argstr = get_reps(samples, config, analysis, process)
    toks = argstr.split()
    lines = []
    for i in range(0, len(toks), 2):
        lines.append(toks[i] + "=" + toks[i + 1])
    content = "\n".join(lines) + "\n"
    fn = os.path.join(
        "TMP", "reps_" + analysis + "_" + get_dict_hash({"c": content}) + ".args"
    )
    if not os.path.exists(fn):
        makeoutdir("TMP")
        with open(fn + "." + str(os.getpid()), "w") as fh:
            fh.write(content)
        os.replace(fn + "." + str(os.getpid()), fn)
    return "@" + fn


# a count file of the DE, DEU and DAS templates: <sample>_mapped_sorted_unique.counts.gz,
# with DEDUP in the run <sample>_mapped_sorted_unique_dedup.counts.gz
COUNT_FILE_SUFFIX = re.compile(r"_mapped_sorted_unique(_dedup)?\.counts\.gz$")


def _diego_sample(countfile: str) -> str:
    """name of the sample of a count file, a file of another name is an error"""
    sample, found = COUNT_FILE_SUFFIX.subn("", os.path.basename(countfile))
    if not found:
        raise ValueError(
            f"DIEGO: {countfile} is not the count file of a sample, its name has to end "
            "with _mapped_sorted_unique.counts.gz or _mapped_sorted_unique_dedup.counts.gz"
        )
    return sample


def get_diego_samples(samples: list, config: dict, analysis: str) -> str:
    """samples for diego analysis

    One row per count file: the name of the sample in the table of DIEGO (the
    last directories of the file and the sample, joined by '-') and the file.
    The names are those of get_diego_groups, with and without DEDUP in the run.

    Parameters
    ----------
    samples : list
        count files of the samples
    config : dict
        config json file parsed by snakemake.common.configfile
    analysis : str
        workflow part

    Returns
    -------
    str
        samples for diego analysis

    Raises
    ------
    ValueError
        a file is not the count file of a sample; as a parameter of a rule the
        function is called before any job, the workflow ends with the message
    """
    logid = scriptname + ".Params_get_diego_samples: "
    log.debug(logid + "Samples: " + str(samples))
    ret = defaultdict(list)
    for sample in samples:
        scond = sample.split(os.sep)[4:-1]
        log.debug(logid + "WORKING ON: " + str(sample) + " CONDITION: " + str(scond))
        wcfile = str.join("-", sample.split(os.sep)[-4:-1] + [_diego_sample(sample)])
        ret[wcfile].append(sample)

    log.debug(logid + "RETURN: " + str(ret))

    slist = ""
    for key, val in ret.items():
        slist += str(key) + "\t"
        slist += "\t".join(val)
        slist += os.linesep

        log.debug(logid + "RETURN: " + str(slist))
    return slist


def get_diego_groups(samples: list, config: dict, analysis: str) -> str:
    """get diego groups

    One row per group of SETTINGS.GROUPS with the names of its samples as
    get_diego_samples writes them, with and without DEDUP in the run.

    Parameters
    ----------
    samples : list
        count files of the samples
    config : dict
        config json file parsed by snakemake.common.configfile
    analysis : str
        workflow part

    Returns
    -------
    str
        groups for diego analysis

    Raises
    ------
    ValueError
        a count file belongs to no sample of its condition, or GROUPS of the
        condition has no entry for the sample; as a parameter of a rule the
        function is called before any job, the workflow ends with the message
    """
    logid = scriptname + ".Params_get_diego_groups: "
    log.debug(logid + "Samples: " + str(samples))
    ret = defaultdict(list)
    for sample in samples:
        scond = sample.split(os.sep)[4:-1]
        log.debug(logid + "WORKING ON: " + str(sample) + " CONDITION: " + str(scond))
        partconf = mu.sub_dict(config["SETTINGS"], scond)
        log.debug(logid + "CONF: " + str(partconf))
        checkfile = _diego_sample(sample)
        wcfile = str.join("-", sample.split(os.sep)[-4:-1] + [checkfile])
        names = partconf.get("SAMPLES") or []
        if checkfile not in names:
            raise ValueError(
                f"DIEGO: '{checkfile}' of the count file {sample} is no sample of the "
                f"condition {str.join('/', scond)} (SAMPLES: {str.join(', ', names)})"
            )
        groups = partconf.get("GROUPS") or []
        idx = names.index(checkfile)
        if idx >= len(groups):
            raise ValueError(
                f"DIEGO: the sample '{checkfile}' of the condition {str.join('/', scond)} "
                f"has no group (entries of SAMPLES: {len(names)}, of GROUPS: {len(groups)})"
            )
        ret[groups[idx]].append(wcfile)

    slist = ""
    for key, val in ret.items():
        slist += str(key) + "\t"
        slist += "\t".join(val)
        slist += os.linesep
    log.debug(logid + "RETURN: " + str(slist))
    return slist


@check_run
def env_bin_from_config2(samples: list, config: dict, subconf: str) -> tuple:
    """get env and bin from config

    Parameters
    ----------
    samples : list
        samples
    config : dict
        config json file parsed by snakemake.common.configfile
    subconf : str
        part of config

    Returns
    -------
    tuple
        env and bin for workflow part and tool
    """
    logid = scriptname + ".Params_env_bin_from_config2: "
    for s in samples:
        log.debug(logid + "S: " + str(s))
        log.debug(logid + "C: " + str(conditiononly(s, config)))
        check = conditiononly(s, config)

        for k in mu.get_from_dict(config[subconf], check):
            if "BIN" in k:
                mb = k["BIN"]
            else:
                mb = ""
            if "ENV" in k:
                me = k["ENV"]
            else:
                me = ""
        log.debug(logid + str([str(mb), str(me)]))
    return mb, me


@check_run
def env_bin_from_config(config: dict, subconf: str) -> tuple:
    """env and bin from config

    Parameters
    ----------
    config : dict
        config json file parsed by snakemake.common.configfile
    subconf : str
        workflow part

    Returns
    -------
    tuple
        env and bin for workflow part and tool
    """
    logid = scriptname + ".Params_env_bin_from_config: "
    envkey = subconf + "ENV"
    binkey = subconf + "BIN"
    me = config[envkey]
    mb = config[binkey]
    log.debug(logid + str([str(mb), str(me)]))
    return mb, me


@check_run
def sample_from_path(path: str) -> str:
    """sample from path

    Parameters
    ----------
    path : str
        path to sample in workdir

    Returns
    -------
    str
        sample name
    """
    ret = str(os.path.join(os.path.split(str(path))[-1]))
    return ret


def sample_from_wildcard(sample: str, samples: list) -> str:
    """Resolve a wildcard sample identifier to the matching entry of samples.

    Parameters
    ----------
    sample : str
        sample or condition qualified sample name taken from a wildcard
    samples : list
        sample names as returned by sampleslong

    Returns
    -------
    str
        the entry of samples that names exactly this sample
    """
    wanted = str(sample)
    candidates = list(dict.fromkeys(str(x) for x in samples))
    if os.sep in wanted:
        if wanted in candidates:
            return wanted
        raise ValueError(
            "sample " + wanted + " not found in configured samples " + str(samples)
        )
    matches = [x for x in candidates if os.path.basename(x) == wanted]
    if not matches:
        raise ValueError(
            "sample " + wanted + " not found in configured samples " + str(samples)
        )
    if len(matches) > 1:
        raise ValueError(
            "sample "
            + wanted
            + " is ambiguous, candidates: "
            + ", ".join(matches)
            + "; use a condition qualified sample ID"
        )
    return matches[0]


@check_run
def runstate_from_sample(sample: list, config: dict) -> list:
    """all runstates for sample in config

    Parameters
    ----------
    sample : str
        sample name
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    list
        all runstates for sample
    """
    logid = scriptname + ".Params_runstate_from_sample: "
    ret = list()
    for s in sample:
        if len(s.split(os.sep)) < 2:
            s = samplecond(s, config)
        if len(mu.get_from_dict(config["SETTINGS"], s.split(os.sep))) < 1:
            s = os.path.dirname(s)
            n = s.split(os.sep)[-1]
        log.debug(logid + "SAMPLE: " + s)
        try:
            c = mu.get_from_dict(config["SETTINGS"], s.split(os.sep))[0]
        except (KeyError, IndexError, TypeError):
            c = None
        log.debug(logid + "SETTINGS: " + str(c))
        if mu.dict_inst(c):
            if not c.get("SAMPLES"):
                for k, v in c.items():
                    log.debug(
                        logid + "k: " + str(k) + ", v: " + str(v) + " c: " + str(c)
                    )
                    if mu.dict_inst(v) and v.get("SAMPLES"):
                        if k not in ret:
                            ret.append(k)
            else:
                log.debug(logid + "c: " + str(c))
                ret.extend(s.split(os.sep))
        else:
            log.debug(logid + "c: " + str(c) + ", k: " + str(s.split(os.sep)[-1]))
            k = s.split(os.sep)[-1]
            ret.append(k)
    log.debug(logid + "RETURN: " + str(ret))
    return ret


@check_run
def samplecond(sample: str, config: dict) -> list:
    """condition for sample based on config

    Parameters
    ----------
    sample : str
        sample name
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    list
        condition for sample
    """
    logid = scriptname + ".Params_samplecond: "
    ret = list()
    for s in sample:
        log.debug(logid + str(s))
        s = s.replace(".fastq.gz", "")
        check = s.split(os.sep)
        checkdir = check[:-1]
        sname = check[-1]
        tmplist = checkdir
        log.debug(logid + "CHECK: " + str(checkdir))
        for r in runstate_from_sample([s], config):
            if r not in tmplist:
                tmp = check[:-1]
                tmp.append(r)
                if sname in mu.get_from_dict(config["SETTINGS"], tmp)[0].get("SAMPLES"):
                    tmplist.append(r)
        log.debug(logid + "TMPLIST: " + str(tmplist))
        paired = checkpaired([s], config)
        if any(p in paired for p in ["paired", "singlecell"]):
            s = re.sub(r"_[r|R|][1|2]\.", "", s)
        r = os.sep.join(tmplist)
        if r not in s:
            ret.append(os.sep.join([r, os.path.basename(s)]))
        else:
            ret.append(os.sep.join([os.path.dirname(s), os.path.basename(s)]))
    log.debug(logid + "RETURN: " + str(ret))
    return ret


@check_run
def conditiononly(sample: str, config: dict) -> list:
    """only condition for sample

    Parameters
    ----------
    sample : str
        sample name
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    list
        only condition for sample
    """
    logid = scriptname + ".Params_conditiononly: "
    ret = list()
    check = sample.split(os.sep)
    checkdir = check[:-1]
    sname = check[-1]
    ret.extend(checkdir)
    log.debug(logid + "CHECK: " + str(checkdir))
    for r in runstate_from_sample([sample], config):
        log.debug(logid + "runstate " + str(r))
        if r not in ret:
            tmp = list()
            tmp.extend(
                ret
            )  # this will take only the first occurence of sample in settings, should anyways never happen to have the same sample in different subsettings with differing pairedness
            tmp.append(r)
            log.debug(logid + "tmp: " + str(tmp))
            if len(
                mu.get_from_dict(config["SETTINGS"], tmp)
            ) > 0 and sname in mu.get_from_dict(config["SETTINGS"], tmp)[0].get(
                "SAMPLES"
            ):
                ret.append(r)
    log.debug(logid + "ret: " + str(ret))
    return ret


@check_run
def checkpaired(sample: list, config: dict) -> str:
    """check if sample is paired

    Parameters
    ----------
    sample : list
        samples
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    str
        pairedness of sample
    """
    logid = scriptname + ".Params_checkpaired: "
    paired = ""
    for s in sample:
        log.debug(logid + "SAMPLE: " + str(s))
        check = conditiononly(s, config)
        log.debug(logid + "CHECK: " + str(check))
        p = mu.sub_dict(config["SETTINGS"], check)
        if p:
            paired = p.get("SEQUENCING")
            paired = paired.split(",")[0] if "," in paired else paired
        else:
            return None
        # Per sample paired, not implemented yet
        # pairedlist = p.get('SEQUENCING')
        # samplelist = p.get('SAMPLES')
        # x = samplelist.index(s.split(os.sep)[-1])
        # paired = pairedlist[x]
    log.debug(logid + "SEQUENCING: " + str(paired))
    return paired


@check_run
def checkpaired_rep(sample: list, config: dict) -> str:
    """check replicates for pairedness

    Parameters
    ----------
    sample : list
        samples
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    str
        pairedness of replicates
    """
    logid = scriptname + ".Params_checkpaired_rep: "
    log.debug(logid + "SAMPLE: " + str(sample))
    ret = list()
    for s in sample:
        check = conditiononly(s, config)
        p = mu.sub_dict(config["SETTINGS"], check)
        paired = p.get("SEQUENCING")
        # Per sample paired, not implemented yet
        # pairedlist = p.get('SEQUENCING')
        # samplelist = p.get('SAMPLES')
        # x = samplelist.index(s.split(os.sep)[-1])
        # paired = pairedlist[x]
        ret.append(str(paired).replace(",", "_"))
    log.debug(logid + "PAIRED: " + str(ret))
    return str.join(",", ret)


@check_run
def checkstranded(sample: list, config: dict) -> str:
    """check strandedness of sample

    Parameters
    ----------
    sample : list
        samples
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    str
        strandedness of sample
    """
    logid = scriptname + ".Params_checkstranded: "
    ret = list()
    stranded = ""
    for s in sample:
        check = conditiononly(s, config)
        log.debug(logid + "check: " + str(check))
        p = mu.sub_dict(config["SETTINGS"], check)
        log.debug(logid + "P: " + str(p))
        paired = p.get("SEQUENCING")
        # Per sample paired, not implemented yet
        # pairedlist = p.get('SEQUENCING')
        # samplelist = p.get('SAMPLES')
        # x = samplelist.index(s.split(os.sep)[-1])
        # paired = pairedlist[x]
        stranded = (
            paired.split(",")[1]
            if len(paired.split(",")) > 1 and paired.split(",")[1] != "unstranded"
            else ""
        )
    log.debug(logid + "STRANDEDNESS: " + str(stranded))
    return stranded


def resolve_sequencing(seqval: str, default_paired: str, default_stranded: str):
    """Resolve a per-workflow-step SEQUENCING override (e.g. 'single,rf') into
    a (paired, stranded) tuple, falling back to the given defaults (usually
    the global SETTINGS.SEQUENCING derived values, or the resolved MAPPING
    values for steps downstream of MAPPING) when the step itself does not
    define its own override. This allows e.g. a quantseq MAPPING step to run
    in 'single' mode while TRIMMING/DEDUP still see the global 'paired' mode
    needed for UMI extraction from read2.

    Parameters
    ----------
    seqval : str
        SEQUENCING value configured for the step, e.g. 'single,rf', or falsy
        if not configured for this step.
    default_paired : str
        paired value to fall back to when seqval is not set.
    default_stranded : str
        stranded value to fall back to when seqval is not set.

    Returns
    -------
    tuple(str, str)
        (paired, stranded), stranded is '' for no strand, also when the value
        of the step spells it out as 'unstranded' (as checkstranded does for
        SETTINGS)
    """
    if seqval and seqval != "":
        parts = str(seqval).split(",")
        stranded = parts[1] if len(parts) > 1 else ""
        return parts[0], "" if stranded == "unstranded" else stranded
    return default_paired, default_stranded


def step_sequencing(config: dict, step: str, condition, toolenv):
    """SEQUENCING value configured for a workflow step, None if there is none

    One lookup for every step and both engines: the tool level value (inside the
    tool's own dict) wins over the condition level one, which wins over the step
    level one. The caller falls back to ``resolve_sequencing`` defaults (the
    resolved MAPPING value for steps downstream of MAPPING, the global SETTINGS
    value otherwise) when None is returned.

    Parameters
    ----------
    config : dict
        config with a section for ``step``
    step : str
        workflow step, e.g. 'PEAKS'
    condition : list or tuple
        keys of the condition, e.g. the SETUP of the sample set
    toolenv : str or None
        tool of the step, None if unknown
    """
    sconf = config.get(step)
    if not mu.dict_inst(sconf):
        return None
    cconf = mu.sub_dict(sconf, condition)
    cconf = cconf if mu.dict_inst(cconf) else {}
    tool = cconf.get(toolenv) if toolenv else None
    tool = tool if mu.dict_inst(tool) else {}
    return (
        tool.get("SEQUENCING")
        or cconf.get("SEQUENCING")
        or sconf.get("SEQUENCING")
        or None
    )


def mapping_sequencing(config: dict, condition, mapper=None):
    """SEQUENCING value of MAPPING for a condition of the main config, None if none

    Carried into the sub-config of steps downstream of MAPPING (key
    ``MAPPING_SEQUENCING``), which do not contain the MAPPING section. The main
    config has no MAPPINGENV, so the mapper of the combination the sub-config is
    generated for is passed in. Without it the tool is taken from MAPPING.TOOLS or
    the condition level ENV; the tool level values are only used if they all agree,
    else the condition/step level value is carried and a warning is logged.
    """
    mconf = config.get("MAPPING")
    if not mu.dict_inst(mconf):
        return None
    if mapper:
        return step_sequencing(config, "MAPPING", condition, mapper)
    tools = mconf.get("TOOLS")
    candidates = set(tools if mu.dict_inst(tools) else {})
    cconf = mu.sub_dict(mconf, condition)
    if mu.dict_inst(cconf) and isinstance(cconf.get("ENV"), str):
        candidates.add(cconf["ENV"])
    values = {step_sequencing(config, "MAPPING", condition, t) for t in candidates}
    if len(values) == 1:
        return values.pop()
    fallback = step_sequencing(config, "MAPPING", condition, None)
    if len(values) > 1:
        log.warning(
            "MAPPING tools "
            + str(sorted(candidates))
            + " define different SEQUENCING for "
            + str(condition)
            + " and the mapper of the post-processing run is unknown, using "
            + str(fallback)
        )
    return fallback


def carried_mapping_sequencing(config: dict, condition):
    """MAPPING SEQUENCING carried into a post sub-config for this condition

    ``MAPPING_SEQUENCING`` is nested by condition like the step sections, so the
    sub-configs of several conditions merge. None if the condition has no entry.
    """
    node = config.get("MAPPING_SEQUENCING")
    for key in condition:
        if not mu.dict_inst(node):
            break
        node = node.get(key)
    return node if isinstance(node, str) and node else None


UNIQUEPAIRS_VALUES = ("on", "off")


def _uniquepairs_value(value, where: str) -> str:
    """UNIQUEPAIRS value as read at ``where``, a ConfigError if it is neither on nor off"""
    if not isinstance(value, str) or value not in UNIQUEPAIRS_VALUES:
        raise mu.ConfigError(
            f'{where} has to be "on" or "off", got {type(value).__name__}: {value!r}'
        )
    return value


def mapping_uniquepairs(config: dict, condition) -> str:
    """UNIQUEPAIRS of MAPPING for a condition, ``on`` without the key

    Paired-end data: with ``on`` the unique BAM holds complete pairs only, a
    pair is unique only when both mates are. With ``off`` every mate is decided
    on its own, as up to 1.6.3, and a mate can be left without its partner.
    Single-end data is not touched by the key.

    Read like ``BLACKLIST`` of PEAKS: ``MAPPING.UNIQUEPAIRS`` at the step level,
    the value at the level of the condition wins (the deepest level in a nested
    condition tree). In the sub-config of a MAPPING run the value resolved for
    its condition sits at the step level, written by create_subworkflow.

    Parameters
    ----------
    config : dict
        config with a MAPPING section
    condition : list or tuple
        keys of the condition

    Returns
    -------
    str
        on or off

    Raises
    ------
    ConfigError
        if the value that applies is neither "on" nor "off"
    """
    mconf = config.get("MAPPING")
    if not mu.dict_inst(mconf):
        return "on"
    value, where = mconf.get("UNIQUEPAIRS"), "MAPPING.UNIQUEPAIRS"
    node = mconf
    for i, k in enumerate(condition):
        node = node.get(k) if mu.dict_inst(node) else None
        if not mu.dict_inst(node):
            break
        if node.get("UNIQUEPAIRS") is not None:
            value = node["UNIQUEPAIRS"]
            where = "MAPPING." + ".".join(str(x) for x in condition[: i + 1]) + ".UNIQUEPAIRS"
    if value is None:
        return "on"
    return _uniquepairs_value(value, where)


def check_mapping_options(config: dict) -> None:
    """validate UNIQUEPAIRS of MAPPING at startup

    The key is read when the MAPPING sub-workflow is generated. Here the whole
    config is checked, so that a wrong value or a key at a level where nothing
    reads it stops MONSDA before any step runs.

    Parameters
    ----------
    config : dict
        the whole config

    Raises
    ------
    ConfigError
        for a value that is neither "on" nor "off", and for UNIQUEPAIRS below
        the level of a condition (in a tool entry or its OPTIONS)
    """
    logid = scriptname + ".Params_check_mapping_options: "
    mconf = config.get("MAPPING")
    if not mu.dict_inst(mconf):
        return
    settings = config.get("SETTINGS")
    conditions = (
        [tuple(x) for x in mu.keysets_from_dict(settings, "SAMPLES")]
        if mu.dict_inst(settings)
        else []
    )
    levels = {c[:i] for c in conditions for i in range(len(c) + 1)} | {()}

    def walk(node, path):
        found = []
        for k, v in node.items():
            if k == "UNIQUEPAIRS":
                found.append(path)
            elif mu.dict_inst(v):
                found.extend(walk(v, path + (str(k),)))
        return found

    try:
        misplaced = []
        for path in walk(mconf, ()):
            where = ".".join(("MAPPING",) + path + ("UNIQUEPAIRS",))
            if path not in levels:
                misplaced.append(where)
                continue
            node = mconf
            for k in path:
                node = node[k]
            _uniquepairs_value(node["UNIQUEPAIRS"], where)
        if misplaced:
            raise mu.ConfigError(
                ", ".join(sorted(misplaced))
                + ": UNIQUEPAIRS is not read there, it belongs to the level of a "
                "condition (MAPPING.<condition>.UNIQUEPAIRS) or of the step "
                "(MAPPING.UNIQUEPAIRS)"
            )
    except mu.ConfigError as err:
        log.error(logid + str(err))
        raise


# Binary names that are known to be wrong, {tool: {wrong: right}}: the env of the
# tool has no such program and the run stops with "command not found" in the
# first rule that calls it. The config templates up to 1.6.3 named bwa2-mem for
# bwa2. A table of known mistakes, not a check of the binaries of the envs.
WRONG_BINARIES = {"bwa2": {"bwa2-mem": "bwa-mem2"}}


def check_tool_binaries(config: dict) -> None:
    """a binary name in TOOLS that is known to be wrong stops MONSDA at startup

    TOOLS of a step maps a tool to the binary the templates call. Only the
    names of WRONG_BINARIES are looked for, in the steps WORKFLOWS lists: the
    first word of the value is compared, arguments behind it are kept in the
    replacement the message gives.

    Parameters
    ----------
    config : dict
        the whole config

    Raises
    ------
    ConfigError
        for a binary of WRONG_BINARIES, the message gives the entry to write
    """
    logid = scriptname + ".Params_check_tool_binaries: "
    problems = list()
    for step in [x.strip() for x in str(config.get("WORKFLOWS", "")).split(",")]:
        section = config.get(step)
        tools = section.get("TOOLS") if mu.dict_inst(section) else None
        if not mu.dict_inst(tools):
            continue
        for tool, binary in tools.items():
            words = str(binary).split()
            right = WRONG_BINARIES.get(str(tool), dict()).get(words[0]) if words else None
            if right:
                problems.append(
                    f'{step}.TOOLS has "{tool}": "{binary}", but the environment of '
                    f"{tool} has no program {words[0]}, the run would stop with "
                    f'"command not found". Please write "{tool}": '
                    f'"{" ".join([right] + words[1:])}"'
                )
    if problems:
        msg = "; ".join(problems)
        log.error(logid + msg)
        raise mu.ConfigError(msg)


# --------------------------------------------------------------------------- #
# Analysis sets: SET in SETTINGS groups the conditions that are analysed together
# --------------------------------------------------------------------------- #

# The key in SETTINGS, at the level of an ID or of a condition
SET_KEY = "SET"
# The key of the set in a sub-config. SETS and SET are taken in the templates and
# the Nextflow parameters, where they mean the first condition
SET_CONFIG_KEY = "ANALYSISSET"
# The conditions without SET in the sub-config of the run of a set: they are part of the
# runs of several sets (TRACKS of a condition that only holds controls, see step_sets)
SHARED_CONFIG_KEY = "SHAREDCONDITIONS"
# letters, digits and '-': '_' separates the fields of sub-workflow and result file names
SET_NAME = re.compile(r"^[A-Za-z0-9][A-Za-z0-9-]*$")
# post-processing steps that are generated across conditions, one sub-workflow per set
SET_STEPS = POST_STEPS
# steps that are adapted to analysis sets and were run with them. DE only on
# consensus peaks, see _set_step_verified
SET_VERIFIED_STEPS = ("PEAKS", "TRACKS")
# steps whose templates read the annotation of the first condition for all of them
SET_ANNOTATION_STEPS = ("PEAKS", "COUNTING", "DE", "DEU", "DAS", "DTU", "CIRCS", "FUSIONS")
# levels of the section of a step in the order header.smk reads REFERENCE and
# ANNOTATION from them, see step_reference
_REFERENCE_LEVELS = {
    "PEAKS": ("condition", "tool", "step"),
    "CIRCS": ("condition", "tool", "step"),
    "FUSIONS": ("condition", "tool", "step"),
}
_REFERENCE_LEVELS_DEFAULT = ("tool", "condition", "step")
# What of SEQUENCING the tools of a post-processing step take once for all
# conditions of a run, as (parts, source) per tool. "step" is the value the step
# resolves (step_layout: SEQUENCING of the step, of MAPPING, of SETTINGS),
# "settings" the one of SETTINGS alone (the variables paired and stranded of the
# header, a SEQUENCING of the step or of MAPPING does not change them). A tool
# that is not listed takes both parts from the step (TRACKS: ucsc picks its
# rule by strandedness and flips an rf library by mate). The MACS tools of
# PEAKS resolve the layout per sample and are never compared. See
# _layout_reads for what depends on the options of a tool.
_LAYOUT_BOTH = ("paired", "stranded")
_LAYOUT_DEFAULT = ((_LAYOUT_BOTH, "step"),)
_LAYOUT_PARTS = {
    "PEAKS": {
        # pairedness is not read, strandedness picks the rule that makes the BED
        "piranha": ((("stranded",), "settings"),),
        "peaks": ((("stranded",), "settings"),),
        "scyphy": ((("stranded",), "settings"),),
    },
    "COUNTING": {
        # featureCounts with the layout of the step, the FASTQ counts with the
        # one of SETTINGS
        "countreads": ((_LAYOUT_BOTH, "step"), (("paired",), "settings")),
        "salmon": ((_LAYOUT_BOTH, "settings"),),
        "kallisto": ((_LAYOUT_BOTH, "settings"),),
        "simpleaf": ((("paired",), "settings"),),
        "oarfish": (),
    },
    "CIRCS": {"ciri2": ()},
    # in FASTQ mode, nothing in junction mode
    "FUSIONS": {"starfusion": ((("paired",), "settings"),)},
}
# strandedness with which ucsc reads the pairedness (the reads are flipped by mate)
_LAYOUT_RF = ("rf", "ISR")


def condition_set(config: dict, condition) -> Optional[str]:
    """analysis set of a condition

    ``SET`` of the deepest level of the condition path in SETTINGS that has the
    key: a ``SET`` at the level of an ID holds for all conditions below it, the
    one of a condition wins.

    Parameters
    ----------
    config : dict
        the whole config
    condition : list or tuple
        keys of the condition

    Returns
    -------
    str or None
        name of the set, None for a condition without one

    Raises
    ------
    ConfigError
        if the value is no string or holds anything but letters, digits and
        ``-``. Nothing is converted: ``"SET": 1`` is not the set ``1``
    """
    node = config.get("SETTINGS")
    path, name, where = list(), None, None
    for key in condition:
        node = node.get(key) if mu.dict_inst(node) else None
        if not mu.dict_inst(node):
            break
        path.append(str(key))
        if SET_KEY in node:
            name, where = node[SET_KEY], ".".join(["SETTINGS"] + path + [SET_KEY])
    if where is None:
        return None
    # fullmatch: with match, $ also matches before a newline at the end of the name
    if not isinstance(name, str) or not SET_NAME.fullmatch(name):
        msg = (
            f"{where} is {name!r}: the name of an analysis set has to be a string "
            + "of letters, digits and '-' that starts with a letter or a digit"
        )
        log.error(scriptname + ".Params_condition_set: " + msg)
        raise mu.ConfigError(msg)
    return name


def check_set_names(config: dict, conditions: list = None) -> dict:
    """analysis set of every condition, with the checks of the names

    Parameters
    ----------
    config : dict
        the whole config
    conditions : list, optional
        the conditions, by default all conditions with read data

    Returns
    -------
    dict
        {condition as tuple: name of its set or None}, in the order of the conditions

    Raises
    ------
    ConfigError
        for a name that is no valid one (condition_set), for ``SET`` as a key of
        SETTINGS itself and for two names that differ only in case (they would
        be one directory on a file system that ignores case)
    """
    logid = scriptname + ".Params_check_set_names: "
    settings = config.get("SETTINGS")
    if not mu.dict_inst(settings):
        return dict()
    msg = None
    if SET_KEY in settings:
        msg = (
            f"SETTINGS.{SET_KEY} is not read: the analysis set is a key of an ID "
            + f"or of a condition (SETTINGS.<ID>.{SET_KEY}, "
            + f"SETTINGS.<ID>.<condition>.{SET_KEY})"
        )
    names = dict()
    if not msg:
        if conditions is None:
            conditions = sequencing_keysets(config)
        for condition in conditions:
            names[tuple(condition)] = condition_set(config, condition)
        spelled = defaultdict(list)
        for name in dict.fromkeys(x for x in names.values() if x is not None):
            spelled[name.lower()].append(name)
        clash = [" and ".join(v) for v in spelled.values() if len(v) > 1]
        if clash:
            # no "SETTINGS: " in front: MONSDA stops with "SETTINGS invalid: <message>"
            msg = (
                f"the analysis sets {'; '.join(clash)} differ only in case, "
                + "please give them one spelling or different names"
            )
    if msg:
        log.error(logid + msg)
        raise mu.ConfigError(msg)
    return names


def has_sets(config: dict) -> bool:
    """True if a condition of the config has an analysis set"""
    return any(x is not None for x in check_set_names(config).values())


def _step_has_entry(config: dict, step: str, condition) -> bool:
    """True if the condition has an entry in the section of the step"""
    section = config.get(step)
    return bool(mu.dict_inst(section)) and len(
        mu.get_from_dict(section, list(condition))
    ) > 0


def _set_label(name, capital: bool = False) -> str:
    """how a message names a set, the conditions of a config without SET are one run"""
    if name is None:
        label = "the conditions without SET (they are analysed together)"
    else:
        label = f"the analysis set '{name}'"
    return label[0].upper() + label[1:] if capital else label


def step_sets(config: dict, step: str, conditions: list = None) -> dict:
    """the conditions that take part in a post-processing step, by analysis set

    A condition takes part if it has an entry in the section of the step. One
    without an entry is in no set, whatever its ``SET``: it is never a
    sub-workflow of its own, its samples can be controls (PEAKS).

    PEAKS: a condition without ``SET`` that only holds controls of the IP
    samples of other conditions (control_only_conditions) is in no set either,
    also with an entry in PEAKS. The entry gives its controls their own FILTER
    (peak_control_filters), every set filters its copy of them.

    TRACKS: such a condition with an entry in TRACKS is one of the conditions
    of every set that uses one of its samples as a control
    (control_condition_sets), so its tracks are listed in the hub of each of
    these sets. It is the only case of a condition in more than one set. A
    condition that no set of the step uses stays without a set, which is the
    error below.

    Parameters
    ----------
    config : dict
        the whole config
    step : str
        post-processing step
    conditions : list, optional
        the conditions, by default all conditions with read data

    Returns
    -------
    dict
        {name of the set: conditions as lists}, sets and conditions in the order
        of the conditions. One entry with the key None for a step in which no
        condition with a ``SET`` takes part

    Raises
    ------
    ConfigError
        if some of the conditions that take part have a ``SET`` and others have
        none, naming them, and for what check_set_names finds
    """
    if conditions is None:
        conditions = sequencing_keysets(config)
    conditions = [list(x) for x in conditions]
    names = check_set_names(config, conditions)
    groups = dict()
    for condition in conditions:
        if _step_has_entry(config, step, condition):
            groups.setdefault(names[tuple(condition)], list()).append(condition)
    only, others, unresolved = list(), dict(), None
    if step in ("PEAKS", "TRACKS") and None in groups and len(groups) > 1:
        only, others, unresolved = _control_only(config)
        left = list()
        used = control_condition_sets(config) if step == "TRACKS" else dict()
        for condition in groups.pop(None):
            if condition not in only:
                left.append(condition)
            elif step == "TRACKS":
                using = [x for x in used.get(tuple(condition), ()) if x in groups]
                for name in using:
                    groups[name].append(condition)
                if not using:
                    left.append(condition)
        if left:
            groups[None] = left
    if None in groups and len(groups) > 1:
        without = ", ".join(os.sep.join(x) for x in groups[None])
        having = ", ".join(
            f"{os.sep.join(c)} ({name})"
            for name, conds in groups.items()
            if name is not None
            for c in conds
        )
        msg = (
            f"{step}: the condition(s) {without} have no SET in SETTINGS, the "
            + f"condition(s) {having} have one. The conditions that take part in "
            + "a step (have an entry for it) need a SET either all or none: "
            + f"conditions without one would be analysed as one more run of {step}"
            + ". Please give them a SET, or take their entry out of "
            + f"{step} if they are not to be analysed."
        )
        if unresolved is not None:
            msg += (
                " A condition that only holds controls of the peak calling "
                + "needs no SET, but that cannot be decided here, a control of "
                + f"PEAKS.COMPARABLE does not resolve: {unresolved}"
            )
        elif step == "PEAKS":
            detail = "; ".join(
                f"{os.sep.join(x)}: {', '.join(others.get(tuple(x)) or ['none'])}"
                for x in groups[None]
            )
            msg += (
                " Only a condition whose samples are all controls of IP samples "
                + "of other conditions (PEAKS.COMPARABLE) needs no SET; samples "
                + f"that are no such control: {detail}"
            )
        elif step == "TRACKS" and mu.dict_inst(config.get("PEAKS")):
            unused = [os.sep.join(x) for x in groups[None] if x in only]
            detail = "; ".join(
                f"{os.sep.join(x)}: {', '.join(others.get(tuple(x)) or ['none'])}"
                for x in groups[None]
                if x not in only
            )
            msg += (
                " Only a condition whose samples are all controls of IP samples "
                + "of other conditions (PEAKS.COMPARABLE) needs no SET: its "
                + "tracks are listed in the hub of every analysis set that uses "
                + "one of them."
            )
            if unused:
                msg += (
                    f" The controls of {', '.join(unused)} are used by no "
                    + "analysis set that takes part in TRACKS."
                )
            if detail:
                msg += f" Samples that are no such control: {detail}"
        log.error(scriptname + ".Params_step_sets: " + msg)
        raise mu.ConfigError(msg)
    return groups


def _peak_control_use(config: dict, quiet: bool = True) -> tuple:
    """which samples PEAKS uses as controls, with the samples SETTINGS lists

    The IP samples are those of the conditions with an entry in PEAKS, their
    controls are searched in the samples of all conditions
    (resolve_peak_control). A control that does not resolve is not logged
    here, the lookup goes on without it: check_peak_options logs it once,
    which is the only caller that sets quiet to False.

    Returns
    -------
    tuple
        ({control: its IP samples}, the first error of a control that does
        not resolve or None), samples in samplecond form
    """
    conditions = sequencing_keysets(config)
    pool = _settings_samples(config, conditions, "PEAKS")
    called = [x for x in conditions if _step_has_entry(config, "PEAKS", x)]
    users, unresolved = dict(), None
    for sample in _settings_samples(config, called, "PEAKS"):
        try:
            control = resolve_peak_control(sample, config, pool, quiet=quiet)
        except mu.ConfigError as err:
            unresolved = unresolved or err
            continue
        except Exception as err:
            # a config the lookup cannot read stops no startup check here, the
            # checks of PEAKS and the sub-workflow report it
            unresolved = unresolved or f"{type(err).__name__}: {err}"
            continue
        if control:
            users.setdefault(control, list()).append(sample)
    return users, unresolved


def _control_only(config: dict) -> tuple:
    """control_only_conditions, with what speaks against the other conditions

    Returns
    -------
    tuple
        (the control-only conditions as lists, {condition as tuple: its
        samples that are no control of an IP of another condition}, the first
        error of a control that does not resolve or None)
    """
    users, unresolved = _peak_control_use(config)
    ips = {x for group in users.values() for x in group}
    only, others = list(), dict()
    for condition in sequencing_keysets(config):
        samples = _settings_samples(config, [condition], "PEAKS")
        rest = [x for x in samples if x not in users or x in ips]
        if samples and not rest:
            only.append(list(condition))
        else:
            others[tuple(condition)] = rest
    return only, others, unresolved


def control_only_conditions(config: dict) -> list:
    """conditions that only hold controls of the peak calling

    Every sample of such a condition (those in PEAKS.EXCLUDE aside) is the
    control of an IP sample in ``PEAKS.COMPARABLE`` and none of them has a
    control of its own, so the IP samples are of other conditions. Typical:
    the inputs of several targets in a condition of their own.

    No peaks are called for such a condition. Next to analysis sets it needs
    no ``SET`` and belongs to no set, with or without an entry in PEAKS
    (step_sets); a named set that holds nothing else is refused
    (_check_set_controls).

    Parameters
    ----------
    config : dict
        the whole config

    Returns
    -------
    list
        the conditions as lists, in the order of SETTINGS. Resolved with the
        samples SETTINGS lists; an IP sample whose control does not resolve
        is left out
    """
    if not mu.dict_inst(config.get("PEAKS")):
        return list()
    return _control_only(config)[0]


def control_condition_sets(config: dict) -> dict:
    """the analysis sets that use the controls of a condition

    A set uses a condition if the control lookup of PEAKS
    (resolve_peak_control) gives one of the samples of the condition for an IP
    sample of the set.

    Parameters
    ----------
    config : dict
        the whole config

    Returns
    -------
    dict
        {condition as tuple: names of the sets}, the sets in the order of
        their IP samples in SETTINGS. IP samples of a condition without
        ``SET`` and IP samples whose control does not resolve are left out
    """
    users, _ = _peak_control_use(config)
    names = check_set_names(config)
    ret = dict()
    for control, ips in users.items():
        condition = tuple(control.split(os.sep)[:-1])
        for ip in ips:
            name = names.get(tuple(ip.split(os.sep)[:-1]))
            if name is not None and name not in ret.setdefault(condition, list()):
                ret[condition].append(name)
    return {k: v for k, v in ret.items() if v}


def shared_conditions(config: dict, conditions: list) -> list:
    """the conditions of the run of an analysis set that have no ``SET``

    They are part of the run of every set that uses them (step_sets, TRACKS
    of a condition that only holds controls). The generators of both engines
    write them into the sub-config of the run (``SHAREDCONDITIONS``), which no
    longer holds a ``SET`` that is inherited from the level of an ID.

    Parameters
    ----------
    config : dict
        the whole config
    conditions : list
        the conditions of the run of a named set

    Returns
    -------
    list
        the conditions as paths (``<ID>/<condition>``), in the given order
    """
    return [
        os.sep.join(str(k) for k in x)
        for x in conditions
        if condition_set(config, x) is None
    ]


def analysis_sets(config: dict, step: str, conditions: list) -> list:
    """the runs of a post-processing step, one per analysis set

    For the generators of both engines (make_post, nf_make_post): each entry is
    one sub-workflow per tool of the step.

    Parameters
    ----------
    config : dict
        the whole config
    step : str
        post-processing step
    conditions : list
        the conditions of the run

    Returns
    -------
    list
        (name of the set, its conditions as lists) per set, in the order of the
        conditions. ``[(None, None)]`` if no condition with a ``SET`` takes part
        in the step: one run that is not restricted, as without analysis sets.
        TRACKS: a condition without ``SET`` that only holds controls is in the
        list of every set that uses it (step_sets)

    Raises
    ------
    ConfigError
        see step_sets
    """
    groups = step_sets(config, step, conditions)
    if not groups or None in groups:
        return [(None, None)]
    return list(groups.items())


def set_tool_dir(toolenv: str, setname: str = None) -> str:
    """directory of the results of a tool below ``<STEP>/<combination>``

    The tool, with the name of the analysis set for a named set
    (``macs3-<set>``). It is the last part of ``combo`` of a sub-workflow.
    """
    return f"{toolenv}-{setname}" if setname else str(toolenv)


def set_file_prefix(setname: str = None) -> str:
    """first field of the file names of the sub-workflow and sub-config of a post-processing step"""
    return f"set-{setname}" if setname else "allconditions"


def _step_level(config: dict, step: str, condition, tool, key: str, levels) -> tuple:
    """(value, level) of a key of the section of a step, the first level that has the key"""
    sconf = config.get(step)
    sconf = sconf if mu.dict_inst(sconf) else {}
    cconf = sconf
    for k in condition:
        cconf = cconf.get(k) if mu.dict_inst(cconf) else None
    cconf = cconf if mu.dict_inst(cconf) else {}
    tconf = cconf.get(tool) if tool else None
    nodes = {"condition": cconf, "tool": tconf if mu.dict_inst(tconf) else {}, "step": sconf}
    for level in levels:
        if key in nodes[level]:
            return nodes[level][key], level
    return None, None


def _step_reference(config: dict, step: str, condition, tool=None) -> tuple:
    """step_reference with the levels the values come from"""
    settings = config.get("SETTINGS")
    for k in condition:
        settings = settings.get(k) if mu.dict_inst(settings) else None
    settings = settings if mu.dict_inst(settings) else {}
    tool = str(tool).split("_")[0] if tool else None
    levels = _REFERENCE_LEVELS.get(step, _REFERENCE_LEVELS_DEFAULT)
    # the sub-config of a run holds the entries of its conditions and, of the
    # level of the step, the keys create_subworkflow carries (ANNOTATION is one
    # of them, REFERENCE is not): a REFERENCE there never reaches the header
    reflevels = tuple(x for x in levels if x != "step")
    ref, reflevel = _step_level(config, step, condition, tool, "REFERENCE", reflevels)
    if not ref:
        ref, reflevel = settings.get("REFERENCE"), "SETTINGS"
    annolevels = ("condition",) if step in ("CIRCS", "FUSIONS") else levels
    anno, annolevel = _step_level(config, step, condition, tool, "ANNOTATION", annolevels)
    if not anno:
        default = settings.get("ANNOTATION")
        default = default if mu.dict_inst(default) else {}
        anno = default.get("GTF") if default.get("GTF") else default.get("GFF")
        annolevel = "SETTINGS"
    return ref, anno, reflevel, annolevel


def step_reference(config: dict, step: str, condition, tool=None) -> tuple:
    """REFERENCE and ANNOTATION a post-processing step resolves for a condition

    The lookups of ``header.smk``, which reads them for the first condition of a
    sub-workflow only. The section of the step comes first: for PEAKS, CIRCS
    and FUSIONS the level of the condition before the entry of the tool before
    the level of the step, for the other steps the entry of the tool first
    (CIRCS and FUSIONS read ANNOTATION at the level of the condition only).
    Without a value there REFERENCE of SETTINGS, and of ANNOTATION of SETTINGS
    the GTF, the GFF if that is empty.

    REFERENCE at the level of the step is not looked at: the header reads that
    level of the sub-config of the run, which does not hold the key, so the
    run uses the value of SETTINGS. This function returns what the run uses.

    Parameters
    ----------
    config : dict
        the whole config
    step : str
        post-processing step
    condition : list or tuple
        keys of the condition
    tool : str, optional
        tool of the step, without it the entry of a tool is not looked at

    Returns
    -------
    tuple
        (REFERENCE, ANNOTATION), None for what is not set
    """
    return _step_reference(config, step, condition, tool)[:2]


def _settings_layout(config: dict, condition) -> tuple:
    """(paired, stranded) of SEQUENCING of SETTINGS of a condition"""
    settings = config.get("SETTINGS")
    for k in condition:
        settings = settings.get(k) if mu.dict_inst(settings) else None
    value = settings.get("SEQUENCING") if mu.dict_inst(settings) else None
    return resolve_sequencing(value if isinstance(value, str) else None, "", "")


def step_layout(config: dict, step: str, condition, tool=None, mapper=None) -> tuple:
    """read layout and strandedness a post-processing step resolves for a condition

    As ``header.smk`` does for the first condition of a sub-workflow:
    ``SEQUENCING`` of the step (step_sequencing), then that of MAPPING for the
    condition, then the one of SETTINGS. DTU does not fall back to MAPPING.

    A post-processing step runs once per mapper, and ``SEQUENCING`` of MAPPING
    can be set in the entry of a mapper: ``mapper`` is the one of the run. Without
    it mapping_sequencing takes the value the mappers agree on, or the one of
    the condition or step level of MAPPING if they differ.

    Returns
    -------
    tuple
        (paired, stranded), e.g. ('paired', 'rf')
    """
    tool = str(tool).split("_")[0] if tool else None
    paired, stranded = _settings_layout(config, condition)
    if step != "DTU" and mu.dict_inst(config.get("MAPPING")):
        paired, stranded = resolve_sequencing(
            mapping_sequencing(config, condition, mapper), paired, stranded
        )
    return resolve_sequencing(
        step_sequencing(config, step, condition, tool), paired, stranded
    )


def _set_step_verified(config: dict, step: str) -> bool:
    """True for the steps that are adapted to analysis sets: PEAKS, TRACKS, DE on consensus peaks"""
    if step == "DE":
        try:
            return de_counton(config) == "peaks"
        except mu.ConfigError:
            return True  # reported by the DE check
    return step in SET_VERIFIED_STEPS


def _set_tool_conditions(step: str, tool, conditions: list, config: dict) -> list:
    """conditions of a set the tool runs for: a MACS tool skips those without an entry for it"""
    if step == "PEAKS" and tool in DE_PEAK_TOOLS:
        called = {tuple(x) for x in _peak_called_conditions(config, tool)}
        return [x for x in conditions if tuple(x) in called]
    return list(conditions)


def _check_set_references(config: dict, step: str, groups: dict) -> None:
    """genome and annotation of the conditions that a step analyses together

    - Inside a set (and for the conditions of a config without SET, which are
      one run) REFERENCE has to be the same, and ANNOTATION where the step
      reads it: the sub-workflow takes both from its first condition.
    - A key of the step level that holds a file of one genome (ANNOTATION,
      for PEAKS also BLACKLIST) must not be what sets of different genomes
      resolve, and DE.POSTDE works with one organism.
    - The control of an IP sample (PEAKS, MACS tools) has to be of the genome
      of the IP.
    """
    logid = scriptname + ".Params_check_analysis_sets: "
    section = config[step]
    tools = [str(x) for x in (section.get("TOOLS") or {})] or [None]
    annotated = step in SET_ANNOTATION_STEPS and not (
        step == "DE" and _set_step_verified(config, step)
    )
    msg = None
    setrefs = dict()  # set -> REFERENCE values of its conditions
    steplevel = {"ANNOTATION": dict(), "BLACKLIST": dict()}  # key -> set -> REFERENCE
    for tool in tools:
        for name, conditions in groups.items():
            seen = dict()
            for condition in _set_tool_conditions(step, tool, conditions, config):
                ref, anno, _, annolevel = _step_reference(config, step, condition, tool)
                key = (str(ref), str(anno) if annotated else None)
                seen.setdefault(key, list()).append(os.sep.join(condition))
                setrefs.setdefault(name, dict())[str(ref)] = None
                if annotated and annolevel == "step":
                    steplevel["ANNOTATION"].setdefault(name, str(ref))
                if step == "PEAKS" and section.get("BLACKLIST"):
                    # peak_blacklist: the deepest level of the condition wins
                    node, own = section, False
                    for k in condition:
                        node = node.get(k) if mu.dict_inst(node) else None
                        own = own or bool(mu.dict_inst(node) and node.get("BLACKLIST"))
                    if not own:
                        steplevel["BLACKLIST"].setdefault(name, str(ref))
            if len(seen) > 1 and not msg:
                detail = "; ".join(
                    f"{', '.join(conds)}: REFERENCE {ref}"
                    + (f", ANNOTATION {anno}" if annotated else "")
                    for (ref, anno), conds in seen.items()
                )
                msg = (
                    f"{step}: {_set_label(name)} "
                    + ("differ" if name is None else "mixes conditions that differ")
                    + f" in REFERENCE{' or ANNOTATION' if annotated else ''} "
                    + f"({detail}). A post-processing step reads both from one "
                    + "condition for all of them. Conditions that must not be "
                    + "analysed together need their own SET in SETTINGS."
                )
    for key, refs in steplevel.items():
        if not msg and len(set(refs.values())) > 1:
            sets = ", ".join(f"'{k}' ({v})" for k, v in refs.items())
            msg = (
                f"{step}.{key} at the level of the step is used by the analysis "
                + f"sets {sets}, which differ in REFERENCE: one file cannot fit "
                + f"two genomes. Please set {key} at the level of the conditions "
                + f"({step}.<condition>.{key})."
            )
    postde = section.get("POSTDE") if step == "DE" else None
    if not msg and mu.dict_inst(postde) and postde.get("enabled"):
        refs = {k: ", ".join(v) for k, v in setrefs.items() if k is not None}
        if len(set(refs.values())) > 1:
            sets = ", ".join(f"'{k}' ({v})" for k, v in refs.items())
            msg = (
                f"DE.POSTDE is enabled and the analysis sets {sets} differ in "
                + "REFERENCE: POSTDE works with one organism for all sets. Please "
                + "run the sets of one genome in a config of their own or set "
                + "DE.POSTDE.enabled to false."
            )
    if not msg and step == "PEAKS":
        every = sequencing_keysets(config)
        pool = _settings_samples(config, every, "PEAKS")
        for tool in [x for x in tools if x in DE_PEAK_TOOLS]:
            for name, conditions in groups.items():
                called = _set_tool_conditions(step, tool, conditions, config)
                for sample in _settings_samples(config, called, "PEAKS"):
                    try:
                        control = resolve_peak_control(sample, config, pool, quiet=True)
                    except mu.ConfigError:
                        # resolved with the samples found in FASTQ, the
                        # sub-workflow reports what does not resolve there
                        continue
                    if not control:
                        continue
                    own = step_reference(config, step, sample.split(os.sep)[:-1], tool)[0]
                    other = step_reference(config, step, control.split(os.sep)[:-1], tool)[0]
                    if str(own) != str(other) and not msg:
                        msg = (
                            f"PEAKS: the control {control} of the IP sample "
                            + f"{sample} is of a condition with another REFERENCE "
                            + f"({other}, the IP: {own}). A control has to be "
                            + "mapped to the genome of its IP."
                        )
    if msg:
        log.error(logid + msg)
        raise mu.ConfigError(msg)


def _tool_option(config: dict, step: str, condition, tool, key: str):
    """value of a key in OPTIONS of the entry of a tool for a condition, None without it"""
    node = config.get(step)
    for k in list(condition) + [tool]:
        node = node.get(k) if mu.dict_inst(node) else None
    options = node.get("OPTIONS") if mu.dict_inst(node) else None
    return options.get(key) if mu.dict_inst(options) else None


def _layout_reads(config: dict, step: str, tool, conditions: list, named: bool) -> tuple:
    """what of SEQUENCING is compared for a tool: (parts, source) as in _LAYOUT_PARTS

    Without ``SET`` what the tool takes once for all conditions of a run. Not
    the layout for STAR-Fusion in junction mode (FASTQ mode: one condition
    with the option is enough, the run takes the mode from one of them) and
    for DE, DEU and DAS when no condition counts with featureCounts.

    Inside a named set also all of SEQUENCING as the step resolves it, whatever
    the tool reads: the set says that its conditions belong together.
    """
    reads = _LAYOUT_PARTS.get(step, {}).get(tool, _LAYOUT_DEFAULT)
    if step == "FUSIONS" and tool == "starfusion":
        modes = [_tool_option(config, step, x, tool, "FASTQ") for x in conditions]
        if not any(str(x or "").lower() in ("1", "true", "yes") for x in modes):
            reads = ()
    if step in ("DE", "DEU", "DAS") and tool:
        counttools = [_tool_option(config, step, x, tool, "COUNTTOOL") for x in conditions]
        if all(x and x != "featureCounts" for x in counttools):
            reads = ()
    if named:
        reads = _LAYOUT_DEFAULT + tuple(x for x in reads if x not in _LAYOUT_DEFAULT)
    return reads


def _layout_of(config: dict, step: str, condition, tool, mapper, source: str) -> tuple:
    """(paired, stranded) of a condition from a source of _LAYOUT_PARTS, 'unstranded' is ''"""
    if source == "settings":
        paired, stranded = _settings_layout(config, condition)
    else:
        paired, stranded = step_layout(config, step, condition, tool, mapper)
    return paired or "", "" if stranded == "unstranded" else stranded or ""


def _layout_detail(layouts: dict, parts) -> str:
    """the conditions by the value of the parts of SEQUENCING, '' if they all agree"""
    seen = dict()
    for condition, (paired, stranded) in layouts.items():
        value = [paired] if "paired" in parts else []
        value += [stranded or "unstranded"] if "stranded" in parts else []
        seen.setdefault(",".join(value), list()).append(condition)
    if len(seen) < 2:
        return ""
    return "; ".join(f"{', '.join(conds)}: {value}" for value, conds in seen.items())


def _check_set_layout(config: dict, step: str, groups: dict) -> None:
    """read layout and strandedness of the conditions that a step analyses together

    A sub-workflow takes SEQUENCING once for all its conditions, see
    _LAYOUT_PARTS for what each tool reads and from where. The MACS tools of
    PEAKS and DE on consensus peaks resolve the layout per sample and are not
    checked. The step runs once per mapper and SEQUENCING of MAPPING can
    depend on the mapper: every mapper of MAPPING.TOOLS is checked.

    - Conditions of one analysis set that differ are a ConfigError: the set
      says that they belong together.
    - Without ``SET``: single-end next to paired-end conditions are a
      ConfigError where the tool reads the read layout, such a run cannot be
      processed (TRACKS: only with an rf library, the one rule that reads the
      pairedness). Conditions that differ in strandedness are a warning, the
      run is processed with one strandedness for all.

    Which condition gives the value of a run is not said: it is not simply the
    first one of the config.
    """
    logid = scriptname + ".Params_check_analysis_sets: "
    section = config[step]
    if step == "DE" and _set_step_verified(config, step):
        return
    mapping = config.get("MAPPING")
    mappers = mapping.get("TOOLS") if mu.dict_inst(mapping) else None
    mappers = [str(x) for x in mappers] if mu.dict_inst(mappers) else []
    mappers = mappers if mappers and step != "DTU" else [None]
    own = "Conditions that must not be analysed together need their own SET in SETTINGS."
    warned = set()
    for tool in [str(x) for x in (section.get("TOOLS") or {})] or [None]:
        tool = tool.split("_")[0] if tool else None
        if step == "PEAKS" and tool in DE_PEAK_TOOLS:
            continue
        who = tool or step
        for name, conditions in groups.items():
            for parts, source in _layout_reads(config, step, tool, conditions, name is not None):
                runs = dict()  # layouts of the conditions -> the mappers that give them
                for mapper in mappers if source == "step" else [None]:
                    layouts = tuple(
                        (os.sep.join(x), _layout_of(config, step, x, tool, mapper, source))
                        for x in conditions
                    )
                    runs.setdefault(layouts, list()).append(mapper)
                for layouts, used in runs.items():
                    layouts = dict(layouts)
                    # named only where the mappers give different layouts
                    mapped = f" with the mapper {', '.join(used)}" if len(runs) > 1 else ""
                    where = "SEQUENCING of SETTINGS" if source == "settings" else "SEQUENCING"
                    if name is not None:
                        detail = _layout_detail(layouts, parts)
                        if not detail:
                            continue
                        what = {
                            ("paired",): "the read layout",
                            ("stranded",): "the strandedness",
                        }.get(tuple(parts), "read layout and strandedness")
                        msg = (
                            f"{step}: {_set_label(name)} mixes conditions that differ"
                            + f" in {where} ({detail}){mapped}. {step} reads {what}"
                            + f" from one condition for all of them. {own}"
                        )
                        log.error(logid + msg)
                        raise mu.ConfigError(msg)
                    only = (
                        f" {who} reads SEQUENCING of SETTINGS, the one of {step} "
                        + "or of MAPPING does not change it."
                        if source == "settings"
                        else ""
                    )
                    detail = _layout_detail(layouts, ("stranded",)) if "stranded" in parts else ""
                    if detail:
                        msg = (
                            f"{step}: {_set_label(None)} differ in strandedness "
                            + f"({detail}){mapped}. {who} takes the strandedness once "
                            + "for all conditions of a run: the conditions with "
                            + "another value than the run takes are processed with "
                            + f"a strandedness that is not theirs.{only} {own}"
                        )
                        if msg not in warned:
                            warned.add(msg)
                            log.warning(logid + msg)
                    detail = _layout_detail(layouts, ("paired",)) if "paired" in parts else ""
                    flipped = any(x[1] in _LAYOUT_RF for x in layouts.values())
                    if detail and (step != "TRACKS" or flipped):
                        why = (
                            "the reads of an rf library are flipped by mate, the "
                            + "samples of the other read layout would get the wrong "
                            + "strand"
                            if step == "TRACKS"
                            else "single-end and paired-end data cannot be processed "
                            + "in one run"
                        )
                        msg = (
                            f"{step}: {_set_label(None)} differ in the read layout "
                            + f"({detail}){mapped}. {who} takes the read layout once "
                            + f"for all conditions of a run: {why}.{only} {own}"
                        )
                        log.error(logid + msg)
                        raise mu.ConfigError(msg)


def _comparable_groups(comparable) -> list:
    """(name of the comparison, group) for every group a COMPARABLE names"""
    ret = list()
    if not mu.dict_inst(comparable):
        return ret
    for name, sides in comparable.items():
        for side in sides if isinstance(sides, (list, tuple)) else []:
            for group in side if isinstance(side, (list, tuple)) else [side]:
                ret.append((str(name), str(group)))
    return ret


def comparison_sides(comparable, groups) -> dict:
    """{name of the comparison: [groups of a side, groups of the other]}

    Without COMPARABLE all of ``groups`` against all, see comparable_as_string.
    The run compares such a pair in both directions, here it comes once.
    """
    if not (mu.dict_inst(comparable) and comparable):
        return {f"{a}-vs-{b}": [[a], [b]] for a, b in itertools.combinations(sorted(groups), 2)}
    # a side is a list, and the scripts split every name at "+" as well
    return {
        str(name): [
            [
                g
                for entry in (side if isinstance(side, (list, tuple)) else [side])
                for g in str(entry).split("+")
                if g
            ]
            for side in sides
        ]
        for name, sides in comparable.items()
        if isinstance(sides, (list, tuple))
    }


def _check_set_comparisons(config: dict, step: str, groups: dict) -> None:
    """every analysis set that runs DE, DEU, DAS or DTU needs the groups of every comparison

    COMPARABLE of a step is one for all sets, each set gets it unchanged. A set
    without a group of a comparison would stop in R, after the mapping and
    the counting. DE on consensus peaks checks this with the samples it counts
    (de_peak_samples). Nothing is checked without analysis sets, and for a set
    without any group in SETTINGS.
    """
    if step not in ("DE", "DEU", "DAS", "DTU") or None in groups:
        return
    if step == "DE" and _set_step_verified(config, step):
        return
    wanted = _comparable_groups(config[step].get("COMPARABLE"))
    for name, conditions in groups.items():
        samples = _settings_samples(config, conditions, step)
        have = sorted({x for x in peak_groups(samples, config) if x})
        if not have:
            continue
        for comparison, group in wanted:
            if group not in have:
                msg = (
                    f"{step}: {_set_label(name)} has no sample of the group "
                    + f"{group} that the comparison {comparison} of "
                    + f"{step}.COMPARABLE names (groups of the set: "
                    + f"{', '.join(have)}). COMPARABLE holds for every analysis "
                    + "set: the groups of its comparisons have to exist in each "
                    + f"set that runs {step}."
                )
                log.error(scriptname + ".Params_check_analysis_sets: " + msg)
                raise mu.ConfigError(msg)


def _check_set_controls(config: dict, step: str, groups: dict) -> None:
    """no analysis set of PEAKS that only holds the controls of other sets

    A sample is a control inside the run of the set of its IP. A set of its
    own for the inputs of other sets holds no IP: its run would call peaks on
    the inputs. A condition that only holds controls needs no ``SET``
    (control_only_conditions), with an entry in PEAKS its controls get their
    own FILTER.
    """
    if step != "PEAKS" or None in groups:
        return
    users, _ = _peak_control_use(config)
    ips = {x for group in users.values() for x in group}
    names = check_set_names(config)
    for name, conditions in groups.items():
        samples = _settings_samples(config, conditions, step)
        if not samples or any(x not in users or x in ips for x in samples):
            continue
        using = sorted(
            {
                str(names.get(tuple(ip.split(os.sep)[:-1])))
                for x in samples
                for ip in users[x]
            }
        )
        where = ", ".join(os.sep.join(x) for x in conditions)
        msg = (
            f"PEAKS: {_set_label(name)} holds no IP sample: its samples "
            + f"({', '.join(samples)}) are the controls of IP samples of the "
            + f"analysis set(s) {', '.join(repr(x) for x in using)}, and its run "
            + "would call peaks on these controls. A condition that only holds "
            + f"controls needs no SET: please take SET out of SETTINGS of {where}. "
            + "Its entry in PEAKS can stay, every set that uses the controls "
            + "then filters its copy of them with the FILTER of that entry."
        )
        log.error(scriptname + ".Params_check_analysis_sets: " + msg)
        raise mu.ConfigError(msg)


# the checks of check_analysis_sets per post-processing step, and what each one verifies
_SET_CHECKS = (
    (
        _check_set_references,
        "REFERENCE and ANNOTATION of the conditions that are analysed together",
    ),
    (
        _check_set_layout,
        "read layout and strandedness of the conditions that are analysed together",
    ),
    (
        _check_set_comparisons,
        "the groups of the comparisons in every analysis set",
    ),
    (
        _check_set_controls,
        "that no analysis set of PEAKS only holds the controls of other sets",
    ),
)


def _warn_set_conditions_without_entry(config: dict, step: str, groups: dict, names: dict):
    """say which conditions of an analysis set a step leaves out

    A condition without an entry for a step takes no part in it. Without sets
    the generator says so for every such condition; with sets it is dropped
    before the generator sees it. One warning per step, for the conditions
    whose set runs the step without them. Not for PEAKS with a MACS tool,
    where the generator still names them, and not for the conditions that only
    hold controls in DE on consensus peaks, which are not counted anyway.
    """
    if None in groups:
        return
    tools = [str(x).split("_")[0] for x in (config[step].get("TOOLS") or {})]
    if step == "PEAKS" and any(x in DE_PEAK_TOOLS for x in tools):
        return
    controls = list()
    if step == "DE" and _set_step_verified(config, step):
        controls = control_only_conditions(config)
    left = [
        f"{os.sep.join(c)} ({name})"
        for c, name in names.items()
        if name in groups
        and not _step_has_entry(config, step, c)
        and list(c) not in controls
    ]
    if left:
        log.warning(
            scriptname
            + ".Params_check_analysis_sets: "
            + f"{step}: the condition(s) {', '.join(left)} have a SET and no "
            + f"entry in {step}, they are left out of the {step} run of their "
            + "analysis set"
        )


def _note_control_only_entries(config: dict, step: str, groups: dict, names: dict):
    """say what the PEAKS entry of a condition that only holds controls is used for

    Next to analysis sets such a condition without ``SET`` is in no set
    (step_sets): no peaks are called for it, and of its entry only FILTER is
    read, for the copy of its controls that every set filters. The other
    options of the entry are read by nothing, so this is said once at startup.
    """
    if step != "PEAKS" or None in groups:
        return
    noted = [
        os.sep.join(x)
        for x in control_only_conditions(config)
        if names.get(tuple(x)) is None and _step_has_entry(config, step, x)
    ]
    if noted:
        log.info(
            scriptname
            + ".Params_check_analysis_sets: "
            + f"PEAKS: the condition(s) {', '.join(noted)} have no SET and only "
            + "hold controls of the peak calling: no peaks are called for them, "
            + "and of their entry in PEAKS only FILTER is used, for the copy of "
            + "the controls that each analysis set filters"
        )


def _note_shared_tracks(config: dict, step: str, groups: dict, names: dict):
    """say in which hubs the tracks of a condition without ``SET`` are listed

    TRACKS next to analysis sets: a condition that only holds controls of the
    peak calling is part of the run of every set that uses them (step_sets).
    """
    if step != "TRACKS" or None in groups:
        return
    noted = dict()
    for name, conditions in groups.items():
        for condition in conditions:
            if names.get(tuple(condition)) is None:
                noted.setdefault(os.sep.join(condition), list()).append(name)
    if noted:
        log.info(
            scriptname
            + ".Params_check_analysis_sets: "
            + "TRACKS: the condition(s) "
            + "; ".join(f"{k} ({', '.join(v)})" for k, v in noted.items())
            + " have no SET and only hold controls of the peak calling: their "
            + "tracks are built once and listed in the hub of every analysis "
            + "set that uses one of them as a control (the sets in brackets)"
        )


def check_analysis_sets(config: dict) -> dict:
    """validate the analysis sets and what the conditions of a run share, at startup

    The same check for both engines. It also covers configs without any ``SET``:
    their conditions are one run per post-processing step.

    Parameters
    ----------
    config : dict
        the whole config

    Returns
    -------
    dict
        {condition as tuple: name of its set or None}

    Raises
    ------
    ConfigError
        - a ``SET`` that is no valid name, names that differ only in case, ``SET``
          as a key of SETTINGS (check_set_names),
        - per post-processing step in WORKFLOWS: conditions with and without
          ``SET`` that take part in the step (step_sets); conditions of one set,
          or of a config without ``SET``, that differ in REFERENCE or in
          ANNOTATION where the step reads it; conditions of one set that differ
          in read layout or strandedness, and in a config without ``SET``
          single-end next to paired-end conditions where the tool takes the
          read layout once for a run (another strandedness is a warning
          there, see _check_set_layout); ANNOTATION or BLACKLIST of the
          step level used by sets of different genomes; DE.POSTDE with sets of
          different genomes; a control of another genome than its IP; a set
          without a group of a comparison of DE, DEU, DAS or DTU; a set of
          PEAKS that only holds the controls of the IP samples of other sets

    Notes
    -----
    A check of a step that ends with another exception than ConfigError (a
    config it cannot read, or a bug of the check) does not stop MONSDA: the
    step is left to its sub-workflow. A warning names the check, the step, the
    exception and what was not verified.
    """
    logid = scriptname + ".Params_check_analysis_sets: "
    if not mu.dict_inst(config.get("SETTINGS")):
        return dict()
    conditions = sequencing_keysets(config)
    names = check_set_names(config, conditions)
    workflows = [x.strip() for x in str(config.get("WORKFLOWS", "")).split(",")]
    for step in workflows:
        if step not in SET_STEPS or not mu.dict_inst(config.get(step)):
            continue
        groups = step_sets(config, step, conditions)
        if not groups:
            continue
        if None not in groups and not _set_step_verified(config, step):
            log.warning(
                logid
                + f"analysis sets are not yet verified for {step}: the step is "
                + f"generated once per set ({', '.join(str(x) for x in groups)}), "
                + "but it is not adapted to sets and was not run with them"
            )
        _warn_set_conditions_without_entry(config, step, groups, names)
        _note_control_only_entries(config, step, groups, names)
        _note_shared_tracks(config, step, groups, names)
        for check, what in _SET_CHECKS:
            try:
                check(config, step, groups)
            except mu.ConfigError:
                raise
            except Exception as err:
                # a config this check cannot read is left to the sub-workflow and
                # stops no run, but it is said: a check that did not run is no
                # check that passed
                log.warning(
                    logid
                    + f"{check.__name__} could not be run for {step} and was "
                    + f"skipped ({type(err).__name__}: {err}). MONSDA goes on; "
                    + f"not verified for {step}: {what}."
                )
    return names


def _peak_has_settings(sample: str, config: dict) -> bool:
    """False for a sample whose condition is not part of SETTINGS

    That is a control from a condition that is skipped for the step, given by
    its full key, the sub-config carries no SETTINGS for it.
    """
    cond = sample.split(os.sep)[:-1]
    return not cond or len(mu.get_from_dict(config["SETTINGS"], cond)) > 0


def _peak_sample(sample: str, config: dict) -> str:
    """sample in samplecond form (condition path plus name)"""
    if not _peak_has_settings(sample, config):
        return sample
    try:
        return samplecond([sample], config)[0].replace("MAPPED/", "")
    except (KeyError, IndexError):
        return sample


def _peak_comparable(sample: str, config: dict) -> dict:
    """COMPARABLE that applies to a sample, the deepest condition level wins

    The condition level COMPARABLE applies only to samples below that level,
    the step level one to all samples whose condition has none of its own.
    """
    pconf = config["PEAKS"]
    pairlist = pconf.get("COMPARABLE")
    condition = (
        conditiononly(sample, config)
        if _peak_has_settings(sample, config)
        else sample.split(os.sep)[:-1]
    )
    for k in condition:
        pconf = pconf.get(k) if mu.dict_inst(pconf) else None
        if not mu.dict_inst(pconf):
            break
        if "COMPARABLE" in pconf:
            pairlist = pconf["COMPARABLE"]
    if pairlist and not isinstance(pairlist, dict):
        raise mu.ConfigError(
            f"PEAKS COMPARABLE has to be a mapping of IP sample to control sample, "
            f"got {type(pairlist).__name__}: {pairlist}"
        )
    return pairlist


def resolve_peak_control(sample: str, config: dict, samples: list, quiet: bool = False):
    """resolve the control of an IP sample to one concrete sample

    A key or value of ``COMPARABLE`` qualified with its condition path is taken
    as given. A bare control name resolves to the sample of that name in the
    condition of the IP, otherwise to the only sample of that name in another
    condition.

    Parameters
    ----------
    sample : str
        IP sample name
    config : dict
        config json file parsed by snakemake.common.configfile
    samples : list
        samples to search the control in
    quiet : bool, optional
        True for a caller that catches the error and goes on without the
        control: the error is raised, but not logged. The check that stops
        MONSDA for it logs it, so that one mistake is one ERROR record

    Returns
    -------
    str or None
        control in samplecond form, None if the sample has no control

    Raises
    ------
    ConfigError
        for a list value, a sample named as its own control, a control that is
        no sample of ``samples``, or a bare control name that exists in several
        other conditions but not in the condition of the IP
    """
    logid = scriptname + ".Params_resolve_peak_control: "
    pairlist = _peak_comparable(sample, config)
    if not pairlist:
        return None
    ipname = _peak_sample(sample, config)
    entry = None
    for k, v in pairlist.items():
        if str(k) == ipname:
            entry = v
            break
        if os.sep not in str(k) and str(k) == os.path.basename(ipname):
            entry = v
    if entry is None:
        return None
    if isinstance(entry, (list, tuple)):
        raise mu.ConfigError(
            f"PEAKS COMPARABLE for {ipname} is a list ({entry}), only a single "
            "control sample per IP sample is supported"
        )
    control = str(entry)
    if control == ipname or (
        os.sep not in control and control == os.path.basename(ipname)
    ):
        # without this the name would be searched in the other conditions, and
        # an IP of the same name there would silently become the control
        msg = (
            f"PEAKS COMPARABLE names {ipname} as its own control ({control}). A "
            "sample is not the control of itself: please name its input sample. "
            "A sample of the same name in another condition has to be named "
            "with its condition path."
        )
        if not quiet:
            log.error(logid + msg)
        raise mu.ConfigError(msg)
    candidates = list()
    for x in samples:
        c = _peak_sample(x, config)
        if c == ipname or c in candidates:
            continue
        if c == control or (
            os.sep not in control and os.path.basename(c) == control
        ):
            candidates.append(c)
    if os.sep in control:
        return (
            control
            if control in candidates
            else _missing(ipname, control, logid, samples, config, quiet)
        )
    own = [c for c in candidates if os.path.dirname(c) == os.path.dirname(ipname)]
    if own:
        return own[0]
    if len(candidates) == 1:
        return candidates[0]
    if len(candidates) > 1:
        conds = ", ".join(sorted(os.path.dirname(c) for c in candidates))
        # the example is the candidate closest to the IP in the condition tree
        # (the input of its own ID), not the first one found
        ipkeys = ipname.split(os.sep)
        example = max(
            candidates,
            key=lambda c: len(os.path.commonprefix([ipkeys, c.split(os.sep)])),
        )
        msg = (
            f"Control {control} of IP sample {ipname} exists in several other "
            f"conditions ({conds}) but not in its own, please qualify it with "
            f"its condition path in PEAKS COMPARABLE, e.g. {example}"
        )
        if not quiet:
            log.error(logid + msg)
        raise mu.ConfigError(msg)
    return _missing(ipname, control, logid, samples, config, quiet)


def _missing(
    ipname: str, control: str, logid: str, samples: list, config: dict, quiet: bool = False
):
    searched = ", ".join(sorted({_peak_sample(x, config) for x in samples}))
    msg = (
        f"PEAKS COMPARABLE sets control {control} for sample {ipname}, but no such "
        f"sample was found. Searched the samples of the PEAKS step (samples listed "
        f"in PEAKS EXCLUDE are not part of it): {searched}. Please check the config."
    )
    if not quiet:
        log.error(logid + msg)
    raise mu.ConfigError(msg)


def get_peak_controls(config: dict, samples: list, pool: list = None) -> set:
    """samples that are used as control (input) for peak calling

    Parameters
    ----------
    config : dict
        config json file parsed by snakemake.common.configfile
    samples : list
        samples to resolve the controls for
    pool : list, optional
        samples to search the controls in, by default samples

    Returns
    -------
    set
        resolved control samples in samplecond form
    """
    controls = set()
    for x in samples:
        c = resolve_peak_control(x, config, pool or samples)
        if c:
            controls.add(c)
    return controls


def peak_summary_controls(samples: list, config: dict, pool: list = None) -> list:
    """control of each IP sample of a PEAKS run, for the summary of the peak calls

    The control FindPeaks gets for the sample (resolve_peak_control), one entry
    per sample in the order of samples, so that a shell can index both lists.

    Parameters
    ----------
    samples : list
        IP samples in samplecond form
    config : dict
        config json file parsed by snakemake.common.configfile
    pool : list, optional
        samples to search the controls in, by default samples

    Returns
    -------
    list
        control in samplecond form, ``-`` for a sample without control
    """
    return [resolve_peak_control(x, config, pool or samples) or "-" for x in samples]


def peak_summary_formats(
    samples: list, types: list, config: dict, tool: str, pool: list = None
) -> list:
    """format MACS reads the BAMs of each peak call in, for the summary of the peak calls

    The format FindPeaks gives MACS for the sample and the BAM type
    (peak_bam_format). The summary counts what MACS counts for the call: the
    reads of a call in the format BAM, the fragments of one in the format BAMPE.

    Parameters
    ----------
    samples : list
        IP samples in samplecond form
    types : list
        BAM types of the run
    config : dict
        config json file parsed by snakemake.common.configfile
    tool : str
        peak caller the options are read for
    pool : list, optional
        samples of the run with the samples that are only searched for controls

    Returns
    -------
    list
        BAM or BAMPE, one entry per sample and BAM type: sample by sample, the
        BAM types of a sample in their order, as the summary lists its BAMs
    """
    return [
        peak_bam_format(x, bamtype, config, tool, pool)
        for x in samples
        for bamtype in types
    ]


def _check_comparable_keys(samples: list, config: dict):
    """every key of a COMPARABLE has to match a sample it applies to"""
    groups = dict()
    for x in samples:
        pairlist = _peak_comparable(x, config)
        if pairlist:
            groups.setdefault(id(pairlist), (pairlist, list()))[1].append(
                _peak_sample(x, config)
            )
    for pairlist, members in groups.values():
        for k in pairlist:
            k = str(k)
            if not any(
                k == m or (os.sep not in k and k == os.path.basename(m))
                for m in members
            ):
                msg = (
                    f"PEAKS COMPARABLE key {k} matches no sample. Searched the "
                    f"samples of the PEAKS step it applies to (samples listed in "
                    f"PEAKS EXCLUDE are not part of it): {', '.join(sorted(members))}"
                )
                log.error(scriptname + ".Params_set_pairing: " + msg)
                raise mu.ConfigError(msg)


def _check_control_cycles(samples: list, config: dict, pool: list):
    """following the controls from a sample must not lead back to a sample

    A control is not called as an IP. In a cycle every sample is a control, so
    none of them would be called and the samples that are meant as their input
    would be called as IP without control, without a message.
    """
    for x in samples:
        chain = [_peak_sample(x, config)]
        while True:
            try:
                control = resolve_peak_control(chain[-1], config, pool, quiet=True)
            except mu.ConfigError:
                # the control of a sample that is not called in this run
                break
            if not control:
                break
            if control in chain:
                cycle = chain[chain.index(control):] + [control]
                msg = (
                    f"PEAKS COMPARABLE holds a cycle of controls: {' -> '.join(cycle)} "
                    "(sample -> its control). A control is not called as an IP, "
                    "so peaks would be called for none of them: please check "
                    "which of these samples is the input."
                )
                log.error(scriptname + ".Params_set_pairing: " + msg)
                raise mu.ConfigError(msg)
            chain.append(control)


@check_run
def set_pairing(samples: list, config: dict, pool: list = None) -> list:
    """get the samples to call peaks for

    These are all samples that are not used as control, with or without a
    matching control in ``COMPARABLE``. A key of ``COMPARABLE`` that matches no
    sample, a control that cannot be resolved (resolve_peak_control) and a cycle
    of controls are a ConfigError.

    Parameters
    ----------
    samples : list
        samples
    config : dict
        config json file parsed by snakemake.common.configfile
    pool : list, optional
        samples to search the controls in, by default samples. Larger than
        samples if conditions are skipped for the step, their samples are
        not called but can be the control of an IP of another condition

    Returns
    -------
    list
        samples to call peaks for
    """
    logid = scriptname + ".Params_set_pairing: "
    log.debug(logid + "SAMPLES: " + str(samples))
    if not any(_peak_comparable(x, config) for x in samples):
        return samples
    pool = pool or samples
    _check_comparable_keys(pool, config)
    controls = get_peak_controls(config, samples, pool)
    _check_control_cycles(samples, config, pool)
    ret = [
        _peak_sample(x, config)
        for x in samples
        if _peak_sample(x, config) not in controls
    ]
    log.debug(logid + "return: " + str(ret))
    return ret


def peak_control_bam(
    sample: str,
    stype: str,
    config: dict,
    samples: list,
    scombo: str = "",
    bamdir: str = "MAPPED",
):
    """BAM file of the control of an IP sample

    Parameters
    ----------
    sample : str
        IP sample name
    stype : str
        BAM type, e.g. sorted or sorted_unique
    config : dict
        config json file parsed by snakemake.common.configfile
    samples : list
        samples to search the control in
    scombo : str, optional
        tool combination below bamdir, by default ""
    bamdir : str, optional
        directory the BAM is read from, by default "MAPPED". The directory of
        the filtered BAMs of a PEAKS run already ends with the tool
        combination, it is given without scombo

    Returns
    -------
    str or None
        path of the BAM, None if the sample has no control
    """
    matching = resolve_peak_control(sample, config, samples)
    if not matching:
        return None
    path = os.sep.join(x for x in (bamdir, scombo, matching) if x)
    return f"{path}_mapped_{stype}.bam"


@check_run
def get_pairing(
    sample: str,
    stype: str,
    config: dict,
    samples: list,
    scombo: str = "",
    bamdir: str = "MAPPED",
) -> str:
    """get the control argument for peak calling of a sample

    Parameters
    ----------
    sample : str
        sample name
    stype : str
        unique or sorted
    config : dict
        config json file parsed by snakemake.common.configfile
    samples : list
        samples
    scombo : str, optional
        condition and tools to work on, by default ""
    bamdir : str, optional
        directory the control BAM is read from, by default "MAPPED", see
        peak_control_bam

    Returns
    -------
    str
        control argument, empty if the sample has no control
    """
    logid = scriptname + ".Params_get_pairing: "
    control = peak_control_bam(sample, stype, config, samples, scombo, bamdir)
    if not control:
        log.warning(
            logid
            + f"No control for sample {sample}, calling peaks without input control"
        )
        return ""
    log.info(logid + "PAIRINGS: " + sample + ": " + control)
    retstr = f"-c {control}"
    log.debug(logid + retstr)
    return retstr


def _option_flags(value: str, switches: str) -> list:
    """the flags a string of command line arguments sets, as the tool reads them

    A long flag (``--name``, ``--name=value``) is returned without its value. A
    word with one dash is read letter by letter, as getopt and argparse do:
    ``-Bq 0.05`` sets ``-B`` and ``-q``. ``switches`` are the letters of the
    short flags that take no value, the first other letter takes the rest of
    the word as its value. A word that starts with a dash and a digit or a dot
    is a number, the value of the flag before it (``--shift -100``).
    """
    try:
        words = shlex.split(value)
    except ValueError:
        words = value.split()
    flags = list()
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


def _reserved_flag(flag: str, short: tuple, long: tuple) -> bool:
    """True if a flag (see _option_flags) is one of the given short or long flags

    A long flag also in a shortened form (``--out`` for ``--outdir``), which
    getopt and argparse accept.
    """
    if not flag.startswith("--"):
        return flag in short
    return any(name.startswith(flag) for name in long)


# short flags of samtools view that take no value
_SAMTOOLS_VIEW_SWITCHES = "bC1uhHcpPXMBS?"
# arguments of samtools view that change what it writes instead of selecting reads
_PEAK_FILTER_RESERVED = (
    ("-c", "-o", "-U"),
    ("--count", "--output", "--unoutput", "--output-unselected"),
)
# short flags of macs callpeak that take no value
_MACS_SWITCHES = "Bh"
# arguments of macs callpeak that the rule FindPeaks sets itself, and what sets them
_FINDPEAKS_RESERVED = (
    (
        ("-t",),
        ("--treatment",),
        "the BAM of the sample is given by MONSDA, peaks are called for every "
        "sample of SETTINGS that is no control",
    ),
    (
        ("-c",),
        ("--control",),
        "the control of a sample is set with PEAKS.COMPARABLE",
    ),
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


def check_findpeaks(sample: str, config: dict, tool: str) -> None:
    """the tool option FINDPEAKS of a MACS tool must not set what the rule sets

    The rule FindPeaks gives macs callpeak the BAM (``-t``), the control
    (``-c``), the name and directory of the output (``-n``, ``--outdir``) and
    the format (``-f``). FINDPEAKS comes after them and MACS takes the value
    it reads last: another name or directory leaves the rule without the files
    it expects, after the peak call, and another format reads a paired-end
    sample as single reads without a message.

    Parameters
    ----------
    sample : str
        a sample of the condition, in samplecond form
    config : dict
        config json file parsed by snakemake.common.configfile
    tool : str
        peak caller the option is read for, macs2 or macs3

    Raises
    ------
    ConfigError
        if FINDPEAKS of the condition of the sample holds one of these flags
    """
    tool = str(tool).split("_")[0]
    value = _peak_option(sample, config, tool, "FINDPEAKS")
    if not isinstance(value, str):
        return
    for flag in _option_flags(value, _MACS_SWITCHES):
        for short, long, what in _FINDPEAKS_RESERVED:
            if _reserved_flag(flag, short, long):
                condition = os.sep.join(conditiononly(sample, config))
                msg = (
                    f"PEAKS FINDPEAKS of {tool} for the condition {condition} sets "
                    f"{flag}, which the rule of the peak calling sets itself: "
                    f"{what}. Please remove {flag} from FINDPEAKS."
                )
                log.error(scriptname + ".Params_check_findpeaks: " + msg)
                raise mu.ConfigError(msg)


# samples already named in the warning of peak_filter, the rules ask several times
_PEAK_FILTER_WARNED = set()


def peak_filter(sample: str, config: dict, tool: str) -> str:
    """read filter of a sample for the filtered BAMs of a PEAKS run

    The tool option ``FILTER`` of the condition of the sample, arguments for
    ``samtools view``. A sample without SETTINGS in the sub-config is the
    control of a sample of another condition (one that is skipped for the tool
    or belongs to another analysis set): its ``FILTER`` is the one the generator
    carried in ``CONTROLFILTER`` (peak_control_filters). Without that key (a
    sub-config of an older version) it has none: it is filtered with the
    ``BLACKLIST`` only, a warning names it once.

    Parameters
    ----------
    sample : str
        sample in samplecond form
    config : dict
        config json file parsed by snakemake.common.configfile
    tool : str
        peak caller the options are read for

    Returns
    -------
    str
        arguments for samtools view, empty without FILTER

    Raises
    ------
    ConfigError
        if FILTER is not a string, or holds an argument that changes what
        samtools view writes (``-c``, ``-o``, ``-U``): with ``-U`` the rule
        would not even stop, the BAM is valid and a second file is written
    """
    logid = scriptname + ".Params_peak_filter: "
    tool = str(tool).split("_")[0]
    if not _peak_has_settings(sample, config):
        carried = config.get("CONTROLFILTER")
        carried = carried.get(tool) if mu.dict_inst(carried) else None
        if mu.dict_inst(carried) and sample in carried:
            return str(carried[sample] or "").strip()
        if (sample, tool) not in _PEAK_FILTER_WARNED:
            _PEAK_FILTER_WARNED.add((sample, tool))
            log.warning(
                logid
                + f"Sample {sample} is of a condition without an entry for PEAKS "
                + f"with {tool}, no FILTER is applied to it, only the BLACKLIST "
                + "if one is set"
            )
        return ""
    entry = tool_params(sample, None, config, "PEAKS", tool)
    options = entry.get("OPTIONS") if mu.dict_inst(entry) else None
    value = options.get("FILTER") if mu.dict_inst(options) else None
    if value is None or value == "":
        return ""
    if not isinstance(value, str):
        raise mu.ConfigError(
            f"PEAKS FILTER of {tool} for sample {sample} has to be a string of "
            f"samtools view arguments, got {type(value).__name__}: {value}"
        )
    for flag in _option_flags(value, _SAMTOOLS_VIEW_SWITCHES):
        if _reserved_flag(flag, *_PEAK_FILTER_RESERVED):
            msg = (
                f"PEAKS FILTER of {tool} for sample {sample} holds {flag}: FILTER "
                "selects reads with arguments of samtools view, the BAM is "
                f"written by the filter rule. {flag} makes samtools view write "
                "something else (a count, another file, a second file with the "
                "reads that were not selected), please remove it."
            )
            log.error(logid + msg)
            raise mu.ConfigError(msg)
    return value.strip()


def peak_control_filters(
    config: dict, tool: str, called: list, pool: list, setname: str = None
) -> dict:
    """read filter of the controls that a PEAKS run takes from other conditions

    A PEAKS run (the conditions of one analysis set with an entry for the tool,
    or all of them without sets) filters its own copy of every control. A
    control from a condition of the run is filtered like every sample of it. A
    control from another condition takes the ``FILTER`` of its own entry for
    the tool if its condition has one (a condition of another set), otherwise
    the ``FILTER`` of its IP (a condition without an entry for the tool).

    To be called on the whole config when the sub-config of the run is written,
    the result goes into ``CONTROLFILTER`` of the sub-config (see peak_filter),
    for both engines.

    Parameters
    ----------
    config : dict
        the whole config
    tool : str
        peak caller
    called : list
        samples of the run, in samplecond form
    pool : list
        samples the controls are searched in: called and those of all other
        conditions
    setname : str, optional
        analysis set of the run, for the message

    Returns
    -------
    dict
        {control in samplecond form: FILTER, empty for none} for the controls
        from conditions that are not part of the run

    Raises
    ------
    ConfigError
        if one control without an entry of its own belongs to IP samples of the
        run with different FILTER
    """
    tool = str(tool).split("_")[0]
    own = {_peak_sample(x, config) for x in called}
    conditions = {os.path.dirname(x) for x in own}
    entries = [list(x) for x in _peak_called_conditions(config, tool)]
    found = dict()
    for sample in called:
        control = resolve_peak_control(sample, config, pool)
        if not control or os.path.dirname(control) in conditions:
            continue
        if control.split(os.sep)[:-1] in entries:
            source, value = control, peak_filter(control, config, tool)
        else:
            source = _peak_sample(sample, config)
            value = peak_filter(source, config, tool)
        found.setdefault(control, dict())[source] = value
    ret = dict()
    for control, values in found.items():
        if len(set(values.values())) > 1:
            detail = ", ".join(f"{k}: {v!r}" for k, v in sorted(values.items()))
            key = ".".join(["PEAKS"] + control.split(os.sep)[:-1] + [tool, "OPTIONS", "FILTER"])
            msg = (
                f"PEAKS: the control {control} has no entry for {tool} and takes "
                + f"the FILTER of its IP samples, which differ in {_set_label(setname)} "
                + f"({detail}). One run filters one copy of a control: please give "
                + "these conditions the same FILTER, give the condition of the "
                + f"control an entry for {tool} with its own FILTER ({key}; a "
                + "condition that only holds controls needs no SET for it), or put "
                + "the conditions into different analysis sets (SET in SETTINGS)."
            )
            log.error(scriptname + ".Params_peak_control_filters: " + msg)
            raise mu.ConfigError(msg)
        ret[control] = next(iter(values.values()))
    return ret


def peak_blacklist(sample: str, config: dict):
    """blacklist that applies to a sample, the deepest condition level wins

    ``PEAKS.BLACKLIST`` at the level of the condition of the sample, falling
    back to the step level. An empty value is no value.

    Parameters
    ----------
    sample : str
        sample in samplecond form
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    str or None
        path of the BED file, None without a blacklist

    Raises
    ------
    ConfigError
        if BLACKLIST is not a string
    """
    pconf = config["PEAKS"]
    blacklist = pconf.get("BLACKLIST")
    condition = (
        conditiononly(sample, config)
        if _peak_has_settings(sample, config)
        else sample.split(os.sep)[:-1]
    )
    for k in condition:
        pconf = pconf.get(k) if mu.dict_inst(pconf) else None
        if not mu.dict_inst(pconf):
            break
        if pconf.get("BLACKLIST"):
            blacklist = pconf["BLACKLIST"]
    if not blacklist:
        return None
    if not isinstance(blacklist, str):
        raise mu.ConfigError(
            f"PEAKS BLACKLIST has to be the path of one BED file, "
            f"got {type(blacklist).__name__}: {blacklist}"
        )
    return blacklist


def _carried_sequencing(config: dict, key: str, condition):
    """value of a condition in a SEQUENCING key carried into a sub-config, None without one"""
    node = config.get(key)
    for k in condition:
        if not mu.dict_inst(node):
            return None
        node = node.get(k)
    return node if isinstance(node, str) and node else None


def peak_sequencing(
    sample: str, config: dict, tool: str, pool: list = None, mapper: str = None
) -> str:
    """read layout of a sample of a PEAKS run, e.g. paired or single

    Resolved for the condition of the sample: one PEAKS run covers all
    conditions and they can differ in their layout. ``SEQUENCING`` of PEAKS
    comes first (tool level before condition level before step level), then
    that of MAPPING for the condition, then ``SEQUENCING`` of SETTINGS.

    In the sub-config of a PEAKS run the condition and step level value of
    PEAKS is read from ``PEAKS_SEQUENCING`` and that of MAPPING from
    ``MAPPING_SEQUENCING``, both written per condition by create_subworkflow:
    the ``SEQUENCING`` at the step level of a merged sub-config is the value of
    one of its conditions. In the whole config the sections are read directly.

    A sample of a condition that is skipped for the tool has no SETTINGS in the
    sub-config. It is there as control and is read like the IP samples it is
    the control of, MACS takes both files in one format.

    Parameters
    ----------
    sample : str
        sample in samplecond form
    config : dict
        config json file parsed by snakemake.common.configfile
    tool : str
        peak caller the options are read for
    pool : list, optional
        samples of the run with the samples that are only searched for
        controls, needed for a control of a skipped condition
    mapper : str, optional
        mapper of the run, to read the MAPPING section of the whole config

    Returns
    -------
    str
        first part of the SEQUENCING value (paired, single, ...), empty if
        nothing is known about the sample

    Raises
    ------
    ConfigError
        if a control without SETTINGS belongs to IP samples of different layouts
    """
    tool = str(tool).split("_")[0] if tool else None
    if not _peak_has_settings(sample, config):
        found = dict()
        for x in pool or []:
            if not _peak_has_settings(x, config):
                continue
            if resolve_peak_control(x, config, pool) == sample:
                found[_peak_sample(x, config)] = peak_sequencing(
                    x, config, tool, mapper=mapper
                )
        if len(set(found.values())) > 1:
            msg = (
                f"PEAKS: control {sample} belongs to IP samples of different read "
                f"layouts ({', '.join(f'{k}: {v}' for k, v in sorted(found.items()))}"
                "), one control cannot be single-end and paired-end"
            )
            log.error(scriptname + ".Params_peak_sequencing: " + msg)
            raise mu.ConfigError(msg)
        return next(iter(found.values()), "")
    condition = conditiononly(sample, config)
    paired = checkpaired([sample], config) or ""
    mseq = _carried_sequencing(config, "MAPPING_SEQUENCING", condition)
    if not mseq and mu.dict_inst(config.get("MAPPING")):
        mseq = mapping_sequencing(config, condition, mapper)
    paired = resolve_sequencing(mseq, paired, "")[0]
    if mu.dict_inst(config.get("PEAKS_SEQUENCING")):
        cconf = mu.sub_dict(config.get("PEAKS") or {}, condition)
        entry = cconf.get(tool) if mu.dict_inst(cconf) and tool else None
        pseq = (entry.get("SEQUENCING") if mu.dict_inst(entry) else None) or (
            _carried_sequencing(config, "PEAKS_SEQUENCING", condition)
        )
    else:
        pseq = step_sequencing(config, "PEAKS", condition, tool)
    return resolve_sequencing(pseq, paired, "")[0]


def peak_all_paired(samples: list, config: dict, tool: str, pool: list = None) -> bool:
    """True if every sample of the list is paired-end, see peak_sequencing

    For the calls that take the BAMs of all samples of a PEAKS run at once: an
    option for paired-end reads is only given if it fits all of them.
    """
    return bool(samples) and all(
        peak_sequencing(x, config, tool, pool) == "paired" for x in samples
    )


def peak_bam_format(
    sample: str, bamtype: str, config: dict, tool: str, pool: list = None
) -> str:
    """format MACS reads the BAMs of a sample in, BAMPE or BAM

    BAMPE for a paired-end sample (see peak_sequencing) and every BAM type, MACS
    then takes the fragments from the read pairs. That holds for the BAM types
    of uniquely mapped reads as well: they hold complete pairs (UNIQUEPAIRS of
    MAPPING, the default), and from a pair that lost a mate (UNIQUEPAIRS off)
    MACS still reads the fragment if the first mate is left. MACS
    reads IP and control in one format, so a paired-end IP whose control is not
    paired-end is read as BAM as well.

    Parameters
    ----------
    sample : str
        IP sample in samplecond form
    bamtype : str
        BAM type, e.g. sorted or sorted_unique; the format does not depend on it
    config : dict
        config json file parsed by snakemake.common.configfile
    tool : str
        peak caller the options are read for
    pool : list, optional
        samples of the run with the samples that are only searched for controls

    Returns
    -------
    str
        BAMPE or BAM
    """
    if peak_sequencing(sample, config, tool, pool) != "paired":
        return "BAM"
    control = resolve_peak_control(sample, config, pool or [sample])
    if control and peak_sequencing(control, config, tool, pool) != "paired":
        log.warning(
            scriptname
            + ".Params_peak_bam_format: "
            + f"PEAKS: {sample} is paired-end, its control {control} is not, "
            "both are read as single reads (BAM)"
        )
        return "BAM"
    return "BAMPE"


def peak_hub_id(samples: list, config: dict) -> str:
    """ID of the track hub of a PEAKS run, one hub for all conditions

    The conditions of the samples of the step, path separators replaced by
    ``_``, sorted and joined with ``-`` (``Ecoli_KO-Ecoli_WT``). It does not
    depend on the order of the samples or of the conditions in the config.
    The hub of an analysis set (``ANALYSISSET`` of the sub-config) is named
    after the set.

    Parameters
    ----------
    samples : list
        samples of the PEAKS step
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    str
        hub ID
    """
    if config.get(SET_CONFIG_KEY):
        return str(config[SET_CONFIG_KEY])
    conditions = {
        os.path.dirname(_peak_sample(x, config)).replace(os.sep, "_") for x in samples
    }
    return "-".join(sorted(x for x in conditions if x))


def track_hub_uid(config: dict, sets: str) -> str:
    """prefix of the hub files of a TRACKS run (``-i`` of GenerateTrackDb.py)

    ``TRACKS/<first condition>`` with the path separators of the condition
    replaced by ``_``, as before; for an analysis set (``ANALYSISSET`` of the
    sub-config) ``TRACKS/set-<name>_``, one hub per set.

    Parameters
    ----------
    config : dict
        sub-config of the TRACKS run
    sets : str
        first condition of the sub-config, SETS of the header
    """
    if config.get(SET_CONFIG_KEY):
        return "TRACKS" + os.sep + set_file_prefix(config[SET_CONFIG_KEY]) + "_"
    return "TRACKS" + os.sep + str(sets).replace(os.sep, "_")


def track_hub_options(config: dict, options: str) -> str:
    """arguments of GenerateTrackDb.py for a TRACKS run, with the labels of the hub of a set

    The tool options as given; for an analysis set the name and the labels of
    the hub come first, so that the tool options can still replace them.
    """
    name = config.get(SET_CONFIG_KEY)
    if not name:
        return options
    return (
        f"-b '{name}' --hubshortlabel '{name}' --hublonglabel 'TRACKS {name}' "
        + str(options or "")
    ).strip()


def track_options(config: dict, sample: str) -> str:
    """tool options of the hub call of ucsc for a sample (arguments of GenerateTrackDb.py)

    ``OPTIONS.UCSC`` of the entry of ucsc for the condition of the sample, and
    ``OPTIONS.TRACKS`` if the entry has no key ``UCSC``: the lookup of
    ``track_options`` of ``ucsc.smk``. The Nextflow template gets the result
    per sample (``TRACKMETA``, nf_fetch_params).

    Parameters
    ----------
    config : dict
        sub-config of the TRACKS run
    sample : str
        sample in samplecond form (condition path plus name)
    """
    opts = tool_params(sample, None, config, "TRACKS", "ucsc")["OPTIONS"]
    return str(opts["UCSC"] if "UCSC" in opts else opts.get("TRACKS", ""))


def track_shared_flag(config: dict) -> Optional[str]:
    """ending of the file that marks a shared track as listed in the hub of a set

    ``set-<name>.trackdone`` for the TRACKS run of an analysis set with
    conditions that several sets share (``SHAREDCONDITIONS`` of the
    sub-config, a condition without ``SET`` that only holds controls). The
    tracks of their samples are one file for all sets, and each set has to
    list them in its own hub. None for every other run.

    Parameters
    ----------
    config : dict
        sub-config of the TRACKS run
    """
    name = config.get(SET_CONFIG_KEY)
    if name and config.get(SHARED_CONFIG_KEY):
        return set_file_prefix(name) + ".trackdone"
    return None


def track_done_flag(config: dict, sample: str) -> str:
    """ending of the file that marks the track of a sample as listed in the hub of a TRACKS run

    ``trackdone`` (``<track>.bw.trackdone``), and track_shared_flag for the
    samples of a condition that several analysis sets share.

    Parameters
    ----------
    config : dict
        sub-config of the TRACKS run
    sample : str
        sample in samplecond form (condition path plus name)
    """
    shared = config.get(SHARED_CONFIG_KEY) or ()
    if os.path.dirname(str(sample)) in shared:
        return track_shared_flag(config) or "trackdone"
    return "trackdone"


def peak_track_calls(
    samples: list,
    types: list,
    combo: str,
    tool: str,
    bins: str,
    genome: str,
    hubid: str,
) -> str:
    """shell commands that write the track hub of a PEAKS run

    One GenerateTrackDb.py call per sample and BAM type, sorted by sample and
    type and chained with ``&&``, so the hub files do not depend on the order
    in which the samples were processed. The GenerateTrack process of the
    Nextflow templates builds the same commands.

    Parameters
    ----------
    samples : list
        samples peaks were called for, in samplecond form
    types : list
        BAM types
    combo : str
        tool combination, directory below TRACKS/PEAKS
    tool : str
        peak caller, directory of the logs
    bins : str
        path to the scripts
    genome : str
        genome written to genomes.txt
    hubid : str
        ID of the hub, see peak_hub_id

    Returns
    -------
    str
        the commands, empty without samples
    """
    hubdir = f"TRACKS/PEAKS/{combo}/"
    opt = f"-b '{hubid}' --hubshortlabel '{hubid}' --hublonglabel 'PEAKS {combo} {hubid}'"
    calls = list()
    for sample, stype in sorted((s, t) for s in set(samples) for t in types):
        fw = f"{hubdir}{sample}_peak_{stype}.fw.bw"
        fr = f"{hubdir}{sample}_peak_{stype}.re.bw"
        ol = f"LOGS/{combo}/{sample}/PEAKS/{tool}/peaktrack_{stype}.log"
        # track names carry the condition, sample names can repeat between conditions;
        # UCSC allows letters, digits and underscores only
        name = peak_label(sample) + f"_peak_{stype}"
        calls.append(
            f"mkdir -p $(dirname {fw}) $(dirname {ol}) && "
            f'echo -e "{fw}\\t{name}\\n{fr}\\t{name}"|python3 {bins}/Analysis/GenerateTrackDb.py '
            f"-i {hubdir} -e 1 -f STDIN -u '' -g {genome} {opt} && "
            f"touch {fw}.trackdone && touch {fr}.trackdone 2> {ol}"
        )
    return " && ".join(calls)


def peak_label(sample: str) -> str:
    """label of a sample of a PEAKS run where its path cannot be used

    The sample in samplecond form with everything but letters, digits and
    underscores replaced by ``_`` (``Ecoli/KO/ip1`` is ``Ecoli_KO_ip1``). It
    carries the condition, sample names can repeat between conditions. Used
    for the track names of the hub, the columns of the consensus table and
    in file names that name more than one sample.

    Parameters
    ----------
    sample : str
        sample in samplecond form

    Returns
    -------
    str
        the label
    """
    return re.sub(r"[^A-Za-z0-9_]", "_", str(sample))


def peak_labels(samples: list) -> list:
    """labels of the samples of a PEAKS run, see peak_label

    Parameters
    ----------
    samples : list
        samples in samplecond form

    Returns
    -------
    list
        one label per sample, in the order of samples

    Raises
    ------
    ConfigError
        if two samples get the same label
    """
    labels = [peak_label(x) for x in samples]
    clash = defaultdict(list)
    for sample, label in zip(samples, labels):
        clash[label].append(str(sample))
    clash = {k: v for k, v in clash.items() if len(v) > 1}
    if clash:
        msg = (
            "PEAKS: samples that differ only in characters other than letters, digits "
            "and underscores get the same label, please rename one of them: "
            + "; ".join(f"{', '.join(v)} -> {k}" for k, v in sorted(clash.items()))
        )
        log.error(scriptname + ".Params_peak_labels: " + msg)
        raise mu.ConfigError(msg)
    return labels


def peak_groups(samples: list, config: dict) -> list:
    """group of each sample of a PEAKS run

    The lookup of the DE step (get_reps): the entry of ``SETTINGS.GROUPS`` of
    the condition of the sample at the position the sample has in ``SAMPLES``.
    The label is not qualified by the condition, samples of two conditions
    with the same label are one group.

    Parameters
    ----------
    samples : list
        samples in samplecond form
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    list
        one group label per sample, in the order of samples. Empty for a
        sample without a group: no ``GROUPS`` in its condition, a list
        shorter than ``SAMPLES`` or an empty entry
    """
    groups = list()
    for sample in samples:
        parts = str(sample).split(os.sep)
        settings = mu.sub_dict(config["SETTINGS"], parts[:-1])
        names = settings.get("SAMPLES") if mu.dict_inst(settings) else None
        labels = settings.get("GROUPS") if mu.dict_inst(settings) else None
        group = ""
        if (
            isinstance(names, (list, tuple))
            and isinstance(labels, (list, tuple))
            and parts[-1] in names
        ):
            idx = list(names).index(parts[-1])
            if idx < len(labels) and labels[idx] is not None:
                group = str(labels[idx]).strip()
        groups.append(group)
    return groups


def peak_minreps(samples: list, config: dict, tool: str) -> int:
    """replicates of one group that have to support a consensus peak

    Read from the tool option ``CONSENSUS`` (``"minreps=3"``) of the
    conditions of the samples. There is one consensus set for all conditions
    of a PEAKS run: a condition without the option follows the others, two
    conditions with different values are an error.

    Parameters
    ----------
    samples : list
        IP samples in samplecond form
    config : dict
        config json file parsed by snakemake.common.configfile
    tool : str
        peak caller the options are read for

    Returns
    -------
    int
        the value of minreps, 2 if no condition sets it

    Raises
    ------
    ConfigError
        if CONSENSUS is not ``minreps=<number above 0>`` or differs between
        conditions
    """
    logid = scriptname + ".Params_peak_minreps: "
    tool = str(tool).split("_")[0]
    found = dict()
    for sample in samples:
        condition = os.path.dirname(str(sample))
        if condition in found:
            continue
        entry = tool_params(sample, None, config, "PEAKS", tool)
        options = entry.get("OPTIONS") if mu.dict_inst(entry) else None
        value = options.get("CONSENSUS") if mu.dict_inst(options) else None
        if value is None or (isinstance(value, str) and not value.strip()):
            found[condition] = None
            continue
        match = (
            re.fullmatch(r"\s*minreps\s*=\s*([0-9]+)\s*", value, flags=re.IGNORECASE)
            if isinstance(value, str)
            else None
        )
        if not match or int(match.group(1)) < 1:
            msg = (
                f"PEAKS CONSENSUS of {tool} for condition {condition} has to be a "
                f"string of the form minreps=<number of replicates, at least 1>, "
                f"e.g. minreps=2, got {type(value).__name__}: {value}"
            )
            log.error(logid + msg)
            raise mu.ConfigError(msg)
        found[condition] = int(match.group(1))
    found = {k: v for k, v in found.items() if v is not None}
    if len(set(found.values())) > 1:
        msg = (
            f"PEAKS CONSENSUS of {tool} differs between conditions "
            f"({', '.join(f'{k}: {v}' for k, v in sorted(found.items()))}), but one "
            "consensus peak set is built for all conditions of the run. Please set "
            "the same minreps for all of them"
        )
        log.error(logid + msg)
        raise mu.ConfigError(msg)
    return next(iter(found.values()), 2)


def peak_idr(config: dict) -> bool:
    """IDR between the replicates of a PEAKS run is switched on

    Opt-in with ``"IDR": true`` at the top level of ``PEAKS``. The words
    true, yes, on, 1 and false, no, off, 0 are read as well, anything else is
    an error: a string that is not empty would otherwise count as true.

    Parameters
    ----------
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    bool
        True if IDR is to be run, False without the key

    Raises
    ------
    ConfigError
        if the value is neither true nor false
    """
    return _peak_switch(
        config, "IDR", "Arguments for idr are set with the tool option IDR"
    )


def peak_idr_no_pairs(config: dict) -> str:
    """warning of a PEAKS run with IDR switched on and no replicate pair

    One text for both engines: peakidr.smk logs it when the sub-workflow of the
    run is parsed, the Nextflow generator when it resolves the pairs. It names
    the analysis set of the run (``ANALYSISSET`` of the sub-config), every set
    is a run of its own and several of them can be without a pair.
    """
    name = config.get(SET_CONFIG_KEY)
    where = f"in {_set_label(name)} " if name else ""
    return (
        f"PEAKIDR: IDR is switched on, but {where}no group of SETTINGS GROUPS "
        + "has two IP samples, the tables stay empty"
    )


def _peak_switch(config: dict, key: str, hint: str) -> bool:
    """value of a true/false key at the top level of PEAKS, False without it

    The words true, yes, on, 1 and false, no, off, 0 are read as well. Anything
    else is a ConfigError that ends with hint.
    """
    value = (config.get("PEAKS") or {}).get(key)
    if value is None:
        return False
    if isinstance(value, bool):
        return value
    if isinstance(value, (int, str)):
        word = str(value).strip().lower()
        if word in ("true", "yes", "on", "1"):
            return True
        if word in ("", "false", "no", "off", "0"):
            return False
    msg = (
        f"PEAKS {key} has to be true or false, got {type(value).__name__}: {value}. "
        + hint
    )
    log.error(f"{scriptname}.Params_peak_{key.lower()}: {msg}")
    raise mu.ConfigError(msg)


def peak_chipqc(config: dict) -> bool:
    """ChIP QC of a PEAKS run is switched on

    Opt-in with ``"CHIPQC": true`` at the top level of ``PEAKS``, read like
    ``IDR`` (peak_idr): true, yes, on, 1 and false, no, off, 0, anything else
    is an error.

    Parameters
    ----------
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    bool
        True if the QC rules are to be run, False without the key

    Raises
    ------
    ConfigError
        if the value is neither true nor false
    """
    return _peak_switch(
        config,
        "CHIPQC",
        "Arguments for the QC tools are set with the tool options FINGERPRINT, "
        "PROFILE, CROSSCORR, PRESEQ and ANNOTATE",
    )


def get_idr_pairs(samples: list, config: dict, pool: list = None) -> dict:
    """replicate pairs of a PEAKS run for IDR

    Per group every unordered pair of its IP samples. Groups are the labels
    of ``SETTINGS.GROUPS`` as for the consensus peak set (peak_groups), not
    qualified by the condition. A sample that is the control of another one
    is in no pair. Samples without a group are in no pair either: nothing says
    that they are replicates of each other.

    Parameters
    ----------
    samples : list
        samples of the PEAKS step, IP samples and controls, as for set_pairing
    config : dict
        config json file parsed by snakemake.common.configfile
    pool : list, optional
        samples to search the controls in, by default samples, see set_pairing

    Returns
    -------
    dict
        group label -> sorted list of pairs (tuples of two samples in
        samplecond form, the first one sorts before the second), in the order
        of the labels. A group with one IP sample has an empty list
    """
    logid = scriptname + ".Params_get_idr_pairs: "
    ips = sorted({_peak_sample(x, config) for x in set_pairing(samples, config, pool)})
    members = defaultdict(list)
    nogroup = list()
    for sample, group in zip(ips, peak_groups(ips, config)):
        if group:
            members[group].append(sample)
        else:
            nogroup.append(sample)
    if nogroup:
        log.warning(
            logid
            + "No IDR for samples without a group in SETTINGS GROUPS, replicates "
            + "are the samples of one group: "
            + ", ".join(nogroup)
        )
    return {g: list(itertools.combinations(members[g], 2)) for g in sorted(members)}


def peak_idr_names(pairs: dict) -> dict:
    """file names of the replicate pairs of a PEAKS run

    ``<group>/<a>_vs_<b>`` below the IDR directory, with the labels of the
    two samples (peak_label). The group label is a free text of the config,
    it is turned into one directory name the same way.

    Parameters
    ----------
    pairs : dict
        pairs per group, see get_idr_pairs

    Returns
    -------
    dict
        name of the pair -> the two samples in samplecond form

    Raises
    ------
    ConfigError
        if two pairs get the same name
    """
    names = dict()
    for group, members in pairs.items():
        for a, b in members:
            name = os.sep.join([peak_label(group), f"{peak_label(a)}_vs_{peak_label(b)}"])
            if name in names:
                msg = (
                    f"PEAKS IDR: the pairs {' and '.join(names[name])} and {a} and {b} "
                    f"get the same file name {name}, please rename a sample or a group"
                )
                log.error(scriptname + ".Params_peak_idr_names: " + msg)
                raise mu.ConfigError(msg)
            names[name] = (a, b)
    return names


def _peak_option(sample: str, config: dict, tool: str, key: str):
    """tool option of the PEAKS entry of the condition of a sample, None if not set"""
    entry = tool_params(sample, None, config, "PEAKS", str(tool).split("_")[0])
    options = entry.get("OPTIONS") if mu.dict_inst(entry) else None
    return options.get(key) if mu.dict_inst(options) else None


def peak_idr_filetype(pair: tuple, config: dict, tool: str) -> str:
    """type of the peak files of a replicate pair

    ``broadPeak`` if ``FINDPEAKS`` of the condition of a sample holds the
    option ``--broad``, ``narrowPeak`` otherwise, as the peak calling rule
    decides it.

    Parameters
    ----------
    pair : tuple
        two samples in samplecond form
    config : dict
        config json file parsed by snakemake.common.configfile
    tool : str
        peak caller the options are read for

    Returns
    -------
    str
        narrowPeak or broadPeak, empty if the two samples differ: one file
        type is given to idr, such a pair cannot be compared
    """
    types = {
        "broadPeak"
        if "--broad" in str(_peak_option(x, config, tool, "FINDPEAKS") or "").split()
        else "narrowPeak"
        for x in pair
    }
    return types.pop() if len(types) == 1 else ""


def peak_idr_options(pair: tuple, config: dict, tool: str) -> str:
    """extra arguments of idr for a replicate pair, the tool option ``IDR``

    Parameters
    ----------
    pair : tuple
        two samples in samplecond form
    config : dict
        config json file parsed by snakemake.common.configfile
    tool : str
        peak caller the options are read for

    Returns
    -------
    str
        arguments for idr, empty without the option

    Raises
    ------
    ConfigError
        if IDR is not a string, or differs between the conditions of the two
        samples: they are compared in one idr call
    """
    logid = scriptname + ".Params_peak_idr_options: "
    tool = str(tool).split("_")[0]
    found = list()
    for sample in pair:
        value = _peak_option(sample, config, tool, "IDR")
        if value is None:
            value = ""
        if not isinstance(value, str):
            msg = (
                f"PEAKS IDR of {tool} for sample {sample} has to be a string of "
                f"idr arguments, got {type(value).__name__}: {value}"
            )
            log.error(logid + msg)
            raise mu.ConfigError(msg)
        found.append(value.strip())
    if len(set(found)) > 1:
        msg = (
            f"PEAKS IDR of {tool} differs between the samples {' and '.join(pair)} "
            f"('{found[0]}' and '{found[1]}'). They are of one group and compared "
            "in one idr call, please set the same option for their conditions"
        )
        log.error(logid + msg)
        raise mu.ConfigError(msg)
    return found[0] if found else ""


def peak_qc_option(sample: str, config: dict, tool: str, key: str) -> str:
    """extra arguments of a QC tool of a PEAKS run for one sample

    The tool option ``key`` (``CROSSCORR``, ``PRESEQ``, ``ANNOTATE``) of the condition of
    the sample. A sample of a condition without an entry for the tool (the
    control of a sample of another condition) has none.

    Parameters
    ----------
    sample : str
        sample in samplecond form
    config : dict
        config json file parsed by snakemake.common.configfile
    tool : str
        peak caller the options are read for
    key : str
        name of the tool option

    Returns
    -------
    str
        arguments for the QC tool, empty without the option

    Raises
    ------
    ConfigError
        if the option is not a string
    """
    tool = str(tool).split("_")[0]
    if not _peak_has_settings(sample, config):
        return ""
    value = _peak_option(sample, config, tool, key)
    if value is None:
        return ""
    if not isinstance(value, str):
        msg = (
            f"PEAKS {key} of {tool} for sample {sample} has to be a string of "
            f"arguments, got {type(value).__name__}: {value}"
        )
        log.error(scriptname + ".Params_peak_qc_option: " + msg)
        raise mu.ConfigError(msg)
    return value.strip()


def _set_multiqc_title(value: str, setname: str) -> str:
    """arguments of MultiQC with the name of the analysis set in the title of the report"""
    args = shlex.split(value or "")
    for i, arg in enumerate(args):
        if arg in ("--title", "-i") and i + 1 < len(args):
            args[i + 1] = f"{args[i + 1]} {setname}"
            break
        if arg.startswith("--title="):
            args[i] = f"{arg} {setname}"
            break
    else:
        args += ["--title", setname]
    return " ".join(shlex.quote(x) for x in args)


def peak_qc_run_option(
    samples: list, config: dict, tool: str, key: str, setname: str = None
) -> str:
    """extra arguments of a QC tool that is called once for a PEAKS run

    The tool option ``key`` (``FINGERPRINT``, ``PROFILE``, ``ANNOTATE`` for
    the consensus set) of the conditions of the samples. One call covers the
    samples of all conditions: a condition without the option follows the
    others, two conditions with different values are an error.

    The run of an analysis set (``setname``, by default ``ANALYSISSET`` of the
    sub-config) gets the name of the set into the title of its MultiQC report
    (``MULTI``): appended to a title of the option, the title without one.

    Parameters
    ----------
    samples : list
        samples in samplecond form
    config : dict
        config json file parsed by snakemake.common.configfile
    tool : str
        peak caller the options are read for
    key : str
        name of the tool option

    Returns
    -------
    str
        arguments for the QC tool, empty if no condition sets the option

    Raises
    ------
    ConfigError
        if the option is not a string or differs between conditions
    """
    tool = str(tool).split("_")[0]
    setname = setname or config.get(SET_CONFIG_KEY)
    found = dict()
    for sample in samples:
        condition = os.path.dirname(str(sample))
        if condition in found:
            continue
        found[condition] = peak_qc_option(sample, config, tool, key)
    found = {k: v for k, v in found.items() if v}
    if len(set(found.values())) > 1:
        msg = (
            f"PEAKS {key} of {tool} differs between conditions "
            f"({', '.join(f'{k}: {v}' for k, v in sorted(found.items()))}), but it "
            "is used in one call for all conditions of the run"
            + (f" of {_set_label(setname)}" if setname else "")
            + ". Please set the same option for all of them"
        )
        log.error(scriptname + ".Params_peak_qc_run_option: " + msg)
        raise mu.ConfigError(msg)
    value = next(iter(found.values()), "")
    if key == "MULTI" and setname:
        return _set_multiqc_title(value, setname)
    return value


# MACS tools, only their PEAKS run writes the consensus set and the filtered BAMs
DE_PEAK_TOOLS = ("macs2", "macs3")


def de_counton(config: dict) -> str:
    """features the DE step counts on

    ``"COUNTON": "peaks"`` at the top level of DE counts the reads on the
    consensus peaks of a PEAKS run instead of on the genes of the annotation.

    Parameters
    ----------
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    str
        'peaks' or 'genes', the default without the key or with an empty value

    Raises
    ------
    ConfigError
        for any other value, a typo must not silently run the gene mode
    """
    de = config.get("DE")
    value = de.get("COUNTON") if mu.dict_inst(de) else None
    if value is None or (isinstance(value, str) and not value.strip()):
        return "genes"
    if isinstance(value, str) and value.strip().lower() in ("peaks", "genes"):
        return value.strip().lower()
    msg = f"DE.COUNTON has to be 'peaks' or 'genes' (default), got {value!r}"
    log.error(scriptname + ".Params_de_counton: " + msg)
    raise mu.ConfigError(msg)


def de_peak_dir(config: dict, scombo: str) -> str:
    """directory of the PEAKS run that DE on consensus peaks reads

    ``PEAKS/<combination>/<tool>``, for the DE run of an analysis set the PEAKS
    run of the same set, ``PEAKS/<combination>/<tool>-<set>``. The one place
    that knows this path, for both engines.

    Parameters
    ----------
    config : dict
        sub-config of the DE run
    scombo : str
        tool combination of the steps before, can be empty
    """
    return os.sep.join(
        [x for x in ["PEAKS", scombo, resolve_peak_env(config, rundir=True)] if x]
    )


def resolve_peak_env(config: dict, rundir: bool = False) -> str:
    """MACS tool of the PEAKS run that DE on consensus peaks counts on

    ``DE.PEAKTOOL`` if set, otherwise the only MACS tool in ``PEAKS.TOOLS``.
    The sub-config of the DE step has no PEAKS section, create_subworkflow
    writes the resolved tool into its ``DE.PEAKTOOL``.

    Parameters
    ----------
    config : dict
        config json file parsed by snakemake.common.configfile
    rundir : bool, optional
        True returns the directory of that PEAKS run below
        ``PEAKS/<combination>`` instead: the tool, and for the DE run of an
        analysis set (``ANALYSISSET`` of the sub-config) the tool with the set
        (set_tool_dir). See de_peak_dir

    Returns
    -------
    str
        macs2 or macs3

    Raises
    ------
    ConfigError
        if DE.PEAKTOOL is no MACS tool or no tool of the PEAKS step, and
        without DE.PEAKTOOL if PEAKS is missing, has no MACS tool or several
    """
    lead = "DE.COUNTON is 'peaks' but "
    known = ", ".join(DE_PEAK_TOOLS)
    de = config.get("DE")
    peaktool = de.get("PEAKTOOL") if mu.dict_inst(de) else None
    peaks = config.get("PEAKS")
    tools = None
    if mu.dict_inst(peaks) and mu.dict_inst(peaks.get("TOOLS")):
        tools = [str(x) for x in peaks["TOOLS"]]
    if peaktool is not None and peaktool != "":
        if not isinstance(peaktool, str) or peaktool not in DE_PEAK_TOOLS:
            msg = (
                lead
                + f"DE.PEAKTOOL is {peaktool!r}, the consensus peaks are only "
                + f"written by {known}"
            )
        elif tools is not None and peaktool not in tools:
            msg = (
                lead
                + f"DE.PEAKTOOL {peaktool} is not a tool of the PEAKS step "
                + f"(PEAKS.TOOLS: {', '.join(tools)})"
            )
        else:
            return set_tool_dir(peaktool, config.get(SET_CONFIG_KEY)) if rundir else peaktool
    elif not mu.dict_inst(peaks):
        msg = (
            lead
            + "the config has no PEAKS section, DE counts on the consensus "
            + f"peaks of a PEAKS run with {known}"
        )
    else:
        macs = [x for x in (tools or []) if x in DE_PEAK_TOOLS]
        if len(macs) == 1:
            return set_tool_dir(macs[0], config.get(SET_CONFIG_KEY)) if rundir else macs[0]
        if macs:
            msg = (
                lead
                + f"PEAKS.TOOLS has several MACS tools ({', '.join(macs)}), set "
                + "DE.PEAKTOOL to one of them"
            )
        else:
            msg = (
                lead
                + f"PEAKS.TOOLS has no MACS tool ({known}), only these write the "
                + "consensus peaks"
            )
    log.error(scriptname + ".Params_resolve_peak_env: " + msg)
    raise mu.ConfigError(msg)


def _peak_called_conditions(config: dict, tool: str) -> list:
    """conditions with an entry for the tool in PEAKS, peaks are called for their samples"""
    ret = list()
    for condition in sequencing_keysets(config):
        node, found = config.get("PEAKS"), True
        for key in list(condition) + [tool]:
            if not mu.dict_inst(node) or key not in node:
                found = False
                break
            node = node[key]
        if found:
            ret.append(condition)
    return ret


# samples already named in a warning of de_peak_samples, DE asks for its samples several times
_DE_PEAK_WARNED = set()


def _de_has_entry(config: dict, condition) -> bool:
    """True if the condition has an entry in DE"""
    de = config.get("DE")
    return bool(mu.dict_inst(de)) and len(mu.get_from_dict(de, list(condition))) > 0


def de_peak_groups(samples: list, config: dict) -> list:
    """groups of the samples DE on consensus peaks counts

    The groups the count table has a column for. The controls of the peak
    calling and the samples in DE.EXCLUDE are not counted, a group that only
    they belong to is not part of it (see peak_groups for the lookup).

    Parameters
    ----------
    samples : list
        the DE samples, e.g. SAMPLES of the sub-config of the DE step
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    list
        the group labels, sorted, each one once
    """
    groups = peak_groups([_peak_sample(x, config) for x in samples], config)
    return sorted({x for x in groups if x})


def _check_de_conditions(config: dict, controls: set, discover, conditions=None) -> list:
    """conditions without an entry in DE, none of them may hold a sample to count

    A condition whose samples are all controls of the peak calling (or in
    DE.EXCLUDE) needs no entry in DE: nothing of it is counted, DE is generated
    without it. Returns these conditions.
    """
    logid = scriptname + ".Params_de_peak_samples: "
    skipped = list()
    for condition in sequencing_keysets(config) if conditions is None else conditions:
        if _de_has_entry(config, condition):
            continue
        left = [
            x
            for x in discover(config, [condition], "DE")
            if _peak_sample(x, config) not in controls
        ]
        if left:
            msg = (
                f"DE.COUNTON is 'peaks' but the condition {os.sep.join(condition)} "
                + f"has no entry in DE and its sample(s) {', '.join(left)} are no "
                + "controls of the peak calling, they would have to be counted. "
                + "Please add a DE entry for the condition or list the samples "
                + "in DE.EXCLUDE."
            )
            log.error(logid + msg)
            raise mu.ConfigError(msg)
        skipped.append(condition)
    return skipped


def _check_de_comparisons(config: dict, samples: list, setname: str = None) -> None:
    """the comparisons of DE on consensus peaks need a counted sample for every group

    The R step stops on a group that is no column of the count table, after
    the mapping, the peak calling and the counting. With analysis sets the
    samples are those of one set: DE.COMPARABLE holds for every set, each set
    that runs DE needs the groups of every comparison.
    """
    logid = scriptname + ".Params_de_peak_samples: "
    lead = "DE.COUNTON is 'peaks' but "
    if setname:
        lead += f"in {_set_label(setname)} "
    hint = (
        "the controls of the peak calling and the samples in DE.EXCLUDE are "
        + "not counted"
    )
    groups = de_peak_groups(samples, config)
    comparable = config["DE"].get("COMPARABLE")
    msg = None
    if not comparable:
        if len(groups) < 2:
            have = (
                f"are all of the group {groups[0]}"
                if groups
                else "have no group in SETTINGS"
            )
            msg = (
                lead
                + "DE has no COMPARABLE and there is nothing to compare: the "
                + f"counted samples {have} ({hint}). Please check GROUPS in "
                + "SETTINGS or set DE.COMPARABLE."
            )
    elif mu.dict_inst(comparable):
        missing = dict()  # comparison -> its groups without a counted sample
        for name, sides in comparable.items():
            for side in sides if isinstance(sides, (list, tuple)) else []:
                for group in side if isinstance(side, (list, tuple)) else [side]:
                    if str(group) not in groups:
                        missing.setdefault(str(name), dict())[str(group)] = None
        if missing:
            # each comparison once, with all its groups
            problems = [
                f"the comparison {name} of DE.COMPARABLE names the "
                + f"group{'s' if len(lost) > 1 else ''} {' and '.join(lost)}"
                for name, lost in missing.items()
            ]
            several = sum(len(x) for x in missing.values()) > 1
            msg = (
                lead
                + "; ".join(problems)
                + f", which {'have' if several else 'has'} no counted sample: "
                + f"{hint}. Groups with counted samples: "
                + f"{', '.join(groups) if groups else 'none'}"
            )
            if setname:
                msg += (
                    ". DE.COMPARABLE holds for every analysis set: the groups of "
                    + "its comparisons have to exist in each set that runs DE. A "
                    + "set that is not to be compared needs no entry in DE"
                )
    if msg:
        log.error(logid + msg)
        raise mu.ConfigError(msg)


def _de_peak_runs(config: dict) -> list:
    """the runs of DE on consensus peaks: (set, all conditions with that SET)

    ``[(None, None)]`` without analysis sets in DE, one run over all
    conditions. The conditions of a set include those without an entry in DE,
    they belong to the PEAKS run of the set and can hold its controls.
    """
    groups = step_sets(config, "DE")
    if not groups or None in groups:
        return [(None, None)]
    names = check_set_names(config)
    return [(name, [list(c) for c, n in names.items() if n == name]) for name in groups]


def _de_peak_called(config: dict, tool: str, discover, conditions=None) -> list:
    """samples peaks are called for with the tool, of all conditions or of those given"""
    called = [
        x
        for x in _peak_called_conditions(config, tool)
        if conditions is None or list(x) in conditions
    ]
    return discover(config, called, "PEAKS")


def de_peak_samples(samples: list, config: dict, settings: bool = False) -> list:
    """DE samples for DE on consensus peaks, see _de_peak_samples_set

    With analysis sets (``SET`` in SETTINGS) every set that takes part in DE is
    a run of its own on the PEAKS run of the same set: the controls are those
    of the peak calling of the set, a sample that is only the control of an IP
    of another set is counted in its own. The checks are made per set.
    """
    runs = _de_peak_runs(config)
    if runs == [(None, None)]:
        return _de_peak_samples_set(samples, config, settings)
    samples = list(dict.fromkeys(samples))
    names = check_set_names(config)
    discover = _settings_samples if settings else get_condition_samples
    keep, controls, unresolved = list(), set(), None
    for name, conditions in runs:
        prefixes = tuple(os.sep.join(x) + os.sep for x in conditions)
        mine = [x for x in samples if _peak_sample(x, config).startswith(prefixes)]
        keep.extend(_de_peak_samples_set(mine, config, settings, name, conditions))
        try:
            called = _de_peak_called(config, resolve_peak_env(config), discover, conditions)
            pool = discover(config, sequencing_keysets(config), "PEAKS")
            controls |= get_peak_controls(config, called, pool) if called else set()
        except mu.ConfigError as err:
            if not settings:
                raise
            unresolved = unresolved or (name, err)
    # conditions without SET hold no sample to count, e.g. the inputs of all sets
    unassigned = [list(c) for c, n in names.items() if n is None]
    if unassigned:
        try:
            _check_de_conditions(config, controls, discover, unassigned)
        except mu.ConfigError:
            if unresolved is None:
                raise
            # the controls of a set did not resolve, so its inputs look like
            # samples to count: the cause is the control, not a missing DE entry
            name, err = unresolved
            msg = (
                "DE.COUNTON is 'peaks' but the controls of the peak calling of "
                + f"{_set_label(name)} cannot be resolved, so the samples to "
                + f"count cannot be told from the controls: {err}"
            )
            log.error(scriptname + ".Params_de_peak_samples: " + msg)
            raise mu.ConfigError(msg) from err
    return [x for x in samples if x in keep]


def _de_peak_samples_set(
    samples: list,
    config: dict,
    settings: bool = False,
    setname: str = None,
    conditions: list = None,
) -> list:
    """DE samples for DE on consensus peaks, of one run

    The controls (inputs) of the peak calling are no DE samples. Every other
    sample has to be an IP sample of the PEAKS run of resolve_peak_env, only
    those have a filtered BAM to count in. Controls are resolved as in the
    PEAKS step: for the samples of the conditions with an entry for the tool,
    searched in the samples of all conditions.

    For the run of an analysis set, ``setname`` is its name and ``conditions``
    are the conditions with that ``SET``: the PEAKS run, the conditions
    without an entry in DE and the comparisons are those of the set.

    What is left are the samples that are counted. A condition without an
    entry in DE must not hold one of them, and the comparisons of DE have to
    work with their groups: every group of DE.COMPARABLE needs a counted
    sample, and without DE.COMPARABLE (all against all, see
    comparable_as_string) there have to be two groups.

    Parameters
    ----------
    samples : list
        samples of the DE step, DE.EXCLUDE applied
    config : dict
        the whole config with its PEAKS section
    settings : bool, optional
        True before the FASTQ files are in place: the samples of the PEAKS run
        are taken as SETTINGS lists them. What needs the samples found in
        FASTQ is then left to the call without it: a control that does not
        resolve and a DE sample without called peaks are no error

    Returns
    -------
    list
        samples without the controls, order and form as given, each sample
        once

    Raises
    ------
    ConfigError
        if the peak tool cannot be resolved, a sample that is no control is
        not called in the PEAKS run, a condition without an entry in DE holds
        a sample that is no control, a comparison names a group without a
        counted sample, or there is nothing to compare
    """
    logid = scriptname + ".Params_de_peak_samples: "
    lead = "DE.COUNTON is 'peaks' but "
    tool = resolve_peak_env(config)
    if not mu.dict_inst(config.get("PEAKS")):
        msg = (
            lead
            + "the config has no PEAKS section to resolve the controls of the "
            + "peak calling from"
        )
        log.error(logid + msg)
        raise mu.ConfigError(msg)
    discover = _settings_samples if settings else get_condition_samples
    pool = discover(config, sequencing_keysets(config), "PEAKS")
    called = _de_peak_called(config, tool, discover, conditions)
    try:
        controls = get_peak_controls(config, called, pool) if called else set()
    except mu.ConfigError:
        if settings:
            return list(samples)
        raise
    ips = {_peak_sample(x, config) for x in called} - controls
    # each sample once: in a condition tree with a leaf name below two branches
    # the samples are listed twice, and would be counted twice
    samples = list(dict.fromkeys(samples))
    keep = [x for x in samples if _peak_sample(x, config) not in controls]
    missing = sorted({_peak_sample(x, config) for x in keep} - ips)
    if missing and not settings:
        msg = (
            lead
            + f"no peaks are called with {tool} for the DE sample(s) "
            + f"{', '.join(missing)} (listed in PEAKS.EXCLUDE, or the condition "
            + f"has no entry for {tool} in PEAKS), so there is no filtered BAM "
            + "to count in. Please list them in DE.EXCLUDE or call peaks for them."
        )
        log.error(logid + msg)
        raise mu.ConfigError(msg)
    _check_de_conditions(config, controls, discover, conditions)
    if keep:
        _check_de_comparisons(config, keep, setname)
    dropped = [x for x in samples if x not in keep]
    if dropped and not settings:
        log.info(
            logid
            + "Controls of the peak calling are no DE samples: "
            + ", ".join(dropped)
        )
        # an IP that is the control of another IP: PEAKS does not call it, its
        # group is counted with one sample less
        names = {_peak_sample(x, config): x for x in called}
        for name in sorted({_peak_sample(x, config) for x in dropped} & set(names)):
            if name in _DE_PEAK_WARNED:
                continue
            own = resolve_peak_control(names[name], config, pool)
            if not own:
                continue
            _DE_PEAK_WARNED.add(name)
            users = sorted(
                k
                for k, v in names.items()
                if k != name and resolve_peak_control(v, config, pool) == name
            )
            log.warning(
                logid
                + f"{name} is the control of {', '.join(users)} in PEAKS and has a "
                + f"control of its own ({own}). As a control it is not called with "
                + f"{tool} and is no DE sample, its group is counted without it."
            )
    return keep


def de_peak_conditions(config: dict, conditions: list) -> list:
    """conditions the DE step on consensus peaks is generated for

    Those with an entry in DE. A condition without one is left out if all its
    samples are controls of the peak calling or listed in DE.EXCLUDE, e.g. the
    inputs in a condition of their own: nothing of it is counted.

    Parameters
    ----------
    config : dict
        the whole config with its PEAKS section
    conditions : list
        conditions of the run

    Returns
    -------
    list
        the conditions with an entry in DE, as given and in the given order

    Raises
    ------
    ConfigError
        if a condition without an entry in DE holds a sample that is no
        control and not excluded, naming the condition
    """
    logid = scriptname + ".Params_de_peak_conditions: "
    left = [x for x in conditions if not _de_has_entry(config, x)]
    if left:
        tool = resolve_peak_env(config)
        pool = get_condition_samples(config, sequencing_keysets(config), "PEAKS")
        runs = _de_peak_runs(config)
        check, controls = left, set()
        if runs != [(None, None)]:
            # the controls of the peak calling of each set that runs DE; a
            # condition of a set that does not run DE is left out without a check
            names = check_set_names(config)
            desets = {name for name, _ in runs}
            check = [
                x for x in left if names.get(tuple(x)) is None or names[tuple(x)] in desets
            ]
        for _, setconds in runs:
            called = _de_peak_called(config, tool, get_condition_samples, setconds)
            controls |= get_peak_controls(config, called, pool) if called else set()
        for condition in _check_de_conditions(
            config, controls, get_condition_samples, check
        ):
            log.info(
                logid
                + f"DE.COUNTON is 'peaks': the condition {os.sep.join(condition)} "
                + "has no entry in DE, its samples are controls of the peak "
                + "calling or excluded. DE is generated without it."
            )
    return [x for x in conditions if x not in left]


def de_peak_guard(
    saf: str, bam: str, logfile: str, threads: int = 1, sample: str = None
) -> str:
    """shell checks of DE on consensus peaks that run before featureCounts

    Text for the shell of the count rule, empty in gene mode so that the
    command there is the one without them. Stops with exit code 1 and one line
    in the log of the rule and on stderr

    - for a consensus set without a peak: featureCounts exits 255 on a SAF
      without features,
    - for a filtered BAM without reads: featureCounts then stops for
      paired-end reads with a message about the library type, for single-end
      reads the R step fails on a column of zeros.

    Parameters
    ----------
    saf : str
        SAF file of the consensus set
    bam : str
        filtered BAM of the sample
    logfile : str
        log of the rule
    threads : int, optional
        threads of the rule, by default 1
    sample : str, optional
        the sample with its condition path, the form DE.EXCLUDE takes for one
        sample. The message for a BAM without reads names it

    Returns
    -------
    str
        the checks, ending with a separator
    """
    named = f"the sample {sample}" if sample else "the sample"
    return (
        f"if [[ $(tail -n +2 {saf} | grep -c . || true) -lt 1 ]]; then "
        f"echo 'ERROR: consensus peak set is empty, nothing to count' | tee {logfile} >&2; exit 1; fi; "
        f"dereads=$(samtools view -c -@ {threads} {bam} 2> {logfile}); "
        "if [[ $dereads -lt 1 ]]; then "
        f"echo 'ERROR: no reads in {bam}, list {named} in DE.EXCLUDE' | tee {logfile} >&2; exit 1; fi; "
    )


def check_de_counton(config: dict) -> str:
    """validate DE on consensus peaks before anything is generated

    The same check for Snakemake and Nextflow runs.

    Parameters
    ----------
    config : dict
        the whole config

    Returns
    -------
    str
        'peaks' or 'genes', see de_counton. Always 'genes' without DE in WORKFLOWS

    Raises
    ------
    ConfigError
        for COUNTON or PEAKTOOL below the top level of DE, where nothing
        reads them, for a value of DE.COUNTON that cannot be read, and in peak
        mode without PEAKS before DE in WORKFLOWS, without
        a MACS tool to take the peaks from (resolve_peak_env), with DE.POSTDE
        enabled, with another COUNTTOOL than featureCounts, and for what
        de_peak_samples finds in the samples SETTINGS lists: a condition
        without an entry in DE that holds a sample to count, a comparison
        that names a group without a counted sample, nothing to compare
    """
    logid = scriptname + ".Params_check_de_counton: "
    lead = "DE.COUNTON is 'peaks' but "
    workflows = [x.strip() for x in str(config.get("WORKFLOWS", "")).split(",")]
    de = config.get("DE")
    if "DE" not in workflows or not mu.dict_inst(de):
        return "genes"
    misplaced = _de_misplaced_keys(de, ["DE"])
    if misplaced:
        msg = (
            f"{', '.join(misplaced)} would be ignored: COUNTON and PEAKTOOL are "
            + "keys of the top level of DE (DE.COUNTON, DE.PEAKTOOL), DE would "
            + "count on genes"
        )
        log.error(logid + msg)
        raise mu.ConfigError(msg)
    mode = de_counton(config)
    if mode != "peaks":
        return mode
    msg = None
    if "PEAKS" not in workflows:
        msg = (
            lead
            + "PEAKS is not in WORKFLOWS, DE counts on the consensus peaks and "
            + "in the filtered BAMs of the PEAKS run of this config"
        )
    elif workflows.index("PEAKS") > workflows.index("DE"):
        msg = (
            lead
            + "DE runs first, please list PEAKS before DE in WORKFLOWS, DE reads "
            + "the files of the PEAKS run"
        )
    elif mu.dict_inst(de.get("POSTDE")) and de["POSTDE"].get("enabled"):
        msg = (
            "DE.POSTDE is enabled and DE.COUNTON is 'peaks': POSTDE works on "
            "genes, consensus peaks have no gene IDs. Please set DE.POSTDE.enabled "
            "to false or remove DE.COUNTON."
        )
    if msg:
        log.error(logid + msg)
        raise mu.ConfigError(msg)
    resolve_peak_env(config)
    for tool in de.get("TOOLS") or []:
        for options in mu.collect_tool_options(de, tool) or []:
            counttool = (
                options.get("COUNTTOOL", "featureCounts")
                if mu.dict_inst(options)
                else "featureCounts"
            )
            if counttool != "featureCounts":
                msg = (
                    lead
                    + f"COUNTTOOL of {tool} is {counttool}, consensus peaks are "
                    + "counted with featureCounts only"
                )
                log.error(logid + msg)
                raise mu.ConfigError(msg)
    if mu.dict_inst(config.get("SETTINGS")):
        # conditions and comparisons, with the samples SETTINGS lists: the FASTQ
        # files do not have to be in place for that
        try:
            de_peak_samples(_de_settings_samples(config), config, settings=True)
        except mu.ConfigError:
            raise
        except Exception as err:
            # a config this check cannot read is left to the DE step, as before
            log.debug(logid + f"samples and comparisons not checked: {err!r}")
    return mode


def check_de_exclude(config: dict) -> list:
    """DE.EXCLUDE before anything is generated

    An entry that names no sample of SETTINGS is a warning, nothing is
    excluded by it. In gene mode the comparisons have to work without the
    excluded samples: a group whose samples are all excluded has no column in
    the count table and the R step stops on it, after the mapping and the
    counting. Peak mode checks its comparisons in check_de_counton. Both
    engines read DE.EXCLUDE, the check is the same for them.

    Parameters
    ----------
    config : dict
        the whole config

    Returns
    -------
    list
        the entries of DE.EXCLUDE that match no sample

    Raises
    ------
    ConfigError
        in gene mode, only for what DE.EXCLUDE takes away: a comparison of
        DE.COMPARABLE that names a group whose samples are all excluded, and
        without DE.COMPARABLE fewer than two groups left to compare
    """
    logid = scriptname + ".Params_check_de_exclude: "
    workflows = [x.strip() for x in str(config.get("WORKFLOWS", "")).split(",")]
    de = config.get("DE")
    if "DE" not in workflows or not mu.dict_inst(de):
        return list()
    if not de.get("EXCLUDE") or not mu.dict_inst(config.get("SETTINGS")):
        return list()
    try:
        unmatched = exclude_unmatched(config, "DE")
        conditions = [x for x in sequencing_keysets(config) if _de_has_entry(config, x)]
        every = _settings_samples(config, sequencing_keysets(config))
        counted = _settings_samples(config, conditions)
        kept = _settings_samples(config, conditions, "DE")
        groups = de_peak_groups(kept, config)
        lost = [x for x in de_peak_groups(counted, config) if x not in groups]
    except Exception as err:
        # a config this check cannot read is left to the DE step, as before
        log.debug(logid + f"DE.EXCLUDE not checked: {err!r}")
        return list()
    for entry in unmatched:
        log.warning(
            logid
            + f"DE.EXCLUDE: {entry!r} matches no sample of SETTINGS, nothing is "
            + "excluded by it. An entry is the name of a sample, which applies to "
            + "every condition with a sample of that name, or the name with its "
            + f"condition path{', like ' + every[0] if every else ''}."
        )
    if de_counton(config) == "peaks" or len(kept) == len(counted):
        return unmatched
    comparable = de.get("COMPARABLE")
    msg = None
    if not comparable:
        if len(groups) < 2:
            have = (
                f"are all of the group {groups[0]}" if groups else "have no group"
            )
            msg = (
                "DE has no COMPARABLE and nothing is left to compare: the samples "
                + f"that are not listed in DE.EXCLUDE {have}. Please check "
                + "DE.EXCLUDE and GROUPS in SETTINGS or set DE.COMPARABLE."
            )
    elif mu.dict_inst(comparable):
        problems = list()
        for name, sides in comparable.items():
            for side in sides if isinstance(sides, (list, tuple)) else []:
                for group in side if isinstance(side, (list, tuple)) else [side]:
                    if str(group) in lost:
                        problems.append(
                            f"the comparison {name} of DE.COMPARABLE names the "
                            + f"group {group}"
                        )
        if problems:
            msg = (
                "; ".join(dict.fromkeys(problems))
                + ", whose samples are all listed in DE.EXCLUDE: the count table "
                + "has no column of it. Groups with samples left: "
                + f"{', '.join(groups) if groups else 'none'}"
            )
    if msg:
        log.error(logid + msg)
        raise mu.ConfigError(msg)
    return unmatched


# the steps that compare the groups of SETTINGS, and the script of DE that is
# made for data without replicates
REPLICATE_STEPS = ("DE", "DEU", "DAS", "DTU")
NO_REP_SCRIPT = "EDGER_no_rep.R"
NO_REP_DOCS = 'See the section "DE without replicates" of the documentation (workflows).'
# what every warning for DE says of a test without replicates, whatever the
# configured scripts do: both ways to a result are workarounds
NO_REP_STATEMENT = (
    "DE without replicates is not recommended: the p-values and the FDR of a "
    "comparison that is tested with a fixed BCV (fallback of EDGER.R, "
    f"{NO_REP_SCRIPT}) are not valid statistics. "
)


def check_compared_groups(config: dict) -> None:
    """a comparison whose group is only in conditions without an entry in the step

    DE, DEU, DAS and DTU leave a condition without an entry in their section
    out. A group that only such conditions have gets no column in the count
    table, and R would stop on a comparison that names it after the mapping and
    the counting. DE on consensus peaks is checked in check_de_counton.

    Raises
    ------
    ConfigError
        for a comparison of COMPARABLE that names such a group, and without
        COMPARABLE if the conditions left have less than two groups and all
        conditions have more
    """
    logid = scriptname + ".Params_check_compared_groups: "
    for step in [x for x in REPLICATE_STEPS if x in workflow_steps(config)]:
        conditions = sequencing_keysets(config)
        without = [x for x in conditions if not _step_has_entry(config, step, x)]
        if (
            not without
            or len(without) == len(conditions)
            or (step == "DE" and de_counton(config) == "peaks")
        ):
            continue
        run = [x for x in conditions if x not in without]
        every, left = (
            {x for x in peak_groups(_settings_samples(config, y, step), config) if x}
            for y in (conditions, run)
        )
        comparable = config[step].get("COMPARABLE")
        lost = [
            f"the comparison {name} of {step}.COMPARABLE names the group {part}"
            for name, group in _comparable_groups(comparable)
            for part in ([group] if group in every else group.split("+"))
            if part in every - left
        ]
        if not comparable and len(left) < 2 <= len(every):
            lost = [f"{step} has no COMPARABLE and less than two groups left to compare"]
        if lost:
            msg = (
                f"{step}: {'; '.join(dict.fromkeys(lost))}. The condition(s) "
                + f"{', '.join(os.sep.join(x) for x in without)} have no entry in {step} and "
                + "are left out of it, groups of the other conditions: "
                + f"{', '.join(sorted(left)) or 'none'}. Please give them an entry in "
                + f"{step}{' or take the comparison out' if comparable else ''}."
            )
            log.error(logid + msg)
            raise mu.ConfigError(msg)


def check_de_replicates(config: dict) -> list:
    """warn for a compared group with a single sample, before anything is generated

    DE, DEU, DAS and DTU need replicates in every group that is compared. A
    config without them passes every other check, and the R step of DE stops
    after the mapping and the counting, or tests with a fixed dispersion. The
    warning names the groups, their comparisons and what the scripts of DE do
    then (with DE.POSTDE enabled EDGER.R skips a comparison it would test with
    a fixed dispersion), and says for DE that this is not recommended and that the p-values
    and the FDR of a test with a fixed dispersion are not valid statistics
    (NO_REP_STATEMENT). Never an error: a user may want exactly that run, and
    a config this check cannot read is left to the step.

    The samples are those the step counts, as SETTINGS lists them: of the
    conditions with an entry in the step, without EXCLUDE, for DE on consensus
    peaks without the controls of the peak calling, per analysis set. No
    warning for DE if every script in DE.TOOLS is NO_REP_SCRIPT.

    Parameters
    ----------
    config : dict
        the whole config

    Returns
    -------
    list
        the warnings that were logged, one per step and analysis set
    """
    logid = scriptname + ".Params_check_de_replicates: "
    workflows = [x.strip() for x in str(config.get("WORKFLOWS", "")).split(",")]
    ret = list()
    for step in REPLICATE_STEPS:
        if step not in workflows or not mu.dict_inst(config.get(step)):
            continue
        try:
            ret.extend(_single_sample_groups(config, step))
        except Exception as err:
            log.debug(logid + f"replicates of {step} not checked: {err!r}")
    for msg in ret:
        log.warning(logid + msg)
    return ret


def check_de_no_rep_script(config: dict) -> list:
    """NO_REP_SCRIPT as a script of DE, before anything is generated

    The script tests every comparison with a fixed BCV, also when the groups
    have replicates, and check_de_replicates is silent if it is the only
    script: one warning names the entry of DE.TOOLS and says that the script
    is a workaround whose p-values and FDR are not valid statistics
    (NO_REP_STATEMENT).

    The script writes no input for PostDE. With DE.POSTDE enabled the DE
    step of both engines waits for that file (output bundle of run_edger) and
    ends with an error after the script has run, so that is an error here.

    Parameters
    ----------
    config : dict
        the whole config

    Returns
    -------
    list
        the warning that was logged, empty without the script in DE.TOOLS

    Raises
    ------
    ConfigError
        with the script in DE.TOOLS and DE.POSTDE enabled
    """
    logid = scriptname + ".Params_check_de_no_rep_script: "
    workflows = [x.strip() for x in str(config.get("WORKFLOWS", "")).split(",")]
    de = config.get("DE")
    if "DE" not in workflows or not mu.dict_inst(de) or not mu.dict_inst(de.get("TOOLS")):
        return list()
    named = ", ".join(
        f'"{tool}": "{script}"'
        for tool, script in de["TOOLS"].items()
        if os.path.basename(str(script)) == NO_REP_SCRIPT
    )
    if not named:
        return list()
    if mu.dict_inst(de.get("POSTDE")) and de["POSTDE"].get("enabled"):
        msg = (
            f"DE.POSTDE is enabled and DE.TOOLS has {named}: {NO_REP_SCRIPT} writes "
            "no input for PostDE, the DE step waits for that file and ends with an "
            "error after the script has run. Please set DE.POSTDE.enabled to false, "
            "or use Analysis/DE/EDGER.R if every compared group has replicates."
        )
        log.error(logid + msg)
        raise mu.ConfigError(msg)
    msg = (
        f"DE: DE.TOOLS has {named}. {NO_REP_SCRIPT} is a workaround for data "
        "without replicates: it tests every comparison with a fixed BCV (DE option "
        "bcv=, default 0.2) and estimates no dispersion, also for groups that have "
        f"replicates. {NO_REP_STATEMENT}If every compared group has replicates, "
        f"use Analysis/DE/EDGER.R. {NO_REP_DOCS}"
    )
    log.warning(logid + msg)
    return [msg]


def _single_sample_groups(config: dict, step: str) -> list:
    """the messages of check_de_replicates for one step"""
    section = config[step]
    tools = section.get("TOOLS") if mu.dict_inst(section.get("TOOLS")) else dict()
    scripts = [os.path.basename(str(x)) for x in tools.values()]
    if scripts and all(x == NO_REP_SCRIPT for x in scripts):
        return list()
    # what is said of a script is said of the configured ones, of both for
    # scripts of the user
    shipped = [x for x in ("EDGER.R", "DESEQ2.R") if x in scripts]
    if not shipped and NO_REP_SCRIPT not in scripts:
        shipped = ["EDGER.R", "DESEQ2.R"]
    named = " and ".join(f"Analysis/DE/{x}" for x in shipped)
    conditions = [
        x for x in sequencing_keysets(config) if _step_has_entry(config, step, x)
    ]
    counted = _settings_samples(config, conditions, step)
    if step == "DE" and de_counton(config) == "peaks":
        counted = de_peak_samples(counted, config, settings=True)
    comparable = section.get("COMPARABLE")
    ret = list()
    for setname, setconds in analysis_sets(config, step, conditions):
        members = None if setconds is None else {tuple(x) for x in setconds}
        samples = [
            x
            for x in counted
            if members is None or tuple(x.split(os.sep)[:-1]) in members
        ]
        bygroup = dict()
        for sample, group in zip(samples, peak_groups(samples, config)):
            if group:
                bygroup.setdefault(group, list()).append(sample)
        allpairs = not (mu.dict_inst(comparable) and comparable)
        comparisons = comparison_sides(comparable, bygroup)
        single, names, both, one = dict(), list(), list(), list()
        for name, sides in comparisons.items():
            groups = [g for side in sides for g in side]
            lone = [g for g in groups if len(bygroup.get(g, [])) == 1]
            if not lone:
                continue
            for group in lone:
                single[group] = bygroup[group][0]
            names.append(name)
            # what the scripts do is known for one group on each side
            if all(len(side) == 1 for side in sides):
                (both if len(lone) == len(groups) else one).append(name)
        if not single:
            continue
        many = len(single) > 1
        msg = (
            f"{step}{' of ' + _set_label(setname) if setname else ''}: the "
            + f"group{'s' if many else ''} "
            + ", ".join(f"{g} ({s})" for g, s in single.items())
            + f" {'have' if many else 'has'} a single sample and "
            + f"{'take' if many else 'takes'} part in the "
            + f"comparison{'s' if len(names) > 1 else ''} {', '.join(names)}. "
            + (
                f"{step} has no COMPARABLE: all groups are compared with each other "
                + "and every pair in both directions, a comparison A-vs-B named here "
                + "runs as B-vs-A as well. "
                if allpairs
                else ""
            )
            + f"{step} needs replicates, at least two samples in every group that is "
            + "compared. "
        )
        if step != "DE":
            msg += (
                f"MONSDA has no script for data without replicates and no fallback for {step}. "
            )
        else:
            msg += NO_REP_STATEMENT
            alone = len(shipped) == 1
            postde = mu.dict_inst(section.get("POSTDE")) and section["POSTDE"].get(
                "enabled"
            )
            if not shipped:
                # a script of the user next to NO_REP_SCRIPT, nothing is known of it
                pass
            elif not any(len(x) > 1 for x in bygroup.values()):
                msg += (
                    f"No group of the run has replicates: {named} "
                    + f"stop{'s' if alone else ''} in R, after the counting. "
                )
            else:
                if both:
                    fallback = "a fixed BCV of 0.4 instead of an estimated dispersion"
                    does = {
                        "EDGER.R": "Analysis/DE/EDGER.R tests such a comparison with "
                        + f"{fallback} (it stops with controlgenes=)",
                        "DESEQ2.R": "Analysis/DE/DESEQ2.R stops there",
                    }
                    if postde:
                        # PostDE takes no design without residual degrees of
                        # freedom: EDGER.R makes no test with the fallback then
                        does["EDGER.R"] = (
                            "Analysis/DE/EDGER.R skips such a comparison and writes "
                            + "no result tables for it, since DE.POSTDE is enabled (it "
                            + "stops with controlgenes=)"
                        )
                    msg += (
                        f"In {', '.join(both)} both groups have a single sample: "
                        + f"{', '.join(does[x] for x in shipped)}. "
                    )
                    if postde and "EDGER.R" in shipped:
                        msg += (
                            "With Snakemake the rule that runs EDGER.R then ends with "
                            + "an error, it waits for the result tables of every "
                            + "comparison. Leave such a comparison out of "
                            + "DE.COMPARABLE, or disable DE.POSTDE: EDGER.R then tests "
                            + f"it with {fallback}. "
                        )
                if one:
                    msg += (
                        f"In {', '.join(one)} only one group has a single sample: {named} "
                        + f"test{'s' if alone else ''} such a comparison as usual, with "
                        + "the dispersion of the other group. "
                    )
            several = [x for x in names if any(len(side) > 1 for side in comparisons[x])]
            if several:
                # validate_comparisons of scripts/lib/_lib.R, called by all three
                msg += (
                    f"In {', '.join(several)} a side has several groups: the DE scripts "
                    + f"of MONSDA (EDGER.R, DESEQ2.R, {NO_REP_SCRIPT}) take one group per "
                    + "side and stop for such a comparison. "
                )
            if NO_REP_SCRIPT in scripts:
                msg += (
                    f"Analysis/DE/{NO_REP_SCRIPT} of this config is a workaround that "
                    + "tests with a fixed BCV. "
                    + "There is no such script for DESeq2: leave deseq2 out of TOOLS. "
                )
            else:
                msg += (
                    "The workaround for data without replicates is "
                    + f"Analysis/DE/{NO_REP_SCRIPT}, which "
                    + 'tests with a fixed BCV: "TOOLS": {"edger": "Analysis/DE/'
                    + f'{NO_REP_SCRIPT}"}}. '
                )
            if postde:
                msg += f"{NO_REP_SCRIPT} writes no input for PostDE: disable DE.POSTDE with it. "
        ret.append(msg + NO_REP_DOCS)
    return ret


def _de_misplaced_keys(node: dict, path: list) -> list:
    """COUNTON and PEAKTOOL below the top level of DE, as dotted paths

    Only the top level is read (de_counton, resolve_peak_env). In the entry of
    a condition or among the OPTIONS of a tool the keys would do nothing and DE
    would count on genes without a message. The names of comparisons, cutoffs
    and tools and the POSTDE section are no config keys of this kind.
    """
    found = list()
    for key, value in node.items():
        if len(path) > 1 and key in ("COUNTON", "PEAKTOOL"):
            found.append(".".join(path + [str(key)]))
        elif mu.dict_inst(value) and not (
            len(path) == 1 and key in ("COMPARABLE", "CUTOFFS", "POSTDE", "TOOLS")
        ):
            found.extend(_de_misplaced_keys(value, path + [str(key)]))
    return found


def _de_settings_samples(config: dict) -> list:
    """DE samples as SETTINGS lists them: conditions with an entry in DE, DE.EXCLUDE applied"""
    conditions = [x for x in sequencing_keysets(config) if _de_has_entry(config, x)]
    return _settings_samples(config, conditions, "DE")


def check_de_peak_samples(config: dict) -> list:
    """check the samples of DE on consensus peaks before any step runs

    Same check as de_peak_samples makes when the DE step is generated, to be
    called once the FASTQ files of the run are in place. DE is the last step,
    without this a sample without called peaks would stop the run only after
    the mapping and the peak calling.

    Parameters
    ----------
    config : dict
        the whole config

    Returns
    -------
    list
        the DE samples without the controls of the peak calling, empty in
        gene mode and if no sample is found (the run reports that itself)

    Raises
    ------
    ConfigError
        see de_peak_samples
    """
    de = config.get("DE")
    if not mu.dict_inst(de) or de_counton(config) != "peaks":
        return list()
    conditions = [
        x for x in sequencing_keysets(config) if len(mu.get_from_dict(de, list(x)))
    ]
    try:
        samples = get_condition_samples(config, conditions, "DE")
    except mu.ConfigError:
        raise
    except ValueError:
        # FASTQ files that match no sample, reported by the sample check of the run
        return list()
    return de_peak_samples(samples, config) if samples else list()


# tool options of the ChIP QC of a PEAKS run: one value for all conditions, and per sample
PEAK_RUN_OPTIONS = ("FINGERPRINT", "CORRELATION", "CORRPLOT", "PROFILE", "MULTI")
PEAK_SAMPLE_OPTIONS = ("CROSSCORR", "PRESEQ")


def _settings_samples(config: dict, conditions: list, subwork: str = None) -> list:
    """samples of the conditions as SETTINGS lists them, without those in EXCLUDE of the step

    In the form of get_condition_samples, but without a look at the FASTQ
    files: for checks that run before the reads are in place.
    """
    ret = list()
    for condition in conditions:
        leaf = mu.sub_dict(config["SETTINGS"], list(condition))
        names = leaf.get("SAMPLES") if mu.dict_inst(leaf) else None
        for sample in names if isinstance(names, (list, tuple)) else []:
            sample = str(sample).replace(" ", "")
            qualified = os.sep.join(list(condition) + [sample])
            if not _excluded(config, subwork, sample, qualified):
                ret.append(qualified)
    return ret


# keys of the ChIP part of PEAKS that are read in the OPTIONS of a MACS tool and nowhere
# else. IDR is one more: the arguments of idr there, and the switch at the step level
PEAK_TOOL_OPTIONS = (
    ("FILTER", "CONSENSUS") + PEAK_RUN_OPTIONS + PEAK_SAMPLE_OPTIONS + ("ANNOTATE",)
)


def _check_peak_key_levels(config: dict, tools: list, conditions: list):
    """every key of the ChIP part of PEAKS sits where it is read

    - FILTER, CONSENSUS, IDR (arguments of idr) and the options of the QC
      tools are tool options, ``PEAKS.<condition>.<tool>.OPTIONS``.
    - BLACKLIST is a key of a condition or of the step.
    - IDR and CHIPQC as switches are keys of the step.

    At another level a key is read by nothing: peaks would be called on
    unfiltered reads, a consensus set built with the default, a QC tool run
    without its arguments, without a message. Only the levels above the tool
    entries and the entries of the MACS tools are looked at; other steps and
    other peak callers may use the same names.
    """
    peaks = config["PEAKS"]
    problems = list()
    kinds = dict()

    def found(where, key, kind=None):
        problems.append(f"{where}.{key}")
        kinds.setdefault(kind or key, None)

    for key in PEAK_TOOL_OPTIONS:
        if key in peaks:
            found("PEAKS", key)
    for condition in conditions:
        node = peaks
        for depth, key in enumerate(condition, 1):
            node = node.get(key) if mu.dict_inst(node) else None
            if not mu.dict_inst(node):
                break
            where = ".".join(["PEAKS"] + list(condition[:depth]))
            for key in PEAK_TOOL_OPTIONS + ("IDR", "CHIPQC"):
                if key in node:
                    found(where, key)
            if depth < len(condition):
                continue
            for tool in tools:
                entry = node.get(tool)
                if not mu.dict_inst(entry):
                    continue
                for key in PEAK_TOOL_OPTIONS + ("IDR", "CHIPQC", "BLACKLIST"):
                    if key in entry:
                        found(f"{where}.{tool}", key)
                options = entry.get("OPTIONS")
                for key in ("CHIPQC", "BLACKLIST"):
                    if mu.dict_inst(options) and key in options:
                        found(f"{where}.{tool}.OPTIONS", key)
    problems = list(dict.fromkeys(problems))
    if not problems:
        return
    home = "PEAKS.<condition>.<tool>.OPTIONS."
    hints = list()
    options = [x for x in kinds if x in PEAK_TOOL_OPTIONS]
    if options:
        hints.append(
            f"{', '.join(options)} {'is a tool option' if len(options) == 1 else 'are tool options'} "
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
    # no "PEAKS: " in front: the keys are named with their path, and MONSDA
    # stops with "PEAKS config invalid: <message>"
    msg = f"{', '.join(problems)} would be ignored. {'; '.join(hints)}"
    log.error(scriptname + ".Params_check_peak_options: " + msg)
    raise mu.ConfigError(msg)


def check_peak_options(config: dict) -> None:
    """validate the keys of the filter, consensus, IDR and QC part of PEAKS at startup

    The Snakemake templates of the MACS tools read these keys when the PEAKS
    sub-workflow is parsed, the Nextflow ones get them when it is generated, in
    a full run that is after the mapping. The same functions are called here on
    the whole config, with the samples SETTINGS lists, so that a wrong value
    stops MONSDA before any step runs, for both engines. That includes the
    control assignment (PEAKS.COMPARABLE): the sub-workflow resolves it with
    the samples found in FASTQ, which are among the samples of SETTINGS, so
    a name that matches none of them here matches none there. One case could
    resolve there and stops here all the same: a bare control name that fits
    several other conditions, if only one of these samples has FASTQ files.
    The message asks for the qualified name, which holds with and without
    the files. Only what the files decide is left: a sample of SETTINGS
    without FASTQ files (check_peak_samples, once the files are in place) and
    a BLACKLIST file that does not exist (check_peak_files).

    Parameters
    ----------
    config : dict
        the whole config

    Raises
    ------
    ConfigError
        for IDR or CHIPQC that is neither true nor false, a key of the ChIP
        part at a level where nothing reads it (_check_peak_key_levels: the
        tool options outside the OPTIONS of the tool, BLACKLIST inside a tool
        entry, the switches IDR and CHIPQC below the step), a FILTER or
        BLACKLIST that is no
        string, a FILTER that changes what samtools view writes, a FINDPEAKS
        that sets what the peak calling rule sets itself (check_findpeaks), a
        COMPARABLE that is no mapping, has a key that matches no sample, a
        control that is no sample or cannot be told from others, a list as
        value, a sample as its own control or a cycle of controls, a
        CONSENSUS that cannot be read, tool options that have to
        agree between conditions and do not (CONSENSUS; with CHIPQC the options
        in PEAK_RUN_OPTIONS and ANNOTATE, of these PROFILE and ANNOTATE only if
        the run has an annotation and with it the rules that read them; with
        IDR the option IDR within a group), and samples or replicate pairs that
        get the same label
    """
    logid = scriptname + ".Params_check_peak_options: "
    workflows = [x.strip() for x in str(config.get("WORKFLOWS", "")).split(",")]
    peaks = config.get("PEAKS")
    if "PEAKS" not in workflows or not mu.dict_inst(peaks):
        if "TRACKS" in workflows and mu.dict_inst(peaks):
            _log_unresolved_track_controls(config)
        return
    tools = [str(x) for x in (peaks.get("TOOLS") or [])]
    macs = [x for x in tools if x in DE_PEAK_TOOLS]
    idr, chipqc = peak_idr(config), peak_chipqc(config)
    others = [x for x in tools if x not in DE_PEAK_TOOLS]
    used = [
        key
        for key, on in (("BLACKLIST", peaks.get("BLACKLIST")), ("IDR", idr), ("CHIPQC", chipqc))
        if on
    ]
    if others and used:
        log.warning(
            logid
            + f"PEAKS {', '.join(used)} only applies to {', '.join(DE_PEAK_TOOLS)}, "
            + f"it is ignored for {', '.join(others)}"
        )
    if not mu.dict_inst(config.get("SETTINGS")):
        return
    conditions = sequencing_keysets(config)
    # for every peak caller, the header of the sub-workflow reads these keys
    _warn_peak_unread_levels(config, conditions)
    if not macs:
        return
    _check_peak_key_levels(config, macs, conditions)
    pool = _settings_samples(config, conditions, "PEAKS")
    # one PEAKS run per analysis set, the options of a run are checked per set
    runs = analysis_sets(config, "PEAKS", conditions)
    ips, without = dict(), dict()  # IP samples of all runs, those without a control
    for tool in macs:
        for setname, setconds in runs:
            try:
                found = _check_peak_tool_options(
                    config, tool, pool, idr, chipqc, setconds, setname
                )
            except mu.ConfigError:
                raise
            except Exception as err:
                # a config this check cannot read is left to the sub-workflow, as before
                log.debug(logid + f"options of {tool} not checked: {err!r}")
                continue
            ips.update(dict.fromkeys(found[0] if found else []))
            without.update(dict.fromkeys(found[1] if found else []))
    _warn_peak_ips_without_control(macs, sorted(ips), sorted(without))


def _log_unresolved_track_controls(config: dict) -> None:
    """a control of PEAKS.COMPARABLE that does not resolve, in a run without PEAKS

    TRACKS reads the controls of the peak calling when conditions with and
    without ``SET`` take part: a condition that only holds controls is listed
    in the hubs of the sets that use them (step_sets). The lookups there go on
    without a control that does not resolve and do not log it. With PEAKS in
    WORKFLOWS check_peak_options stops for it; without, the error is logged
    here, once for a sample, and stops nothing.
    """
    try:
        names = check_set_names(config)
        sets = {
            name
            for condition, name in names.items()
            if _step_has_entry(config, "TRACKS", list(condition))
        }
        if None in sets and len(sets) > 1:
            _peak_control_use(config, quiet=False)
    except Exception as err:
        log.debug(
            scriptname + f".Params_check_peak_options: controls of TRACKS not checked: {err!r}"
        )


def _warn_peak_ips_without_control(tools: list, ips: list, without: list) -> None:
    """one warning for the IP samples that PEAKS.COMPARABLE gives no control

    A peak call without control is allowed, but an entry that was forgotten
    looks the same in the config: the sample is called without background, and
    only the summary of the peak calls says so, after the run. ips are the
    samples peaks are called for with a MACS tool (the controls are none of
    them, nor the samples of a condition without an entry for the tool),
    without those of them that have no control.
    """
    if not without:
        return
    logid = scriptname + ".Params_check_peak_options: "
    remedy = (
        "A call without control is allowed. If a control exists, assign it in "
        "PEAKS.COMPARABLE (IP sample: control sample)."
    )
    if len(without) == len(ips):
        log.warning(
            logid
            + f"PEAKS: no sample has a control in PEAKS.COMPARABLE, all {len(ips)} "
            + f"samples of the conditions with an entry for {', '.join(tools)} are "
            + "called WITHOUT control. An input sample of such a condition is called "
            + f"like an IP. {remedy}"
        )
        return
    one = len(without) == 1
    log.warning(
        logid
        + f"PEAKS: {len(without)} IP sample{'' if one else 's'} "
        + f"{'has' if one else 'have'} no entry in PEAKS.COMPARABLE and "
        + f"{'is' if one else 'are'} called WITHOUT control with {', '.join(tools)}: "
        + f"{', '.join(without)}. Every sample that is no control of another one "
        + f"is called as IP, an input without an entry too. {remedy}"
    )


def _warn_peak_unread_levels(config: dict, conditions: list) -> None:
    """ANNOTATION and REFERENCE of PEAKS at a level the sub-workflow does not get

    The header of the sub-workflow reads both in the entry of the condition
    and in that of the tool, ANNOTATION also at the level of the step. A level
    above the conditions that is no condition itself, e.g. the ID above two
    conditions, is read for BLACKLIST only: the run takes the value of another
    place or of SETTINGS, without a word. The same holds for REFERENCE at the
    level of the step, which is not carried into the sub-config of either
    engine. One warning names the keys.
    """
    peaks = config["PEAKS"]
    known = {tuple(x) for x in conditions}
    found = dict()  # dotted key -> the key in the entry of a condition below it
    if peaks.get("REFERENCE") and conditions:
        found["PEAKS.REFERENCE"] = ".".join(["PEAKS"] + list(conditions[0]) + ["REFERENCE"])
    for condition in conditions:
        node = peaks
        for depth, key in enumerate(condition[:-1], 1):
            node = node.get(key) if mu.dict_inst(node) else None
            if not mu.dict_inst(node):
                break
            if tuple(condition[:depth]) in known:
                continue
            for name in ("ANNOTATION", "REFERENCE"):
                if node.get(name):
                    where = ".".join(["PEAKS"] + list(condition[:depth]) + [name])
                    found.setdefault(where, ".".join(["PEAKS"] + list(condition) + [name]))
    if not found:
        return
    several = len(found) > 1
    log.warning(
        scriptname
        + ".Params_check_peak_options: "
        + f"{', '.join(found)} {'are' if several else 'is'} not read: PEAKS reads "
        + "ANNOTATION and REFERENCE in the entry of a condition (e.g. "
        + f"{next(iter(found.values()))}) or of its tool, and ANNOTATION at the "
        + "level of the step (PEAKS.ANNOTATION), REFERENCE not. A level in between "
        + "is read for BLACKLIST only. The run takes the value of one of these places or "
        + f"of SETTINGS, please move the key{'s' if several else ''}."
    )


def check_peak_samples(config: dict) -> None:
    """the control assignment of PEAKS with the samples found in FASTQ, before any step runs

    check_peak_options resolves the controls with the samples SETTINGS lists.
    A PEAKS run works on the samples that have FASTQ files: a control or a key
    of PEAKS.COMPARABLE that names a sample of SETTINGS without FASTQ files
    does not resolve there, which stops the PEAKS sub-workflow, in a full run
    after the mapping. This is the same resolution on the files, to be called
    once the FASTQ files of the run are in place (after FETCH, BASECALL and
    DEMUX), for both engines.

    Parameters
    ----------
    config : dict
        the whole config

    Raises
    ------
    ConfigError
        what set_pairing and resolve_peak_control raise, with a note that the
        samples are those found in FASTQ
    """
    workflows = [x.strip() for x in str(config.get("WORKFLOWS", "")).split(",")]
    peaks = config.get("PEAKS")
    if (
        "PEAKS" not in workflows
        or not mu.dict_inst(peaks)
        or not mu.dict_inst(config.get("SETTINGS"))
    ):
        return
    macs = [str(x) for x in (peaks.get("TOOLS") or []) if str(x) in DE_PEAK_TOOLS]
    if not macs:
        return
    conditions = sequencing_keysets(config)
    try:
        pool = get_condition_samples(config, conditions, "PEAKS")
        runs = [
            _de_peak_called(config, tool, get_condition_samples, setconds)
            for tool in macs
            for _setname, setconds in analysis_sets(config, "PEAKS", conditions)
        ]
    except mu.ConfigError:
        raise
    except ValueError:
        # FASTQ files that match no sample, reported by the sample check of the run
        return
    for called in runs:
        if not called:
            continue
        try:
            set_pairing(called, config, pool)
            get_peak_controls(config, called, pool)
        except mu.ConfigError as err:
            msg = (
                f"{err} This is the result with the samples found in FASTQ: a "
                "sample that SETTINGS lists and that has no FASTQ file is not "
                "part of the run."
            )
            raise mu.ConfigError(msg) from err


def check_peak_files(config: dict, run: bool = True, workdir: str = None) -> None:
    """the BLACKLIST files of a PEAKS run of a MACS tool have to exist

    A blacklist is an input of the filter of every sample it applies to (IP
    samples and their controls). Nothing writes it, so a file that is missing
    at startup stops the PEAKS sub-workflow, in a full run after the mapping.
    To be called after check_peak_options, which validates the keys.

    Parameters
    ----------
    config : dict
        the whole config
    run : bool, optional
        True for a run that MONSDA starts itself: a missing file is an error.
        False if the calls are only saved (--save): nothing runs, the file can
        still be put in place, a warning names it
    workdir : str, optional
        the directory given with -d, where both engines resolve the path. By
        default the directory MONSDA is started in

    Raises
    ------
    ConfigError
        with run, if a BLACKLIST file that a PEAKS run reads does not exist
    """
    logid = scriptname + ".Params_check_peak_files: "
    workflows = [x.strip() for x in str(config.get("WORKFLOWS", "")).split(",")]
    peaks = config.get("PEAKS")
    if (
        "PEAKS" not in workflows
        or not mu.dict_inst(peaks)
        or not mu.dict_inst(config.get("SETTINGS"))
    ):
        return
    conditions = sequencing_keysets(config)
    pool = _settings_samples(config, conditions, "PEAKS")
    used = dict()  # blacklist -> conditions whose samples are filtered with it
    for tool in [str(x) for x in (peaks.get("TOOLS") or []) if str(x) in DE_PEAK_TOOLS]:
        called = _de_peak_called(config, tool, _settings_samples)
        if not called:
            continue
        samples = {_peak_sample(x, config) for x in called}
        samples |= get_peak_controls(config, called, pool)
        for sample in sorted(samples):
            blacklist = peak_blacklist(sample, config)
            if blacklist:
                used.setdefault(blacklist, dict())[os.path.dirname(sample)] = None
    missing = [
        f"{path} (condition{'s' if len(conds) > 1 else ''} {', '.join(conds)})"
        for path, conds in used.items()
        if not os.path.isfile(os.path.join(workdir or "", path))
    ]
    if not missing:
        return
    several = len(missing) > 1
    msg = (
        f"PEAKS BLACKLIST file{'s' if several else ''} {', '.join(missing)} "
        f"{'do' if several else 'does'} not exist. The filter of the PEAKS step "
        "reads the blacklist and nothing writes it: please put the file in "
        "place or correct the path (relative to the working directory)."
    )
    if run:
        log.error(logid + msg)
        raise mu.ConfigError(msg)
    log.warning(
        logid + msg + " Nothing runs with --save; the saved PEAKS call stops without the file."
    )


# Steps whose workflows read REFERENCE or ANNOTATION whenever they run, with the
# tools that do (None: every tool of the step). PEAKS and DE read ANNOTATION
# in some modes only, see _reads_annotation, COUNTING, DE and DTU the
# REFERENCE, see _reads_reference. rustqc of QC runs on the mapped reads with
# the annotation MAPPING resolves. Not listed is a tool that reads a file only
# to build what it keeps in the directory of the reference (the index of
# salmon without OPTIONS.BAM, kallisto, simpleaf and of DTU with salmon, the
# table of alevinfry, the annotation in the index of STAR, the library of
# STAR-Fusion): whether that is built again depends on what is in that
# directory, a missing file is left to the engine there, as before.
_REFERENCE_READERS = {"MAPPING": None, "PEAKS": None, "TRACKS": None, "CIRCS": None}
_ANNOTATION_READERS = {
    "QC": ("rustqc",),
    "COUNTING": ("countreads", "oarfish"),
    "DE": None,
    "DEU": None,
    "DAS": None,
    "DTU": None,
    "CIRCS": None,
    "PEAKS": None,
}


def _entry_option(entry, key: str) -> str:
    """OPTIONS.<key> of the entry of a tool in a condition, '' without a value"""
    options = entry.get("OPTIONS") if mu.dict_inst(entry) else None
    value = options.get(key) if mu.dict_inst(options) else None
    return value.strip() if isinstance(value, str) else ""


def _reads_reference(config: dict, step: str, tool: str, entry) -> bool:
    """True if the workflow of the tool reads the reference the step resolves

    Next to the steps of _REFERENCE_READERS a quantifier that is given the
    reference with the mapped reads: oarfish (COUNTING, and as COUNTTOOL of DE
    on genes and of DTU) and salmon of COUNTING with OPTIONS.BAM.
    """
    if step == "COUNTING":
        bam = _entry_option(entry, "BAM").lower()
        return tool == "oarfish" or (tool == "salmon" and bam in ("transcriptome", "genome"))
    if step == "DE":
        counter = _entry_option(entry, "COUNTTOOL")
        return de_counton(config) != "peaks" and counter not in ("", "featureCounts")
    if step == "DTU":
        return _entry_option(entry, "COUNTTOOL") not in ("", "salmon")
    return step in _REFERENCE_READERS


def _reads_annotation(config: dict, step: str, tool: str, level: str, entry=None) -> bool:
    """True if the workflow of the tool reads the annotation the step resolves

    PEAKS annotates the peaks only with an ANNOTATION of its own (level is not
    SETTINGS), and the profile of the ChIP QC of the MACS tools reads whatever
    is resolved. DE on consensus peaks counts on the peaks, not on an annotation.
    salmon of COUNTING reads it for genome alignments (OPTIONS.BAM 'genome').
    """
    if step == "PEAKS":
        return level != "SETTINGS" or (tool in DE_PEAK_TOOLS and peak_chipqc(config))
    if step == "DE" and de_counton(config) == "peaks":
        return False
    if step == "COUNTING" and tool == "salmon":
        return _entry_option(entry, "BAM").lower() == "genome"
    tools = _ANNOTATION_READERS.get(step, ())
    return tools is None or tool in tools


def check_reference_files(
    config: dict, run: bool = True, workdir: str = None, nextflow: bool = False
) -> list:
    """the REFERENCE and ANNOTATION files that a configured step reads have to exist

    Nothing writes these files. A path that names no file stops the first
    sub-workflow that reads it: the reference at the index of the mapper, after
    the pre-processing, the annotation at the counting, after the mapping. The
    values are those the header of a sub-workflow resolves (_step_reference:
    the section of the step, then SETTINGS, of ANNOTATION the GTF and the GFF
    only without one), for every condition and tool with an entry in a step of
    WORKFLOWS that reads the file (_reads_reference, _reads_annotation, which
    look at the options of the tool where the file is read in some modes only).
    A file that no such step reads is not looked at, e.g. a GFF next to a GTF
    or the annotation of a config that only maps.

    What a step has built from the file before does not replace it: the
    mapping rules of the Snakemake templates name the reference as input next
    to the index, and the name of the index of a run is a hash over the path
    of the reference, so the index of another reference in the same directory
    is not the one of this run. The check does not look at the outputs. A
    directory in which every output exists is stopped as well if a file the
    config names was removed.

    A path is taken as it is written, relative to the directory the
    sub-workflows resolve it in. Snakemake runs them in workdir (--directory).
    The Nextflow templates read a path relative to the directory MONSDA is
    started in or to workdir, depending on the template.

    Parameters
    ----------
    config : dict
        the whole config
    run : bool, optional
        True for a run that MONSDA starts itself: a missing file is an error.
        False if the calls are only saved (--save): nothing runs, the file can
        still be put in place, a warning names it
    workdir : str, optional
        the directory given with -d, by default the directory MONSDA is
        started in
    nextflow : bool, optional
        True for a run with Nextflow: a file found relative to the directory
        MONSDA is started in or to workdir counts as found. By default only
        workdir, as for Snakemake

    Returns
    -------
    list
        the paths that do not exist

    Raises
    ------
    ConfigError
        with run, if a file that a step reads does not exist
    """
    logid = scriptname + ".Params_check_reference_files: "
    if not mu.dict_inst(config.get("SETTINGS")):
        return list()
    bases = list(dict.fromkeys(("", workdir or ""))) if nextflow else [workdir or ""]
    missing = dict()  # path -> (its keys, conditions, steps that read it)
    try:
        conditions = sequencing_keysets(config)
        workflows = [x.strip() for x in str(config.get("WORKFLOWS", "")).split(",")]

        def entries(step, condition):
            """the tools of a step with their entries in a condition"""
            section = node = config.get(step)
            for k in condition:
                node = node.get(k) if mu.dict_inst(node) else None
            if step not in workflows or not mu.dict_inst(section) or not mu.dict_inst(node):
                return dict()
            return {str(x): node[x] for x in (section.get("TOOLS") or []) if x in node}

        for step in workflows:
            if not (step in _REFERENCE_READERS or step in _ANNOTATION_READERS):
                continue
            for condition in conditions:
                settings = mu.sub_dict(config["SETTINGS"], list(condition))
                for tool, entry in entries(step, condition).items():
                    # the step and tool whose keys the header resolves the files
                    # with: the QC of the mapped reads is part of the MAPPING run
                    sources = [(step, tool)]
                    if step == "QC":
                        sources = [("MAPPING", x) for x in entries("MAPPING", condition)]
                    for source, stool in sources:
                        ref, anno, reflevel, annolevel = _step_reference(
                            config, source, condition, stool
                        )
                        wanted = list()
                        # the sub-config of a MAPPING run holds the entry of the tool, a
                        # REFERENCE at the level of the condition is left to the engine
                        if _reads_reference(config, step, tool, entry) and not (
                            step == "MAPPING" and reflevel == "condition"
                        ):
                            wanted.append(("REFERENCE", ref, reflevel))
                        if step in _ANNOTATION_READERS and _reads_annotation(
                            config, step, tool, annolevel, entry
                        ):
                            kind = "ANNOTATION"
                            if annolevel == "SETTINGS":
                                default = settings.get("ANNOTATION") if mu.dict_inst(settings) else None
                                kind += ".GTF" if mu.dict_inst(default) and default.get("GTF") else ".GFF"
                            wanted.append((kind, anno, annolevel))
                        for key, path, level in wanted:
                            if not isinstance(path, str) or not path.strip():
                                continue
                            if any(os.path.exists(os.path.join(x, path)) for x in bases):
                                continue
                            where = {
                                "SETTINGS": ["SETTINGS"] + list(condition),
                                "condition": [source] + list(condition),
                                "tool": [source] + list(condition) + [stool],
                                "step": [source],
                            }[level]
                            found = missing.setdefault(path, (dict(), dict(), dict()))
                            found[0][".".join(where + [key])] = None
                            found[1][os.sep.join(condition)] = None
                            found[2][step] = None
    except Exception as err:
        # a config this check cannot read is left to the sub-workflows, as before
        log.debug(logid + f"REFERENCE and ANNOTATION files not checked: {err!r}")
        return list()

    def listed(entries):
        return "; ".join(
            f"{path} ({', '.join(keys)}; condition{'s' if len(conds) > 1 else ''} "
            + f"{', '.join(conds)}; read by {', '.join(steps)})"
            for path, (keys, conds, steps) in entries.items()
        )

    if not missing:
        return list()
    several = len(missing) > 1
    msg = (
        f"File{'s' if several else ''} named in the config that "
        + f"{'do' if several else 'does'} not exist: {listed(missing)}. Nothing writes "
        + f"{'them' if several else 'it'}: please put the file{'s' if several else ''} "
        + "in place or correct the path (relative to the working directory)."
    )
    if run:
        log.error(logid + msg)
        raise mu.ConfigError(msg)
    log.warning(
        logid + msg + " Nothing runs with --save; the saved calls stop without the file."
    )
    return list(missing)


def _peak_run_has_annotation(config: dict, tool: str) -> bool:
    """an annotation applies to the PEAKS run of a tool

    The places the header of the sub-workflow takes it from: ANNOTATION of
    PEAKS at the step level, at the level of a called condition or in its tool
    entry, else the GTF or GFF of SETTINGS.ANNOTATION of a called condition.
    Without one the QC has no profile and no annotate rule. The sub-workflow
    reads one condition; if only some of the called conditions have an
    annotation this is True, the stricter answer.
    """
    peaks = config.get("PEAKS")
    if not mu.dict_inst(peaks):
        return False
    if peaks.get("ANNOTATION"):
        return True
    for condition in _peak_called_conditions(config, tool):
        node = mu.sub_dict(peaks, list(condition))
        if mu.dict_inst(node):
            entry = node.get(tool)
            if node.get("ANNOTATION") or (mu.dict_inst(entry) and entry.get("ANNOTATION")):
                return True
        settings = mu.sub_dict(config["SETTINGS"], list(condition))
        anno = settings.get("ANNOTATION") if mu.dict_inst(settings) else None
        if mu.dict_inst(anno) and (anno.get("GTF") or anno.get("GFF")):
            return True
    return False


def _check_peak_tool_options(
    config: dict,
    tool: str,
    pool: list,
    idr: bool,
    chipqc: bool,
    conditions: list = None,
    setname: str = None,
):
    """the checks of check_peak_options for one MACS tool and one run

    pool are the samples of all conditions. conditions and setname are those of
    an analysis set, without them the run covers all conditions.

    Returns the IP samples of the run and those of them without a control
    (two lists in samplecond form), None if no peaks are called in the run.
    """
    for sample in pool:
        peak_blacklist(sample, config)
    called = _de_peak_called(config, tool, _settings_samples, conditions)
    if not called:
        return
    checked = set()
    for sample in called:
        peak_filter(sample, config, tool)
        condition = os.path.dirname(_peak_sample(sample, config))
        if condition not in checked:
            checked.add(condition)
            check_findpeaks(sample, config, tool)
    # Who is a control, with the samples SETTINGS lists. The sub-workflow
    # resolves the controls with the samples found in FASTQ, and those are
    # among the samples of SETTINGS: a key that matches none of them, a control
    # that is none of them, a list and a cycle do not resolve there either, so
    # they stop MONSDA here. So does a bare control name that fits several
    # conditions (see check_peak_options). A sample of SETTINGS without FASTQ
    # files is what only the files can show (check_peak_samples).
    ips = sorted({_peak_sample(x, config) for x in set_pairing(called, config, pool)})
    controls = get_peak_controls(config, called, pool)
    # one FILTER for a control that is taken from a condition without an entry
    peak_control_filters(config, tool, called, pool, setname)
    peak_labels(ips)
    peak_minreps(ips, config, tool)
    if idr:
        pairs = get_idr_pairs(called, config, pool)
        peak_idr_names(pairs)
        for members in pairs.values():
            for pair in members:
                peak_idr_options(pair, config, tool)
    if chipqc:
        peak_labels(sorted(set(ips) | controls))
        # a control of a condition without an entry for the tool has no options
        qcsamples = sorted(set(ips) | (controls & set(called)))
        # the profile and annotate rules exist only with an annotation, without
        # one nothing reads PROFILE and ANNOTATE
        annotated = _peak_run_has_annotation(config, tool)
        for key in PEAK_RUN_OPTIONS:
            if key == "PROFILE" and not annotated:
                continue
            peak_qc_run_option(qcsamples, config, tool, key, setname)
        if annotated:
            peak_qc_run_option(ips, config, tool, "ANNOTATE", setname)
        for sample in qcsamples:
            for key in PEAK_SAMPLE_OPTIONS:
                peak_qc_option(sample, config, tool, key)
    # the IP samples of the run, and those of them COMPARABLE gives no control
    return ips, [x for x in ips if not resolve_peak_control(x, config, pool)]


@check_run
def post_checkpaired(sample: list, config: dict) -> str:
    """check if sample is paired

    Parameters
    ----------
    sample : list
        samples
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    str
        pairedness of sample
    """
    logid = scriptname + ".Params_checkpaired: "
    ret = list()
    paired = ""
    for s in sample:
        log.debug(logid + "SAMPLE: " + str(sample))
        check = conditiononly(sample, config)
        p = mu.sub_dict(config["SETTINGS"], check)
        log.debug(logid + "P: " + str(p))
        paired = p.get("SEQUENCING").split(",")[0]
    log.debug(logid + "PAIRED: " + str(paired))
    return paired


@check_run
def check_IP(sample: list, config: dict) -> str:
    """get IP information from config

    Parameters
    ----------
    sample : list
        samples
    config : dict
        config json file parsed by snakemake.common.configfile

    Returns
    -------
    str
        IP information
    """
    logid = scriptname + ".Params_check_IP: "
    ret = list()
    ip = ""
    for s in sample:
        log.debug(logid + "SAMPLE: " + str(s))
        check = os.path.dirname(s).split(os.sep)
        tmplist = check
        for r in runstate_from_sample([s], config):
            if r not in tmplist:
                tmplist.extend(r)
        log.debug(logid + "TMP: " + str(tmplist))
        check = mu.get_from_dict(config["PEAKS"], tmplist)[0]
        log.debug(logid + "CHECK: " + str(check))
        if "IP" in check:
            ip = check["IP"]
        else:
            log.debug(logid + "Key IP not found in config")
    log.debug(logid + "IP is: " + str(ip))
    return str(ip)


@check_run
def check_tool_params(
    sample: str, runstate: str, config: dict, subconf: str, idx: str
) -> str:
    """check if tool parameters are set in config

    Parameters
    ----------
    sample : str
        sample name
    runstate : str
        condition tree part
    config : dict
        config json file parsed by snakemake.common.configfile
    subconf : str
        part of config
    idx : str
        tool step

    Returns
    -------
    str
        tool and sample specific parameters
    """
    try:
        par = tool_params(sample, runstate, config, subconf)["OPTIONS"][idx]
        if par != "":
            return par
        elif subconf == "MAPPING":
            return "std"
        else:
            return ""
    except (KeyError, IndexError, TypeError):
        if subconf == "MAPPING":
            return "std"
        else:
            return ""


@check_run
def comparable_as_string(config: dict, subwork: str, samples: list = None) -> str:
    """get comparables as string from config

    Parameters
    ----------
    config : dict
        config json file parsed by snakemake.common.configfile
    subwork : str
        workflow part
    samples : list, optional
        the samples the step counts, in samplecond form. Read only without
        COMPARABLE and with a non-empty EXCLUDE in the step: the excluded
        samples have no column in the count table

    Returns
    -------
    str
        DE comparables. Without COMPARABLE all groups against all: the
        groups of SETTINGS, for DE on consensus peaks (DE.COUNTON 'peaks') the
        groups of the counted samples, see de_peak_groups, and with samples
        and an EXCLUDE list in the step the groups of these samples
    """
    logid = scriptname + ".comparable_as_string: "
    log.debug(logid + "this is the config: " + str(config))
    check = config[subwork].get("COMPARABLE")
    if check:
        log.debug(logid + "determine comparables in " + subwork)
        complist = []
        compdict = config[subwork]["COMPARABLE"]
        for contrast in compdict:
            As = ""
            Bs = ""
            for condition in compdict[contrast][0]:
                As = (As + "+" + condition).strip("+")
            for condition in compdict[contrast][1]:
                Bs = (Bs + "+" + condition).strip("+")
            complist.append(f"{contrast}:{As}-vs-{Bs}")
        compstr = ",".join(complist)
        return compstr
    else:
        log.warning(
            logid + "no comparables found in " + subwork + ". Compare All vs. All."
        )
        if subwork == "DE" and de_counton(config) == "peaks":
            # DE on consensus peaks counts neither the controls of the peak
            # calling nor the samples in DE.EXCLUDE: all against all over the
            # groups that have a column in the count table. SAMPLES of the
            # sub-config are the counted samples.
            samples = config.get("SAMPLES")
            if samples is None:
                samples = de_peak_samples(
                    _de_settings_samples(config), config, settings=True
                )
            flattened = de_peak_groups(samples, config)
            log.debug(logid + "Groups of the counted samples: " + str(flattened))
            combined = list(itertools.permutations(flattened, 2))
        elif samples is not None and config[subwork].get("EXCLUDE"):
            # EXCLUDE of the step took samples out: all against all over the
            # groups of the samples that are left. A group whose samples are all
            # excluded has no column in the count table.
            flattened = de_peak_groups(samples, config)
            log.debug(logid + "Groups of the samples left: " + str(flattened))
            combined = list(itertools.permutations(flattened, 2))
        else:
            groups_by_condition = list(mu.yield_from_dict("GROUPS", config))
            log.debug(logid + "Groups by condition: " + str(groups_by_condition))
            flattened = sorted(
                set(val for sublist in groups_by_condition for val in sublist)
            )
            log.debug(logid + "Flattened groups: " + str(flattened))
            combined = list(set(itertools.permutations(flattened, 2)))
        log.debug(logid + "Combined groups: " + str(combined))
        complist = []
        for key, value in combined:
            complist.append(f"{key}-vs-{value}:{key}-vs-{value}")
        compstr = ",".join(complist)
        log.debug(logid + "Comparables string: " + compstr)
        return compstr


@check_run
def get_combo_name(combinations: list) -> mu.NestedDefaultDict:
    """get combination of environments and tools

    Parameters
    ----------
    combinations : list
        list of conditions

    Returns
    -------
    mu.NestedDefaultDict
        dict of environments and tools per condition
    """
    logid = scriptname + ".Params_get_combo_name: "
    combname = mu.NestedDefaultDict()

    for condition in combinations:
        log.debug(logid + "CONDITION: " + str(condition))
        combname[condition]["envs"] = list()
        combname[condition]["works"] = list()
        combos = combinations[condition]

        for combi in combos:
            envs = list()
            works = list()
            for step in combi:
                if isinstance(step, list):
                    for substep in step:
                        for work, env in substep.items():
                            envs.append(env)
                            works.append(work)
                else:
                    for work, env in step.items():
                        envs.append(env)
                        works.append(work)
            combname[condition]["envs"].append(str.join("-", envs))
            combname[condition]["works"].append(str.join("-", works))

    log.debug(logid + "ComboName: " + str(combname))
    return combname


@check_run
def fixRunParameters(
    config: dict,
    env: str,
    sample: str,
    runstate: str,
    workflow: str,
    step: str,
    paramToFix: str,
    fixedParam: str,
) -> str:
    para = tool_params(sample, runstate, config, workflow, env)["OPTIONS"].get(step, "")
    if paramToFix in para and fixedParam:
        return re.sub(paramToFix + r" [0-9a-zA-Z\.\_\-\\/]+", fixedParam, para)
    elif fixedParam:
        return f"{para} {fixedParam}".strip()
    else:
        log.warning(
            f"No parameter to fix {paramToFix} in INDEX options or fix {fixedParam} defined for {para}!"
        )
        return para


#
# Params.py ends here
