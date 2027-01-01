# Demux.py ---

# Pool manifest for the DEMUX preprocessing step: validates the DEMUX section of
# the config (pools, read structures, barcodes) against SETTINGS and derives the
# per pool sample sheet data and the expected FASTQ outputs.

import glob
import logging
import os
import csv
import re
import xml.etree.ElementTree as ET
from contextlib import contextmanager

from natsort import natsorted

from MONSDA.Params import get_conditions
from MONSDA.Utils import ConfigError

log = logging.getLogger(__name__)

scriptname = os.path.basename(__file__).replace(".py", "")

SEGMENT_OPS = "TBMSC"
_SEGMENT = re.compile(r"^(\d+|\+)([TBMSC])$")
# pool names end up in paths, rule wildcards and unquoted shell words of the templates
_POOL_NAME = re.compile(r"[A-Za-z0-9._-]+")
# tools that read an Illumina run folder, the others read FASTQ or an unaligned BAM
BCL_TOOLS = ("bclconvert", "bcl2fastq")


@contextmanager
def pool_errors(name: str):
    """Put `Pool <name>: ` in front of a ValueError, the checks do not know the name of the pool."""
    try:
        yield
    except ValueError as err:
        raise ValueError(f"Pool {name}: {err}") from None


def parse_read_structure(rs: str) -> list:
    """Parse an fqtk style read structure, e.g. `8B+T` -> [(8, "B"), (None, "T")].

    `None` as length means `+` (remainder of the read), only allowed last.
    """
    if not isinstance(rs, str) or not rs.strip():
        raise ValueError("Empty read structure")
    rs = rs.strip().upper()
    parts = re.findall(r"(\d+|\+)(.)", rs)
    if "".join(a + b for a, b in parts) != rs:
        raise ValueError(f"Invalid read structure '{rs}'")
    ret = []
    for i, (num, op) in enumerate(parts):
        if op not in SEGMENT_OPS:
            raise ValueError(
                f"Unknown operator '{op}' in read structure '{rs}', "
                f"expected one of {', '.join(SEGMENT_OPS)}"
            )
        if num == "+":
            if i != len(parts) - 1:
                raise ValueError(
                    f"'+' is only allowed in the last segment of '{rs}'"
                )
            ret.append((None, op))
        else:
            ret.append((int(num), op))
    return ret


def barcode_lengths(structures: list) -> list:
    """Lengths of all B segments over the structures, in order."""
    ret = []
    for rs in structures:
        for length, op in parse_read_structure(rs):
            if op == "B":
                if length is None:
                    raise ValueError(
                        f"Barcode segment of '{rs}' needs a fixed length, not '+'"
                    )
                ret.append(length)
    return ret


def auto_mismatches(lengths: list) -> int:
    """Allowed barcode mismatches: 0 if all segments < 7 nt, 2 if all > 10 nt, else 1."""
    if all(x < 7 for x in lengths):
        return 0
    if all(x > 10 for x in lengths):
        return 2
    return 1


def load_barcodes(spec) -> dict:
    """Read barcodes from an inline dict or a TSV (`sample<TAB>barcode`)."""
    if isinstance(spec, dict):
        items = spec.items()
    elif isinstance(spec, str):
        if not os.path.isfile(spec):
            raise ValueError(f"Barcode file {spec} does not exist")
        items = []
        with open(spec) as fh:
            for n, line in enumerate(fh):
                line = line.rstrip("\r\n")
                if not line.strip():
                    continue
                cols = line.split("\t")
                if n == 0 and cols[0].strip().lower().startswith("sample"):
                    continue
                if len(cols) < 2:
                    raise ValueError(
                        f"Line {n + 1} of {spec} needs sample and barcode separated by a tab"
                    )
                if cols[0].strip() in [k.strip() for k, _ in items]:
                    raise ValueError(
                        f"Sample {cols[0].strip()} appears twice in {spec}"
                    )
                items.append((cols[0], cols[1]))
    else:
        raise ValueError("BARCODES must be a dict or a path to a TSV file")
    return {str(k).strip(): str(v).strip().upper() for k, v in items}


def _conditions(config: dict) -> list:
    """(cond path, sequencing, samples) for every condition leaf."""
    ret = []
    for key in get_conditions(config):
        node = config["SETTINGS"]
        for part in key:
            node = node[part]
        ret.append(("/".join(key), node.get("SEQUENCING", ""), node["SAMPLES"]))
    return ret


def resolve_sample(key: str, config: dict) -> str:
    """Map a barcode key to `cond/path/sample`; the key is a sample name or a full path."""
    key = key.strip()
    hits = []
    for cond, _, samples in _conditions(config):
        for s in samples:
            full = f"{cond}/{s}"
            if key == full:
                return full
            if key == s:
                hits.append(full)
    if not hits:
        raise ValueError(f"Sample '{key}' is not defined in SETTINGS")
    if len(hits) > 1:
        raise ValueError(
            f"Sample name '{key}' is ambiguous, use one of the full keys: "
            + ", ".join(hits)
        )
    return hits[0]


def _sequencing_paired(config: dict, cond: str) -> bool:
    for c, seq, _ in _conditions(config):
        if c == cond:
            return str(seq).split(",")[0] == "paired"
    raise ValueError(f"Condition {cond} not found")  # pragma: no cover


def _as_list(x) -> list:
    if x is None or x == "":
        return []
    if isinstance(x, (list, tuple)):
        return [str(i) for i in x]
    return [str(x)]


def _input_type(inputs: list) -> str:
    if len(inputs) == 1 and os.path.isdir(inputs[0]):
        return "runfolder"
    if len(inputs) == 1 and inputs[0].endswith(".bam"):
        return "bam"
    if all(re.search(r"\.(fastq|fq)(\.gz)?$", i) for i in inputs):
        return "fastq"
    raise ValueError(
        f"INPUT must be a run folder, a .bam file or FASTQ files, got {inputs}"
    )


def _t_count(structures: list) -> int:
    return sum(
        1 for rs in structures if any(op == "T" for _, op in parse_read_structure(rs))
    )


def _outputs(sample: str, paired: bool) -> list:
    if paired:
        return [f"FASTQ/{sample}_R1.fastq.gz", f"FASTQ/{sample}_R2.fastq.gz"]
    return [f"FASTQ/{sample}.fastq.gz"]


def read_runinfo(runfolder: str) -> list:
    """Reads of a run folder from RunInfo.xml: number, cycles, index flag."""
    path = os.path.join(runfolder, "RunInfo.xml")
    if not os.path.isfile(path):
        raise ValueError(f"No RunInfo.xml found in run folder {runfolder}")
    try:
        root = ET.parse(path).getroot()
    except ET.ParseError as err:
        raise ValueError(f"Cannot parse {path}: {err}")
    reads = []
    for r in root.iter("Read"):
        try:
            number, cycles = int(r.get("Number")), int(r.get("NumCycles"))
        except (TypeError, ValueError):
            raise ValueError(f"<Read> without a number in Number or NumCycles in {path}") from None
        reads.append({"number": number, "cycles": cycles, "index": r.get("IsIndexedRead", "N").upper() == "Y"})
    if not reads:
        raise ValueError(f"No <Read> entries in {path}")
    return sorted(reads, key=lambda x: x["number"])


def default_bcl_structures(reads: list, lengths: list) -> list:
    """One read structure per read: non-index `+T`, index reads take the barcode segments in order."""
    n_index = sum(1 for r in reads if r["index"])
    if len(lengths) > n_index:
        raise ValueError(
            f"{len(lengths)} barcode segments but the run has only {n_index} index reads"
        )
    ret = []
    k = 0
    for r in reads:
        if not r["index"]:
            ret.append("+T")
            continue
        if k >= len(lengths):
            ret.append(f"{r['cycles']}S")
            continue
        ln = lengths[k]
        k += 1
        if ln > r["cycles"]:
            raise ValueError(
                f"Barcode segment of {ln} nt is longer than index read {r['number']} "
                f"({r['cycles']} cycles)"
            )
        ret.append(f"{ln}B" + (f"{r['cycles'] - ln}S" if ln < r["cycles"] else ""))
    return ret


def _mask(structures: list, reads: list, mapping: dict, sep: str) -> str:
    if len(structures) != len(reads):
        raise ValueError(
            f"Need one read structure per read, got {len(structures)} for {len(reads)} reads"
        )
    out = []
    for rs, read in zip(structures, reads):
        segs = parse_read_structure(rs)
        fixed = sum(n for n, _ in segs if n is not None)
        text = ""
        last = None
        for n, op in segs:
            if op not in mapping:
                raise ValueError(f"Read structure operator '{op}' of '{rs}' is not supported for BCL input")
            if n is None:
                n = read["cycles"] - fixed
                if n < 1:
                    raise ValueError(
                        f"Read structure '{rs}' needs more than the {read['cycles']} cycles of read {read['number']}"
                    )
                fixed = read["cycles"]
            c = mapping[op]
            if c == last:
                m = re.search(r"(\d+)$", text)
                text = text[: m.start()] + str(int(m.group(1)) + n)
            else:
                text += f"{c}{n}"
            last = c
        if fixed != read["cycles"]:
            raise ValueError(
                f"Read structure '{rs}' covers {fixed} cycles but read {read['number']} has "
                f"{read['cycles']} cycles"
            )
        out.append(text)
    return sep.join(out)


def override_cycles(structures: list, reads: list) -> str:
    """bcl-convert OverrideCycles, e.g. `Y151;I8;I8;Y151`."""
    return _mask(structures, reads, {"T": "Y", "B": "I", "M": "U", "S": "N"}, ";")


def bases_mask(structures: list, reads: list) -> str:
    """bcl2fastq --use-bases-mask, e.g. `Y151,I8,I8,Y151`."""
    return _mask(structures, reads, {"T": "Y", "B": "I", "M": "Y", "S": "N"}, ",")


def _lane_list(lanes) -> list:
    """Lane numbers from a string (comma/space separated), int or list; each a positive integer."""
    if isinstance(lanes, (list, tuple)):
        tokens = [str(x) for x in lanes]
    else:
        tokens = re.split(r"[,\s]+", str(lanes or "").strip())
    tokens = [t for t in tokens if t]
    for t in tokens:
        if not re.fullmatch(r"[1-9]\d*", t):
            raise ValueError(f"LANES entry '{t}' is not a positive integer")
    return tokens


def _sheet_indexes(pool: dict) -> tuple:
    """Per sample list of index segments, and the number of segments."""
    return len(barcode_lengths(pool["read_structures"])), {
        info["tool_id"]: info["barcode"].split("-")
        for info in pool["samples"].values()
    }


def write_bclconvert_samplesheet(pool: dict, path: str) -> None:
    """BCL Convert v2 sample sheet; samples are named by tool id."""
    n, idx = _sheet_indexes(pool)
    lanes = _lane_list(pool.get("lanes"))
    mm = pool["mismatches"]
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["[Header]"])
        w.writerow(["FileFormatVersion", 2])
        w.writerow([])
        w.writerow(["[BCLConvert_Settings]"])
        w.writerow(["OverrideCycles", override_cycles(pool["read_structures"], pool["reads"])])
        w.writerow(["BarcodeMismatchesIndex1", mm])
        if n == 2:
            w.writerow(["BarcodeMismatchesIndex2", mm])
        w.writerow(["CreateFastqForIndexReads", 1])
        w.writerow([])
        w.writerow(["[BCLConvert_Data]"])
        w.writerow((["Lane"] if lanes else []) + ["Sample_ID", "Index"] + (["Index2"] if n == 2 else []))
        for lane in lanes or [None]:
            for tid, segs in idx.items():
                w.writerow(([lane] if lane else []) + [tid] + segs)


def write_bcl2fastq_samplesheet(pool: dict, path: str) -> None:
    """bcl2fastq sample sheet; Sample_ID and Sample_Name are the tool id."""
    n, idx = _sheet_indexes(pool)
    lanes = _lane_list(pool.get("lanes"))
    with open(path, "w", newline="") as fh:
        w = csv.writer(fh, lineterminator="\n")
        w.writerow(["[Data]"])
        w.writerow(
            (["Lane"] if lanes else [])
            + ["Sample_ID", "Sample_Name", "index"]
            + (["index2"] if n == 2 else [])
        )
        for lane in lanes or [None]:
            for tid, segs in idx.items():
                w.writerow(([lane] if lane else []) + [tid, tid] + segs)


def _check_bcl_structures(structures: list, reads: list) -> None:
    """Read structures of a run folder pool must fit the BCL sample sheets.

    The sheets take the barcode segments in order as Index (i7) and Index2 (i5), so
    each segment has to sit in its own index read, starting with the first index read;
    template (T) segments belong in the non-index reads.
    """
    with_barcode = []
    for rs, read in zip(structures, reads):
        ops = [op for _, op in parse_read_structure(rs)]
        nb = ops.count("B")
        if not read["index"]:
            if nb:
                raise ValueError(
                    "inline barcodes from BCL are not supported yet "
                    f"(barcode segment in read {read['number']}, '{rs}')"
                )
            continue
        if "T" in ops:
            raise ValueError(
                f"template (T) segment in index read {read['number']} ('{rs}') "
                "is not supported for BCL input, use B and S in index reads"
            )
        if nb > 1:
            raise ValueError(
                f"{nb} barcode segments in index read {read['number']} ('{rs}'), "
                "the BCL sample sheets take at most one per index read"
            )
        without = [n for n, has in with_barcode if not has]
        if nb and without:
            raise ValueError(
                f"barcode segment in index read {read['number']} ('{rs}') but none "
                f"in index read {without[0]}; the first barcode segment must be in the "
                "first index read (i7), a barcode in the second index read only is not supported"
            )
        with_barcode.append((read["number"], bool(nb)))
    if sum(has for _, has in with_barcode) > 2:
        raise ValueError("BCL sample sheets support at most two barcode segments")


_warned = set()


def _warn_once(msg: str) -> None:
    """Log a warning once per process, the manifest is built several times per run."""
    if msg not in _warned:
        _warned.add(msg)
        log.warning(msg)


def _pool_settings(pool) -> dict:
    """The entry of a pool in DEMUX.POOLS, which has to be a dict, as its OPTIONS."""
    pool = pool or {}
    if not isinstance(pool, dict):
        raise ValueError(
            f"the settings of a pool must be a dict with TOOL, INPUT, READ_STRUCTURE and BARCODES, got a {type(pool).__name__}"
        )
    if not isinstance(pool.get("OPTIONS") or {}, dict):
        raise ValueError(f"OPTIONS must be a dict, got {pool['OPTIONS']!r}")
    return pool


def _build_pool(name: str, pool: dict, tool: str, config: dict) -> dict:
    inputs = _as_list(pool.get("INPUT"))
    if not inputs:
        raise ValueError("INPUT is missing")
    for i in inputs:
        if not os.path.exists(i):
            raise ValueError(f"input {i} does not exist")
        same = [x for x in inputs if os.path.realpath(x) == os.path.realpath(i)]
        if len(same) > 1:
            raise ValueError(f"INPUT has the same file twice: {', '.join(same)}")
    input_type = _input_type(inputs)
    if tool in BCL_TOOLS and input_type != "runfolder":
        raise ValueError(f"TOOL {tool} needs a run folder as INPUT, got {inputs}")
    if tool not in BCL_TOOLS and input_type == "runfolder":
        raise ValueError(
            f"TOOL {tool} reads FASTQ or BAM input, use "
            f"{' or '.join(BCL_TOOLS)} for the run folder {inputs[0]}"
        )
    barcodes = load_barcodes(pool.get("BARCODES", {}))
    if not barcodes:
        raise ValueError("BARCODES is empty")

    rs = pool.get("READ_STRUCTURE")
    structures = rs.split() if isinstance(rs, str) else _as_list(rs)
    reads = None
    if input_type == "runfolder":
        reads = read_runinfo(inputs[0])
        if structures:
            if len(structures) != len(reads):
                raise ValueError(
                    "READ_STRUCTURE needs one read structure per read, "
                    f"RunInfo.xml has {len(reads)} reads but {len(structures)} were given"
                )
        else:
            seglens = {tuple(len(x) for x in bc.split("-")) for bc in barcodes.values()}
            if len(seglens) != 1:
                raise ValueError(
                    "all barcodes of a run folder pool need the same segment lengths"
                )
            structures = default_bcl_structures(reads, list(seglens.pop()))
        _check_bcl_structures(structures, reads)
        override_cycles(structures, reads)  # validates the cycles
    elif pool.get("LANES"):
        _warn_once(
            f"Pool {name}: LANES is only used for run folder input, ignored for {input_type} input"
        )
    if not structures:
        raise ValueError("READ_STRUCTURE is missing")
    if input_type == "fastq" and len(structures) != len(inputs):
        raise ValueError(
            f"{len(structures)} read structures for {len(inputs)} input files"
        )
    lengths = barcode_lengths(structures)
    if not lengths:
        raise ValueError(f"READ_STRUCTURE {structures} has no barcode (B) segment")
    nt = _t_count(structures)
    if nt not in (1, 2):
        raise ValueError(
            f"READ_STRUCTURE {structures} must have one or two template (T) reads"
        )
    paired = nt == 2
    if tool == "multx":
        multx_layout(structures)

    opts = pool.get("OPTIONS") or {}
    mm = opts.get("MISMATCHES", "auto")
    if mm in ("auto", "", None):
        mismatches = auto_mismatches(lengths)
    else:
        try:
            mismatches = int(str(mm).strip())
        except ValueError:
            mismatches = -1
        if mismatches < 0:
            raise ValueError(
                f"OPTIONS MISMATCHES must be 'auto' or a non-negative integer, got '{mm}'"
            )
        if tool in BCL_TOOLS and mismatches > 2:
            raise ValueError(
                f"{tool} allows 0, 1 or 2 barcode mismatches, got {mismatches}"
            )

    resolved = {}
    for key, bc in barcodes.items():
        sample = resolve_sample(key, config)
        if not re.fullmatch(r"[ACGTN-]+", bc):
            raise ValueError(
                f"barcode '{bc}' of sample {key} contains characters other than "
                "A, C, G, T, N (segments are separated by '-')"
            )
        seg = [len(x) for x in bc.split("-")]
        if seg != lengths:
            raise ValueError(
                f"barcode '{bc}' of sample {key} does not match "
                f"the barcode lengths {lengths} of READ_STRUCTURE {structures}"
            )
        cond = sample.rsplit("/", 1)[0]
        if _sequencing_paired(config, cond) != paired:
            raise ValueError(
                f"READ_STRUCTURE {structures} gives "
                f"{'paired' if paired else 'single'}-end reads but condition {cond} "
                f"is configured as {'single' if paired else 'paired'}"
            )
        if sample in resolved:
            raise ValueError(
                f"sample {sample} has more than one barcode entry "
                f"(key '{key}' resolves to a sample that is already listed)"
            )
        resolved[sample] = bc
    seen = {}
    for sample, bc in resolved.items():
        if bc in seen:
            raise ValueError(
                f"barcode {bc} is used by both {seen[bc]} and {sample}"
            )
        seen[bc] = sample

    samples = {}
    for n, sample in enumerate(natsorted(resolved), 1):
        samples[sample] = {
            "tool_id": f"S{n}",
            "barcode": resolved[sample],
            "outputs": _outputs(sample, paired),
        }
    ret = {
        "tool": tool,
        "input_type": input_type,
        "inputs": inputs,
        "read_structures": structures,
        "paired": paired,
        "mismatches": mismatches,
        "lanes": ",".join(_lane_list(pool.get("LANES"))),
        "extra": str(opts.get("EXTRA", "") or ""),
        "ignore_names": str(opts.get("IGNORE_NAMES", "")).strip().lower() in ("1", "true", "yes"),
        "samples": samples,
    }
    if reads is not None:
        ret["reads"] = reads
        ret["samplesheet"] = ""
    return ret


def demux_manifest(config: dict, tool: str = None) -> dict:
    """Validated pools of the DEMUX step, sorted by name, optionally of one tool."""
    section = config.get("DEMUX")
    if not section:
        return {}
    tools = section.get("TOOLS") or {}
    tool_names = list(tools) if isinstance(tools, dict) else _as_list(tools)
    manifest = {}
    owner = {}
    for name in natsorted(section.get("POOLS") or {}):
        if (
            not _POOL_NAME.fullmatch(str(name))
            or str(name) in (".", "..")
            or str(name)[0] in ".-"
        ):
            raise ValueError(
                f"Pool name '{name}' may only contain letters, digits, '.', '_' and '-' "
                "and must not start with '.' or '-'"
            )
        with pool_errors(name):
            pool = _pool_settings(section["POOLS"][name])
            ptool = pool.get("TOOL")
            if not ptool:
                if len(tool_names) != 1:
                    raise ValueError(f"TOOL is required when TOOLS has {len(tool_names)} entries")
                ptool = tool_names[0]
            if ptool not in tool_names:
                raise ValueError(f"TOOL {ptool} is not listed in DEMUX TOOLS {tool_names}")
            built = _build_pool(name, pool, ptool, config)
            for s in built["samples"]:
                if s in owner:
                    raise ValueError(f"sample {s} is also in pool {owner[s]}")
                owner[s] = name
        if tool is None or tool == ptool:
            manifest[name] = built
    log.debug(scriptname + ".demux_manifest: " + str(list(manifest)))
    return manifest


def check_pools(config: dict) -> None:
    """Startup check: DEMUX in WORKFLOWS needs at least one pool, without one nothing would run."""
    steps = [x.strip() for x in str(config.get("WORKFLOWS", "")).split(",")]
    if "DEMUX" in steps and not (config.get("DEMUX") or {}).get("POOLS"):
        raise ConfigError(
            "DEMUX is in WORKFLOWS but DEMUX.POOLS is missing or empty. It needs one entry per pool: "
            "its name with TOOL, INPUT, READ_STRUCTURE and BARCODES"
        )


def expected_outputs(config: dict) -> dict:
    """`cond/sample` -> final FASTQ paths for every sample of every pool.

    Built from BARCODES and the condition's SEQUENCING only, INPUT is not looked at:
    the raw pool is often archived once it has been demultiplexed, and a finished
    demux must still be recognised. demux_manifest checks INPUT and READ_STRUCTURE
    (also against SEQUENCING) whenever the demux has to run.
    """
    section = config.get("DEMUX") or {}
    ret = {}
    for name in natsorted(section.get("POOLS") or {}):
        with pool_errors(name):
            pool = _pool_settings(section["POOLS"][name])
            barcodes = load_barcodes(pool.get("BARCODES", {}))
            if not barcodes:
                raise ValueError("BARCODES is empty")
            for key in barcodes:
                sample = resolve_sample(key, config)
                ret[sample] = _outputs(sample, _sequencing_paired(config, sample.rsplit("/", 1)[0]))
    return ret


def demux_samples(config: dict) -> list:
    """All `cond/sample` demultiplexed by any pool (without looking at INPUT)."""
    return natsorted(expected_outputs(config))


def unpooled_missing_samples(config: dict) -> list:
    """`cond/sample` of SETTINGS that are in no DEMUX pool and have no FASTQ on disk.

    Usually a forgotten barcode; MONSDA logs them before the demux starts.
    """
    pooled = set(expected_outputs(config))
    ret = []
    for cond, _, samples in _conditions(config):
        for s in samples:
            full = f"{cond}/{s}"
            if full in pooled:
                continue
            if not glob.glob(os.path.join("FASTQ", glob.escape(full)) + "*.fastq.gz"):
                ret.append(full)
    return natsorted(ret)


def demux_outputs(manifest: dict) -> dict:
    """Map `pool/<tool_id>_R<n>.fastq.gz` to the final `FASTQ/...` path."""
    ret = {}
    for name, pool in manifest.items():
        for info in pool["samples"].values():
            for n, dest in enumerate(info["outputs"], 1):
                ret[f"{name}/{info['tool_id']}_R{n}.fastq.gz"] = dest
    return ret


def pool_tools(config: dict) -> dict:
    """Tool -> names of the pools it demultiplexes."""
    ret = {}
    for name, pool in demux_manifest(config).items():
        ret.setdefault(pool["tool"], []).append(name)
    return ret


def demux_done(config: dict) -> bool:
    """True if every expected output exists and is non-empty.

    Works without the raw pool (see expected_outputs). A finished demux is therefore
    not redone when barcodes or pools change, the demultiplexed FASTQs have to be
    deleted for that.
    """
    outs = [o for paths in expected_outputs(config).values() for o in paths]
    return all(os.path.isfile(o) and os.path.getsize(o) > 0 for o in outs)


# --- template support -----------------------------------------------------------
# Values the DEMUX templates of both engines need per pool. They are computed
# here once and stored in the per tool manifest (see demux_job_manifest), so the
# Snakemake and Nextflow templates do not each reimplement them.


def fqtk_samplesheet(pool: dict) -> str:
    """fqtk `--sample-metadata` TSV: tool ids and barcodes with the segments concatenated."""
    rows = ["sample_id\tbarcode"]
    for info in pool["samples"].values():
        rows.append(f"{info['tool_id']}\t{info['barcode'].replace('-', '')}")
    return "\n".join(rows) + "\n"


def bam_fastq_files(pool: dict) -> list:
    """FASTQ `samtools fastq` writes for each read structure of a BAM pool, in structure order.

    Structures with a template (T) segment are the reads (R1, R2 in order), the
    others are index reads (I1, I2 in order) filled from the BC tag.
    """
    ret = []
    nread = nindex = 0
    for rs in pool["read_structures"]:
        if any(op == "T" for _, op in parse_read_structure(rs)):
            nread += 1
            ret.append(f"R{nread}.fq.gz")
        else:
            nindex += 1
            ret.append(f"I{nindex}.fq.gz")
    if nindex > 2:
        raise ValueError(
            f"BAM input supports at most two index reads, READ_STRUCTURE "
            f"{pool['read_structures']} has {nindex}"
        )
    return ret


def _index_length(rs: str) -> str:
    segs = parse_read_structure(rs)
    if any(n is None for n, _ in segs):
        return "*"
    return str(sum(n for n, _ in segs))


def bam_to_fastq_cmd(pool: dict, name: str) -> str:
    """Shell snippet converting the BAM of the pool `name` to one FASTQ per read structure.

    Uses the shell variables `bam` (input BAM), `fqdir` (output directory),
    `threads` and `log` (appended to), which the template sets. One index read
    is read with `--index-format i<len>`. For two index reads the BC tag of the
    first record decides: with a separator (e.g. ACGTACGT-TTGACCAA) `i*i*`,
    else `i<len1>i<len2>`; a fixed format would shift one of the two cases.

    A BAM that is cut off or damaged fails. `samtools quickcheck` finds a cut between two
    blocks, after which `samtools fastq` (1.25) would end with status 0. All other damage is
    found by gzip, which unpacks the BAM (its blocks are gzip members with a checksum each):
    `samtools fastq` with two threads or more does not always end if it reads a block with a
    damaged head or a cut itself.
    """
    files = bam_fastq_files(pool)
    reads = [f for f in files if f.startswith("R")]
    index = sorted(
        (f, rs) for f, rs in zip(files, pool["read_structures"]) if f.startswith("I")
    )
    args = ["samtools fastq -n -@ \"$threads\""]
    if len(reads) == 2:
        args.append('-1 "$fqdir/R1.fq.gz" -2 "$fqdir/R2.fq.gz"')
    else:
        args.append('-0 "$fqdir/R1.fq.gz"')
    for f, _ in index:
        args.append(f'--{f[:2].lower()} "$fqdir/{f}"')
    pre = (
        'if ! samtools quickcheck -u "$bam" 2>> "$log"; then '
        f'echo "ERROR: pool {name}: $bam is missing, cut off or damaged" | tee -a "$log" >&2; exit 1; fi; '
        'mkdir -p "$fqdir"; '
    )
    if index:
        fmt = "".join(f"i{_index_length(rs)}" for _, rs in index)
        if len(index) == 2:
            pre += (
                f"fmt={fmt}; "
                "bc=$(samtools view \"$bam\" | head -n 1 | tr '\\t' '\\n' | grep '^BC:Z:' || true); "
                "case \"${bc#BC:Z:}\" in *[!ACGTNacgtn]*) fmt='i*i*';; esac; "
            )
            args.append('--index-format "$fmt"')
        else:
            # quoted like "$fmt" above, a bare i* would be globbed by the shell
            args.append(f'--index-format "{fmt}"')
    return pre + '(set -o pipefail; gzip -cd "$bam" | ' + " ".join(args) + (
        ' -) 2>> "$log" || { '
        f'echo "ERROR: pool {name}: $bam is damaged or its reads can not be written: '
        '$( (grep "^gzip: " "$log" || grep -e "^.E::" -e "^samtools" "$log") | sed "s/decompression OK, //; 1q")" '
        '| tee -a "$log" >&2; rm -rf "$fqdir"; exit 1; }'
    )


def multx_layout(structures: list) -> tuple:
    """(index read positions, template read positions, inline) of `structures` for fastq-multx.

    fastq-multx takes the barcode either from whole index reads (`<n>B`) or from
    the start of R1 (`<n>B+T`, trimmed off the read); other layouts need fqtk.
    """
    index, reads, inline = [], [], False
    for i, rs in enumerate(structures):
        ops = [op for _, op in parse_read_structure(rs)]
        if ops == ["B"]:
            index.append(i)
        elif ops == ["B", "T"] and not reads:
            inline = True
            reads.append(i)
        elif set(ops) == {"T"}:
            reads.append(i)
        else:
            break
    else:
        if reads and (index or inline) and not (index and inline):
            return index, reads, inline
    raise ValueError(
        f"READ_STRUCTURE {structures} is not supported by multx, barcodes must be whole "
        "index reads (<n>B) or the leading segment of R1 (<n>B+T); use fqtk for other layouts"
    )


def multx_barcodes(pool: dict) -> str:
    """fastq-multx `-B` file: tool id and barcode (dual index as `i7-i5`) per line."""
    return "".join(f"{i['tool_id']}\t{i['barcode']}\n" for i in pool["samples"].values())


# Shell functions that check the FASTQ inputs of fqtk and fastq-multx and name their unmatched
# reads, see input_check. Each input is read once more next to the demultiplexer, which is the
# slower one.
_INPUT_CHECK = r"""
unpack() { case "$1" in *.gz) gzip -cd "$1";; *) cat "$1";; esac; }
# names of the reads without comment (from a blank, a tab or the _ of _1:N:0:ACGT on) and mate
# number (/1 or .1); the file $2 gets the number of sound records and, in a second line, what
# is wrong after them
read_names() {
    unpack "$1" | LC_ALL=C awk -v status="$2" '
        BEGIN {
            while ((getline head) > 0) {
                if (head == "") {
                    while ((getline head) > 0) if (head != "") problem = "has an empty line before record " n + 1
                    break
                }
                if ((getline seq) <= 0 || (getline plus) <= 0 || (getline qual) <= 0) problem = "ends within record " n + 1
                else if (substr(head, 1, 1) != "@") problem = "has no @ at the start of record " n + 1
                else if (substr(plus, 1, 1) != "+") problem = "has no + line in record " n + 1
                else if (length(seq) != length(qual)) problem = "has a sequence and a quality of different length in record " n + 1
                if (problem) break
                n++
                if (match(head, /[ \t\r]|_[1-4]:[YN]:/)) head = substr(head, 1, RSTART - 1)
                i = length(head) - 1; mate = substr(head, i, 1)
                if (mate == "/" || mate == ".") head = substr(head, 1, i - 1)
                print head
            }
            while ((getline head) > 0) { }
            print n + 0 > status
            if (problem) print problem > status
        }'
}
pool_error() { echo "ERROR: pool $pool: $1" | tee -a "$log" >&2; failed=yes; }
stop_if_failed() {
    if [ -n "$failed" ]; then
        rm -rf "$out/pass1" "$out/pass2" "$out/bam2fastq"
        for id in $ids unmatched; do rm -f "$out/$id".R?.fq.gz; done
        exit 1
    fi
}
start_check() {
    failed=""; k=0
    for f in "$@"; do
        k=$((k + 1)); : > "$out/check.$k"; : > "$out/check.$k.names"
        {
            (set -o pipefail; read_names "$f" "$out/check.$k" | md5sum > "$out/check.$k.names") ||
                echo "is missing, cut off or damaged after $(head -n 1 "$out/check.$k") reads" >> "$out/check.$k"
        } 2>> "$log" &
    done
}
# fastq-multx takes the last record for damaged if the last line has no line end
check_line_ends() {
    for f in "$@"; do
        if [ -n "$(unpack "$f" | tail -c 1)" ]; then pool_error "$f has no line end after its last line, fastq-multx needs one"; fi
    done
}
# what the log says about the failure: the lines after "panicked at" or from "Error:" on, else the last two
reason() {
    lines=$(awk '
        n && /^(note: |\[|$)/ {exit}
        !n && /panicked at/ {n = 3; next}
        !n && /^([Ee]rror|fastq-multx): / {n = 3}
        n {print; if (!--n) exit}' "$log")
    echo "${lines:-$(grep -v "$(printf '\t')" "$log" | tail -n 2)}" | tr '\n' ' ' | cut -c 1-500
}
# finish_check <tool> <inputs>, with the exit status of the tool in $rc
finish_check() {
    wait
    tool=$1; shift
    k=0; counts=""; reads=""; uneven=""; order=""; other=""
    for f in "$@"; do
        k=$((k + 1)); n=$(head -n 1 "$out/check.$k"); problem=$(sed 1d "$out/check.$k" | tail -n 1); names=$(cat "$out/check.$k.names")
        rm -f "$out/check.$k" "$out/check.$k.names"
        case "$n" in ''|*[!0-9]*) names="";; esac
        if [ -z "$names" ]; then problem="could not be checked, awk or md5sum did not run to the end"
        elif [ -z "$problem" ] && [ "$n" -eq 0 ]; then problem="has no reads"; fi
        if [ -n "$problem" ]; then pool_error "$f $problem"; fi
        if [ "$n" != "${reads:-$n}" ]; then uneven=yes; fi
        if [ "$names" != "${order:-$names}" ] && [ -z "$other$ignore_names" ]; then other=$f; fi
        counts="$counts $f: $n"; reads=$n; order=${order:-$names}
    done
    stop_if_failed
    if [ -n "$uneven" ]; then
        pool_error "the inputs differ in the number of reads$hint:$counts"
    elif [ -n "$other" ]; then
        pool_error "$1 and $other do not have the same reads in the same order, $(
            paste <(read_names "$1" /dev/null) <(read_names "$other" /dev/null) 2> /dev/null |
                awk -F '\t' '$1 != $2 && !n {n = NR; print "read " n " is " $1 " and " $2}'
            ). If this is the same read, set IGNORE_NAMES in the OPTIONS of the pool"
    elif [ "$rc" -ne 0 ] || grep -q "panicked at" "$log"; then  # fqtk can end with 0 after that
        pool_error "$tool ended with exit status $rc: $(reason)"
        if [ "$tool" = fastq-multx ]; then check_line_ends "$@"; fi
    fi
    stop_if_failed
}
# keep_unmatched <directory the tool has written to>
keep_unmatched() {
    for r in 1 2; do
        if [ -f "$1/unmatched.R$r.fq.gz" ]; then mv -f "$1/unmatched.R$r.fq.gz" "$out/unmatched_R$r.fastq.gz"; fi
    done
}
""".strip()


def input_check(pool: dict, name: str) -> str:
    """Shell functions `start_check`, `finish_check` and `keep_unmatched` for the pool `name`.

    Uses the shell variables `out` (pool directory) and `log`. A template calls
    `start_check` with the inputs, runs the tool with its exit status in `rc` and calls
    `finish_check` with the name of the tool and the inputs. That stops the job if the
    reads would be lost, wrong or in the wrong sample:

    - an input is missing, empty, cut off or damaged, or has a record that is not complete
      or not in FASTQ format,
    - the inputs do not have the same number of reads or, by the names, not the same reads in
      the same order (the names are not compared with IGNORE_NAMES in the OPTIONS of the pool),
    - the tool has failed.

    The ERROR line in `$log` and on stderr (where both engines show it) names the pool,
    the file and the record, and the FASTQ the tool has written are deleted. Neither
    tool does this itself: fastq-multx 1.4.2 takes the end of its first input (the file
    with the barcode) for the end of the pool and leaves out damaged records of an only input,
    fqtk 0.5.0 ends with status 0 after the first damaged record of an only input, and
    both ignore the read names.

    `keep_unmatched` then renames the unmatched reads of both tools to
    `$out/unmatched_R<n>.fastq.gz`.
    """
    ids = " ".join(i["tool_id"] for i in pool["samples"].values())
    with_tag = pool["input_type"] == "bam" and any(f.startswith("I") for f in bam_fastq_files(pool))
    hint = " (reads without BC tag in the BAM?)" if with_tag else ""
    ignore = "yes" if pool.get("ignore_names") else ""
    return f'pool="{name}"; ids="{ids}"; hint="{hint}"; ignore_names="{ignore}"\n{_INPUT_CHECK}'


def multx_cmd(pool: dict, name: str) -> str:
    """Shell snippet demultiplexing the pool `name` with fastq-multx.

    Uses the shell variables `multx` (binary), `out` (pool directory holding
    barcodes.txt), `log` (appended to) and `threads`, and the positional parameters
    `$1`, `$2`, ... = the input FASTQs in read structure order, which the template
    sets. Writes `$out/<tool_id>.R<n>.fq.gz` per sample with reads and
    `$out/unmatched_R<n>.fastq.gz`. Index reads go first with output `n/a`.

    An inline barcode at the start of R1 gets a second pass: the unmatched reads of
    pass 1 lose their first base (R1 only) and go through fastq-multx again; both
    passes are concatenated per sample. awk cuts the base, as it keeps a read that
    has no base left: a tool that drops it puts R1 and R2 out of step.

    The inputs are checked, see input_check. The job also fails if fastq-multx has not
    taken all reads, in pass 2 all unmatched reads of pass 1.
    """
    index, reads, inline = multx_layout(pool["read_structures"])
    nreads = range(1, len(reads) + 1)
    rlist = " ".join(str(n) for n in nreads)
    call = f'$multx -B "$out/barcodes.txt" -m {pool["mismatches"]} -d 2 -b'
    if pool["extra"]:
        call += " " + pool["extra"]

    def run(files, outdir, na=0):
        return (
            f"rc=0; {call} {' '.join(files)} "
            + "-o n/a " * na
            + " ".join(f'-o "{outdir}/%.R{n}.fq.gz"' for n in nreads)
            + ' >> "$log" 2>&1 || rc=$?'
        )

    def checked(files, outdir, na=0):
        return [
            'start_check "$@"',
            run(files, outdir, na),
            'finish_check fastq-multx "$@"',
            'if [ "$(summary total)" != "$reads" ]; then pool_error "fastq-multx took only $(summary total) of '
            '$reads reads"; check_line_ends "$@"; stop_if_failed; fi',
        ]

    head = [
        input_check(pool, name),
        'summary() { awk -v id="$1" \'$1 == id {n = $2} END {print n + 0}\' "$log"; }',
    ]
    files = [f'"${i + 1}"' for i in index + reads]
    if not inline:
        return "\n".join(head + checked(files, "$out", len(index)) + ['keep_unmatched "$out"'])

    p1, p2 = "$out/pass1", "$out/pass2"
    files2 = [f'"{p2}/trimmed.R1.fq.gz"'] + [f'"{p1}/unmatched.R{n}.fq.gz"' for n in nreads if n > 1]
    return "\n".join(
        head
        + [f'rm -rf "{p1}" "{p2}"; mkdir -p "{p1}" "{p2}"']
        + checked(files, p1)
        + [
            f'src="{p1}"; unmatched=$(summary unmatched)',
            'if [ "$unmatched" -gt 0 ]; then',
            f'(set -o pipefail; gzip -cd "{p1}/unmatched.R1.fq.gz" | '
            "LC_ALL=C awk 'NR % 2 == 0 {$0 = substr($0, 2)} {print}' | "
            f'gzip -1 > "{p2}/trimmed.R1.fq.gz") 2>> "$log" || {{ '
            'pool_error "the first base of the unmatched reads could not be cut off"; stop_if_failed; }',
            run(files2, p2),
            'if [ "$rc" -ne 0 ] || [ "$(summary total)" != "$unmatched" ]; then pool_error "fastq-multx ended with '
            'exit status $rc in the second pass and took $(summary total) of $unmatched reads"; stop_if_failed; fi',
            f'src="{p2}"',
            "fi",
            'keep_unmatched "$src"',
            f'for id in $ids; do for r in {rlist}; do rm -f "$out/$id.R$r.fq.gz"; '
            f'for p in "{p1}" "{p2}"; do if [ -f "$p/$id.R$r.fq.gz" ]; then '
            'cat "$p/$id.R$r.fq.gz" >> "$out/$id.R$r.fq.gz"; fi; done; done; done',
            f'rm -rf "{p1}" "{p2}"',
        ]
    )


def bcl_cmd(pool: dict) -> str:
    """Shell snippet demultiplexing a run folder pool with bcl-convert or bcl2fastq.

    Uses the shell variables `out` (pool directory) and `log` (appended to). demux_bcl of
    the templates puts the binary, the run folder, the sample sheet and EXTRA in place of
    {bcl}, {runfolder}, {sheet} and {extra}. The tool writes to `$out/out`; undetermined reads, reports and
    logs (bcl2fastq: stats) are moved to `$out`, the index read FASTQs stay there.
    """
    if pool["tool"] == "bclconvert":
        side = "Logs"
        call = (
            '{bcl} --bcl-input-directory {runfolder} --output-directory "$out/out" --sample-sheet {sheet} '
            "--no-lane-splitting true --fastq-gzip-compression-level 4"
        )
    else:
        side = "Stats"
        call = (
            '{bcl} --runfolder-dir {runfolder} --output-dir "$out/out" --sample-sheet {sheet} '
            f"--barcode-mismatches {pool['mismatches']} "
            f"--use-bases-mask {bases_mask(pool['read_structures'], pool['reads'])} "
            "--no-lane-splitting --create-fastq-for-index-reads"
        )
    return "\n".join(
        [
            'rm -rf "$out/out"',
            call + ' {extra} >> "$log" 2>&1',
            f'for f in "$out"/out/Undetermined_* "$out/out/Reports" "$out/out/{side}"; do if [ -e "$f" ]; '
            'then rm -rf "$out/$(basename "$f")"; mv "$f" "$out/"; fi; done',
        ]
    )


def demux_job_manifest(config: dict, tool: str) -> dict:
    """Manifest of one tool's DEMUX job: `demux_manifest` plus the template fields
    `bam_fastqs` and `bam2fastq` for BAM pools, `input_check` for fqtk pools,
    `multx_barcodes` and `multx_cmd` for multx pools and `bcl_cmd` for run folder pools."""
    manifest = demux_manifest(config, tool)
    for name, pool in manifest.items():
        if pool["input_type"] == "bam":
            with pool_errors(name):
                pool["bam_fastqs"] = bam_fastq_files(pool)
            pool["bam2fastq"] = bam_to_fastq_cmd(pool, name)
        if pool["tool"] == "fqtk":
            pool["input_check"] = input_check(pool, name)
        if pool["tool"] == "multx":
            pool["multx_barcodes"] = multx_barcodes(pool)
            pool["multx_cmd"] = multx_cmd(pool, name)
        if pool["tool"] in BCL_TOOLS:
            pool["bcl_cmd"] = bcl_cmd(pool)
    return manifest
