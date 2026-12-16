# Demux.py ---

# Pool manifest for the DEMUX preprocessing step: validates the DEMUX section of
# the config (pools, read structures, barcodes) against SETTINGS and derives the
# per pool sample sheet data and the expected FASTQ outputs.

import logging
import os
import re

from natsort import natsorted

from MONSDA.Params import get_conditions

log = logging.getLogger(__name__)

scriptname = os.path.basename(__file__).replace(".py", "")

SEGMENT_OPS = "TBMSC"
_SEGMENT = re.compile(r"^(\d+|\+)([TBMSC])$")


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


def _input_type(pool: str, inputs: list) -> str:
    if len(inputs) == 1 and os.path.isdir(inputs[0]):
        return "runfolder"
    if len(inputs) == 1 and inputs[0].endswith(".bam"):
        return "bam"
    if all(re.search(r"\.(fastq|fq)(\.gz)?$", i) for i in inputs):
        return "fastq"
    raise ValueError(
        f"Pool {pool}: INPUT must be a run folder, a .bam file or FASTQ files, got {inputs}"
    )


def _t_count(structures: list) -> int:
    return sum(
        1 for rs in structures if any(op == "T" for _, op in parse_read_structure(rs))
    )


def _outputs(sample: str, paired: bool) -> list:
    if paired:
        return [f"FASTQ/{sample}_R1.fastq.gz", f"FASTQ/{sample}_R2.fastq.gz"]
    return [f"FASTQ/{sample}.fastq.gz"]


def _build_pool(name: str, pool: dict, tool: str, config: dict) -> dict:
    inputs = _as_list(pool.get("INPUT"))
    if not inputs:
        raise ValueError(f"Pool {name}: INPUT is missing")
    for i in inputs:
        if not os.path.exists(i):
            raise ValueError(f"Pool {name}: input {i} does not exist")
    input_type = _input_type(name, inputs)
    if input_type == "runfolder":
        raise NotImplementedError("runfolder pools need Task 2")

    rs = pool.get("READ_STRUCTURE")
    structures = rs.split() if isinstance(rs, str) else _as_list(rs)
    if not structures:
        raise ValueError(f"Pool {name}: READ_STRUCTURE is missing")
    if input_type == "fastq" and len(structures) != len(inputs):
        raise ValueError(
            f"Pool {name}: {len(structures)} read structures for {len(inputs)} input files"
        )
    lengths = barcode_lengths(structures)
    if not lengths:
        raise ValueError(f"Pool {name}: READ_STRUCTURE {structures} has no barcode (B) segment")
    nt = _t_count(structures)
    if nt not in (1, 2):
        raise ValueError(
            f"Pool {name}: READ_STRUCTURE {structures} must have one or two template (T) reads"
        )
    paired = nt == 2

    opts = pool.get("OPTIONS") or {}
    mm = opts.get("MISMATCHES", "auto")
    mismatches = auto_mismatches(lengths) if mm in ("auto", "", None) else int(mm)

    barcodes = load_barcodes(pool.get("BARCODES", {}))
    if not barcodes:
        raise ValueError(f"Pool {name}: BARCODES is empty")
    resolved = {}
    for key, bc in barcodes.items():
        sample = resolve_sample(key, config)
        seg = [len(x) for x in bc.split("-")]
        if seg != lengths or not re.fullmatch(r"[ACGTN]+(-[ACGTN]+)*", bc):
            raise ValueError(
                f"Pool {name}: barcode '{bc}' of sample {key} does not match "
                f"the barcode lengths {lengths} of READ_STRUCTURE {structures}"
            )
        cond = sample.rsplit("/", 1)[0]
        if _sequencing_paired(config, cond) != paired:
            raise ValueError(
                f"Pool {name}: READ_STRUCTURE {structures} gives "
                f"{'paired' if paired else 'single'}-end reads but condition {cond} "
                f"is configured as {'single' if paired else 'paired'}"
            )
        if sample in resolved:
            raise ValueError(
                f"Pool {name}: sample {sample} has more than one barcode entry "
                f"(key '{key}' resolves to a sample that is already listed)"
            )
        resolved[sample] = bc
    seen = {}
    for sample, bc in resolved.items():
        if bc in seen:
            raise ValueError(
                f"Pool {name}: barcode {bc} is used by both {seen[bc]} and {sample}"
            )
        seen[bc] = sample

    samples = {}
    for n, sample in enumerate(natsorted(resolved), 1):
        samples[sample] = {
            "tool_id": f"S{n}",
            "barcode": resolved[sample],
            "outputs": _outputs(sample, paired),
        }
    return {
        "tool": tool,
        "input_type": input_type,
        "inputs": inputs,
        "read_structures": structures,
        "paired": paired,
        "mismatches": mismatches,
        "lanes": str(pool.get("LANES", "") or ""),
        "extra": str(opts.get("EXTRA", "") or ""),
        "samples": samples,
    }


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
        pool = section["POOLS"][name]
        ptool = pool.get("TOOL")
        if not ptool:
            if len(tool_names) != 1:
                raise ValueError(
                    f"Pool {name}: TOOL is required when TOOLS has {len(tool_names)} entries"
                )
            ptool = tool_names[0]
        if ptool not in tool_names:
            raise ValueError(
                f"Pool {name}: TOOL {ptool} is not listed in DEMUX TOOLS {tool_names}"
            )
        built = _build_pool(name, pool, ptool, config)
        for s in built["samples"]:
            if s in owner:
                raise ValueError(f"Sample {s} is in pools {owner[s]} and {name}")
            owner[s] = name
        if tool is None or tool == ptool:
            manifest[name] = built
    log.debug(scriptname + ".demux_manifest: " + str(list(manifest)))
    return manifest


def demux_samples(config: dict) -> list:
    """All `cond/sample` demultiplexed by any pool."""
    return natsorted(
        s for pool in demux_manifest(config).values() for s in pool["samples"]
    )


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
    """True if every expected output exists and is non-empty."""
    outs = demux_outputs(demux_manifest(config)).values()
    return all(os.path.isfile(o) and os.path.getsize(o) > 0 for o in outs)
