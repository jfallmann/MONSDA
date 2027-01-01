## demux_common.smk: shared part of the DEMUX templates, the first line of every
## <tool>.smk is `include: "demux_common.smk"`.
##
## Template contract for every DEMUX tool (Snakemake):
## - make_demux writes one job per tool, built from header.smk, the combo block,
##   <tool>.smk and footer.smk. The subconfig carries DEMUXENV, DEMUXBIN and
##   DEMUX_MANIFEST, the absolute path of PreDEMUX_<tool>.manifest.json. That file holds
##   the tool's pools as returned by MONSDA.Demux.demux_job_manifest. BCL pools also get
##   `samplesheet` (absolute path of the generated sample sheet) and `bcl_cmd` (see
##   MONSDA.Demux.bcl_cmd); BAM pools get `bam_fastqs` and `bam2fastq`, see
##   MONSDA.Demux.bam_to_fastq_cmd.
## - POOLS and DEMUXOUT are defined here. DEMUXOUT maps
##   "<pool>/<tool_id>_R<n>.fastq.gz" to the final FASTQ/<cond>/<sample>[_R<n>].fastq.gz.
## - rule themall (here, so it stays the first rule) requests every DEMUXOUT value.
## - The tool template defines one `rule demux_<tool>` with wildcard pool,
##   output touch("DEMUX/{pool}/.done"), log "LOGS/DEMUX/{pool}/<tool>.log" and
##   conda ""+DEMUXENV+".yaml". When it finishes, DEMUX/{pool}/<tool_id>_R<n>.fastq.gz
##   must exist for every sample of the pool (single end: _R1 only). Use demux_finish
##   for that: a sample without reads gets an empty gzip and a WARNING line in the log,
##   a pool without reads for any sample fails the job with an ERROR line in the log.
##   Side outputs (unmatched reads, metrics, sample sheets) stay in DEMUX/{pool}/.
## - BCL tools (bcl-convert, bcl2fastq) name their files <Sample_ID>_S<k>_R<n>_001.fastq.gz
##   with k in sample sheet row order; demux_bcl, the shell text of both, matches the
##   <tool_id>_S*_ prefix instead of relying on k.
## - rule demux_link (here) hard-links each canonical file to its FASTQ path.

import shlex
from MONSDA.Demux import demux_outputs, fqtk_samplesheet

DEMUXBIN, DEMUXENV = env_bin_from_config(config, 'DEMUX')
POOLS = json.load(open(config["DEMUX_MANIFEST"]))
DEMUXOUT = demux_outputs(POOLS)
DEMUXSRC = {dest: src for src, dest in DEMUXOUT.items()}

wildcard_constraints:
    pool = '|'.join(map(re.escape, POOLS))

def demux_finish(pool, src):
    """Shell snippet that ends every demux_<tool> rule.

    Moves the tool's per sample FASTQ, `src` with the placeholders {id} (tool id)
    and {read} (1 or 2) relative to DEMUX/<pool>/, to DEMUX/<pool>/<tool_id>_R<read>.fastq.gz.
    `src` may contain `*`, the first match is used. A missing file or one without
    reads is replaced by an empty gzip and a WARNING line is appended to "$log", which
    the rule shell sets to its log file. If no sample has reads, an ERROR line goes to
    "$log" and stderr and the job fails (wrong i5 orientation, a BAM without BC tag
    or a wrong READ_STRUCTURE are the usual causes).
    """
    p = POOLS[pool]
    ids = " ".join(shlex.quote(i["tool_id"]) for i in p["samples"].values())
    # tool id -> cond/sample for the warning
    names = " ".join(
        f'{shlex.quote(i["tool_id"])}) name={shlex.quote(s)};;' for s, i in p["samples"].items()
    )
    reads = "1 2" if p["paired"] else "1"
    d = shlex.quote("DEMUX/" + pool)
    s = src.replace("{id}", "${id}").replace("{read}", "${read}")
    pattern = '"' + s.replace("*", '"*"') + '"'
    return (
        'nonempty=0; '
        f'for id in {ids}; do case "$id" in {names} esac; for read in {reads}; do '
        f'for src in {d}/{pattern}; do break; done; dst={d}/"${{id}}_R${{read}}.fastq.gz"; '
        'if [ -f "$src" ] && [ -n "$(gzip -cd "$src" 2>/dev/null | head -c 1)" ]; then mv -f "$src" "$dst"; nonempty=$((nonempty + 1)); '
        'else rm -f "$src"; gzip -c < /dev/null > "$dst"; '
        f'echo "WARNING: no reads for sample $id ($name) read $read in pool {pool}, wrote an empty $dst" >> "$log"; fi; '
        'done; done; '
        'if [ "$nonempty" -eq 0 ]; then '
        f'echo "ERROR: no reads for any sample of pool {pool}, check the barcodes (i5 orientation), '
        'the BC tag of a BAM input and READ_STRUCTURE" | tee -a "$log" >&2; exit 1; fi'
    )

def demux_inputs(pool, inputs):
    """Inputs for the demultiplexer in read structure order: the pool's FASTQs, or for
    a BAM pool the FASTQs bam2fastq writes to "$fqdir"."""
    p = POOLS[pool]
    if p["input_type"] == "bam":
        return " ".join('"$fqdir/' + f + '"' for f in p["bam_fastqs"])
    return " ".join(shlex.quote(str(i)) for i in inputs)

def demux_bcl(pool, runfolder, sheet):
    """Shell snippet of a BCL tool: `bcl_cmd` of the manifest with the binary, the paths
    of this job and EXTRA, then demux_finish on the files the tool names <tool_id>_S<k>_R<read>_001.fastq.gz."""
    p = POOLS[pool]
    values = {"bcl": DEMUXBIN, "runfolder": shlex.quote(str(runfolder)), "sheet": shlex.quote(str(sheet)), "extra": p["extra"]}
    cmd = re.sub(r"\{(bcl|runfolder|sheet|extra)\}", lambda m: values[m.group(1)], p["bcl_cmd"])
    return cmd + "\n" + demux_finish(pool, "out/{id}_S*_R{read}_001.fastq.gz")

rule themall:
    input:  list(DEMUXOUT.values())

rule demux_link:
    input:  done = lambda wildcards: "DEMUX/" + DEMUXSRC[wildcards.demuxout].split("/")[0] + "/.done"
    output: "{demuxout}"
    wildcard_constraints:
            demuxout = '|'.join(map(re.escape, DEMUXOUT.values()))
    params: src = lambda wildcards: "DEMUX/" + DEMUXSRC[wildcards.demuxout]
    shell:  "ln -f {params.src:q} {output:q} 2>/dev/null || cp {params.src:q} {output:q}; touch {output:q}"
