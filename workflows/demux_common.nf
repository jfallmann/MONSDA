// demux_common.nf: shared part of the DEMUX templates, included by every <tool>.nf
// with `include { demux_finish; demux_inputs; demux_pools } from "demux_common.nf"`.
//
// Template contract for every DEMUX tool (Nextflow):
// - nf_make_demux writes one subflow per tool from header.nf, <tool>.nf and
//   `workflow { DEMUX(dummy) }`. The params DEMUXENV, DEMUXBIN, DEMUX_MANIFEST (the
//   pools, same file as for Snakemake, see demux_common.smk) and DEMUX_PUBLISH (JSON map
//   "<pool>/<tool_id>_R<n>.fastq.gz" -> final FASTQ path) come from the command line.
// - The tool template defines `process demux_<tool>` with the input
//   `tuple val(pool), path(inputs)`. It writes ${pool}/<tool_id>_R<n>.fastq.gz for every
//   sample (single end: _R1 only), using demux_finish for the renaming and the empty gzip
//   plus WARNING for samples without reads (no reads in the whole pool fails the task),
//   side files under ${pool}/ and its log as ${pool}/<tool>.log. BAM inputs are converted
//   inside the same process (bam2fastq). The shell text of the BCL tools is demux_bcl.
// - It publishes everything under ${pool}/ with
//   publishDir "${workflow.workDir}/../", mode: 'link',
//   saveAs: {fn -> PUBLISH[fn] ?: (fn.endsWith('.log') ? "LOGS/DEMUX/" + fn : "DEMUX/" + fn)}
//   so canonical FASTQs land in FASTQ/, the log in LOGS/DEMUX/<pool>/ and the rest in DEMUX/<pool>/.
// - `workflow DEMUX { take: collection ... }` feeds demux_pools() into the process.

DEMUXENV = get_always('DEMUXENV')
DEMUXBIN = get_always('DEMUXBIN')
// JsonSlurperClassic gives plain maps: the LazyMap of JsonSlurper is not thread safe, and
// the tasks of several pools read POOLS and PUBLISH (saveAs) concurrently
POOLS = new groovy.json.JsonSlurperClassic().parse(new File(get_always('DEMUX_MANIFEST')))
PUBLISH = new groovy.json.JsonSlurperClassic().parse(new File(get_always('DEMUX_PUBLISH')))

// [pool, [input files]] for every pool of this tool, relative inputs resolve against the project directory
def demux_pools(){
    return POOLS.collect{ name, p -> [name, p.inputs.collect{ i -> i.startsWith('/') ? file(i) : file("${workflow.workDir}/../" + i) }] }
}

// Like demux_pools, plus the sample sheet MONSDA generated for the pool as third element: BCL tools declare it as a
// `path` input, so it is staged into the task (no shared filesystem needed) and changed barcodes change the task hash
def demux_pools_sheet(){
    return demux_pools().collect{ t -> [t[0], t[1], file(POOLS[t[0]].samplesheet)] }
}

// Inputs for the demultiplexer in read structure order: the staged FASTQs, or for a BAM pool the FASTQs bam2fastq writes to $fqdir
def demux_inputs(pool, inputs){
    def p = POOLS[pool]
    if (p.input_type == 'bam') return p.bam_fastqs.collect{ f -> '"$fqdir/' + f + '"' }.join(' ')
    def files = (inputs instanceof Collection) ? inputs.toList() : [inputs]
    return files.collect{ f -> "'" + f.toString() + "'" }.join(' ')
}

// Shell snippet ending every demux process: moves the tool output src ({id} = tool id, {read} = 1/2, relative to ${pool}/,
// may contain *, the first match is used) to ${pool}/<tool_id>_R<read>.fastq.gz, a missing or read-less file becomes an
// empty gzip plus a WARNING line in $log; if no sample has reads, an ERROR line goes to $log and stderr and the task fails
def demux_finish(pool, src){
    def p = POOLS[pool]
    def ids = p.samples.values().collect{ s -> s.tool_id }.join(' ')
    // tool id -> cond/sample (single quoted for the shell) for the warning
    def names = p.samples.collect{ k, v -> v.tool_id + ") name='" + k.toString().replace("'", "'\\''") + "';;" }.join(' ')
    def reads = p.paired ? '1 2' : '1'
    def s = src.replace('{id}', '${id}').replace('{read}', '${read}')
    def pattern = '"' + s.replace('*', '"*"') + '"'
    return 'nonempty=0; for id in ' + ids + '; do case "$id" in ' + names + ' esac; for read in ' + reads + '; do ' +
        'for src in "' + pool + '"/' + pattern + '; do break; done; dst="' + pool + '/${id}_R${read}.fastq.gz"; ' +
        'if [ -f "$src" ] && [ -n "$(gzip -cd "$src" 2>/dev/null | head -c 1)" ]; then mv -f "$src" "$dst"; nonempty=$((nonempty + 1)); ' +
        'else rm -f "$src"; gzip -c < /dev/null > "$dst"; ' +
        'echo "WARNING: no reads for sample $id ($name) read $read in pool ' + pool + ', wrote an empty $dst" >> "$log"; fi; ' +
        'done; done; ' +
        'if [ "$nonempty" -eq 0 ]; then ' +
        'echo "ERROR: no reads for any sample of pool ' + pool + ', check the barcodes (i5 orientation), ' +
        'the BC tag of a BAM input and READ_STRUCTURE" | tee -a "$log" >&2; exit 1; fi'
}

// Shell snippet of a BCL tool: bcl_cmd of the manifest with the binary, the staged paths of this task and EXTRA, then
// demux_finish on the files the tool names <tool_id>_S<k>_R<read>_001.fastq.gz
def demux_bcl(pool, inputs, sheet){
    def p = POOLS[pool]
    def values = [bcl: DEMUXBIN, runfolder: demux_inputs(pool, inputs), sheet: "'" + sheet + "'", extra: p.extra]
    def cmd = p.bcl_cmd.replaceAll(/\{(bcl|runfolder|sheet|extra)\}/){ m -> values[m[1]].toString() }
    return cmd + '\n' + demux_finish(pool, 'out/{id}_S*_R{read}_001.fastq.gz')
}
