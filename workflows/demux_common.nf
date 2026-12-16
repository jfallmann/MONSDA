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
//   plus WARNING for samples without reads, side files under ${pool}/ and its log as
//   ${pool}/<tool>.log. BAM inputs are converted inside the same process (bam2fastq).
// - It publishes everything under ${pool}/ with
//   publishDir "${workflow.workDir}/../", mode: 'link',
//   saveAs: {fn -> PUBLISH[fn] ?: (fn.endsWith('.log') ? "LOGS/DEMUX/" + fn : "DEMUX/" + fn)}
//   so canonical FASTQs land in FASTQ/, the log in LOGS/DEMUX/<pool>/ and the rest in DEMUX/<pool>/.
// - `workflow DEMUX { take: collection ... }` feeds demux_pools() into the process.

DEMUXENV = get_always('DEMUXENV')
DEMUXBIN = get_always('DEMUXBIN')
POOLS = new groovy.json.JsonSlurper().parse(new File(get_always('DEMUX_MANIFEST')))
PUBLISH = new groovy.json.JsonSlurper().parse(new File(get_always('DEMUX_PUBLISH')))

// [pool, [input files]] for every pool of this tool, relative inputs resolve against the project directory
def demux_pools(){
    return POOLS.collect{ name, p -> [name, p.inputs.collect{ i -> i.startsWith('/') ? file(i) : file("${workflow.workDir}/../" + i) }] }
}

// Inputs for the demultiplexer in read structure order: the staged FASTQs, or for a BAM pool the FASTQs bam2fastq writes to $fqdir
def demux_inputs(pool, inputs){
    def p = POOLS[pool]
    if (p.input_type == 'bam') return p.bam_fastqs.collect{ f -> '"$fqdir/' + f + '"' }.join(' ')
    def files = (inputs instanceof Collection) ? inputs.toList() : [inputs]
    return files.collect{ f -> "'" + f.toString() + "'" }.join(' ')
}

// Shell snippet ending every demux process: moves the tool output src ({id} = tool id, {read} = 1/2, relative to ${pool}/)
// to ${pool}/<tool_id>_R<read>.fastq.gz, a missing or read-less file becomes an empty gzip plus a WARNING line in $log
def demux_finish(pool, src){
    def p = POOLS[pool]
    def ids = p.samples.values().collect{ s -> s.tool_id }.join(' ')
    def reads = p.paired ? '1 2' : '1'
    def s = src.replace('{id}', '${id}').replace('{read}', '${read}')
    return 'for id in ' + ids + '; do for read in ' + reads + '; do ' +
        'src="' + pool + '/' + s + '"; dst="' + pool + '/${id}_R${read}.fastq.gz"; ' +
        'if [ -f "$src" ] && [ -n "$(gzip -cd "$src" 2>/dev/null | head -c 1)" ]; then mv -f "$src" "$dst"; ' +
        'else rm -f "$src"; gzip -c < /dev/null > "$dst"; ' +
        'echo "WARNING: no reads for sample $id read $read in pool ' + pool + ', wrote an empty $dst" >> "$log"; fi; ' +
        'done; done'
}
