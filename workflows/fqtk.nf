// fqtk.nf: DEMUX with fqtk, one task per pool, input FASTQs (one per read structure)
// or an unaligned BAM that is converted with samtools fastq first.
// The template contract is described in demux_common.nf.

include { demux_finish; demux_inputs; demux_pools } from "demux_common.nf"

process demux_fqtk{
    conda "$DEMUXENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DEMUXENV"
    cpus THREADS
    cache 'lenient'

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {fn -> PUBLISH[fn] ?: (fn.endsWith('.log') ? "LOGS/DEMUX/" + fn : "DEMUX/" + fn)}

    input:
    tuple val(pool), path(inputs, stageAs: 'in?/*')

    output:
    path "${pool}/*", emit: files

    script:
    def p = POOLS[pool]
    def sheet = 'sample_id\tbarcode\n' + p.samples.values().collect{ s -> s.tool_id + '\t' + s.barcode.replace('-', '') }.join('\n') + '\n'
    def conv = p.bam2fastq ?: ''
    def bam = p.input_type == 'bam' ? inputs.toString() : ''
    // fqtk refuses to run with fewer than 5 threads, also if the task has fewer cpus
    def fqthreads = Math.max(5, task.cpus as int)
    """
    out=${pool}
    log=${pool}/fqtk.log
    mkdir -p \$out
    : > \$log
    printf '%s' '${sheet}' > \$out/samples.tsv
    bam='${bam}'; fqdir=bam2fastq; threads=${task.cpus}
    ${conv}
    ${p.input_check}
    start_check ${demux_inputs(pool, inputs)}
    rc=0
    $DEMUXBIN demux --inputs ${demux_inputs(pool, inputs)} --read-structures ${p.read_structures.join(' ')} --sample-metadata \$out/samples.tsv --output \$out --max-mismatches ${p.mismatches} --threads ${fqthreads} ${p.extra} >> \$log 2>&1 || rc=\$?
    finish_check fqtk ${demux_inputs(pool, inputs)}
    keep_unmatched \$out
    ${demux_finish(pool, '{id}.R{read}.fq.gz')}
    rm -rf \$fqdir
    """
}

workflow DEMUX{
    take: collection

    main:
    demux_fqtk(Channel.fromList(demux_pools()))

    emit:
    files = demux_fqtk.out.files
}
