// multx.nf: DEMUX with fastq-multx, one task per pool, input FASTQs (one per read structure)
// or an unaligned BAM that is converted with samtools fastq first.
// Barcodes are whole index reads or the start of R1; an inline R1 barcode gets a second pass
// on the unmatched reads with one base trimmed off (MONSDA.Demux.multx_cmd).
// The template contract is described in demux_common.nf.

include { demux_finish; demux_inputs; demux_pools } from "demux_common.nf"

process demux_multx{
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
    def conv = p.bam2fastq ?: ''
    def bam = p.input_type == 'bam' ? inputs.toString() : ''
    """
    out=${pool}
    log=${pool}/multx.log
    multx=${DEMUXBIN}
    mkdir -p \$out
    : > \$log
    printf '%s' '${p.multx_barcodes}' > \$out/barcodes.txt
    bam='${bam}'; fqdir=bam2fastq; threads=${task.cpus}
    ${conv}
    set -- ${demux_inputs(pool, inputs)}
    ${p.multx_cmd}
    ${demux_finish(pool, '{id}.R{read}.fq.gz')}
    rm -rf \$fqdir
    """
}

workflow DEMUX{
    take: collection

    main:
    demux_multx(Channel.fromList(demux_pools()))

    emit:
    files = demux_multx.out.files
}
