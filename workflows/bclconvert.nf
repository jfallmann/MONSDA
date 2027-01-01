// bclconvert.nf: DEMUX with bcl-convert, one task per pool, input an Illumina run folder and
// the sample sheet MONSDA generated for the pool (samples named by tool id).
// Undetermined reads, Reports and Logs end up in DEMUX/<pool>/, the index read FASTQs in DEMUX/<pool>/out/.
// The template contract is described in demux_common.nf.

include { demux_bcl; demux_pools_sheet } from "demux_common.nf"

process demux_bclconvert{
    conda "$DEMUXENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DEMUXENV"
    cpus THREADS
    cache 'lenient'

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {fn -> PUBLISH[fn] ?: (fn.endsWith('.log') ? "LOGS/DEMUX/" + fn : "DEMUX/" + fn)}

    input:
    tuple val(pool), path(inputs, stageAs: 'in?/*'), path(sheet)

    output:
    path "${pool}/*", emit: files

    script:
    """
    out=${pool}
    log=${pool}/bclconvert.log
    mkdir -p \$out
    : > \$log
    ${demux_bcl(pool, inputs, sheet)}
    """
}

workflow DEMUX{
    take: collection

    main:
    demux_bclconvert(Channel.fromList(demux_pools_sheet()))

    emit:
    files = demux_bclconvert.out.files
}
