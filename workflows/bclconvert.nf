// bclconvert.nf: DEMUX with bcl-convert, one task per pool, input an Illumina run folder and
// the sample sheet MONSDA generated for the pool (samples named by tool id).
// Undetermined reads, Reports and Logs end up in DEMUX/<pool>/, the index read FASTQs in DEMUX/<pool>/out/.
// The template contract is described in demux_common.nf.

include { demux_finish; demux_inputs; demux_pools_sheet } from "demux_common.nf"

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
    def p = POOLS[pool]
    """
    out=${pool}
    log=${pool}/bclconvert.log
    mkdir -p \$out
    : > \$log
    rm -rf \$out/out
    $DEMUXBIN --bcl-input-directory ${demux_inputs(pool, inputs)} --output-directory \$out/out --sample-sheet '${sheet}' --no-lane-splitting true --fastq-gzip-compression-level 4 ${p.extra} >> \$log 2>&1
    for f in \$out/out/Undetermined_* \$out/out/Reports \$out/out/Logs; do if [ -e "\$f" ]; then rm -rf "\$out/\$(basename "\$f")"; mv "\$f" \$out/; fi; done
    ${demux_finish(pool, 'out/{id}_S*_R{read}_001.fastq.gz')}
    """
}

workflow DEMUX{
    take: collection

    main:
    demux_bclconvert(Channel.fromList(demux_pools_sheet()))

    emit:
    files = demux_bclconvert.out.files
}
