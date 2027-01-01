BINS = get_always('BINS')
DTUENV = get_always('DTUENV')
DTUBIN = get_always('DTUBIN')
DTUREF = get_always('DTUREF')
DTUREFDIR = "${workflow.workDir}/../"+get_always('DTUREFDIR')
DTUANNO = get_always('DTUANNO')
DTUDECOY = get_always('DTUDECOY')
DTUIDX = get_always('DTUIDX')
DTUUIDX = get_always('DTUUIDX')
DTUUIDXNAME = get_always('DTUUIDXNAME')+'.idx'
COUNTTOOL = (get_always('drimseq_DTU_params_COUNTTOOL') ?: get_always('DTUCOUNTTOOL') ?: 'salmon').trim()
COUNTBIN = COUNTTOOL
COUNTENV = COUNTTOOL
IDXPARAMS = get_always('drimseq_DTU_params_INDEX') ?: ''
COUNTPARAMS = get_always('drimseq_DTU_params_QUANT') ?: ''
DTUIMPORT = (COUNTTOOL == 'oarfish') ? ((get_always('drimseq_DTU_params_DTU_IMPORT') ?: 'no').trim()) : 'scaledTPM'
DTUPARAMS = get_always('drimseq_DTU_params_DTU') ?: ''
RUNTERMINUS = (COUNTTOOL != 'salmon') ? '' : (get_always('drimseq_DTU_params_TERMINUS') ?: '')
if (COUNTTOOL != 'salmon' && (get_always('drimseq_DTU_params_TERMINUS') ?: '')?.length() > 0){
    log.warn "TERMINUS grouping is only supported for the salmon quantifier, ignoring TERMINUS option for COUNTTOOL=${COUNTTOOL}"
}
DTUREPS = get_always('DTUREPS') ?: ''
DTUCOMP = get_always('DTUCOMP') ?: ''
DTUCOMPS = get_always('DTUCOMPS') ?: ''
PVAL = get_always('DTUPVAL') ?: ''
LFC = get_always('DTULFC') ?: ''
PCOMBO = get_always('COMBO') ?: 'none'

//DTU PROCESSES

include { salmon_quant; decompress_annotation_dtu; decompress_genome_dtu; oarfish_dtu_quant; filter_significant_dtu; create_summary_snippet; terminus_collapse } from "dtu_base.nf"

process salmon_idx{
    conda "$COUNTENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$COUNTENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'copyNoFollow',
    saveAs: {filename ->
        if (filename.indexOf(".log") >0)    "LOGS/${COMBO}/${CONDITION}/DTU/drimseq/index.log"
        else if (filename == "drimseq.idx")           "$DTUIDX"
        else                                          "$DTUUIDX"
    }

    input:
    path genome

    output:
     path "$DTUUIDXNAME", emit: idx
    path "*.log", emit: idxlog
    path "*.idx", emit: tmpidx

    script:    
    gen =  genome.getName()
    if (DTUDECOY && DTUDECOY != 'None'){
        decoy = "-d "+"${DTUDECOY}" 
    }else{
        decoy = ''
    }
    """
    $COUNTBIN index $IDXPARAMS $decoy -p ${task.cpus} -t $gen -i $DTUUIDXNAME &> index.log && ln -fs $DTUUIDXNAME drimseq.idx
    """

}

process prepare_dtu_annotation{
    conda "$DTUENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DTUENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf(".gz") > 0)       "DTU/${SCOMBO}/Tables/${file(filename).getName()}"                
        else if (filename.indexOf(".log") > 0)        "LOGS/${SCOMBO}/DTU/drimseq/featurecount_drimseq_annotation.log"
    }

    output:
    path "*.gz", emit: anno
    path "*.log", emit: log

    script:     
    ca = COMBO+"_ANNOTATION.gz"
    ol = "create_DTU_table.log"
    """
    mkdir -p TMP; $BINS/Analysis/build_DTU_table.py $DTUREPS --anno $ca --loglevel DEBUG --nextflow 2>> $ol
    """
}

process run_drimseq{
    conda "$DTUENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DTUENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf("_table") > 0)      "DTU/${SCOMBO}/Tables/${file(filename).getName()}"                
        else if (filename.indexOf("_figure") > 0 || filename.indexOf("_list_") > 0)      "DTU/${SCOMBO}/Figures/${file(filename).getName()}" 
        else if (filename.indexOf(".html") > 0)      "DTU/${SCOMBO}/drimseqReport_${COMBO}_${DTUCOMP}/${file(filename).getName()}"
        else if (filename.indexOf("SESSION") > 0)      "DTU/${SCOMBO}/${file(filename).getName()}"                     
        else if (filename.indexOf("log") > 0)        "LOGS/${SCOMBO}/DTU/drimseq/run_drimseq.log"
    }

    input:
    path counts
    path anno
    path ref

    output:
    path "*_table*", emit: tbls
    path "*_figure*", emit: figs, optional:true
    path "*_list_*", emit: lists
    path "*.html", emit: html, optional:true
    path "*SESSION.gz", emit: session
    path "log", emit: log

    script:    
    outdir = "DTU"+File.separatorChar+"${SCOMBO}"
    bin = "${BINS}"+File.separatorChar+"${DTUBIN}"
    comp = "${DTUCOMP}".split(':')[0]
    dparams = "'${DTUPARAMS}'"
    imp = "'${DTUIMPORT}'"

    """
    mkdir -p Figures Tables
    Rscript --no-environ --no-restore --no-save $bin $anno $ref . $DTUCOMP $PCOMBO ${task.cpus} $dparams $imp &> log && ln -f Tables/* . && touch Figures/placeholder && ln -f Figures/* .
    """
}

process collect_drimseq{
    conda "$DTUENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DTUENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    input:
    path de

    script:
    """
    echo "$de DONE"
    """
}

workflow DTU{ 
    take: collection

    main:
    
    annofile = Channel.fromPath(DTUANNO)

    if (COUNTTOOL == 'salmon'){
        TRIMSAMPLES = LONGSAMPLES.collect{
                element -> return "${workflow.workDir}/../TRIMMED_FASTQ/${COMBO}/"+element+"_{R1,R2}*.fastq.gz"
            }
        trimsamples_ch =  Channel.fromPath(TRIMSAMPLES.sort())
        checkidx = file(DTUUIDX, checkIfExists: get_always('DTUFINISHED') as boolean)

        if (checkidx.exists()){
            idxfile = Channel.fromPath(DTUUIDX)
            if (DTUPAIRED == 'paired'){
                salmon_quant(idxfile.combine(trimsamples_ch.collate(2)))
            } else{
                salmon_quant(idxfile.combine(trimsamples_ch.collate(1)))
            }        
        }
        else{
            genomefile = Channel.fromPath(DTUREF)
            salmon_idx(genomefile)
            if (DTUPAIRED == 'paired'){
                salmon_quant(salmon_idx.out.idx.combine(trimsamples_ch.collate(2)))
            } else{
                salmon_quant(salmon_idx.out.idx.combine(trimsamples_ch.collate(1)))
            }
        }
        quantcounts = salmon_quant.out.counts
    }
    else{
        MAPPEDSAMPLES = LONGSAMPLES.collect{
                element -> return "${workflow.workDir}/../MAPPED/${COMBO}/"+element+"_mapped_sorted.bam"
            }
        mapsamples_ch = Channel.fromPath(MAPPEDSAMPLES.sort())
        decompress_annotation_dtu(annofile)
        annogtf_dtu = decompress_annotation_dtu.out.anno_plain
        decompress_genome_dtu(Channel.fromPath(DTUREF))
        oarfish_dtu_quant(annogtf_dtu.combine(decompress_genome_dtu.out.genome_plain).combine(mapsamples_ch.collate(1)))
        quantcounts = oarfish_dtu_quant.out.counts
    }

    prepare_dtu_annotation()
    if (RUNTERMINUS?.length() > 0){
        terminus_collapse(quantcounts.collect())
        dtucounts = terminus_collapse.out.counts
    }
    else{
        dtucounts = quantcounts
    }
    run_drimseq(dtucounts.collect(), prepare_dtu_annotation.out.anno, annofile)
    filter_significant_dtu(run_drimseq.out.tbls, 'adj_pvalue')
    create_summary_snippet(run_drimseq.out.tbls.concat(filter_significant_dtu.out.sigtbls, run_drimseq.out.figs, run_drimseq.out.lists, run_drimseq.out.session).collect())
    collect_drimseq(run_drimseq.out.tbls.collect().concat(create_summary_snippet.out.snps.collect()))

    emit:
    tbls = run_drimseq.out.tbls
    sigtbls = filter_significant_dtu.out.sigtbls
    figs = run_drimseq.out.figs
    snps = create_summary_snippet.out.snps
}