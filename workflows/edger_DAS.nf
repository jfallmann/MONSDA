BINS = get_always('BINS')
DASENV = get_always('DASENV')
DASBIN = get_always('DASBIN')
DASREF = get_always('DASREF')
DASREFDIR = "${workflow.workDir}/../"+get_always('DASREFDIR')
DASANNO = get_always('DASANNO')
COUNTPARAMS = get_always('edger_DAS_params_QUANT') ?: ''
DASPARAMS = get_always('edger_DAS_params_DAS') ?: ''
DASREPS = get_always('DASREPS') ?: ''
DASCOMP = get_always('DASCOMP') ?: ''
DASCOMPS = get_always('DASCOMPS') ?: ''
PVAL = get_always('DASPVAL') ?: ''
LFC = get_always('DASLFC') ?: ''
PCOMBO = get_always('COMBO') ?: 'none'

COUNTTOOL = get_always('DASCOUNTTOOL') ?: 'featureCounts'
COUNTBIN = COUNTTOOL
COUNTENV = 'countreads_de'

//DAS PROCESSES

process featurecount_edger{
    conda "$COUNTENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$COUNTENV"
    cpus THREADS
    memory { 16.GB * (1 << ((task.attempt ?: 1) - 1)) }
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf(".counts.gz") > 0)      "DAS/${SCOMBO}/Featurecounts/${CONDITION}/${file(filename).getName()}"
        else if (filename.indexOf(".counts.summary") > 0)      "DAS/${SCOMBO}/Featurecounts/${CONDITION}/${file(filename).getName()}"               
        else if (filename.indexOf(".log") > 0)        "LOGS/${SCOMBO}/${file(filename).getSimpleName()}/DAS/edger/featurecounts_edger_unique.log"
    }

    input:
    path fls

    output:
    path "*.counts.gz", emit: fc_cts
    path "*.summary", emit: fc_summary
    path "*.log", emit: fc_log

    script: 
    anno = fls[0]
    reads = fls[1]       
    fn = file(reads).getSimpleName()
    oc = fn+".counts.gz"
    os = fn+".counts.summary"
    ol = fn+".log"
    def sortmem = get_sortmem(task.memory)
    if (DASPAIRED == 'paired'){
        pair = "-p --countReadPairs"
    }
    else{
        pair= ""
    }
    if (DASSTRANDED == 'fr' || DASSTRANDED == 'ISF'){
            stranded = '-s 1'
        }else if (DASSTRANDED == 'rf' || DASSTRANDED == 'ISR'){
            stranded = '-s 2'
        }else{
            stranded = ''
    }
    """
    set -o pipefail; mkdir -p TMP; zcat $anno | $COUNTBIN -T ${task.cpus} $COUNTPARAMS $pair $stranded -a /dev/stdin -o tmpcts $reads 2> $ol && head -n2 tmpcts |gzip > $oc && export LC_ALL=C && tail -n+3 tmpcts|sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -k1,1 -k2,2n -k3,3n -u |gzip >> $oc 2>> $ol && mv tmpcts.summary $os
    """
}

process prepare_count_table{
    conda "$DASENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DASENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename == "COUNTS.gz")      "DAS/${SCOMBO}/Tables/${COMBO}_COUNTS.gz"
        else if (filename == "ANNOTATION.gz")      "DAS/${SCOMBO}/Tables/${COMBO}_ANNOTATION.gz"
        else if (filename == "SampleDict.gz")      "DAS/${SCOMBO}/Tables/${COMBO}_SampleDict.gz"
        else if (filename == "log")      "LOGS/${SCOMBO}/DAS/edger/${COMBO}_prepare_count_table.log"
    }

    input:
    //path '*.count*'// from reads
    path reps

    output: 
    path "*COUNTS.gz", emit: counts
    path "*ANNOTATION.gz", emit: anno
    path "*SampleDict.gz", emit: sdict
    path "log", emit: log

    script:
    repargs = rep_args(DASREPS, reps)
    """
    ${BINS}/Analysis/build_count_table.py $repargs --ids --table COUNTS.gz --anno ANNOTATION.gz --nextflow 2> log
    """
}

process run_edger{
    conda "$DASENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DASENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf("_table") > 0)      "DAS/${SCOMBO}/Tables/${file(filename).getName()}"                
        else if (filename.indexOf("_figure") > 0 || filename.indexOf("_list_") > 0)      "DAS/${SCOMBO}/Figures/${file(filename).getName()}"                
        else if (filename.indexOf("SESSION") > 0)      "DAS/${SCOMBO}/${file(filename).getName()}"                     
        else if (filename.indexOf("log") > 0)        "LOGS/${SCOMBO}/DAS/edger/run_edger.log"
    }

    input:
    //path '*.count*'// from reads
    path cts
    path anno
    path deanno

    output:
    path "*_DataSet_*", emit: datasets
    path "*_table*", emit: tbls
    path "*_table_resultsDiffSpliceExonTest.tsv.gz", emit: result_tbls
    path "*_figure*", emit: figs
    path "*_list_*", emit: lists
    path "*SESSION.gz", emit: session
    path "log", emit: log

    script:    
    outdir = "DAS"+File.separatorChar+"${SCOMBO}"
    bin = "${BINS}"+File.separatorChar+"${DASBIN}"
    """
    mkdir -p Figures Tables
    Rscript --no-environ --no-restore --no-save $bin $anno $cts $deanno . $DASCOMP $PCOMBO ${task.cpus} $DASPARAMS 2> log && mv Tables/* . && mv Figures/* .
    """
}

process filter_significant{
    conda "$DASENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DASENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf("_table") > 0)      "DAS/${SCOMBO}/Tables/${file(filename).getName()}"                                
        else if (filename.indexOf("log") > 0)        "LOGS/${SCOMBO}/DAS/edger/filter_edgerDAS.log"
    }

    input:
    path tabs

    output:
    path "*_table*", emit: sigtbls
    path "log", emit: log

    script:  
    """
    for i in $tabs; do if [[ -s \"\${i}\" ]];then python3 $BINS/Analysis/filter_significant.py --effect-column logFC --adjusted-p-column FDR --p-cutoff $PVAL --lfc-cutoff $LFC --input \"\${i}\" --output-sig Sig_\${i} --output-up SigUP_\${i} --output-down SigDOWN_\${i}; else touch Sig_\${i} SigUP_\${i} SigDOWN_\${i}; fi;done 2> log
    """
}

process create_summary_snippet{
    conda "$DASENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DASENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf(".Rmd") > 0)         "REPORTS/SUMMARY/RmdSnippets/${SCOMBO}.Rmd"                               
        else if (filename.indexOf("log") > 0)        "LOGS/${SCOMBO}/DAS/edger/create_summary_snippet.log"
    }

    input:
    path de

    output:
    path "*.Rmd", emit: snps
    path "log", emit: log

    script:
    inlist = de.toString()
    // inlist = de.toList()  // { $workflow.projectDir += "$it.code,"  }
    """
    touch log; python3 $BINS/Analysis/RmdCreator.py --files $inlist --dir DAS/$SCOMBO --output out.Rmd --env $DASENV --loglevel DEBUG 2>> log
    """
}

process collect_edger{
    conda "$DASENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DASENV"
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

workflow DAS{ 
    take: collection

    main:
    if (COUNTTOOL != 'featureCounts') {
        error "COUNTTOOL ${COUNTTOOL} is not supported for DAS: only 'featureCounts' is valid (oarfish is DE-only, via gene-level aggregation)"
    }
    
    if (RUNDEDUP){
        MAPPEDSAMPLES = LONGSAMPLES.collect{
            element -> return "${workflow.workDir}/../MAPPED/${COMBO}/"+element+"_mapped_sorted_unique_dedup.bam"
        }
    }else{
        MAPPEDSAMPLES = LONGSAMPLES.collect{
            element -> return "${workflow.workDir}/../MAPPED/${COMBO}/"+element+"_mapped_sorted_unique.bam"
        }
    }

    mapsamples_ch = Channel.fromPath(MAPPEDSAMPLES.sort())
    //mapsamples_ch.subscribe {  println "MAP: $it \t COMBO: ${COMBO} SCOMBO: ${SCOMBO} LONG: ${LONGSAMPLES}"  }
    annofile = Channel.fromPath(DASANNO)
    //annofile.subscribe {  println "ANNO: $it \t COMBO: ${COMBO} SCOMBO: ${SCOMBO} LONG: ${LONGSAMPLES}"  }

    featurecount_edger(annofile.combine(mapsamples_ch.collate(1)))
    prepare_count_table(featurecount_edger.out.fc_cts.collect())
    run_edger(prepare_count_table.out.counts, prepare_count_table.out.anno, annofile)
    filter_significant(run_edger.out.result_tbls)
    create_summary_snippet(run_edger.out.tbls.concat(filter_significant.out.sigtbls, run_edger.out.figs, run_edger.out.lists, run_edger.out.session).collect())
    collect_edger(filter_significant.out.sigtbls.collect())

    emit:
    tbls = run_edger.out.tbls
    datasets = run_edger.out.datasets
    sigtbls = filter_significant.out.sigtbls
    figs = run_edger.out.figs
    snps = create_summary_snippet.out.snps
}