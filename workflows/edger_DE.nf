BINS = get_always('BINS')
DEENV = get_always('DEENV')
DEBIN = get_always('DEBIN')
DEREF = get_always('DEREF')
DEREFDIR = "${workflow.workDir}/../"+get_always('DEREFDIR')
DEANNO = get_always('DEANNO')
COUNTPARAMS = get_always('edger_DE_params_QUANT') ?: ''
DEPARAMS = get_always('edger_DE_params_DE') ?: ''
DEREPS = get_always('DEREPS') ?: ''
// The samples DE counts, DESAMPLES of the Snakemake template: the samples of the run
// without those in DE.EXCLUDE, resolved by MONSDA when the workflow is generated
DESAMPLES = get_always('DESAMPLES') ? get_always('DESAMPLES').split(',') : LONGSAMPLES
DECOMP = get_always('DECOMP') ?: ''
DECOMPS = get_always('DECOMPS') ?: ''
PVAL = get_always('DEPVAL') ?: ''
LFC = get_always('DELFC') ?: ''
PCOMBO = get_always('COMBO') ?: 'none'
PCOMBO_NORM = PCOMBO == 'none' ? '' : PCOMBO
POSTDE_ENABLED = get_always('POSTDE_ENABLED') ?: false
POSTDE_INPUTS = get_always('POSTDE_INPUTS') ?: ''
POSTDE_FLAG = POSTDE_ENABLED ? '1' : '0'

COUNTTOOL = (get_always('edger_DE_params_COUNTTOOL') ?: get_always('DECOUNTTOOL') ?: 'featureCounts').trim()
COUNTBIN = (COUNTTOOL == 'featureCounts') ? 'featureCounts' : COUNTTOOL
COUNTENV = (COUNTTOOL == 'featureCounts') ? 'countreads_de' : COUNTTOOL

//DE PROCESSES

process decompress_annotation_edger{
    conda "$COUNTENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$COUNTENV"
    cpus 1
	cache 'lenient'

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename == "log")        "LOGS/${SCOMBO}/DE/edger/decompress_annotation.log"
    }

    input:
    path anno

    output:
    path "annotation.gtf", emit: anno_plain
    path "log", emit: log

    script:
    """
    zcat -f $anno > annotation.gtf 2> log; if [ ! -s annotation.gtf ]; then echo "ERROR: decompressed annotation from $anno is empty, check source file and filesystem" >> log; exit 1; fi
    """
}

process featurecount_edger{
    conda "$COUNTENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$COUNTENV"
    cpus THREADS
    memory { 16.GB * (1 << ((task.attempt ?: 1) - 1)) }
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf(".counts.gz") > 0)      "DE/${SCOMBO}/Featurecounts/${CONDITION}/${file(filename).getName()}"
        else if (filename.indexOf(".counts.summary") > 0)      "DE/${SCOMBO}/Featurecounts/${CONDITION}/${file(filename).getName()}"               
        else if (filename.indexOf(".log") > 0)        "LOGS/${SCOMBO}/${file(filename).getSimpleName()}/DE/edger/featurecounts_edger_unique.log"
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
    if (DEPAIRED == 'paired'){
        pair = "-p --countReadPairs"
    }
    else{
        pair= ""
    }
    if (DESTRANDED == 'fr' || DESTRANDED == 'ISF'){
            stranded = '-s 1'
        }else if (DESTRANDED == 'rf' || DESTRANDED == 'ISR'){
            stranded = '-s 2'
        }else{
            stranded = ''
    }
    """
    set -o pipefail; mkdir -p TMP; : > $ol; if [ ! -s $anno ]; then echo "ERROR: decompressed annotation $anno is empty, check source file and filesystem" >> $ol; exit 1; fi; $COUNTBIN -T ${task.cpus} $COUNTPARAMS $pair $stranded -a $anno -o tmpcts $reads 2>> $ol && head -n2 tmpcts |gzip > $oc && export LC_ALL=C && tail -n+3 tmpcts|sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -k1,1 -k2,2n -k3,3n -u |gzip >> $oc 2>> $ol && mv tmpcts.summary $os
    """
}

process decompress_genome_edger{
    conda "$COUNTENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$COUNTENV"
    cpus 1
	cache 'lenient'

    input:
    path genome

    output:
    path "genome.fa", emit: genome_plain

    script:
    """
    zcat -f $genome > genome.fa; if [ ! -s genome.fa ]; then echo "ERROR: decompressed genome from $genome is empty, check source file and filesystem" >&2; exit 1; fi
    """
}

process oarfish_gene_count{
    conda "$COUNTENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$COUNTENV"
    cpus THREADS
    memory { 16.GB * (1 << ((task.attempt ?: 1) - 1)) }
	cache 'lenient'

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf(".counts.gz") > 0)      "DE/${SCOMBO}/Featurecounts/${CONDITION}/${file(filename).getName()}"
        else if (filename.indexOf(".counts.summary") > 0)      "DE/${SCOMBO}/Featurecounts/${CONDITION}/${file(filename).getName()}"
        else if (filename.indexOf(".log") > 0)        "LOGS/${SCOMBO}/${file(filename).getSimpleName()}/DE/edger/"+"${COUNTENV}"+"_edger_unique.log"
    }

    input:
    path fls

    output:
    path "*.counts.gz", emit: fc_cts
    path "*.summary", emit: fc_summary
    path "*.log", emit: fc_log

    script:
    anno = fls[0]
    genomefa = fls[1]
    bam = fls[2]
    fn = file(bam).getSimpleName().replaceAll(/\Q_mapped_sorted\E/,"")
    oc = fn+".counts.gz"
    os = fn+".counts.summary"
    ol = fn+".log"
    """
    : > $ol; if [ ! -s $anno ]; then echo "ERROR: decompressed annotation $anno is empty, check source file and filesystem" >> $ol; exit 1; fi; samtools collate -@ ${task.cpus} -o namecollated.bam $bam &>> $ol; $COUNTBIN --threads ${task.cpus} --genome-alignments namecollated.bam --annotation $anno --genome-fasta $genomefa $COUNTPARAMS --output $fn &>> $ol && rm -f namecollated.bam && python3 $BINS/Analysis/oarfish_to_featurecounts.py -i ${fn}.quant -g $anno -s ${fn}_mapped_sorted.bam -o $oc 2>> $ol && touch $os
    """
}

process prepare_count_table{
    conda "$DEENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DEENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename == "COUNTS.gz")      "DE/${SCOMBO}/Tables/${COMBO}_COUNTS.gz"
        else if (filename == "ANNOTATION.gz")      "DE/${SCOMBO}/Tables/${COMBO}_ANNOTATION.gz"
        else if (filename == "SampleDict.gz")      "DE/${SCOMBO}/Tables/${COMBO}_SampleDict.gz"
        else if (filename == "log")      "LOGS/${SCOMBO}/DE/edger/${COMBO}_prepare_count_table.log"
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
    repargs = rep_args(DEREPS, reps)
    """
    ${BINS}/Analysis/build_count_table.py $repargs --table COUNTS.gz --anno ANNOTATION.gz --nextflow 2> log
    """
}

process run_edger{
    conda "$DEENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DEENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf("_table") > 0)      "DE/${SCOMBO}/Tables/${file(filename).getName()}"                
        else if (filename.indexOf("_figure") > 0)      "DE/${SCOMBO}/Figures/${file(filename).getName()}"                
        else if (filename.indexOf("SESSION") > 0)      "DE/${SCOMBO}/${file(filename).getName()}"                     
        else if (filename.indexOf("_postde") > 0)      "DE/${SCOMBO}/${file(filename).getName()}"
        // the file is named "log": the log of the rule run_edger of Snakemake
        else if (filename == "log")        "LOGS/${SCOMBO}/DE/edger/run_edger.log"
    }

    input:
    //path '*.count*'// from reads
    path cts
    path anno
    path deanno

    output:
    path "*_table*", emit: tbls
    path "*_table_resultsPValueSorted{,_norm}.tsv.gz", emit: result_tbls
    path "*_figure*", emit: figs
    path "*SESSION.gz", emit: session
    path "DE_edger_${PCOMBO_NORM}_postde.rds", emit: bundle, optional: !POSTDE_ENABLED
    path "log", emit: log

    script:    
    outdir = "DE"+File.separatorChar+"${SCOMBO}"
    bin = "${BINS}"+File.separatorChar+"${DEBIN}"
    """
    mkdir -p Figures Tables
    MONSDA_POSTDE=${POSTDE_FLAG} Rscript --no-environ --no-restore --no-save $bin $anno $cts $deanno . $DECOMP $PCOMBO ${task.cpus} $DEPARAMS 2> log && mv Tables/* . && mv Figures/* .
    """
}

// The tables the rule filter_significant of Snakemake filters, by the names it gives the
// result: those sorted by p-value, with control genes for the normalisation (spike) the
// normalised ones only
process filter_significant{
    conda "$DEENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DEENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf("_table") > 0)      "DE/${SCOMBO}/Tables/${file(filename).getName()}"                                
        else if (filename == "log")        "LOGS/${SCOMBO}/DE/edger/filter_edgerDE.log"
    }

    input:
    path tabs

    output:
    path "*_table*", emit: sigtbls
    path "log", emit: log

    script:  
    """
    for i in $tabs; do o=\${i/PValueSorted/}; if [[ -e \"\${i%.tsv.gz}_norm.tsv.gz\" ]]; then continue; fi; if [[ -s \"\${i}\" ]];then python3 $BINS/Analysis/filter_significant.py --effect-column log2FoldChange --adjusted-p-column padj --p-cutoff $PVAL --lfc-cutoff $LFC --input \"\${i}\" --output-sig Sig_\${o} --output-up SigUP_\${o} --output-down SigDOWN_\${o}; else touch Sig_\${o} SigUP_\${o} SigDOWN_\${o}; fi;done 2> log
    """
}

process create_summary_snippet{
    conda "$DEENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DEENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf(".Rmd") > 0)         "REPORTS/SUMMARY/RmdSnippets/${SCOMBO}.Rmd"                               
        else if (filename == "log")        "LOGS/${SCOMBO}/DE/edger/create_summary_snippet.log"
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
    touch log; python3 $BINS/Analysis/RmdCreator.py --files $inlist --dir DE/$SCOMBO --output out.Rmd --env $DEENV --loglevel DEBUG 2>> log
    """
}

process collect_edger{
    conda "$DEENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DEENV"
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

process postde{
    conda "postde.yaml"
    container "oras://jfallmann/monsda:postde"
    cpus THREADS
	cache 'lenient'

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename == "log")      "LOGS/${SCOMBO}/DE/edger/postde.log"
        else if (filename == "postde")      "POSTDE/${SCOMBO}"
    }

    input:
    path 'bundle'
    path 'postde_inputs'

    output:
    path "postde", emit: postde_out
    path "log", emit: log

    script:
    """
    postde_workdir=\$PWD
    (cd postde_inputs && Rscript "${BINS}/Analysis/PostDE/run.R" --bundle "\$postde_workdir/bundle" --config "config.json" --output "\$postde_workdir/postde") 2> "\$postde_workdir/log" && test -s "\$postde_workdir/postde/manifest.json"
    """
}

workflow DE{ 
    take: collection

    main:
    
    annofile = Channel.fromPath(DEANNO)
    //annofile.subscribe {  println "ANNO: $it \t COMBO: ${COMBO} SCOMBO: ${SCOMBO} LONG: ${LONGSAMPLES}"  }

    decompress_annotation_edger(annofile)
    annogtf = decompress_annotation_edger.out.anno_plain

    if (COUNTTOOL == 'featureCounts'){
        if (RUNDEDUP){
            MAPPEDSAMPLES = DESAMPLES.collect{
                element -> return "${workflow.workDir}/../MAPPED/${COMBO}/"+element+"_mapped_sorted_unique_dedup.bam"
            }
        }else{
            MAPPEDSAMPLES = DESAMPLES.collect{
                element -> return "${workflow.workDir}/../MAPPED/${COMBO}/"+element+"_mapped_sorted_unique.bam"
            }
        }

        mapsamples_ch = Channel.fromPath(MAPPEDSAMPLES.sort())
        //mapsamples_ch.subscribe {  println "MAP: $it \t COMBO: ${COMBO} SCOMBO: ${SCOMBO} LONG: ${LONGSAMPLES}"  }

        featurecount_edger(annogtf.combine(mapsamples_ch.collate(1)))
        countcts = featurecount_edger.out.fc_cts
    }else{
        MAPPEDSAMPLES = DESAMPLES.collect{
            element -> return "${workflow.workDir}/../MAPPED/${COMBO}/"+element+"_mapped_sorted.bam"
        }
        mapsamples_ch = Channel.fromPath(MAPPEDSAMPLES.sort())

        decompress_genome_edger(Channel.fromPath(DEREF))
        oarfish_gene_count(annogtf.combine(decompress_genome_edger.out.genome_plain).combine(mapsamples_ch.collate(1)))
        countcts = oarfish_gene_count.out.fc_cts
    }

    prepare_count_table(countcts.collect())
    run_edger(prepare_count_table.out.counts, prepare_count_table.out.anno, annofile)
    filter_significant(run_edger.out.result_tbls)
    create_summary_snippet(run_edger.out.tbls.concat(filter_significant.out.sigtbls, run_edger.out.figs, run_edger.out.session).collect())
    collect_edger(filter_significant.out.sigtbls.collect())

    if (POSTDE_ENABLED) {
        postde(run_edger.out.bundle, Channel.fromPath(POSTDE_INPUTS, checkIfExists: true, type: 'dir'))
    }

    emit:
    tbls = run_edger.out.tbls
    sigtbls = filter_significant.out.sigtbls
    figs = run_edger.out.figs
    snps = create_summary_snippet.out.snps
}