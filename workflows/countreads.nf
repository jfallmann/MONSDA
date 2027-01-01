COUNTENV = get_always('COUNTINGENV')
COUNTBIN = get_always('COUNTINGBIN')
COUNTIDX = get_always('COUNTINGIDX')
COUNTUIDX = get_always('COUNTINGUIDX')
COUNTUIDXNAME = get_always('COUNTINGUIDXNAME')
COUNTREF = get_always('COUNTINGREF')
COUNTREFDIR = "${workflow.workDir}/../"+get_always('COUNTINGREFDIR')
COUNTANNO = get_always('COUNTINGANNO')
COUNTPREFIX = get_always('COUNTINGPREFIX') ?: COUNTBIN.split(' ')[0]
COUNTUIDX?.replace('.idx','') 

COUNTPARAMS = get_always('countreads_params_QUANT') ?: ''
FEAT = get_always('COUNTINGFEAT') ?: ''
COUNTMAP = get_always('COUNTINGMAP') ?: ''

//COUNTING PROCESSES
process count_fastq{
    conda "base.yaml"
    container "oras://jfallmann/monsda:"+"base"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf(".count") > 0)      "COUNTS/${SCOMBO}/${CONDITION}/${file(filename).getSimpleName()}.count"   
        else if (filename.indexOf(".log") > 0)        "LOGS/${SCOMBO}/${CONDITION}/${file(filename).getSimpleName()}/COUNTING/countreads/countfastq.log"
    }

    input:
    path reads

    output:
    path "*.count", emit: fq_cts
    path "*.log", emit: fq_log

    script:    
    if (PAIRED in ['paired', 'singlecell']){
        rds = sort_reads(reads)
        r1 = rds[0]
        r2 = rds[1]
        fn = file(r1).getSimpleName().replaceAll(/\Q_R1\E/,"")    
        oo = fn+"_raw_R1_fq.count"        
        ft = file(r2).getSimpleName().replaceAll(/\Q_R2\E/,"")    
        ot = ft+"_raw_R2_fq.count"
        ol = fn+".log"
        """
        set -o pipefail
        a=\$(zcat $r1|wc -l ); echo \$((a/4)) > $oo 2>> $ol &&
        a=\$(zcat $r2|wc -l ); echo \$((a/4)) > $ot 2>> $ol
        """
    }else{
        fn = file(reads[0]).getSimpleName().replaceAll(/\Q\E/,"")    
        oc = fn+"_raw_fq.count"
        ol = fn+".log"
        """
        set -o pipefail; a=\$(zcat $reads|wc -l ); echo \$((a/4)) > $oc 2>> $ol
        """
    }
}

process count_trimmed_fastq{
    conda "base.yaml"
    container "oras://jfallmann/monsda:"+"base"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf(".count") > 0)      "COUNTS/${SCOMBO}/${CONDITION}/${file(filename).getSimpleName()}.count"   
        else if (filename.indexOf(".log") > 0)        "LOGS/${SCOMBO}/${CONDITION}/${file(filename).getSimpleName()}/COUNTING/countreads/count_trimmedreads.log"
    }

    input:
    path reads

    output:
    path "*.count", emit: fqt_cts
    path "*.log", emit: fqt_log

    script:    
    if (PAIRED in ['paired', 'singlecell']){
        rds = sort_reads(reads)
        r1 = rds[0]
        r2 = rds[1]
        fn = file(r1).getSimpleName().replaceAll(/\Q_R1_trimmed\E/,"")    
        oo = fn+"_trimmed_R1_fq.count"        
        ft = file(r2).getSimpleName().replaceAll(/\Q_R2_trimmed\E/,"")    
        ot = ft+"_trimmed_R2_fq.count"
        ol = fn+".log"
        """
        set -o pipefail
        a=\$(zcat $r1|wc -l ); echo \$((a/4)) > $oo 2>> $ol &&
        a=\$(zcat $r2|wc -l ); echo \$((a/4)) > $ot 2>> $ol
        """
    }else{
        fn = file(reads[0]).getSimpleName().replaceAll(/\Q_trimmed\E/,"")    
        oc = fn+"_trimmed_fq.count"
        ol = fn+".log"
        """
        set -o pipefail; a=\$(zcat $reads|wc -l ); echo \$((a/4)) > $oc 2>> $ol
        """
    }
}

process count_dedup_fastq{
    conda "base.yaml"
    container "oras://jfallmann/monsda:"+"base"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf(".count") > 0)      "COUNTS/${SCOMBO}/${CONDITION}/${file(filename).getSimpleName()}.count"   
        else if (filename.indexOf(".log") > 0)        "LOGS/${SCOMBO}/${CONDITION}/${file(filename).getSimpleName()}/COUNTING/countreads/count_dedupreads.log"
    }

    input:
    path reads

    output:
    path "*.count", emit: fqd_cts
    path "*.log", emit: fqd_log

    script:    
    if (PAIRED in ['paired', 'singlecell']){
        rds = sort_reads(reads)
        r1 = rds[0]
        r2 = rds[1]
        fn = file(r1).getSimpleName().replaceAll(/\Q_R1_dedup\E/,"")    
        oo = fn+"_dedup_R1_fq.count"        
        ft = file(r2).getSimpleName().replaceAll(/\Q_R2_dedup\E/,"")    
        ot = ft+"_dedup_R2_fq.count"
        ol = fn+".log"
        """
        set -o pipefail
        a=\$(zcat $r1|wc -l ); echo \$((a/4)) > $oo 2>> $ol &&
        a=\$(zcat $r2|wc -l ); echo \$((a/4)) > $ot 2>> $ol
        """
    }else{
        fn = file(reads[0]).getSimpleName().replaceAll(/\Q_dedup\E/,"")    
        oc = fn+"_dedup_fq.count"
        ol = fn+".log"
        """
        set -o pipefail; a=\$(zcat $reads|wc -l ); echo \$((a/4)) > $oc 2>> $ol
        """
    }
}

process count_mappers{
    conda "samtools.yaml"
    container "oras://jfallmann/monsda:"+"samtools"
    cpus THREADS
    memory { 16.GB * (1 << ((task.attempt ?: 1) - 1)) }
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf(".count") > 0)      "COUNTS/${SCOMBO}/${CONDITION}/${file(filename).getSimpleName()}.count"        
        else if (filename.indexOf(".log") > 0)        "LOGS/${SCOMBO}/${CONDITION}/${file(filename).getSimpleName()}/COUNTING/countreads/count_mappers.log"

    }

    input:
    path reads

    output:
    path "*.count", emit: map_cts

    script:        
    fn = file(reads).getSimpleName()
    oc = fn+".count"
    ol = fn+".log"
    def sortmem = get_sortmem(task.memory)
    """
    set -o pipefail; mkdir -p TMP; export LC_ALL=C; samtools view -F 260 $reads | cut -d\$'\\t' -f1|sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -u |wc -l > $oc 2>> $ol
    """
}

process featurecount{
    conda "$COUNTENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$COUNTENV"
    cpus THREADS
    memory { 16.GB * (1 << ((task.attempt ?: 1) - 1)) }
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".counts.gz"))      "COUNTS/Featurecounts_${FEAT}s/${SCOMBO}/${CONDITION}/${file(filename).getSimpleName()}.counts.gz"        
        else if (filename.indexOf(".summary") > 0)      "COUNTS/Featurecounts_${FEAT}s/${SCOMBO}/${CONDITION}/${file(filename).getSimpleName()}.counts.summary"        
        else if (filename.indexOf(".log") > 0)        "LOGS/${SCOMBO}/${CONDITION}/${file(filename).getSimpleName()}/COUNTING/countreads/featurecount_${FEAT}s.log"

    }

    publishDir "${workflow.workDir}/../LOGS/${SCOMBO}/${CONDITION}/COUNTING/countreads" , mode: 'copy', pattern: "*.summary"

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
    if (COUNTINGPAIRED == 'paired'){
        pair = "-p --countReadPairs"
    }
    else{
        pair= ""
    }
    if (COUNTINGSTRANDED == 'fr' || COUNTINGSTRANDED == 'ISF'){
            stranded = '-s 1'
        }else if (COUNTINGSTRANDED == 'rf' || COUNTINGSTRANDED == 'ISR'){
            stranded = '-s 2'
        }else{
            stranded = ''
    }
    // featureCounts does not count pairs in a file without reads, it stops
    """
    set -o pipefail; mkdir -p TMP; pair="$pair"; first=\$(samtools view $reads | head -c 1) || [[ -n \$first ]]; [[ -n \$first ]] || pair=""; gzip -cdfq $anno | $COUNTBIN -T ${task.cpus} $COUNTPARAMS \$pair $stranded $COUNTMAP -a /dev/stdin -o tmpcts $reads 2> $ol && head -n2 tmpcts |gzip > $oc && export LC_ALL=C && tail -n+3 tmpcts|sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -k1,1 -k2,2n -k3,3n -u |gzip >> $oc 2>> $ol && mv tmpcts.summary $os
    """
}


process prepare_count_table{
    conda "base.yaml"
    container "oras://jfallmann/monsda:"+"base"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".counts.gz"))      "COUNTS/Featurecounts_${FEAT}s/${SCOMBO}/${CONDITION}/${filename}"
        else if (filename.endsWith(".samples.gz"))      "COUNTS/Featurecounts_${FEAT}s/${SCOMBO}/${CONDITION}/${filename}"
        else if (filename == "log")      "LOGS/${SCOMBO}/${CONDITION}/COUNTING/countreads/Prepare_${FEAT}_count_table.log"
    }

    input:
    path reps

    output:
    path "COUNTS_*.counts.gz", emit: counts
    path "COUNTS_*.samples.gz", emit: anno
    path "log", emit: log

    script:
    // same script as in the snakemake workflow, one table per counting variant
    // (mapped, mapped_unique, mapped_dedup, ...), sample order is the sorted file name
    def stagedlist = (reps instanceof Collection) ? reps.toList() : [reps]
    def variants = stagedlist.groupBy{ f -> f.getName().replaceFirst(/^.*?_mapped_sorted/, '').replaceFirst(/\.counts\.gz$/, '') }
    def cmds = variants.collect{ v, files ->
        def tag = "_mapped"+v
        def names = files.collect{ it.getName() }.sort().join(',')
        return "${BINS}/Analysis/build_count_table_simple.py -r ${names} --table COUNTS${tag}.counts.gz --anno COUNTS${tag}.samples.gz 2>> log"
    }
    """
    touch log && ${cmds.join(' && ')}
    """
}


process summarize_counts{
    conda "base.yaml"
    container "oras://jfallmann/monsda:"+"base"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename == "summary")      "COUNTS/${SCOMBO}/${CONDITION}/summary"
        else if (filename == "log")        "LOGS/${SCOMBO}/${CONDITION}/COUNTING/countreads/summarize_counts.log"
    }

    input:
    //path '*.count*'// from reads
    path reads

    output:
    path "summary", emit: sum
    path "log", emit: sum_log

    script:    
    """
    for i in $reads;do echo -ne \"\$i\\t\" >> summary && if [[ -s \$i ]]; then cat \$i >> summary; else echo '0' >> summary;fi; done 2>> log
    """
}

// The FASTQ files of each sample, counted for the summary only: a sample whose files are no longer
// there is named and left out
def fastq_files(samples, folder, step){
    return Channel.fromList(samples as List).map{ sample ->
        return (PAIRED in ['paired', 'singlecell'] ? ['_R1', '_R2'] : ['']).collect{ read -> file("${workflow.workDir}/../${folder}/${sample}${read}${step}.fastq.gz") }
    }.filter{ reads ->
        def gone = reads.findAll{ read -> !read.exists() }
        gone.each{ read -> log.warn("${read.normalize()} does not exist, its reads are missing in the summary of the counts") }
        return !gone
    }
}

workflow COUNTING{ 
    take: collection

    main:
    def types = ['sorted', 'sorted_unique'] + (RUNDEDUP == 'enabled' ? ['sorted_dedup', 'sorted_unique_dedup'] : [])
    mapsamples_ch = Channel.fromList(LONGSAMPLES as List).combine(Channel.fromList(types)).map{ sample, type -> sample_files("MAPPED/${COMBO}", sample, "_mapped_${type}.bam")[0] }
    annofile = Channel.fromPath(COUNTANNO)
    //annofile.subscribe {  println "ANNO: $it \t COMBO: ${COMBO} SCOMBO: ${SCOMBO} LONG: ${LONGSAMPLES}"  }


    count_fastq(fastq_files(SAMPLES, "FASTQ", ""))
    count_trimmed_fastq(fastq_files(LONGSAMPLES, "TRIMMED_FASTQ/${COMBO}", "_trimmed"))
    // picard finds duplicates in the BAM file and writes no FASTQ files
    def dedupfastq = RUNDEDUP == 'enabled' && !COMBO.tokenize('-').contains('picard')
    count_dedup_fastq(dedupfastq ? fastq_files(LONGSAMPLES, "DEDUP_FASTQ/${COMBO}", "_dedup") : Channel.empty())
    count_mappers(mapsamples_ch.collate(1))
    featurecount(annofile.combine(mapsamples_ch.collate(1)))
    prepare_count_table(featurecount.out.fc_cts.collect())
    summarize_counts(count_fastq.out.fq_cts.concat(count_dedup_fastq.out.fqd_cts.concat(count_trimmed_fastq.out.fqt_cts.concat(count_mappers.out.map_cts))).collect())

    emit:
    counts = summarize_counts.out.sum
    logs = summarize_counts.out.sum_log
}