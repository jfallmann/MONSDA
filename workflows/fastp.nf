TRIMENV=get_always('TRIMMINGENV')
TRIMBIN=get_always('TRIMMINGBIN')

TRIMPARAMS = get_always('fastp_params_TRIM') ?: ''
//int cores = min(THREADS,4)
//TRIMMING PROCESSES

process trim{
    conda "$TRIMENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$TRIMENV"
    cpus 4//cores
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf("_trimmed.fastq.gz") > 0)     "TRIMMED_FASTQ/${COMBO}/${CONDITION}/${file(filename).getSimpleName().replaceAll(/_val_\d{1}|_trimmed|_dedup/,"")}_trimmed.fastq.gz"
        else if (filename.indexOf("report.txt") >0)        "TRIMMED_FASTQ/${COMBO}/${CONDITION}/${file(filename).getSimpleName().replaceAll(/.fastq.gz/,"")}_trimming_report.txt"
        else if (filename ==~ /.*_fastp\.(json|html)/)     "TRIMMED_FASTQ/${COMBO}/${CONDITION}/$filename"
        else if (filename.indexOf(".log") >0)              "LOGS/${COMBO}/${CONDITION}/TRIMMING/fastp/${file(filename).getSimpleName()}.log"
        else null
    }

    input:
    path reads

    output:
    path "*_trimmed.fastq.gz", emit: trim
    path "*{trimming_report.txt,_fastp.json,_fastp.html}", emit: rep

    script:
    if (TRIMMINGPAIRED == 'paired'){
        rds = sort_reads(reads)
        r1 = rds[0]
        r2 = rds[1]
        o = file(r1).getSimpleName().replaceAll(/_dedup/,"").replaceAll(/.fastq.gz/,"")+"_trimmed.fastq.gz"
        p = file(r2).getSimpleName().replaceAll(/_dedup/,"").replaceAll(/.fastq.gz/,"")+"_trimmed.fastq.gz"
        r = file(r1).getSimpleName().replaceAll(/_dedup/,"").replaceAll(/.fastq.gz/,"")+"_trimming_report.txt"
        j = file(r1).getSimpleName().replaceAll(/_dedup/,"").replaceAll(/_R1$/,"")+"_fastp"
        """
        $TRIMBIN $TRIMPARAMS --thread ${task.cpus} --in1 $r1 --in2 $r2 --out1 $o --out2 $p --json ${j}.json --html ${j}.html &> $r 
        """
    }
    else{
        r1 = reads instanceof Collection ? reads[0] : reads
        o = file(r1).getSimpleName().replaceAll(/_dedup/,"").replaceAll(/.fastq.gz/,"")+"_trimmed.fastq.gz"
        r = file(r1).getSimpleName().replaceAll(/_dedup/,"").replaceAll(/.fastq.gz/,"")+"_trimming_report.txt"
        j = file(r1).getSimpleName().replaceAll(/_dedup/,"")+"_fastp"
        """
        $TRIMBIN $TRIMPARAMS --thread ${task.cpus} -i $r1 -o $o --json ${j}.json --html ${j}.html &> $r
        """
    }
}

workflow TRIMMING{
    take: 
    collection    

    main:
    //check = collection.toList()
    if ( PREDEDUP == 'enabled' ){  // && !check.contains('MONSDA.log')){
        trim(reads_for_mode(collection, TRIMMINGPAIRED))
    }else {        
        if (TRIMMINGPAIRED == 'paired'){
            trim(reads_for_mode(samples_ch, TRIMMINGPAIRED).collate(2))
        } else{
            trim(reads_for_mode(samples_ch, TRIMMINGPAIRED).collate(1))
        }
    }

    emit:
    trimmed = trim.out.trim
    report  = trim.out.rep
}
