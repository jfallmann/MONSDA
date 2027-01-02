TRIMENV=get_always('TRIMMINGENV')
TRIMBIN=get_always('TRIMMINGBIN')

TRIMPARAMS = get_always('trimgalore_params_TRIM') ?: ''
//int cores = min(THREADS,4)
//TRIMMING PROCESSES

process trim{
    conda "$TRIMENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$TRIMENV"
    cpus 4//cores
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf("_trimmed.fastq.gz") > 0)     "TRIMMED_FASTQ/${COMBO}/${CONDITION}/${filename}"
        else if (filename.indexOf("report.txt") >0)        "TRIMMED_FASTQ/${COMBO}/${CONDITION}/${filename}"
        else if (filename.indexOf("report.json") >0)       "TRIMMED_FASTQ/${COMBO}/${CONDITION}/$filename"
        else if (filename.indexOf(".log") >0)              "LOGS/${COMBO}/${CONDITION}/TRIMMING/trimgalore/${filename}"
        else null
    }

    input:
    path reads

    output:
    path "*_trimmed.fastq.gz", emit: trim
    path "*trimming_report.{txt,json}", emit: rep

    script:
    undedup = PREDEDUP == 'enabled' ? "rename 's/_dedup(_trimmed|_val_[12])[.]/\\1./' *.fq.gz && " : ''
    if (TRIMMINGPAIRED == 'paired'){
        rds = sort_reads(reads)
        r1 = rds[0]
        r2 = rds[1]
        """
        $TRIMBIN --cores ${task.cpus} --paired --gzip $TRIMPARAMS $r1 $r2 &> trim.log && ${undedup}rename 's/_R([1|2])_val_([1|2]).fq.gz/_R\\1_trimmed.fastq.gz/g' *.fq.gz && rename 's/.fastq.gz_trimming/_trimming/g' *.txt
        """
    }
    else{
        """
        $TRIMBIN --cores ${task.cpus} --gzip $TRIMPARAMS $reads &> trim.log && ${undedup}rename 's/.fq.gz/.fastq.gz/g' *.fq.gz && rename 's/.fastq.gz_trimming/_trimming/g' *.txt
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
