COUNTENV = get_always('COUNTINGENV')
COUNTBIN = get_always('COUNTINGBIN')
COUNTIDX = get_always('COUNTINGIDX')
COUNTUIDX = get_always('COUNTINGUIDX')
COUNTUIDXNAME = get_always('COUNTINGUIDXNAME')
COUNTREF = get_always('COUNTINGREF')
COUNTREFDIR = "${workflow.workDir}/../"+get_always('COUNTINGREFDIR')
COUNTANNO = get_always('COUNTINGANNO')
COUNTDECOY = get_always('COUNTINGDECOY')
COUNTPREFIX = get_always('COUNTINGPREFIX') ?: COUNTBIN.split(' ')[0]

IDXPARAMS = get_always('salmon_params_INDEX') ?: ''
COUNTPARAMS = get_always('salmon_params_QUANT') ?: ''
BAMMODE = (get_always('salmon_params_BAM') ?: '').trim().toLowerCase()

//COUNTING PROCESSES

process trim{
    //conda "$TOOLENV"+".yaml"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf("_trimmed.fastq.gz") > 0)     "TRIMMED_FASTQ/${COMBO}/${CONDITION}/${file(filename).getSimpleName()}.fastq.gz"
        else if (filename.indexOf("report.txt") >0)        "TRIMMED_FASTQ/${COMBO}/${CONDITION}/Trimming_report.txt"
        else null
    }

    input:
    path reads

    output:
    path "*trimmed.fastq.gz" , emit: trim
    path "Trimming_report.txt", emit: rep

    script:
    if (PAIRED == 'paired'){
        rs = sort_reads(reads[0..1])
        r1 = rs[0]
        r2 = rs[1]
        a="Trimming_report.txt"
        b=file(r1).getName().replace(".fastq.gz", "_trimmed.fastq.gz")
        c=file(r2).getName().replace(".fastq.gz", "_trimmed.fastq.gz")
        """
        ln -sf $r1 $b ; ln -sf $r2 $c; echo "simulated $r1 $r2 trimming" > $a
        """
    }else{
        a="Trimming_report.txt"
        b=file(reads).getName().replace(".fastq.gz", "_trimmed.fastq.gz")
        """
        ln -sf $reads $b ; echo "simulated $reads trimming" > $a
        """
    }
}

process salmon_idx{
    conda "$COUNTENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$COUNTENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'copyNoFollow',
    saveAs: {filename ->
        if (filename == "salmon.idx")            "$COUNTIDX"
        else if (filename.indexOf(".log") >0)    "LOGS/${COMBO}/${CONDITION}/COUNTING/salmon/index.log"
        else                                      "$COUNTUIDX"
    }

    input:
    path genome

    output:
    path "salmon.idx", emit: idx

    script:    
    gen =  genome.getName()
    if (COUNTDECOY && COUNTDECOY != 'None'){
        decoy = "-d "+"${COUNTDECOY}" 
    }else{
        decoy = ''
    }
    """
    $COUNTBIN index $IDXPARAMS $decoy -p ${task.cpus} -t $gen -i $COUNTUIDXNAME &> index.log && ln -fs $COUNTUIDXNAME salmon.idx
    """

}

process salmon_quant{
    conda "$COUNTENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$COUNTENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'copyNoFollow',
    saveAs: {filename ->
        if (filename.indexOf(".log") >0)        "LOGS/${COMBO}/${CONDITION}/COUNTING/salmon/${file(filename).getName()}"

        else                                    "COUNTS/${SCOMBO}/${CONDITION}/${file(filename).getName()}"
    }

    input:
    path reads

    output:
    path "*.gz", includeInputs:false, emit: counts
    path "*.log", emit: logs
    path "*", includeInputs:false, emit: rest

    script:

    idx = reads[0]
    if (PAIRED == 'paired'){
        if (STRANDED == 'fr' || STRANDED == 'ISF'){
            stranded = '-l ISF'
        }else if (STRANDED == 'rf' || STRANDED == 'ISR'){
            stranded = '-l ISR'
        }else{
            stranded = '-l IU'
        }
        rs = sort_reads(reads[1..2])
        r1 = rs[0]
        r2 = rs[1]
        fn = file(r1).getSimpleName().replaceAll(/\Q_R1_trimmed\E/,"")
        lf = "salmon_"+fn+".log"
        of = fn+"/quant.sf"
        oz = fn+"/quant.sf.gz"
        ol = fn+"_counts.gz"
        """
        $COUNTBIN quant -p ${task.cpus} -i $idx $stranded -o $fn $COUNTPARAMS -1 $r1 -2 $r2 &>> $lf && gzip $of && ln -fs $oz $ol
        """
    }else{
        if (STRANDED == 'fr' || STRANDED == 'SF'){
            stranded = '-l SF'
        }else if (STRANDED == 'rf' || STRANDED == 'SR'){
            stranded = '-l SR'
        }else{
            stranded = '-l U'
        }
        read = reads[1]
        fn = file(reads[1]).getSimpleName().replaceAll(/\Q_trimmed\E/,"")
        lf = "salmon_"+fn+".log"
        of = fn+"/quant.sf"
        oz = fn+"/quant.sf.gz"
        ol = fn+"_counts.gz"
        """
        $COUNTBIN quant -p ${task.cpus} -i $idx $stranded -o $fn $COUNTPARAMS -r $read &>> $lf && gzip $of && ln -fs $oz $ol
        """
    }
}

process salmon_quant_bam{
    conda "$COUNTENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$COUNTENV"
    cpus THREADS
	cache 'lenient'

    publishDir "${workflow.workDir}/../" , mode: 'copyNoFollow',
    saveAs: {filename ->
        if (filename.indexOf(".log") >0)        "LOGS/${COMBO}/${CONDITION}/COUNTING/salmon/${file(filename).getName()}"
        else                                    "COUNTS/${SCOMBO}/${CONDITION}/${file(filename).getName()}"
    }

    input:
    path bam
    path ref
    path anno

    output:
    path "*.gz", includeInputs:false, emit: counts
    path "*.log", emit: logs
    path "*", includeInputs:false, emit: rest

    script:
    fn = file(bam).getSimpleName().replaceAll(/\Q_mapped_sorted\E/,"")
    lf = "salmon_"+fn+".log"
    of = fn+"/quant.sf"
    oz = fn+"/quant.sf.gz"
    ol = fn+"_counts.gz"
    if (BAMMODE == 'genome'){
        //salmon takes the format from the ending and does not know .gz
        plain = "$fn/"+anno.getName().replaceAll(/\.gz$/,"")
        """
        mkdir -p $fn; samtools collate -@ ${task.cpus} -o namecollated.bam $bam &>> $lf; zcat -f $anno > $plain; $COUNTBIN quant -p ${task.cpus} -a namecollated.bam --annotation $plain --genome $ref $COUNTPARAMS -o $fn &>> $lf && rm -f namecollated.bam $plain && gzip $of && ln -fs $oz $ol
        """
    }else{
        """
        mkdir -p $fn; samtools collate -@ ${task.cpus} -o namecollated.bam $bam &>> $lf; $COUNTBIN quant -p ${task.cpus} -t $ref -a namecollated.bam --deterministic $COUNTPARAMS -o $fn &>> $lf && rm -f namecollated.bam && gzip $of && ln -fs $oz $ol
        """
    }
}

workflow COUNTING{
    take: collection

    main:
   
    if (BAMMODE?.length() > 0){
        MAPPEDSAMPLES = LONGSAMPLES.collect{
            element -> return "${workflow.workDir}/../MAPPED/${COMBO}/"+element+"_mapped_sorted.bam"
        }

        mapsamples_ch = Channel.fromPath(MAPPEDSAMPLES.sort())

        salmon_quant_bam(mapsamples_ch.collate(1), file(COUNTREF), BAMMODE == 'genome' ? file(COUNTANNO) : [])
        outcounts = salmon_quant_bam.out.counts
        outlogs = salmon_quant_bam.out.logs
    }
    else{
        checkidx = file(COUNTUIDX, checkIfExists: get_always('COUNTINGFINISHED') as boolean)
        checktrim = file("${workflow.workDir}/../TRIMMED_FASTQ/${COMBO}")

        if (PAIRED == 'paired'){
            TRIMSAMPLES = LONGSAMPLES.collect{
                element -> return "${workflow.workDir}/../TRIMMED_FASTQ/${COMBO}/"+element+"_{R1,R2}_trimmed.fastq.gz"
            }
        } else{
            TRIMSAMPLES = LONGSAMPLES.collect{
                element -> return "${workflow.workDir}/../TRIMMED_FASTQ/${COMBO}/"+element+"_trimmed.fastq.gz"
            }
        }

        if (checktrim.exists()){
            trimsamples_ch = Channel.fromPath(TRIMSAMPLES.sort())
        } else{
            if (PAIRED == 'paired'){
                trim(samples_ch.collate(2))
            } else{
                trim(samples_ch.collate(1))
            }
            trimsamples_ch = trim.out.trim.flatten()
        }

        if (checkidx.exists()){
            idxfile = Channel.fromPath(COUNTUIDX)
            if (PAIRED == 'paired'){
                salmon_quant(idxfile.combine(trimsamples_ch.collate(2)))
            } else{
                salmon_quant(idxfile.combine(trimsamples_ch.collate(1)))
            }        
        }
        else{
            genomefile = Channel.fromPath(COUNTREF)
            salmon_idx(genomefile)
            if (PAIRED == 'paired'){
                salmon_quant(salmon_idx.out.idx.combine(trimsamples_ch.collate(2)))
            } else{
                salmon_quant(salmon_idx.out.idx.combine(trimsamples_ch.collate(1)))
            }
        }
        outcounts = salmon_quant.out.counts
        outlogs = salmon_quant.out.logs
    }

    emit:
    counts = outcounts
    logs = outlogs
}
