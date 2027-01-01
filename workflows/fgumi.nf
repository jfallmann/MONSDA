DEDUPENV=get_always('DEDUPENV')
DEDUPBIN=get_always('DEDUPBIN')

EXTRACTPARAMS = get_always('fgumi_params_EXTRACT') ?: ''
DEDUPPARAMS = get_always('fgumi_params_DEDUP') ?: ''

process extract_fq{
    conda "$DEDUPENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DEDUPENV"
    cpus THREADS
	cache 'lenient'

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf("_dedup.fastq.gz") > 0)      "DEDUP_FASTQ/${COMBO}/${CONDITION}/${file(filename).getSimpleName()}.fastq.gz"
        else if (filename.indexOf("log") > 0)             "LOGS/${COMBO}/${CONDITION}/DEDUP/fgumi/extract.log"
        else null
    }

    input:
    path samples

    output:
    path "*_dedup.fastq.gz", emit: extract
    path "*_fgumi_extract.bam", emit: ubam
    path "ex.log", emit: logs

    script:
    if (DEDUPPAIRED == 'paired'){
        reads = sort_reads(samples)
        r1 = reads[0]
        r2 = reads[1]
        sn = reads[0].getSimpleName().replace("_R1","")
        ubam = sn+"_fgumi_extract.bam"
        outf = reads[0].getSimpleName()+"_dedup.fastq.gz"
        outf2 = reads[1].getSimpleName()+"_dedup.fastq.gz"
        """
            mkdir -p tmp && $DEDUPBIN extract $EXTRACTPARAMS --inputs $r1 $r2 --sample $sn --library $sn --output $ubam > ex.log 2>&1 && samtools fastq -n -1 $outf -2 $outf2 -0 /dev/null -s /dev/null $ubam >> ex.log 2>&1
        """
    }
    else{
        r1 = samples[0]
        sn = samples[0].getSimpleName().replace(".fastq.gz","")
        ubam = sn+"_fgumi_extract.bam"
        outf = samples[0].getSimpleName()+"_dedup.fastq.gz"
        """
            set -o pipefail; mkdir -p tmp && $DEDUPBIN extract $EXTRACTPARAMS --inputs $r1 --sample $sn --library $sn --output $ubam > ex.log 2>&1 && samtools fastq -n $ubam | gzip -c > $outf && echo done >> ex.log
        """
    }
}

workflow DEDUPEXTRACT{
    take:
    collection

    main:
    //SAMPLE CHANNELS
    if ( PREDEDUP == 'enabled' ){
        if (DEDUPPAIRED == 'paired'){
            extract_fq(reads_for_mode(samples_ch, DEDUPPAIRED).collate( 2 ))
        } else{
            extract_fq(reads_for_mode(samples_ch, DEDUPPAIRED).collate( 1 ))
        }
    }else{
        if (DEDUPPAIRED == 'paired'){
            extract_fq(reads_for_mode(collection, DEDUPPAIRED).collate( 2 ))
        } else{
            extract_fq(reads_for_mode(collection, DEDUPPAIRED).collate( 1 ))
        }
    }

    emit:
    extract = extract_fq.out.extract
    ubam = extract_fq.out.ubam
    logs = extract_fq.out.logs
}
