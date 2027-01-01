DEDUPENV=get_always('DEDUPENV')
DEDUPBIN=get_always('DEDUPBIN')
DEDUPPARAMS = get_always('picard_params_DEDUP') ?: ''
JAVAPARAMS = get_always('picard_params_JAVA') ?: ''

process dedup_bam{
    conda "$DEDUPENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DEDUPENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith("_dedup.bam"))              "MAPPED/${COMBO}/${CONDITION}/${file(filename).getName()}"
        else if (filename.indexOf("_dedup.bam.bai") > 0)  "MAPPED/${COMBO}/${CONDITION}/${file(filename).getName()}"
        else if (filename.indexOf("dedup.log") > 0)       "LOGS/${COMBO}/${CONDITION}/DEDUP/picard/${file(filename).getName()}"
        else if (filename.indexOf("metrix.txt") > 0)      "MAPPED/${COMBO}/${CONDITION}/${file(filename).getName()}"
        else null
    }

    publishDir "${workflow.workDir}/../LOGS/${COMBO}/${CONDITION}/DEDUP/picard" , mode: 'copy', pattern: "*_dedup_metrix.txt"

    input:
    path todedup
    path bami
        
    output:
    path "*_dedup.bam", emit: bam
    path "*_dedup.bam.bai", emit: bai
    path "*_dedup.log", emit: logs
    path "*_dedup_metrix.txt", emit: metrics

    script:
    bams = todedup[0]
    bais = todedup[1]
    outf = bams.getSimpleName()+"_dedup.bam"
    outl = bams.getSimpleName()+"_dedup.log"
    outm = bams.getSimpleName()+"_dedup_metrix.txt"
    rgf = bams.getSimpleName()+"_rg.bam"
    """
    set -o pipefail; mkdir -p TMP; : > $outl; if samtools view -H $bams | grep -c '^@RG' >/dev/null; then ln -sf $bams $rgf; else $DEDUPBIN $JAVAPARAMS AddOrReplaceReadGroups --INPUT $bams --OUTPUT $rgf --RGID ${bams.getSimpleName()} --RGLB MONSDA --RGPL ILLUMINA --RGPU ${bams.getSimpleName()} --RGSM ${bams.getSimpleName()} &>> $outl; fi && $DEDUPBIN $JAVAPARAMS MarkDuplicates --REMOVE_DUPLICATES true --ASSUME_SORT_ORDER coordinate --TMP_DIR TMP --INPUT $rgf --OUTPUT $outf --METRICS_FILE $outm $DEDUPPARAMS &>> $outl && rm -f $rgf && samtools index $outf &>> $outl
    """
}

workflow DEDUPBAM{
    take:
    map
    mapi
    mapu
    mapui

    main:   
    //dedup_bam(collection)
    dedup_bam(map.concat(mapu), mapi.concat(mapui))

    emit:
    dedup = dedup_bam.out.bam
    dedupbai = dedup_bam.out.bai
    deduplog = dedup_bam.out.logs
}


