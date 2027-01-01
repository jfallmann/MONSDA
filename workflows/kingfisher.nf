FETCHENV=get_always('FETCHENV')
FETCHBIN=get_always('FETCHBIN')

KFMETHODS = (get_always('kingfisher_params_DOWNLOAD') ?: '') =~ /(^|\s)(-m|--download-methods)(\s|=)/ ? (get_always('kingfisher_params_DOWNLOAD') ?: '') : ('-m ena-ftp aws-http prefetch ' + (get_always('kingfisher_params_DOWNLOAD') ?: ''))


//FETCH PROCESSES

process kingfisher_get{
    conda "$FETCHENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$FETCHENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf(".fastq.gz") > 0)                "FASTQ/$CONDITION/${file(filename).getSimpleName()}.fastq.gz"
        else if (filename.indexOf(".log") >0)              "LOGS/$CONDITION/FETCH/kingfisher/Kingfisher.log"
        else null
    }

    input:
    val reads

    output:
    path "*fastq.gz", emit: fq
    path "kingfisher.log", emit: log

    script:
    if (PAIRED in ['paired', 'singlecell']){
        """
        kingfisher get -r ${reads} $KFMETHODS -f fastq.gz -t ${task.cpus} --download-threads ${task.cpus} --hide-download-progress &> kingfisher.log && mv ${reads}_1.fastq.gz ${reads}_R1.fastq.gz && mv ${reads}_2.fastq.gz ${reads}_R2.fastq.gz
        """
    }
    else{
        """
        kingfisher get -r ${reads} $KFMETHODS -f fastq.gz -t ${task.cpus} --download-threads ${task.cpus} --hide-download-progress &> kingfisher.log
        """
    }
}

workflow FETCH{
    take: collection

    main:
    //SAMPLE CHANNELS
    samples_ch = Channel.of(SHORTSAMPLES)

    kingfisher_get(samples_ch)

    emit:
    fetched = kingfisher_get.out.fq
}
