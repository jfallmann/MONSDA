MAPENV = get_always('MAPPINGENV')
MAPBIN = get_always('MAPPINGBIN')
MAPIDX = get_always('MAPPINGIDX')
MAPUIDX = get_always('MAPPINGUIDX')
MAPUIDXNAME = get_always('MAPPINGUIDXNAME')
MAPREF = get_always('MAPPINGREF')
MAPREFDIR = "${workflow.workDir}/../"+get_always('MAPPINGREFDIR')
MAPANNO = get_always('MAPPINGANNO')
MAPPREFIX = get_always('MAPPINGPREFIX')
MAPUIDX = MAPUIDX.replace('.idx','')

IDXPARAMS = get_always('bwameth_params_INDEX') ?: ''
MAPPARAMS = get_always('bwameth_params_MAP') ?: ''

IDXBIN = 'bwameth.py index-mem2' //MAPBIN.split('_')[0]
MAPBIN = MAPBIN.replace('_', ' ')

//MAPPING PROCESSES

process collect_tomap{
    input:
    path check

    output:
    path "collect.txt", emit: done

    script:
    """
    echo "$check Collection successful!" > collect.txt
    """
}

process bwameth_idx{
    conda "$MAPENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$MAPENV"
    cpus THREADS
	cache 'lenient'
    label 'big_mem'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'copyNoFollow', overwrite: true,
    saveAs: {filename ->
        if (filename.indexOf("Log.out") > 0)             "LOGS/${COMBO}/${CONDITION}/MAPPING/bwameth/index.log"
        else if (filename.indexOf(".idx") > 0)           "$MAPIDX"
        else                                             "$MAPUIDX"
    }

    input:
    path genome

    output:
    path "$MAPUIDXNAME", emit: idx
    path "Log.out", emit: idxlog
    path "*.idx", emit: tmpidx

    script:
    gen =  genome.getName()
    genfa = MAPPREFIX+genome.getName().replace('.gz', '')
    """
    mkdir -p $MAPUIDXNAME && zcat $gen > $MAPUIDXNAME/$genfa && $IDXBIN $MAPUIDXNAME/$genfa $IDXPARAMS &> Log.out && ln -fs $MAPUIDXNAME/$genfa bwameth.idx
    """

}

process bwameth_mapping{
    conda "$MAPENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$MAPENV"
    cpus THREADS
	cache 'lenient'
    label 'big_mem'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
        saveAs: {filename ->
        if (filename.indexOf("_unmapped.fastq.gz") > 0)   "UNMAPPED/${COMBO}/${CONDITION}/${file(filename).getName()}"
        //else if (filename.indexOf(".sam.gz") >0)          "MAPPED/${COMBO}/${CONDITION}/${file(filename).getName().replaceAll(/_trimmed/,"")}"
        else if (filename.indexOf(".log") >0)          "LOGS/${COMBO}/${CONDITION}/MAPPING/bwameth/${file(filename).getName()}"
        else null
    }

    input:
    path reads

    output:
    path "*.sam.gz", emit: maps
    path "*fastq.gz", includeInputs:false, emit: unmapped
    path "*.log", emit: logs

    script:
    // bwameth ends with an error for a sample without reads
    idx = reads[0]
    if (MAPPINGPAIRED == 'paired'){
        rds = sort_reads(reads[1..2])
        r1 = rds[0]
        r2 = rds[1]
        fn = file(r1).getSimpleName().replaceAll(/\Q_R1_trimmed\E/,"")
        pf = fn+"_mapped.sam.gz"
        uf1 = fn+"_R1_unmapped.fastq.gz"
        uf2 = fn+"_R2_unmapped.fastq.gz"
        lf = "bwameth_"+fn+".log"
        """
        set -o pipefail; touch ${idx}/${MAPPREFIX}*c2t*; first=\$(zcat $r1 | head -c 1 | tr '\\0\\n' __) || [[ -n \$first ]]; { $MAPBIN $MAPPARAMS --threads ${task.cpus} --reference ${idx}/${MAPPREFIX}*.fa $r1 $r2 2> $lf || [[ -z \$first ]]; } | samtools view -h -F 4 -U unmapped.bam - | gzip > $pf && samtools collate -u -O unmapped.bam | samtools fastq -n -c 6 -1 $uf1 -2 $uf2 && rm -f unmapped.bam
        """
    }else{
        read = reads[1]
        fn = file(reads[1]).getSimpleName().replaceAll(/\Q_trimmed\E/,"")
        pf = fn+"_mapped.sam.gz"
        uf = fn+"_unmapped.fastq.gz"
        lf = "bwameth_"+fn+".log"
        """
        set -o pipefail; touch ${idx}/${MAPPREFIX}*c2t*; first=\$(zcat $read | head -c 1 | tr '\\0\\n' __) || [[ -n \$first ]]; { $MAPBIN $MAPPARAMS --threads ${task.cpus} --reference ${idx}/${MAPPREFIX}*.fa $read 2> $lf || [[ -z \$first ]]; } | samtools view -h -F 4 -U unmapped.bam - | gzip > $pf && samtools fastq -n unmapped.bam | pigz > $uf && rm -f unmapped.bam
        """
    }
}

workflow MAPPING{
    take: collection

    main:
    
    checkidx = file(MAPUIDX)
    collection.filter(~/.fastq.gz/)

    if (checkidx.exists()){
        //idxfile = Channel.fromPath("${MAPUIDX}"+File.separator+"${MAPPREFIX}"+"*")
        idxfile = Channel.fromPath(MAPUIDX)
        bwameth_mapping(idxfile.combine(collection))
    }
    else{
        genomefile = Channel.fromPath(MAPREF)
        bwameth_idx(genomefile)
        bwameth_mapping(bwameth_idx.out.idx.combine(collection))
    }

    emit:
    mapped  = bwameth_mapping.out.maps
    logs = bwameth_mapping.out.logs
}
