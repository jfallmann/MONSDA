MAPENV = get_always('MAPPINGENV')
MAPBIN = get_always('MAPPINGBIN')
MAPIDX = get_always('MAPPINGIDX')
MAPUIDX = get_always('MAPPINGUIDX')+'.idx'
MAPUIDXNAME = get_always('MAPPINGUIDXNAME')+'.idx'
MAPREF = get_always('MAPPINGREF')
MAPREFDIR = "${workflow.workDir}/../"+get_always('MAPPINGREFDIR')
MAPANNO = get_always('MAPPINGANNO')
MAPPREFIX = get_always('MAPPINGPREFIX')
MAPUIDX = MAPUIDX.replace('.idx','')

IDXPARAMS = get_always('segemehl3_params_INDEX') ?: ''
MAPPARAMS = get_always('segemehl3_params_MAP') ?: ''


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

process segemehl3_idx{
    conda "$MAPENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$MAPENV"
    cpus THREADS
	cache 'lenient'
    label 'big_mem'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'copyNoFollow',
    saveAs: {filename ->
        if (filename == "segemehl3.idx")                  "$MAPIDX"
        else if (filename.indexOf(".log") >0)             "LOGS/${COMBO}/${CONDITION}/MAPPING/segemehl3/${file(filename).getName()}"
        else                                              "$MAPUIDX"
    }

    input:
    path genome

    output:
    path "segemehl3.idx", emit: idx
    path "$MAPUIDXNAME", emit: uidx

    script:
    gen =  genome.getName()
    """
    $MAPBIN $IDXPARAMS --threads ${task.cpus} -d $gen -x $MAPUIDXNAME &> index.log && ln -s $MAPUIDXNAME segemehl3.idx
    """

}

process segemehl3_mapping{
    conda "$MAPENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$MAPENV"
    cpus THREADS
	cache 'lenient'
    label 'big_mem'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
        saveAs: {filename ->
        if (filename.indexOf("_unmapped.fastq.gz") > 0)   "UNMAPPED/${COMBO}/${CONDITION}/${file(filename).getName()}"
        else if (filename.indexOf(".bed") >0)          "MAPPED/${COMBO}/${CONDITION}/${filename.replaceFirst(MAPPINGPAIRED == 'paired' ? /_R1_trimmed\.fastq(?=\.)/ : /_trimmed\.fastq(?=\.)/, "")}"
        else if (filename.indexOf(".txt") >0)          "MAPPED/${COMBO}/${CONDITION}/${filename.replaceFirst(MAPPINGPAIRED == 'paired' ? /_R1_trimmed\.fastq(?=\.)/ : /_trimmed\.fastq(?=\.)/, "")}"
        else if (filename.indexOf(".log") >0)          "LOGS/${COMBO}/${CONDITION}/MAPPING/segemehl3/${file(filename).getName()}"
        else null
    }

    input:
    path reads

    output:
    path "*.sam.gz", emit: maps
    path "*fastq.gz", includeInputs:false, emit: unmapped
    path "*.bed", includeInputs:false, optional: true, emit: beds
    path "*.txt", includeInputs:false, optional: true, emit: txts
    path "*.log", emit: logs

    script:
    genome = reads[0]
    idxfile = reads[1]
    gen =  genome.getName()
    idx = idxfile.getName()

    if (MAPPINGPAIRED == 'paired'){
        rds = sort_reads(reads[2..3])
        r1 = rds[0]
        r2 = rds[1]
        fn = file_stem(r1).replaceAll(/_R1_trimmed$/,"")
        pf = fn+"_mapped.sam.gz"
        uf1 = fn+"_R1_unmapped.fastq.gz"
        uf2 = fn+"_R2_unmapped.fastq.gz"
        lf = "segemehl3_"+fn+".log"
        """
        set -o pipefail; $MAPBIN $MAPPARAMS --threads ${task.cpus} -i $idx -d $gen -q $r1 -p $r2  2> $lf | samtools view -h -F 4 -U unmapped.bam - | gzip > $pf && samtools collate -u -O unmapped.bam | samtools fastq -n -c 6 -1 $uf1 -2 $uf2 && rm -f unmapped.bam
        """
    }else{
        fn = file_stem(reads[2]).replaceAll(/_trimmed$/,"")
        read = reads[2]
        pf = fn+"_mapped.sam.gz"
        uf = fn+"_unmapped.fastq.gz"
        lf = "segemehl3_"+fn+".log"
        """
        set -o pipefail; $MAPBIN $MAPPARAMS --threads ${task.cpus} -i $idx -d $gen -q $read 2> $lf | samtools view -h -F 4 -U unmapped.bam - | gzip > $pf && samtools fastq -n unmapped.bam | pigz > $uf && rm -f unmapped.bam
        """
    }
}

workflow MAPPING{
    take: collection

    main:
    
    checkidx = file(MAPUIDX)
    collection.filter(~/.fastq.gz/)

    if (checkidx.exists()){
        idxfile = Channel.fromPath(MAPUIDX)
        genomefile = Channel.fromPath(MAPREF)
        segemehl3_mapping(genomefile.combine(idxfile.combine(collection)))
    }
    else{
        genomefile = Channel.fromPath(MAPREF)
        segemehl3_idx(genomefile)
        segemehl3_mapping(genomefile.combine(segemehl3_idx.out.idx.combine(collection)))
    }

    emit:
    mapped  = segemehl3_mapping.out.maps
    logs = segemehl3_mapping.out.logs
}
