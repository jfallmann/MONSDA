//POST MAPPING PROCESSES

// Unique reads of paired-end data: a pair is unique only when both mates are, the unique BAM
// holds complete pairs only. "UNIQUEPAIRS": "off" in MAPPING decides every mate on its own, as
// up to 1.6.3. Single-end data is always decided read by read. UNIQUEMODE of mapping.smk:
// MONSDA resolves it for the condition when the workflow is generated (nf_fetch_params). It
// is a global of the template and so a part of the task hash, a changed UNIQUEPAIRS runs
// uniqsam again with -resume.
UNIQUEMODE = get_always('MAPPINGUNIQUEMODE') ?: 'reads'

process sortsam{
    conda "samtools.yaml"
    container "oras://jfallmann/monsda:"+"samtools"
    cpus THREADS
    memory { 16.GB * (1 << ((task.attempt ?: 1) - 1)) }
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf(".sam.gz") > 0)     "MAPPED/${COMBO}/${CONDITION}/${file(filename).getSimpleName()}.sam.gz"
        else null
    }

    input:
    path map

    output:
    path "*_mapped_sorted.sam.gz", includeInputs:false, emit: sam

    script:
    fn = file(map[0]).getSimpleName()
    sorted = fn+'_sorted.sam.gz'
    //No Maxthread in nextflow 
    def sortmem = get_sortmem(task.memory)
    """
    set -o pipefail; mkdir -p TMP; samtools view -H $map|sed -n '/^@HD/p' |pigz -p ${task.cpus} -f > tmphead; samtools view -H $map|sed -n '/^@SQ/p'|sort -t\$'\\t' -k1,1 -k2,2V |pigz -p ${task.cpus} -f >> tmphead ; samtools view -H $map|sed -n '/^@RG/p'|pigz -p ${task.cpus} -f >> tmphead ; samtools view -H $map|sed -n '/^@PG/p'|pigz -p ${task.cpus} -f >> tmphead ; export LC_ALL=C;samtools view $map|sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k3,3V -k4,4n - |pigz -p ${task.cpus} -f > tmpfile; cat tmphead tmpfile > $sorted && rm -f tmphead tmpfile
    """
}

process sam2bam{
    conda "samtools.yaml"
    container "oras://jfallmann/monsda:"+"samtools"
    cpus THREADS
    memory { 16.GB * (1 << ((task.attempt ?: 1) - 1)) }
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".bam"))       "MAPPED/${COMBO}/${CONDITION}/${file(filename).getSimpleName()}.bam"
        else if (filename.indexOf(".bai") > 0)  "MAPPED/${COMBO}/${CONDITION}/${file(filename).getSimpleName()}.bam.bai"
        else if (filename.indexOf(".log") > 0)  "LOGS/${COMBO}/${CONDITION}/MAPPING/samtools/${file(filename).getSimpleName()}.log"
        else null
    }

    input:
    path sam

    output:
    path "*.bam", emit: bam
    path "*.bai", emit: bai
    path "*.log", emit: logs

    script:
    fn = file(sam[0]).getSimpleName()
    bam = fn+".bam"
    """
    set -o pipefail; zcat $sam | samtools view -bS - | samtools sort -T $fn -o $bam --threads ${task.cpus} && samtools index $bam 2> sam2bam.log
    """
}

process uniqsam{
    conda "samtools.yaml"
    container "oras://jfallmann/monsda:"+"samtools"
    cpus THREADS
    memory { 16.GB * (1 << ((task.attempt ?: 1) - 1)) }
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf("unique.sam.gz") > 0)   "MAPPED/${COMBO}/${CONDITION}/${file(filename).getSimpleName()}.sam.gz"
        else if (filename.indexOf(".log") > 0)       "LOGS/${COMBO}/${CONDITION}/MAPPING/samtools/${file(filename).getSimpleName()}.log"
        else null
    }

    input:
    path sam

    output:
    path "*_unique.sam.gz", includeInputs:false, emit: sam
    path "*.log", emit: logs

    script:
    fn = file(sam[0]).getSimpleName()
    uniq = fn+'_unique.sam.gz'
    // The script picks the filter for unique reads by mapper (bwa, minimap, bowtie2, NH:i:1
    // for all others) and gets its name, {params.mapper} of the Snakemake rule; the staged
    // file does not hold it. The fifth argument is {params.uniquemode}, pairs or reads.
    def mapper = get_always('MAPPINGENV') ?: ''
    """
    $BINS/Shells/UniqueSam_woPicard.sh $sam $uniq ${task.cpus} $mapper $UNIQUEMODE 2> uniq.log
    """
}

process sam2bamuniq{
    conda "samtools.yaml"
    container "oras://jfallmann/monsda:"+"samtools"
    cpus THREADS
    memory { 16.GB * (1 << ((task.attempt ?: 1) - 1)) }
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".bam"))       "MAPPED/${COMBO}/${CONDITION}/${file(filename).getSimpleName()}.bam"
        else if (filename.indexOf(".bai") > 0)  "MAPPED/${COMBO}/${CONDITION}/${file(filename).getSimpleName()}.bam.bai"
        else if (filename.indexOf(".log") > 0)  "LOGS/${COMBO}/${CONDITION}/MAPPING/samtools/${file(filename).getSimpleName()}.log"
        else null
    }

    input:
    path sam

    output:
    path "*.bam", emit: bam
    path "*.bai", emit: bai
    path "*.log", emit: logs

    script:
    fn = file(sam[0]).getSimpleName()
    bam = fn+'.bam'
    """
    set -o pipefail; zcat $sam | samtools view -bS - | samtools sort -T $fn -o $bam --threads ${task.cpus} && samtools index $bam 2> uniquebam.log
    """
}


workflow POSTMAPPING{
    take: collection

    main:
  
    sortsam(collection)
    sam2bam(sortsam.out.sam)
    uniqsam(sortsam.out.sam)
    sam2bamuniq(uniqsam.out.sam)

    emit:
    postmap  = sam2bam.out.bam
    postbai  = sam2bam.out.bai
    postmapuni = sam2bamuniq.out.bam
    postunibai = sam2bamuniq.out.bai
}
