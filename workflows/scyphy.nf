BINS = get_always('BINS')
PEAKSENV = get_always('PEAKSENV')
PEAKSBIN = get_always('PEAKSBIN')
REF = get_always('REFERENCE')
REFDIR = "${workflow.workDir}/../"+get_always('REFDIR')
SETS = get_always('SETS')
IP = get_always('IP')
SOFTPARAMS = get_always('scyphy_params_SOFTCLIP') ?: ''
PREPARAMS = get_always('scyphy_params_PREPROCESS') ?: ''
PEAKSPARAMS = get_always('scyphy_params_FINDPEAKS') ?: ''
// see clippeaks.nf
BEDTAG = '_nosoftclip'
MAPTRACKS = ['', '_ext', '_rev']
EXTEND = 0
SEQPARAMS = '--rna'
PEAKVALUE = 'score'
// the reads the peaks are called on
PEAKREADS = [iCLIP: '_ext', CLIP: '_ext', revCLIP: '_rev'][IP] ?: ''

include { UnzipGenome; UnzipGenome_no_us } from "manipulate_genome.nf"
include { PEAKTRACKS } from "clippeaks.nf"

process RemoveSoftclip{
    conda "$PEAKSENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$PEAKSENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".log"))      "LOGS/${COMBO}/${sample}/PEAKS/${PEAKSENV}/${filename}"
        else      "MAPPED/${COMBO}/${cond_of(sample)}/${filename}"
    }

    input:
    tuple val(sample), val(type), path(bam), path(bai)

    output:
    tuple val(sample), val(type), path("*_nosoftclip.bam"), emit: bam
    path "*_nosoftclip.bam.bai", emit: bai
    path "*.log", emit: log

    script:
    def ob = name_of(sample)+'_mapped_'+type+'_nosoftclip.bam'
    def ol = 'removesoftclip_'+type+'.log'

    """
    set -o pipefail; mkdir -p TMP; python $BINS/Analysis/RemoveSoftClip.py -f $REF -b $bam $SOFTPARAMS -o '-' 2> $ol | samtools sort -T TMP/SAMSORT -o $ob --threads ${task.cpus} '-' 2>> $ol && samtools index $ob 2>> $ol
    """
}

process FindPeaks{
    conda "perl.yaml"
    container "oras://jfallmann/monsda:"+"perl"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".log"))      "LOGS/${SCOMBO}/${sample}/PEAKS/${PEAKSENV}/${filename}"
        else      "PEAKS/${SCOMBO}/${cond_of(sample)}/${filename}"
    }

    input:
    tuple val(sample), val(type), path(pre)

    output:
    tuple val(sample), val(type), path("*_peak_${type}.bed.gz"), emit: peak
    path "*.log", emit: log

    script:
    def oz = name_of(sample)+'_peak_'+type+'.bed.gz'
    def ol = 'findpeaks_'+type+'.log'
    def sortmem = get_sortmem(task.memory)

    """
    set -o pipefail; mkdir -p TMP; zcat $pre | perl $BINS/Analysis/FindPeaks.pl $PEAKSPARAMS -p /dev/stdin 2> $ol | sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip > $oz 2>> $ol
    """
}


workflow PEAKS{
    take: collection

    main:
    UnzipGenome(Channel.fromPath(REF))
    RemoveSoftclip(clip_bams(LONGSAMPLES).map{ sample, type, bam -> tuple(sample, type, bam, file("${bam}.bai", checkIfExists: true)) })
    BamToBed(RemoveSoftclip.out.bam)
    // the peaks are called on one kind of reads, all three get tracks
    ExtendBed(BamToBed.out.bed.combine(UnzipGenome.out.chromsize), ['_ext', '_rev'])
    BedToBedg(BamToBed.out.bed.mix(ExtendBed.out.bed).combine(UnzipGenome.out.chromsize))
    PreprocessPeaks(BedToBedg.out.bedg.filter{ _sample, _type, tag, _bedg -> tag == PEAKREADS })
    FindPeaks(PreprocessPeaks.out.prepeak)
    PEAKTRACKS(FindPeaks.out.peak, BedToBedg.out.strands.map{ sample, type, tag, fw, fr -> tuple(sample, "mapped_${type}${tag}".toString(), fw, fr) }, UnzipGenome.out.unzipped, UnzipGenome.out.index, UnzipGenome.out.chromsize)

    emit:
    trackdb = PEAKTRACKS.out.trackdb
}
