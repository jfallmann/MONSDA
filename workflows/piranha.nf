BINS = get_always('BINS')
PEAKSENV = get_always('PEAKSENV')
PEAKSBIN = get_always('PEAKSBIN')
REF = get_always('REFERENCE')
REFDIR = "${workflow.workDir}/../"+get_always('REFDIR')
SETS = get_always('SETS')
IP = get_always('IP')
PREPARAMS = get_always('piranha_params_PREPROCESS') ?: ''
PEAKSPARAMS = get_always('piranha_params_FINDPEAKS') ?: ''
// see clippeaks.nf
BEDTAG = ''
MAPTRACKS = []
EXTEND = 1
SEQPARAMS = '--rna'
PEAKVALUE = 'score'
// the reads the peaks are called on
PEAKREADS = [iCLIP: '_ext', revCLIP: '_rev'][IP] ?: ''

include { UnzipGenome; UnzipGenome_no_us } from "manipulate_genome.nf"
include { PEAKTRACKS } from "clippeaks.nf"

process FindPeaks{
    conda "$PEAKSENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$PEAKSENV"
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
    set -o pipefail; mkdir -p TMP; export LC_ALL=C; first=\$(zcat $pre | head -c 1 | tr '\\0\\n' __) || [[ -n \$first ]]; if [[ -n \$first ]] ;then zcat $pre | sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k3,3n -k2,2n -k6,6 > sorted.bed; if $PEAKSBIN $PEAKSPARAMS sorted.bed > found.bed 2> $ol; then :; elif grep -q 'Failed to split responses' $ol; then echo "WARNING: no peaks in $pre, Piranha found no difference between the read counts: too few reads, or no bin size (option -b)" | tee -a $ol >&2; : > found.bed; else cat $ol >&2; exit 1; fi; sed '/nan/d' found.bed | sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip > $oz 2>> $ol; else gzip < /dev/null > $oz; echo \"File $pre empty\" >> $ol; fi
    """
}


workflow PEAKS{
    take: collection

    main:
    UnzipGenome(Channel.fromPath(REF))
    BamToBed(clip_bams(LONGSAMPLES))
    reads_ch = BamToBed.out.bed
    if (PEAKREADS){
        ExtendBed(BamToBed.out.bed.combine(UnzipGenome.out.chromsize), [PEAKREADS])
        reads_ch = ExtendBed.out.bed
    }
    BedToBedg(reads_ch.combine(UnzipGenome.out.chromsize))
    PreprocessPeaks(BedToBedg.out.bedg)
    FindPeaks(PreprocessPeaks.out.prepeak)
    PEAKTRACKS(FindPeaks.out.peak, Channel.empty(), UnzipGenome.out.unzipped, UnzipGenome.out.index, UnzipGenome.out.chromsize)

    emit:
    trackdb = PEAKTRACKS.out.trackdb
}
