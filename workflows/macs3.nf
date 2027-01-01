BINS = get_always('BINS')
PEAKSENV = get_always('PEAKSENV')
PEAKSBIN = get_always('PEAKSBIN')
REF = get_always('REFERENCE')
REFDIR = "${workflow.workDir}/../"+get_always('REFDIR')
SETS = get_always('SETS')
IP = get_always('IP')
PREPARAMS = get_always('macs3_params_PREPROCESS') ?: ''
PEAKSAMPLES = get_always('PEAKSAMPLES').split(',') ?: ''
// set when the PEAKS section has its own ANNOTATION, as ANNOPEAK in the Snakemake header
ANNOPEAK = get_always('PEAKANNOTATE') ?: null
PEAKANNO = get_always('PEAKANNO')
// relative, as written to the hub files by Snakemake
HUBGENOME = get_always('REFDIR')
// ID of the one hub of all conditions, peak_hub_id() of MONSDA.Params
PEAKHUB = get_always('PEAKHUB')
// BAM types of the Snakemake template
PEAKTYPES = RUNDEDUP == 'enabled' ? ['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup'] : ['sorted', 'sorted_unique']
// IDR between the replicates of a group, set with "IDR": true at the top level of PEAKS,
// as PEAKIDR in the Snakemake template
PEAKIDR = get_always('PEAKIDR') ?: null
// ChIP QC, set with "CHIPQC": true at the top level of PEAKS, as PEAKCHIPQC in the
// Snakemake template
PEAKCHIPQC = get_always('PEAKCHIPQC') ?: null

include { UnzipGenome; UnzipGenome_no_us } from "manipulate_genome.nf"
include { FilterPeakBam } from "peakfilter.nf"
include { PeakConsensus } from "peakconsensus.nf"
include { PeakIDR; PeakIDRSummary } from "peakidr.nf"
include { PeakSummary } from "peaksummary.nf"
include { PEAKQC } from "peakqc.nf"

// A run needs no process.memory for the sort calls of this template, see get_sortmem of header.nf.
// All per sample processes carry the sample key '<condition path>/<sample>' and the BAM
// type, the publish paths are the ones of the Snakemake template with
// {combo} = ${SCOMBO}, {file} = ${sample} and {type} = ${type}.

// Peaks are called on the filtered BAMs of FilterPeakBam, for the IP and its control.
// The script is the shell of the Snakemake rule: the files MACS published for the sample
// in an earlier run are removed first (narrowPeak next to broadPeak). A control without
// reads is like no control: the IP is called without -c, the log and the error stream of
// the task say so, and the summary of the run (peaksummary.nf) names the sample. With the
// format BAMPE "without reads" means without a fragment MACS counts (first mates of proper
// pairs, samtools view -f 3 -F 2956), see the Snakemake template.
// MACS that cannot build its model ends with an error, and so does the task: the log and
// the error stream get a line that names --nomodel --extsize <n> for FINDPEAKS.
// The FINDPEAKS options of the condition of the sample (tool_params(wildcards.file, ...) in
// Snakemake) and BAM or BAMPE for the sample and the BAM type (peak_bam_format() of
// MONSDA.Params) are inputs: what is only looked up in the script is no part of the task
// hash, and a run with -resume would keep the peaks of the old options.
process FindPeaks{
    conda "$PEAKSENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$PEAKSENV"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename == "${name_of(sample)}_peak_${type}.bed.gz")      "PEAKS/${SCOMBO}/${sample}_peak_${type}.bed.gz"
        else if (filename.endsWith(".log"))        "LOGS/${SCOMBO}/${sample}/PEAKS/macs3/findpeaks_macs_${type}.log"
        else        "PEAKS/${SCOMBO}/${cond_of(sample)}/${filename}"
    }

    input:
    tuple val(sample), val(type), val(peakparams), val(mapmode), path(bam), val(ctl), path(control, stageAs: 'control/*')

    output:
    tuple val(sample), val(type), path("*_peak_${type}.bed.gz"), emit: peak
    tuple val(sample), val(type), path("*_peak_${type}_*"), optional: true, emit: macs
    path "*.log", emit: log

    script:
    // control is the filtered BAM of the input control or empty, staged below control/ as it
    // can have the name of the sample BAM when it comes from another condition; ctl is its
    // sample key
    def cb = control ? control.toString() : ''
    def bc = cb ? '-c '+cb : ''
    def on = name_of(sample)+'_peak_'+type
    def oz = on+'.bed.gz'
    def ol = 'findpeaks_macs_'+type+'.log'
    // the BAMs as the log of the Snakemake rule names them
    def ipbam = "PEAKS/${SCOMBO}/FILTERED/${sample}_mapped_${type}.bam"
    def ctlbam = ctl ? "PEAKS/${SCOMBO}/FILTERED/${ctl}_mapped_${type}.bam" : ''
    // what MACS wrote for the sample in an earlier run, published next to the peak file
    def stale = "${workflow.workDir}/../PEAKS/${SCOMBO}/${sample}_peak_${type}"
    def pe = peakparams.tokenize().contains('--broad') ? 'broadPeak' : 'narrowPeak'

    """
    set -o pipefail; export LC_ALL=C; export MACS3_NUM_THREADS=${task.cpus}; : > $ol; rm -f ${stale}_peaks.* ${stale}_summits.bed 2>> $ol; what=reads; counted=""; note=""; if [[ "$mapmode" == BAMPE ]]; then what=fragments; counted="-f 3 -F 2956"; note=" of fragments (first mates of proper pairs, the format is BAMPE)"; fi; first=\$(samtools view \$counted $bam | head -c 1 | tr '\\0\\n' __) || [[ -n \$first ]]; if [[ -n \$first ]]; then control="$bc"; if [[ -n "$ctlbam" ]]; then cfirst=\$(samtools view \$counted $cb | head -c 1 | tr '\\0\\n' __) || [[ -n \$cfirst ]]; if [[ -z \$cfirst ]]; then echo "WARNING: control $ctlbam has no \$what, calling $ipbam WITHOUT control" | tee -a $ol >&2; control=""; fi; fi; if $PEAKSBIN callpeak -t $bam \$control --outdir . -n $on -f $mapmode $peakparams 2>> $ol; then gzip -f ${on}_peaks.$pe 2>> $ol && ln -sfn ${on}_peaks.${pe}.gz $oz 2>> $ol || exit 1; else if grep -q 'Process for pairing-model is terminated' $ol; then echo "ERROR: $PEAKSBIN could not build its model for $ipbam, too few paired peaks (see above). Set the fragment size with --nomodel --extsize <n> in the tool option FINDPEAKS" | tee -a $ol >&2; fi; exit 1; fi; else gzip < /dev/null > $oz; echo "File $ipbam empty""\$note" >> $ol; fi
    """
}


process AddSequenceToPeak{
    conda "bedtools.yaml"
    container "oras://jfallmann/monsda:"+"bedtools"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".bed.gz"))      "PEAKS/${SCOMBO}/${sample}_peak_seq_${type}.bed.gz"
        else if (filename.endsWith(".log"))        "LOGS/${SCOMBO}/${sample}/PEAKS/macs3/seq2peaks_${type}.log"
    }

    input:
    tuple val(sample), val(type), path(pk), path(fa), path(fai)

    output:
    tuple val(sample), val(type), path("*_peak_seq_${type}.bed.gz"), emit: peak
    path "*.log", optional: true, emit: log

    script:
    def on = name_of(sample)+'_peak_seq_'+type
    def oz = on+'.bed.gz'
    def pt = name_of(sample)+'_peak_chr_'+type+'.tmp'
    def ps = on+'.tmp'
    def ol = 'seq2peaks_'+type+'.log'
    def sortmem = get_sortmem(task.memory)

    """
    set -o pipefail; export LC_ALL=C; mkdir -p TMP; first=\$(zcat $pk | head -c 1 | tr '\\0\\n' __) || [[ -n \$first ]]; if [[ -n \$first ]] ;then python3 $BINS/Universal/PeakSequence.py prepare -b $pk -f $fai > $pt 2> $ol && bedtools getfasta -fi $fa -bed $pt -name -tab -s -fo $ps 2>> $ol && touch $ps && python3 $BINS/Universal/PeakSequence.py merge -b $pk -s $ps 2>> $ol |sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip  > $oz; else gzip < /dev/null > $oz && touch $pt $ps; fi
    """
}


process AnnotatePeak{
    conda "perl.yaml"
    container "oras://jfallmann/monsda:"+"perl"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".bed.gz"))      "PEAKS/${SCOMBO}/${sample}_peak_anno_${type}.bed.gz"
        else if (filename.endsWith(".log"))        "LOGS/${SCOMBO}/${sample}/PEAKS/macs3/annotatepeaks_${type}.log"
    }

    input:
    tuple val(sample), val(type), path(pk)

    output:
    tuple val(sample), val(type), path("*_peak_anno_${type}.bed.gz"), emit: peak
    path "*.log", emit: log

    script:
    def oz = name_of(sample)+'_peak_anno_'+type+'.bed.gz'
    def ol = 'annotatepeaks_'+type+'.log'

    """
    set -o pipefail; perl $BINS/Universal/AnnotateBed.pl -b $pk -a $PEAKANNO 2> $ol |gzip > $oz
    """
}


process PeakToBedg{
    conda "perl.yaml"
    container "oras://jfallmann/monsda:"+"perl"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".fw.bedg.gz"))      "PEAKS/${SCOMBO}/${sample}_peak_${type}.fw.bedg.gz"
        else if (filename.endsWith(".re.bedg.gz"))      "PEAKS/${SCOMBO}/${sample}_peak_${type}.re.bedg.gz"
        else if (filename.endsWith(".log"))        "LOGS/${SCOMBO}/${sample}/PEAKS/macs3/peak2bedg_${type}.log"
    }

    input:
    tuple val(sample), val(type), path(pk), path(sizes)

    output:
    tuple val(sample), val(type), path("*.fw.bedg.gz"), path("*.re.bedg.gz"), emit: bedg
    path "*.log", emit: log

    script:
    def on = name_of(sample)+'_peak_'+type
    def fw = on+'.fw.bedg.gz'
    def fr = on+'.re.bedg.gz'
    def tfw = on+'.fw.tmp.gz'
    def tre = on+'.re.tmp.gz'
    def ol = 'peak2bedg_'+type+'.log'
    def sortmem = get_sortmem(task.memory)

    """
    set -o pipefail; mkdir -p TMP; perl $BINS/Universal/Bed2Bedgraph.pl -f $pk -c $sizes -p score -x $tfw -y $tre -a track 2>> $ol && zcat $tfw|sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n  |gzip > $fw 2>> $ol &&  zcat $tre|sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip > $fr 2>> $ol
    """
}


process NormalizeBedg{
    conda "perl.yaml"
    container "oras://jfallmann/monsda:"+"perl"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".fw.norm.bedg.gz"))      "PEAKS/${SCOMBO}/${sample}_peak_${type}.fw.norm.bedg.gz"
        else if (filename.endsWith(".re.norm.bedg.gz"))      "PEAKS/${SCOMBO}/${sample}_peak_${type}.re.norm.bedg.gz"
        else if (filename.endsWith(".log"))        "LOGS/${SCOMBO}/${sample}/PEAKS/macs3/ucscpeaknormalizebedgraph_${type}.log"
    }

    input:
    tuple val(sample), val(type), path(bedgf), path(bedgr)

    output:
    tuple val(sample), val(type), path("*.fw.norm.bedg.gz"), path("*.re.norm.bedg.gz"), emit: bedg
    path "*.log", emit: log

    script:
    def on = name_of(sample)+'_peak_'+type
    def fw = on+'.fw.norm.bedg.gz'
    def fr = on+'.re.norm.bedg.gz'
    def ol = 'ucscpeaknormalizebedgraph_'+type+'.log'
    def sortmem = get_sortmem(task.memory)

    """
    set -o pipefail; export LC_ALL=C; mkdir -p TMP; fwfirst=\$(zcat $bedgf | head -c 1 | tr '\\0\\n' __) || [[ -n \$fwfirst ]]; refirst=\$(zcat $bedgr | head -c 1 | tr '\\0\\n' __) || [[ -n \$refirst ]]; if [[ -n \$fwfirst ]] ;then zcat $bedgf | scale=\$(bc <<< \"scale=6;\$(zcat $bedgf|cut -f4|perl -wne '{\$x+=\$_;}END{if (\$x == 0){\$x=1} print \$x}')/1000000\") perl -wlane '\$sc=\$ENV{scale};print join(\"\\t\",@F[0..\$#F-1]),\"\\t\",\$F[-1]/\$sc' | sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip > $fw 2> $ol; else gzip < /dev/null > $fw; echo \"File $bedgf empty\" >> $ol; fi && if [[ -n \$refirst ]] ;then zcat $bedgr | scale=\$(bc <<< \"scale=6;\$(zcat $bedgr|cut -f4|perl -wne '{\$x+=\$_;}END{if (\$x == 0){\$x=1} print \$x}')/1000000\") perl -wlane '\$sc=\$ENV{scale};print join(\"\\t\",@F[0..\$#F-1]),\"\\t\",\$F[-1]/\$sc' | sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip > $fr 2> $ol; else gzip < /dev/null > $fr; echo \"File $bedgr empty\" >> $ol; fi
    """
}

process PeakToTRACKS{
    conda "ucsc.yaml"
    container "oras://jfallmann/monsda:"+"ucsc"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".fw.bw"))      "TRACKS/PEAKS/${SCOMBO}/${sample}_peak_${type}.fw.bw"
        else if (filename.endsWith(".re.bw"))      "TRACKS/PEAKS/${SCOMBO}/${sample}_peak_${type}.re.bw"
        else if (filename.endsWith(".log"))        "LOGS/${SCOMBO}/${sample}/PEAKS/macs3/peak2ucsc_${type}.log"
    }

    input:
    tuple val(sample), val(type), path(bedgf), path(bedgr), path(sizes)

    output:
    tuple val(sample), val(type), path("*.fw.bw"), path("*.re.bw"), emit: bw
    path "*.log", emit: log

    script:
    def on = name_of(sample)+'_peak_'+type
    def fw = on+'.fw.bw'
    def fr = on+'.re.bw'
    def ol = 'peak2ucsc_'+type+'.log'

    """
    set -o pipefail; export LC_ALL=C; fwfirst=\$(zcat $bedgf | head -c 1 | tr '\\0\\n' __) || [[ -n \$fwfirst ]]; refirst=\$(zcat $bedgr | head -c 1 | tr '\\0\\n' __) || [[ -n \$refirst ]]; if [[ -n \$fwfirst ]] ;then zcat $bedgf > fw_tmp && bedGraphToBigWig fw_tmp $sizes $fw 2> $ol; else gzip < /dev/null > $fw; echo \"File $bedgf empty\" >> $ol; fi && if [[ -n \$refirst ]] ;then zcat $bedgr > re_tmp && bedGraphToBigWig re_tmp $sizes $fr 2>> $ol; else gzip < /dev/null > $fr; echo \"File $bedgr empty\" >> $ol; fi
    """
}

// One hub for all conditions of the run, written by one task: one GenerateTrackDb.py call
// per sample and BAM type in sorted order, the commands of peak_track_calls() of the
// Snakemake template. The script gets the published bigWig paths, it does not read the files.
process GenerateTrack{
    conda "base.yaml"
    container "oras://jfallmann/monsda:"+"base"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.startsWith("TRACKS/PEAKS/${SCOMBO}/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    val tracks

    output:
    path "TRACKS/PEAKS/${SCOMBO}/*.txt", emit: trackdb
    path "TRACKS/PEAKS/${SCOMBO}/**.trackdone", emit: done
    path "LOGS/${SCOMBO}/**/peaktrack_*.log", emit: log

    script:
    def uid = "TRACKS/PEAKS/${SCOMBO}/"
    def opt = "-b '${PEAKHUB}' --hubshortlabel '${PEAKHUB}' --hublonglabel 'PEAKS ${SCOMBO} ${PEAKHUB}'"
    def calls = tracks.collect{ track ->
        def sample = track[0]
        def type = track[1]
        def fw = "TRACKS/PEAKS/${SCOMBO}/${sample}_peak_${type}.fw.bw"
        def fr = "TRACKS/PEAKS/${SCOMBO}/${sample}_peak_${type}.re.bw"
        def ol = "LOGS/${SCOMBO}/${sample}/PEAKS/macs3/peaktrack_${type}.log"
        // track names carry the condition, sample names can repeat between conditions;
        // UCSC allows letters, digits and underscores only
        def tn = sample.replaceAll(/[^A-Za-z0-9_]/, '_')+'_peak_'+type
        return "mkdir -p \$(dirname $fw) \$(dirname $ol) && echo -e \"${fw}\\t${tn}\\n${fr}\\t${tn}\"|python3 $BINS/Analysis/GenerateTrackDb.py -i $uid -e 1 -f STDIN -u '' -g $HUBGENOME $opt && touch ${fw}.trackdone && touch ${fr}.trackdone 2> $ol"
    }.join(' && ')

    """
    mkdir -p LOGS; touch LOGS/MONSDA.log
    $calls
    """
}


workflow PEAKS{
    take: collection

    main:

    // PEAKSAMPLES entries are "ip" or "ip:control" sample keys. The mapped BAMs of every IP
    // and every control are filtered first, peaks are called on the filtered BAMs. The QC
    // can ask for the BAMs of a sample that is neither (peak_qc_filter_inputs)
    genomefile = Channel.fromPath(REF)

    UnzipGenome(genomefile)
    FilterPeakBam(peak_filter_inputs(PEAKSAMPLES.toList(), PEAKTYPES).mix(peak_qc_filter_inputs()))
    FindPeaks(peak_call_inputs(PEAKSAMPLES.toList(), PEAKTYPES, FilterPeakBam.out.bam).map{ sample, type, bam, ctl, control ->
        tuple(sample, type, sample_params('macs3', 'FINDPEAKS', sample), sample_meta('PEAKBAMS', sample).format[type], bam, ctl, control)
    })
    AddSequenceToPeak(FindPeaks.out.peak.combine(UnzipGenome.out.unzipped).combine(UnzipGenome.out.index))
    if (ANNOPEAK){
        AnnotatePeak(AddSequenceToPeak.out.peak)
    }
    PeakToBedg(FindPeaks.out.peak.combine(UnzipGenome.out.chromsize))
    NormalizeBedg(PeakToBedg.out.bedg)
    PeakToTRACKS(NormalizeBedg.out.bedg.combine(UnzipGenome.out.chromsize))
    GenerateTrack(PeakToTRACKS.out.bw.map{ sample, type, fw, fr -> [sample, type] }.toSortedList{ a, b -> a[0] <=> b[0] ?: a[1] <=> b[1] })
    // one consensus peak set per BAM type from the peaks of all samples
    PeakConsensus(peak_consensus_inputs(PEAKTYPES, FindPeaks.out.peak))
    // IDR for every replicate pair and one table per BAM type, only if switched on
    if (PEAKIDR){
        PeakIDR(peak_idr_inputs(PEAKTYPES, FindPeaks.out.peak))
        PeakIDRSummary(peak_idr_tables(PEAKTYPES, PeakIDR.out.idr))
    }
    // summary of all peak calls of the run, always; its lines (a call without its control
    // or without fragments) go to the console and the log of the run
    PeakSummary(peak_summary_inputs(FilterPeakBam.out.bam, FindPeaks.out.peak))
    peak_summary_lines(PeakSummary.out.log)
    // ChIP QC and its MultiQC report, only if switched on
    if (PEAKCHIPQC){
        PEAKQC(FilterPeakBam.out.bam, FindPeaks.out.peak, FindPeaks.out.macs, PeakConsensus.out.consensus, PEAKIDR ? PeakIDRSummary.out.table : Channel.empty(), PeakSummary.out.tab, UnzipGenome.out.unzipped)
    }

    emit:
    trackdb = GenerateTrack.out.trackdb
}
