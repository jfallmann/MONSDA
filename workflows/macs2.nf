BINS = get_always('BINS')
PEAKSENV = get_always('PEAKSENV')
PEAKSBIN = get_always('PEAKSBIN')
REF = get_always('REFERENCE')
REFDIR = "${workflow.workDir}/../"+get_always('REFDIR')
SETS = get_always('SETS')
IP = get_always('IP')
PREPARAMS = get_always('macs2_params_PREPROCESS') ?: ''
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

include { UnzipGenome; UnzipGenome_no_us } from "manipulate_genome.nf"

// All per sample processes carry the sample key '<condition path>/<sample>' and the BAM
// type, the publish paths are the ones of the Snakemake template with
// {combo} = ${SCOMBO}, {file} = ${sample} and {type} = ${type}.

process FindPeaks{
    conda "$PEAKSENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$PEAKSENV"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename == "${name_of(sample)}_peak_${type}.bed.gz")      "PEAKS/${SCOMBO}/${sample}_peak_${type}.bed.gz"
        else if (filename.endsWith(".log"))        "LOGS/${SCOMBO}/${sample}/PEAKS/macs2/findpeaks_macs_${type}.log"
        else        "PEAKS/${SCOMBO}/${cond_of(sample)}/${filename}"
    }

    input:
    tuple val(sample), val(type), path(bam), path(control, stageAs: 'control/*')

    output:
    tuple val(sample), val(type), path("*_peak_${type}.bed.gz"), emit: peak
    path "*_peak_${type}_*", optional: true, emit: macs
    path "*.log", emit: log

    script:
    // control is the BAM of the input control or empty, staged below control/ as it can
    // have the name of the sample BAM when it comes from another condition
    def bc = control ? '-c '+control : ''
    def on = name_of(sample)+'_peak_'+type
    def oz = on+'.bed.gz'
    def ol = 'findpeaks_macs_'+type+'.log'
    // FINDPEAKS options of the condition of the sample, as tool_params(wildcards.file, ...) in Snakemake
    def peakparams = sample_params('macs2', 'FINDPEAKS', sample)
    def pe = peakparams.tokenize().contains('--broad') ? 'broadPeak' : 'narrowPeak'
    // same rule as the Snakemake template: BAMPE for paired data and BAM types that are not unique
    def maptype = type
    def mapmode = 'BAM'
    if (PEAKPAIRED == 'paired' && !maptype.contains('unique')){
        mapmode = 'BAMPE'
    }

    """
    set +o pipefail; export LC_ALL=C; if [[ -n \"\$(samtools view $bam | head -c 1 | tr '\\0\\n' __)\" ]] ;then $PEAKSBIN callpeak -t $bam $bc --outdir . -n $on -f $mapmode $peakparams 2> $ol && gzip ${on}_peaks.$pe 2>> $ol && ln ${on}_peaks.${pe}.gz $oz 2>> $ol; else gzip < /dev/null > $oz; echo \"File $bam empty\" >> $ol; fi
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
        else if (filename.endsWith(".log"))        "LOGS/${SCOMBO}/${sample}/PEAKS/macs2/seq2peaks_${type}.log"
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
    def sortmem = Math.ceil(task.memory.giga as double) as int

    """
    set +o pipefail; export LC_ALL=C; mkdir -p TMP; if [[ -n \"\$(zcat $pk | head -c 1 | tr '\\0\\n' __)\" ]] ;then python3 $BINS/Universal/PeakSequence.py prepare -b $pk -f $fai > $pt 2> $ol && bedtools getfasta -fi $fa -bed $pt -name -tab -s -fo $ps 2>> $ol && touch $ps && python3 $BINS/Universal/PeakSequence.py merge -b $pk -s $ps 2>> $ol |sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip  > $oz; else gzip < /dev/null > $oz && touch $pt $ps; fi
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
        else if (filename.endsWith(".log"))        "LOGS/${SCOMBO}/${sample}/PEAKS/macs2/annotatepeaks_${type}.log"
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
    perl $BINS/Universal/AnnotateBed.pl -b $pk -a $PEAKANNO 2> $ol |gzip > $oz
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
        else if (filename.endsWith(".log"))        "LOGS/${SCOMBO}/${sample}/PEAKS/macs2/peak2bedg_${type}.log"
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
    def sortmem = Math.ceil(task.memory.giga as double) as int

    """
    mkdir -p TMP; perl $BINS/Universal/Bed2Bedgraph.pl -f $pk -c $sizes -p score -x $tfw -y $tre -a track 2>> $ol && zcat $tfw|sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n  |gzip > $fw 2>> $ol &&  zcat $tre|sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip > $fr 2>> $ol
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
        else if (filename.endsWith(".log"))        "LOGS/${SCOMBO}/${sample}/PEAKS/macs2/ucscpeaknormalizebedgraph_${type}.log"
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
    def sortmem = Math.ceil(task.memory.giga as double) as int

    """
    set +o pipefail; export LC_ALL=C; mkdir -p TMP; if [[ -n \"\$(zcat $bedgf | head -c 1 | tr \'\\0\\n\' __)\" ]] ;then scale=\$(bc <<< \"scale=6;\$(zcat $bedgf|cut -f4|perl -wne '{\$x+=\$_;}END{if (\$x == 0){\$x=1} print \$x}')/1000000\") perl -wlane '\$sc=\$ENV{scale};print join(\"\\t\",@F[0..\$#F-1]),\"\\t\",\$F[-1]/\$sc' <(zcat $bedgf) | sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip > $fw 2> $ol; else gzip < /dev/null > $fw; echo \"File $bedgf empty\" >> $ol; fi && if [[ -n \"\$(zcat $bedgr | head -c 1 | tr \'\\0\\n\' __)\" ]] ;then scale=\$(bc <<< \"scale=6;\$(zcat $bedgr|cut -f4|perl -wne '{\$x+=\$_;}END{if (\$x == 0){\$x=1} print \$x}')/1000000\") perl -wlane '\$sc=\$ENV{scale};print join(\"\\t\",@F[0..\$#F-1]),\"\\t\",\$F[-1]/\$sc' <(zcat $bedgr) | sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip > $fr 2> $ol; else gzip < /dev/null > $fr; echo \"File $bedgr empty\" >> $ol; fi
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
        else if (filename.endsWith(".log"))        "LOGS/${SCOMBO}/${sample}/PEAKS/macs2/peak2ucsc_${type}.log"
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
    export LC_ALL=C; if [[ -n \"\$(zcat $bedgf | head -c 1 | tr \'\\0\\n\' __)\" ]] ;then zcat $bedgf > fw_tmp && bedGraphToBigWig fw_tmp $sizes $fw 2> $ol; else gzip < /dev/null > $fw; echo \"File $bedgf empty\" >> $ol; fi && if [[ -n \"\$(zcat $bedgr | head -c 1 | tr \'\\0\\n\' __)\" ]] ;then zcat $bedgr > re_tmp && bedGraphToBigWig re_tmp $sizes $fr 2>> $ol; else gzip < /dev/null > $fr; echo \"File $bedgr empty\" >> $ol; fi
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
        def ol = "LOGS/${SCOMBO}/${sample}/PEAKS/macs2/peaktrack_${type}.log"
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

    // PEAKSAMPLES entries are "ip" or "ip:control" sample keys, one item per BAM type:
    // (sample key, type, ip bam, control bam or nothing)
    def mapdir = "MAPPED/${COMBO}"
    peaksamples_ch = Channel.fromList(PEAKSAMPLES.toList()).flatMap{ entry ->
        def parts = entry.tokenize(':')
        return PEAKTYPES.collect{ type ->
            def suffix = "_mapped_"+type+".bam"
            def control = parts.size() > 1 ? sample_files(mapdir, parts[1], suffix)[0] : []
            return tuple(parts[0], type, sample_files(mapdir, parts[0], suffix)[0], control)
        }
    }
    genomefile = Channel.fromPath(REF)

    UnzipGenome(genomefile)
    FindPeaks(peaksamples_ch)
    AddSequenceToPeak(FindPeaks.out.peak.combine(UnzipGenome.out.unzipped).combine(UnzipGenome.out.index))
    if (ANNOPEAK){
        AnnotatePeak(AddSequenceToPeak.out.peak)
    }
    PeakToBedg(FindPeaks.out.peak.combine(UnzipGenome.out.chromsize))
    NormalizeBedg(PeakToBedg.out.bedg)
    PeakToTRACKS(NormalizeBedg.out.bedg.combine(UnzipGenome.out.chromsize))
    GenerateTrack(PeakToTRACKS.out.bw.map{ sample, type, fw, fr -> [sample, type] }.toSortedList{ a, b -> a[0] <=> b[0] ?: a[1] <=> b[1] })

    emit:
    trackdb = GenerateTrack.out.trackdb
}
