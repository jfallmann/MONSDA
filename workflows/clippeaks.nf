// What the CLIP peak callers peaks, piranha and scyphy have in common, included by their
// templates. These set
//   BEDTAG      what follows the BAM type in the names of the reads: '' or '_nosoftclip'
//   MAPTRACKS   endings of the tracks of the reads, [] for none
//   EXTEND      the base that stands for a read with iCLIP (upstream of its start) and revCLIP
//               (downstream of its end): 1 for the one next to the read, 0 for the one in it
//   SEQPARAMS, PEAKVALUE   options of PeakSequence.py and column of Bed2Bedgraph.pl
// A sample is known by its key '<condition path>/<sample>' (see header.nf), the publish paths are
// those of the Snakemake templates with {scombo} = ${COMBO}, {combo} = ${SCOMBO}, {file} =
// ${sample} and {type} = ${type}. 'tag' is '' for the reads as they are, '_ext' for the bases
// upstream of their starts and '_rev' for those downstream of their ends.

PEAKTYPES = RUNDEDUP == 'enabled' ? ['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup'] : ['sorted', 'sorted_unique']
// set when the PEAKS section has its own ANNOTATION, as ANNOPEAK in the Snakemake header
ANNOPEAK = get_always('PEAKANNOTATE') ?: null
PEAKANNO = get_always('PEAKANNO')
// relative, as written to the hub files by Snakemake
HUBGENOME = get_always('REFDIR')

// (sample key, BAM type, mapped BAM) for every sample and BAM type, a missing BAM is an error
def clip_bams(samples){
    return Channel.fromList(samples as List).combine(Channel.fromList(PEAKTYPES)).map{ sample, type ->
        tuple(sample, type, sample_files("MAPPED/${COMBO}", sample, "_mapped_${type}.bam")[0])
    }
}

process BamToBed{
    conda "bedtools.yaml"
    container "oras://jfallmann/monsda:"+"bedtools"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".log"))      "LOGS/${COMBO}/${sample}/PEAKS/${PEAKSENV}/${filename}"
        else      "BED/${COMBO}/${cond_of(sample)}/${filename}"
    }

    input:
    tuple val(sample), val(type), path(bam)

    output:
    tuple val(sample), val(type), val(''), path("*.bed.gz"), emit: bed
    path "*.log", emit: log

    script:
    def oz = name_of(sample)+'_mapped_'+type+BEDTAG+'.bed.gz'
    def ol = 'bam2bed_'+type+'.log'
    // every read gets the strand of the RNA: in an rf library all but the second mates are flipped
    def mates = STRANDED in ['rf', 'ISR'] ? '!~' : '=~'
    def sortmem = get_sortmem(task.memory)

    """
    set -o pipefail; mkdir -p TMP; bedtools bamtobed -split -i $bam | sed 's/ /_/g' | perl -wl -a -F'\\t' -n -e '\$F[0] =~ s/\\s/_/g;if(\$F[3]$mates/\\/2\$/){{if (\$F[5] eq \"+\"){{\$F[5] = \"-\"}}elsif(\$F[5] eq \"-\"){{\$F[5] = \"+\"}}}} print join(\"\\t\",@F[0..\$#F])' | sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip > $oz 2> $ol
    """
}

process ExtendBed{
    conda "perl.yaml"
    container "oras://jfallmann/monsda:"+"perl"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".log"))      "LOGS/${COMBO}/${sample}/PEAKS/${PEAKSENV}/${filename}"
        else      "BED/${COMBO}/${cond_of(sample)}/${filename}"
    }

    input:
    tuple val(sample), val(type), val(notag), path(bed), path(sizes)
    each tag

    output:
    tuple val(sample), val(type), val(tag), path("*.bed.gz"), emit: bed
    path "*.log", emit: log

    script:
    def (part, step, opt) = tag == '_ext' ? ['extended', 'extendbed', '-u'] : ['revtrimmed', 'revextendbed', '-d']
    def oz = name_of(sample)+'_mapped_'+part+'_'+type+BEDTAG+'.bed.gz'
    def ol = step+'_'+type+'.log'

    """
    $BINS/Universal/ExtendBed.pl $opt $EXTEND -b $bed -o $oz -g $sizes 2> $ol
    """
}

process BedToBedg{
    conda "bedtools.yaml"
    container "oras://jfallmann/monsda:"+"bedtools"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".log"))      "LOGS/${SCOMBO}/${sample}/PEAKS/${PEAKSENV}/${filename}"
        else if (MAPTRACKS || !(filename =~ /\.(fw|re)\.bedg\.gz$/))      "PEAKS/${SCOMBO}/${cond_of(sample)}/${filename}"
    }

    input:
    tuple val(sample), val(type), val(tag), path(bed), path(sizes)

    output:
    tuple val(sample), val(type), val(tag), path("*.fw.bedg.gz"), path("*.re.bedg.gz"), emit: strands
    tuple val(sample), val(type), val(tag), path("${on}.bedg.gz"), emit: bedg
    path "*.log", emit: log

    script:
    // the names hold the tag only if there are files of more than one kind of reads
    def part = MAPTRACKS ? tag : ''
    on = name_of(sample)+'_mapped_'+type+BEDTAG+part
    def ol = 'bed2bedgraph'+part+'_'+type+'.log'
    def sortmem = get_sortmem(task.memory)

    """
    set -o pipefail; mkdir -p TMP; export LC_ALL=C; bedtools genomecov -i $bed -bg -split -strand + -g $sizes 2>> $ol | perl -wlane 'print join(\"\\t\",@F[0..2],\".\",\$F[3],\"+\")' | sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip > ${on}.fw.bedg.gz && bedtools genomecov -i $bed -bg -split -strand - -g $sizes 2>> $ol | perl -wlane 'print join(\"\\t\",@F[0..2],\".\",\$F[3],\"-\")' | sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip > ${on}.re.bedg.gz && zcat ${on}.fw.bedg.gz ${on}.re.bedg.gz | sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip > ${on}.bedg.gz
    """
}

process PreprocessPeaks{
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
    tuple val(sample), val(type), val(tag), path(bedg)

    output:
    tuple val(sample), val(type), path("*.bed.gz"), emit: prepeak
    path "*.log", emit: log

    script:
    def oz = name_of(sample)+'_prepeak_'+type+BEDTAG+'.bed.gz'
    def ol = 'prepeak_'+type+'.log'
    def sortmem = get_sortmem(task.memory)

    """
    set -o pipefail; mkdir -p TMP; zcat $bedg | perl $BINS/Analysis/PreprocessPeaks.pl -p /dev/stdin $PREPARAMS | sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k3,3n -k2,2n -k6,6 |gzip > $oz 2> $ol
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
        if (filename.endsWith(".log"))      "LOGS/${SCOMBO}/${sample}/PEAKS/${PEAKSENV}/${filename}"
        else      "PEAKS/${SCOMBO}/${cond_of(sample)}/${filename}"
    }

    input:
    tuple val(sample), val(type), path(pk), path(fa), path(fai)

    output:
    tuple val(sample), val(type), path("*_peak_seq_${type}.bed.gz"), emit: peak
    path "*.log", emit: log

    script:
    def on = name_of(sample)+'_peak_seq_'+type
    def oz = on+'.bed.gz'
    def pt = name_of(sample)+'_peak_chr_'+type+'.tmp'
    def ps = on+'.tmp'
    def ol = 'seq2peaks_'+type+'.log'
    def sortmem = get_sortmem(task.memory)

    """
    set -o pipefail; export LC_ALL=C; mkdir -p TMP; first=\$(zcat $pk | head -c 1 | tr '\\0\\n' __) || [[ -n \$first ]]; if [[ -n \$first ]] ;then python3 $BINS/Universal/PeakSequence.py prepare -b $pk -f $fai > $pt 2> $ol && bedtools getfasta -fi $fa -bed $pt -name -tab -s -fo $ps 2>> $ol && touch $ps && python3 $BINS/Universal/PeakSequence.py merge -b $pk -s $ps $SEQPARAMS 2>> $ol |sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip  > $oz; else gzip < /dev/null > $oz && touch $pt $ps $ol; fi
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
        if (filename.endsWith(".log"))      "LOGS/${SCOMBO}/${sample}/PEAKS/${PEAKSENV}/${filename}"
        else      "PEAKS/${SCOMBO}/${cond_of(sample)}/${filename}"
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
        if (filename.endsWith(".log"))      "LOGS/${SCOMBO}/${sample}/PEAKS/${PEAKSENV}/${filename}"
        else      "PEAKS/${SCOMBO}/${cond_of(sample)}/${filename}"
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
    set -o pipefail; mkdir -p TMP; perl $BINS/Universal/Bed2Bedgraph.pl -f $pk -c $sizes -p $PEAKVALUE -x $tfw -y $tre -a track 2>> $ol && zcat $tfw|sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n  |gzip > $fw 2>> $ol &&  zcat $tre|sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip > $fr 2>> $ol
    """
}

// 'what' is peak_<type> for the peaks and mapped_<type><tag> for the reads
process NormalizeBedg{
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
    tuple val(sample), val(what), path(bedgf), path(bedgr)

    output:
    tuple val(sample), val(what), path("*.fw.norm.bedg.gz"), path("*.re.norm.bedg.gz"), emit: bedg
    path "*.log", emit: log

    script:
    def on = name_of(sample)+'_'+what
    def fw = on+'.fw.norm.bedg.gz'
    def fr = on+'.re.norm.bedg.gz'
    def ol = 'ucscpeaknormalizebedgraph_'+(what - 'peak_')+'.log'
    // the bedGraph of the reads has the coverage in column 5
    def col = what.startsWith('mapped_') ? 5 : 4
    def sortmem = get_sortmem(task.memory)

    """
    set -o pipefail; export LC_ALL=C; mkdir -p TMP; fwfirst=\$(zcat $bedgf | head -c 1 | tr '\\0\\n' __) || [[ -n \$fwfirst ]]; refirst=\$(zcat $bedgr | head -c 1 | tr '\\0\\n' __) || [[ -n \$refirst ]]; if [[ -n \$fwfirst ]] ;then zcat $bedgf | scale=\$(bc <<< \"scale=6;\$(zcat $bedgf|cut -f$col|perl -wne '{\$x+=\$_;}END{if (\$x == 0){\$x=1} print \$x}')/1000000\") perl -wlane '\$sc=\$ENV{scale};print join(\"\\t\",@F[0..2]),\"\\t\",\$F[$col-1]/\$sc' | sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip > $fw 2> $ol; else gzip < /dev/null > $fw; echo \"File $bedgf empty\" >> $ol; fi && if [[ -n \$refirst ]] ;then zcat $bedgr | scale=\$(bc <<< \"scale=6;\$(zcat $bedgr|cut -f$col|perl -wne '{\$x+=\$_;}END{if (\$x == 0){\$x=1} print \$x}')/1000000\") perl -wlane '\$sc=\$ENV{scale};print join(\"\\t\",@F[0..2]),\"\\t\",\$F[$col-1]/\$sc' | sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip > $fr 2> $ol; else gzip < /dev/null > $fr; echo \"File $bedgr empty\" >> $ol; fi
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
        if (filename.endsWith(".log"))      "LOGS/${SCOMBO}/${sample}/PEAKS/${PEAKSENV}/${filename}"
        else      "TRACKS/PEAKS/${SCOMBO}/${cond_of(sample)}/${filename}"
    }

    input:
    tuple val(sample), val(what), path(bedgf), path(bedgr), path(sizes)

    output:
    tuple val(sample), val(what), path("*.fw.bw"), path("*.re.bw"), emit: bw
    path "*.log", emit: log

    script:
    def on = name_of(sample)+'_'+what
    def fw = on+'.fw.bw'
    def fr = on+'.re.bw'
    def ol = 'peak2ucsc_'+(what - 'peak_')+'.log'

    """
    set -o pipefail; export LC_ALL=C; fwfirst=\$(zcat $bedgf | head -c 1 | tr '\\0\\n' __) || [[ -n \$fwfirst ]]; refirst=\$(zcat $bedgr | head -c 1 | tr '\\0\\n' __) || [[ -n \$refirst ]]; if [[ -n \$fwfirst ]] ;then zcat $bedgf > fw_tmp && bedGraphToBigWig fw_tmp $sizes $fw 2> $ol; else gzip < /dev/null > $fw; echo \"File $bedgf empty\" >> $ol; fi && if [[ -n \$refirst ]] ;then zcat $bedgr > re_tmp && bedGraphToBigWig re_tmp $sizes $fr 2>> $ol; else gzip < /dev/null > $fr; echo \"File $bedgr empty\" >> $ol; fi
    """
}

// One hub for the samples of the run, written by one task: one GenerateTrackDb.py call per sample
// and BAM type in sorted order, as the Snakemake rule. It gets the published bigWig paths and does
// not read the files. The hub shows the peaks and, if there are any, the tracks of the reads.
process GenerateTrack{
    conda "base.yaml"
    container "oras://jfallmann/monsda:"+"base"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.startsWith("TRACKS/PEAKS/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))      filename
    }

    input:
    val tracks

    output:
    path "TRACKS/PEAKS/**.txt", emit: trackdb
    path "TRACKS/PEAKS/**.trackdone", emit: done
    path "LOGS/${SCOMBO}/**/generatetrack_*.log", emit: log

    script:
    def uid = "TRACKS/PEAKS/${SCOMBO}"+SETS.replace(File.separator, "_")
    def opt = "-n Peaks_${PEAKSENV} -s peaks -l TRACKS_peaks_${PEAKSENV} -b TRACKS_${PEAKSENV}"
    def calls = tracks.findAll{ track -> track[1].startsWith('peak_') }.collect{ sample, what ->
        def type = what - 'peak_'
        def bws = ([what] + MAPTRACKS.collect{ tag -> "mapped_${type}${tag}" }).collectMany{ x -> ['fw', 're'].collect{ orient -> "TRACKS/PEAKS/${SCOMBO}/${sample}_${x}.${orient}.bw" } }
        def ol = "LOGS/${SCOMBO}/${sample}/PEAKS/${PEAKSENV}/generatetrack_${type}.log"
        return "mkdir -p \$(dirname ${bws[0]}) \$(dirname $ol) && echo -e \"${bws.take(4).join('\\n')}\"|python3 $BINS/Analysis/GenerateTrackDb.py -i $uid -e 1 -f STDIN -u '' -g $HUBGENOME $opt 2> $ol && touch ${bws.collect{ bw -> bw+'.trackdone' }.join(' ')}"
    }.join(' && ')

    """
    set -o pipefail; mkdir -p LOGS; touch LOGS/MONSDA.log
    $calls
    """
}

// What every caller does with its peaks. 'reads' are the bedGraphs of the reads that get a track
// next to the peaks: (sample, mapped_<type><tag>, forward, reverse), or none
workflow PEAKTRACKS{
    take:
    peaks
    reads
    fa
    fai
    sizes

    main:
    AddSequenceToPeak(peaks.combine(fa).combine(fai))
    if (ANNOPEAK){
        AnnotatePeak(AddSequenceToPeak.out.peak)
    }
    PeakToBedg(peaks.combine(sizes))
    NormalizeBedg(PeakToBedg.out.bedg.map{ sample, type, fw, fr -> tuple(sample, 'peak_'+type, fw, fr) }.mix(reads))
    PeakToTRACKS(NormalizeBedg.out.bedg.combine(sizes))
    GenerateTrack(PeakToTRACKS.out.bw.map{ sample, what, _fw, _fr -> [sample, what] }.toSortedList{ a, b -> a[0] <=> b[0] ?: a[1] <=> b[1] })

    emit:
    trackdb = GenerateTrack.out.trackdb
}
