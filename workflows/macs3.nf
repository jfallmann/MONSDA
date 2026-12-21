BINS = get_always('BINS')
PEAKSENV = get_always('PEAKSENV')
PEAKSBIN = get_always('PEAKSBIN')
REF = get_always('REFERENCE')
REFDIR = "${workflow.workDir}/../"+get_always('REFDIR')
SETS = get_always('SETS')
IP = get_always('IP')
PREPARAMS = get_always('macs3_params_PREPROCESS') ?: ''
PEAKSPARAMS = get_always('macs3_params_FINDPEAKS') ?: ''
PEAKSAMPLES = get_always('PEAKSAMPLES').split(',') ?: ''

include { UnzipGenome; UnzipGenome_no_us } from "manipulate_genome.nf"

process FindPeaks{
    conda "$PEAKSENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$PEAKSENV"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf(".bed.gz") > 0)      "PEAKS/${SCOMBO}/${CONDITION}/${file(filename).getName()}"                
        else if (filename == ".log")        "LOGS/${SCOMBO}/${CONDITION}/PEAKS/macs3/findpeaks_${file(filename).getName()}.log"
    }

    input:
    path bam

    output:
    path "*_peak*.bed.gz", emit: peak
    path "*.log", emit: log

    script:     
    // bam holds the IP bam, plus the control bam for samples with an input control
    def bams = bam instanceof Collection ? bam.toList() : [bam]
    bf = bams[0]
    bc = bams.size() > 1 ? '-c '+bams[1] : ''
    fn = file(bf).getSimpleName()
    of = fn.replace("_mapped", "_peak")+".bed"
    oz = fn.replace("_mapped", "_peak")+".bed.gz"
    ol = fn.replace("_mapped", "_peak")+".log"
    pe = PEAKSPARAMS.tokenize().contains('--broad') ? 'broadPeak' : 'narrowPeak'
    def sortmem = Math.ceil(task.memory.giga as double) as int 
    // same rule as the Snakemake template: BAMPE for paired data and BAM types that are not unique
    def maptype = fn.contains('_mapped_') ? fn.substring(fn.lastIndexOf('_mapped_')) : fn
    if (PEAKPAIRED == 'paired' && !maptype.contains('unique')){
        mapmode = 'BAMPE'
    }else{
        mapmode = 'BAM'
    }
    
    """      
    set +o pipefail; export LC_ALL=C; if [[ -n \"\$(samtools view $bf | head -c 1 | tr '\\0\\n' __)\" ]] ;then $PEAKSBIN callpeak -t $bf $bc --outdir . -n $of -f $mapmode $PEAKSPARAMS 2> $ol && gzip *_peaks.$pe 2>> $ol && mv -f *_peaks.${pe}.gz $oz 2>> $ol; else gzip < /dev/null > $oz; echo \"File $bf empty\" >> $ol; fi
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
        if (filename.indexOf(".bedg.gz") > 0)      "PEAKS/${SCOMBO}/${CONDITION}/${file(filename).getName()}"                
        else if (filename == ".log")        "LOGS/${SCOMBO}/${CONDITION}/PEAKS/macs3/${file(filename).getName()}_peaktobedgraph.log"
    }

    input:
    path bedf

    output:
    path "*fw.bedg.gz", emit: bedgf
    path "*re.bedg.gz", emit: bedgr
    path "*.log", emit: log

    script: 
    bed = bedf[0]
    sizes = bedf[1]

    fn = file(bed).getSimpleName()
    fw = fn+'.fw.bedg.gz'
    fr = fn+'.re.bedg.gz'
    ol = fn+".log"
    def sortmem = Math.ceil(task.memory.giga as double) as int 

    """
    perl $BINS/Universal/Bed2Bedgraph.pl -f <(zcat $bed) -c $sizes -p peak -x tmp.fw.gz -y tmp.re.gz -a track 2>> $ol && zcat tmp.fw.gz | sort --parallel=${task.cpus} -S $sortmem -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip > $fw 2>> $ol && zcat tmp.re.gz |sort -S $sortmem -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip > $fr 2>> $ol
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
        if (filename.indexOf(".norm.bedg.gz") > 0)      "PEAKS/${SCOMBO}/${CONDITION}/${file(filename).getName()}"                
        else if (filename == ".log")        "LOGS/${SCOMBO}/${CONDITION}/PEAKS/macs3/${file(filename).getName()}_ucscpeaknormalizebedgraph.log"
    }

    input:
    path bedgf
    path bedgr

    output:
    path "*.fw.norm.bedg.gz", emit: bedgf
    path "*.re.norm.bedg.gz", emit: bedgr
    path "*.log", emit: log

    script: 
    fn = file(bedgf).getSimpleName()
    fw = fn+'.fw.norm.bedg.gz'
    fr = fn+'.re.norm.bedg.gz'
    ol = fn+".log"
    def sortmem = Math.ceil(task.memory.giga as double) as int 
    
    """
    export LC_ALL=C; if [[ -n \"\$(zcat $bedgf | head -c 1 | tr \'\\0\\n\' __)\" ]] ;then scale=\$(bc <<< \"scale=6;\$(zcat $bedgf|cut -f4|perl -wne '{\$x+=\$_;}END{if (\$x == 0){\$x=1} print \$x}')/1000000\") perl -wlane '\$sc=\$ENV{scale};print join(\"\\t\",@F[0..\$#F-1]),\"\\t\",\$F[-1]/\$sc' <(zcat $bedgf)| sort -S $sortmem -T TMP -t\$'\\t' -k1,1 -k2,2n |gzip > $fw 2> $ol; else gzip < /dev/null > $fw; echo \"File $bedgf empty\" >> $ol; fi && if [[ -n \"\$(zcat $bedgr | head -c 1 | tr \'\\0\\n\' __)\" ]] ;then scale=\$(bc <<< \"scale=6;\$(zcat $bedgr|cut -f4|perl -wne '{\$x+=\$_;}END{if (\$x == 0){\$x=1} print \$x}')/1000000\") perl -wlane '\$sc=\$ENV{scale};print join(\"\\t\",@F[0..\$#F-1]),\"\\t\",\$F[-1]/\$sc' <(zcat $bedgr)| sort -S $sortmem -T TMP -t\$'\\t' -k1,1 -k2,2n|gzip > $fr 2> $ol; else gzip < /dev/null > $fr; echo \"File $bedgr empty\" >> $ol; fi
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
        if (filename.indexOf(".bw") > 0)      "TRACKS/PEAKS/${SCOMBO}/${CONDITION}/${file(filename).getName()}"                
        else if (filename == ".log")        "LOGS/${SCOMBO}/${CONDITION}/TRACKS/macs3/${file(filename).getName()}_peaktoucsc.log"
    }

    input:
    path bedgf
    path rest
    
    output:
    path "*.fw.bw", emit: bwf
    path "*.re.bw", emit: bwr
    path "*.log", emit: log

    script: 
    bedgr = rest[0]
    sizes = rest[1]
    fn = file(bedgf).getSimpleName()
    fw = fn+'.fw.bw'
    fr = fn+'.re.bw'
    ol = fn+".log"
    
    """
    export LC_ALL=C; if [[ -n \"\$(zcat $bedgf | head -c 1 | tr \'\\0\\n\' __)\" ]] ;then zcat $bedgf > tmp && bedGraphToBigWig tmp $sizes $fw 2> $ol; else gzip < /dev/null > $fw; echo \"File $bedgf empty\" >> $ol; fi && if [[ -n \"\$(zcat $bedgr | head -c 1 | tr \'\\0\\n\' __)\" ]] ;then zcat $bedgr > tmp && bedGraphToBigWig tmp $sizes $fr 2>> $ol; else gzip < /dev/null > $fr; echo \"File $bedgr empty\" >> $ol; fi
    """
}

process GenerateTrack{
    conda "base.yaml"
    container "oras://jfallmann/monsda:"+"base"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf(".txt") > 0)      "TRACKS/PEAKS/${file(filename).getName()}"
        else if (filename == ".log")        "LOGS/${SCOMBO}/${CONDITION}/TRACKS/macs3/${file(filename).getName()}"
    }

    input:
    path bwf
    path bwr

    output:
    path "*.txt", emit: trackdb
    path "*.log", emit: log

    script: 
    uid= SETS.replace(File.separator, "_")
    ol = uid+"_GenerateTrack_peaks.log"
    opt = '-n Peaks_'+"$PEAKSENV"+' -s peaks -l TRACKS_peaks_'+"$PEAKSENV"+' -b TRACKS_'+"$PEAKSENV"
    """
    mkdir -p LOGS;touch LOGS/MONSDA.log; bf=($bwf); br=($bwr); blen=\${#bf[@]}; for i in \"\${!bf[@]}\";do f=\${bf[\$i]}; r=\${br[\$i]}; echo -e \"\$f\\n\$r\"|python3 $BINS/Analysis/GenerateTrackDb.py -i $uid -e 1 -f STDIN -u \"TRACKS/$SETS\" -g $REFDIR $opt 2>> $ol;done
    """
}


workflow PEAKS{ 
    take: collection

    main:
    
    // PEAKSAMPLES entries are "ip" or "ip:control", build (ip bam[, control bam]) items
    def mapdir = "${workflow.workDir}/../MAPPED/${COMBO}/"
    peaksamples_ch = Channel.fromList(PEAKSAMPLES.toList()).flatMap{ entry ->
        def parts = entry.tokenize(':')
        def ipname = parts[0].tokenize('/')[-1]
        def ipfiles = file(mapdir+parts[0]+"_mapped_sorted*.bam")
        return ipfiles.collect{ f ->
            if (parts.size() > 1){
                def suffix = f.getName().substring((ipname+"_mapped_").length())
                return [f, file(mapdir+parts[1]+"_mapped_"+suffix, checkIfExists: true)]
            }
            return [f]
        }
    }
    genomefile = Channel.fromPath(REF)

    UnzipGenome(genomefile)
    FindPeaks(peaksamples_ch)
    PeakToBedg(FindPeaks.out.peak.combine(UnzipGenome.out.chromsize))
    NormalizeBedg(PeakToBedg.out.bedgf.collate(1), PeakToBedg.out.bedgr.collate(1))
    PeakToTRACKS(NormalizeBedg.out.bedgf.collate(1), NormalizeBedg.out.bedgr.collate(1).combine(UnzipGenome.out.chromsize))
    GenerateTrack(PeakToTRACKS.out.bwf.collect(), PeakToTRACKS.out.bwr.collect())

    emit:
    trackdb = GenerateTrack.out.trackdb
}
