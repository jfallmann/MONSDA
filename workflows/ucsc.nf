BINS = get_always('BINS')
TRACKSENV = get_always('TRACKSENV')
TRACKSBIN = get_always('TRACKSBIN')
REF = get_always('REFERENCE')
REFDIR = "${workflow.workDir}/../"+get_always('REFDIR')
// relative, as GenerateTrack of ucsc.smk writes it to the hub files (REFDIR of header.smk)
HUBGENOME = get_always('REFDIR')
SETS = get_always('SETS')
// The hub of the run as MONSDA.Params resolved it when the workflow was generated
// (track_hub_uid and track_hub_options, uid and options of GenerateTrack of ucsc.smk): the
// prefix of the hub files below TRACKS, and for an analysis set the name and the labels of
// its hub. The options of the tool come after them and win.
TRACKSHUB = get_always('TRACKSHUB')
TRACKSHUBOPTS = get_always('TRACKSHUBOPTS') ?: ''
// BAM types of the Snakemake template
TRACKTYPES = RUNDEDUP == 'enabled' ? ['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup'] : ['sorted', 'sorted_unique']

// What GenerateTrack of ucsc.smk resolves per sample, resolved by MONSDA.Params when the
// workflow was generated (TRACKMETA, a JSON map of sample key to values): 'options', the
// tool options of the condition of the sample for GenerateTrackDb.py (track_options), and
// 'done', the ending of the file that marks its tracks as listed in the hub of this run
// (track_done_flag: 'trackdone', and 'set-<name>.trackdone' for a sample that several
// analysis sets share)
def track_meta(sample){
    return sample_meta('TRACKMETA', sample)
}

// The tracks of a sample that several analysis sets share are built once: a run that finds
// both bigWigs published and not older than the BAM lists them in its hub as they are, like
// the Snakemake run of a second set that finds them up to date. The samples of the set
// itself are always processed by its own run.
def track_built(sample, type, bam){
    if (track_meta(sample).done == 'trackdone'){
        return false
    }
    return ['fw', 're'].every{ orient ->
        def bw = file("${workflow.workDir}/../TRACKS/${COMBO}/${sample}_mapped_${type}.${orient}.bw")
        bw.exists() && bw.lastModified() >= bam.lastModified()
    }
}

TRACKBIN = 'ucsc'
TRACKENV = 'ucsc'

include { UnzipGenome; UnzipGenome_no_us } from "manipulate_genome.nf"

// Memory of the sort calls (sortmem): the memory of the task if the run sets one
// (process.memory of a Nextflow config), else 4 GB, the value get_sortmem of header.smk
// gives a rule without a memory resource. A run needs no process.memory for this template.
// All per sample processes carry the sample key '<condition path>/<sample>' and the BAM
// type, the publish paths are the ones of the Snakemake template with
// {scombo} = {combo} = ${COMBO} (ucsc.smk writes below the combination of the mapping,
// without the tool directory), {file} = ${sample} and {type} = ${type}.

process BamToBed{
    conda "bedtools.yaml"
    container "oras://jfallmann/monsda:"+"bedtools"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".bed.gz"))      "BED/${COMBO}/${sample}_mapped_${type}.bed.gz"
        else if (filename.endsWith(".log"))        "LOGS/${COMBO}/${sample}/TRACKS/ucsc/bam2bed_${type}.log"
    }

    input:
    tuple val(sample), val(type), path(bam)

    output:
    tuple val(sample), val(type), path("*.bed.gz"), emit: bed
    path "*.log", emit: log

    script:
    def fo = name_of(sample)+'_mapped_'+type+'.bed.gz'
    def ol = 'bam2bed_'+type+'.log'
    def sortmem = task.memory ? (Math.ceil(task.memory.giga as double) as int) : 4

    if (TRACKSSTRANDED == 'rf' || TRACKSSTRANDED == 'ISR'){
        def flip = TRACKSPAIRED == 'paired' ? 'if(\$F[3]=~/\\/1\$/)' : 'if(1)'
        """
        bedtools bamtobed -split -i $bam | sed 's/ /_/g' | perl -wl -a -F'\\t' -n -e '\$F[0] =~ s/\\s/_/g;$flip{{if (\$F[5] eq \"+\"){{\$F[5] = \"-\"}}elsif (\$F[5] eq \"-\"){{\$F[5] = \"+\"}}}} print join(\"\\t\",@F[0..\$#F])' | sort --parallel=${task.cpus} -S ${sortmem}G -T . -t\$'\\t' -k1,1 -k2,2n |gzip > $fo 2> $ol
        """
    }else{
        """
        bedtools bamtobed -split -i $bam | sed 's/ /_/g' | perl -wl -a -F'\\t' -n -e '\$F[0] =~ s/\\s/_/g;if(\$F[3]=~/\\/2\$/){{if (\$F[5] eq \"+\"){{\$F[5] = \"-\"}}elsif(\$F[5] eq \"-\"){{\$F[5] = \"+\"}}}} print join(\"\\t\",@F[0..\$#F])' | sort --parallel=${task.cpus} -S ${sortmem}G -T . -t\$'\\t' -k1,1 -k2,2n |gzip > $fo 2> $ol
        """
    }
}


process BedToBedg{
    conda "bedtools.yaml"
    container "oras://jfallmann/monsda:"+"bedtools"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".fw.bedg.gz"))      "TRACKS/${COMBO}/${sample}_mapped_${type}.fw.bedg.gz"
        else if (filename.endsWith(".re.bedg.gz"))      "TRACKS/${COMBO}/${sample}_mapped_${type}.re.bedg.gz"
        else if (filename.endsWith(".log"))        "LOGS/${COMBO}/${sample}/TRACKS/ucsc/${type}_ucscbedtobedgraph.log"
    }

    input:
    tuple val(sample), val(type), path(bed), path(sizes)

    output:
    tuple val(sample), val(type), path(bed), path("*.fw.bedg.gz"), path("*.re.bedg.gz"), emit: bedg
    path "*.log", emit: log

    script:
    def on = name_of(sample)+'_mapped_'+type
    def fw = on+'.fw.bedg.gz'
    def fr = on+'.re.bedg.gz'
    def ol = type+'_ucscbedtobedgraph.log'
    def sortmem = task.memory ? (Math.ceil(task.memory.giga as double) as int) : 4

    """
    export LC_ALL=C; export LC_COLLATE=C; bedtools genomecov -i $bed -bg -split -strand + -g $sizes | sort --parallel=${task.cpus} -S ${sortmem}G -T . -t\$'\\t' -k1,1 -k2,2n |gzip > $fw 2> $ol && bedtools genomecov -i $bed -bg -split -strand - -g $sizes |sort -S ${sortmem}G -T . -t\$'\\t' -k1,1 -k2,2n |gzip > $fr 2>> $ol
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
        if (filename.endsWith(".fw.norm.bedg.gz"))      "TRACKS/${COMBO}/${sample}_mapped_${type}.fw.norm.bedg.gz"
        else if (filename.endsWith(".re.norm.bedg.gz"))      "TRACKS/${COMBO}/${sample}_mapped_${type}.re.norm.bedg.gz"
        else if (filename.endsWith(".log"))        "LOGS/${COMBO}/${sample}/TRACKS/ucsc/${type}_ucscnormalizebedgraph.log"
    }

    input:
    tuple val(sample), val(type), path(bedf), path(bedgf), path(bedgr)

    output:
    tuple val(sample), val(type), path("*.fw.norm.bedg.gz"), path("*.re.norm.bedg.gz"), emit: bedg
    path "*.log", emit: log

    script:
    def on = name_of(sample)+'_mapped_'+type
    def fw = on+'.fw.norm.bedg.gz'
    def fr = on+'.re.norm.bedg.gz'
    def ol = type+'_ucscnormalizebedgraph.log'
    def sortmem = task.memory ? (Math.ceil(task.memory.giga as double) as int) : 4

    """
    export LC_ALL=C; n=\$(zcat $bedf|cut -f4|sed 's/\\/[12]\$//'|sort -S ${sortmem}G -T . -u|wc -l); if [[ \$n -eq 0 ]]; then n=1; fi; export scale=\$(bc <<< \"scale=6;\$n/1000000\"); if [[ -n \"\$(zcat $bedgf | head -c 1 | tr \'\\0\\n\' __)\" ]] ;then perl -wlane '\$sc=\$ENV{scale};print join(\"\\t\",@F[0..\$#F-1]),\"\\t\",\$F[-1]/\$sc' <(zcat $bedgf)| sort -S ${sortmem}G -T . -t\$'\\t' -k1,1 -k2,2n |gzip > $fw 2> $ol; else gzip < /dev/null > $fw; echo \"File $bedgf empty\" >> $ol; fi && if [[ -n \"\$(zcat $bedgr | head -c 1 | tr \'\\0\\n\' __)\" ]] ;then perl -wlane '\$sc=\$ENV{scale};print join(\"\\t\",@F[0..\$#F-1]),\"\\t\",\$F[-1]/\$sc' <(zcat $bedgr)| sort -S ${sortmem}G -T . -t\$'\\t' -k1,1 -k2,2n|gzip > $fr 2> $ol; else gzip < /dev/null > $fr; echo \"File $bedgr empty\" >> $ol; fi
    """
}

process BedgToTRACKS{
    conda "ucsc.yaml"
    container "oras://jfallmann/monsda:"+"ucsc"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".fw.bw"))      "TRACKS/${COMBO}/${sample}_mapped_${type}.fw.bw"
        else if (filename.endsWith(".re.bw"))      "TRACKS/${COMBO}/${sample}_mapped_${type}.re.bw"
        else if (filename.endsWith(".log"))        "LOGS/${COMBO}/${sample}/TRACKS/ucsc/${type}_bedgtoucsc.log"
    }

    input:
    tuple val(sample), val(type), path(bedgf), path(bedgr), path(sizes)

    output:
    tuple val(sample), val(type), path("*.fw.bw"), path("*.re.bw"), emit: bw
    path "*.log", emit: log

    script:
    def on = name_of(sample)+'_mapped_'+type
    def fw = on+'.fw.bw'
    def fr = on+'.re.bw'
    def ol = type+'_bedgtoucsc.log'

    """
    export LC_ALL=C; if [[ -n \"\$(zcat $bedgf | head -c 1 | tr \'\\0\\n\' __)\" ]] ;then zcat $bedgf > tmp && bedGraphToBigWig tmp $sizes $fw 2> $ol; else awk 'NR==1{print \$1\"\\t0\\t1\\t0\"}' $sizes > tmp && bedGraphToBigWig tmp $sizes $fw 2> $ol; echo \"File $bedgf empty\" >> $ol; fi && if [[ -n \"\$(zcat $bedgr | head -c 1 | tr \'\\0\\n\' __)\" ]] ;then zcat $bedgr > tmp && bedGraphToBigWig tmp $sizes $fr 2>> $ol; else awk 'NR==1{print \$1\"\\t0\\t1\\t0\"}' $sizes > tmp && bedGraphToBigWig tmp $sizes $fr 2>> $ol; echo \"File $bedgr empty\" >> $ol; fi
    """
}

// The hub of the run, TRACKS/<uid>{trackdb,genomes,hub}.txt. One task with the call of
// GenerateTrack of ucsc.smk per sample and BAM type (GenerateTrackDb.py appends to the
// trackDb), in the order of samples and types: the paths of the published bigWigs relative
// to the run directory, -u '', the genome as Snakemake names it, and the options of the
// condition of the sample. Every call writes the file that marks its tracks as listed and
// its log as the Snakemake rule does, for a sample that several analysis sets share with the
// names of GenerateSharedTrack.
process GenerateTrack{
    conda "base.yaml"
    container "oras://jfallmann/monsda:"+"base"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.startsWith("TRACKS/"))      filename
        else if (filename.startsWith("LOGS/${COMBO}/"))        filename
    }

    input:
    val tracks

    output:
    path "TRACKS/*.txt", emit: trackdb
    path "TRACKS/${COMBO}/**.trackdone", emit: done
    path "LOGS/${COMBO}/**/track_*.log", emit: log

    script:
    def uid = "TRACKS/" + (TRACKSHUB ?: SETS.replace(File.separator, "_"))
    def calls = tracks.collect{ track ->
        def sample = track[0]
        def type = track[1]
        def meta = track_meta(sample)
        def fw = "TRACKS/${COMBO}/${sample}_mapped_${type}.fw.bw"
        def fr = "TRACKS/${COMBO}/${sample}_mapped_${type}.re.bw"
        def tag = meta.done == 'trackdone' ? '' : '.'+meta.done.replace('.trackdone', '')
        def ol = "LOGS/${COMBO}/${sample}/TRACKS/ucsc/track_${type}${tag}.log"
        return "mkdir -p \$(dirname $fw) \$(dirname $ol) && echo -e \"${fw}\\n${fr}\"|python3 $BINS/Analysis/GenerateTrackDb.py -i $uid -e 1 -f STDIN -u '' -g $HUBGENOME $TRACKSHUBOPTS ${meta.options} && touch ${fw}.${meta.done} && touch ${fr}.${meta.done} 2> $ol"
    }.join(' && ')

    """
    mkdir -p LOGS; touch LOGS/MONSDA.log
    $calls
    """
}

workflow TRACKS{
    take: collection

    main:

    genomefile = Channel.fromPath(REF)
    UnzipGenome(genomefile)

    // MAPPED/<combination>/<sample>_mapped_<type>.bam of every sample and BAM type of the
    // run, a missing BAM is an error. Tracks that another analysis set has built already
    // are only listed in the hub (track_built).
    tracks_ch = Channel.fromList(LONGSAMPLES as List).combine(Channel.fromList(TRACKTYPES)).map{ sample, type ->
        tuple(sample, type, sample_files("MAPPED/${COMBO}", sample, "_mapped_${type}.bam")[0])
    }.branch{ sample, type, bam ->
        listed: track_built(sample, type, bam)
        build: true
    }

    BamToBed(tracks_ch.build)
    BedToBedg(BamToBed.out.bed.combine(UnzipGenome.out.chromsize))
    NormalizeBedg(BedToBedg.out.bedg)
    BedgToTRACKS(NormalizeBedg.out.bedg.combine(UnzipGenome.out.chromsize))
    GenerateTrack(BedgToTRACKS.out.bw.map{ sample, type, _fw, _fr -> [sample, type] }.mix(tracks_ch.listed.map{ sample, type, _bam -> [sample, type] }).toSortedList{ a, b -> a[0] <=> b[0] ?: a[1] <=> b[1] })

    emit:
    trackdb = GenerateTrack.out.trackdb
}
