// Filtered BAMs of the PEAKS step, the Nextflow side of peakfilter.smk. Included by the
// templates of the MACS tools, which set PEAKSENV, PEAKSAMPLES and PEAKTYPES.
// One BAM per sample and BAM type: for every IP and for every control, also for the control
// taken from a condition that is skipped for the tool.
// FILTER (tool option), BLACKLIST (condition level before step level) and the read layout
// are resolved per sample by MONSDA.Params when the workflow is generated (PEAKBAMS, see
// nf_peak_bams in Workflows.py). They reach the process as the input meta and not through a
// lookup in its script: a value that is only looked up there is no part of the task hash,
// and a run with -resume would keep the BAMs of the old FILTER.
// The script is the shell of the rule FilterPeakBam: the task works on the paths of the
// Snakemake rule below its work directory, so the log names the same files and the link
// written without FILTER and BLACKLIST is the same relative link. Publishing it (a hard
// link of the link) gives PEAKS/<combo>/FILTERED/<file> -> ../MAPPED/<file> as in Snakemake.
// Snakemake runs a shell with pipefail, Nextflow does not, hence the set -o pipefail.

process FilterPeakBam{
    conda "bedtools.yaml"
    container "oras://jfallmann/monsda:"+"bedtools"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.startsWith("PEAKS/${SCOMBO}/FILTERED/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(sample), val(type), val(meta), path(bam, stageAs: 'mapped/*'), path(bai, stageAs: 'mapped/*'), path(blacklist, stageAs: 'blacklist/*')

    output:
    tuple val(sample), val(type), path("PEAKS/${SCOMBO}/FILTERED/${sample}_mapped_${type}.bam"), path("PEAKS/${SCOMBO}/FILTERED/${sample}_mapped_${type}.bam.bai"), emit: bam
    path "LOGS/${SCOMBO}/${sample}/PEAKS/${PEAKSENV}/filterpeakbam_${type}.log", emit: log

    script:
    // arguments of samtools view, once as they are and once as one word for the log
    def pf = meta.filter ?: ''
    def fq = shell_quote(pf)
    // the blacklist as the config names it (log, messages) and the staged file
    def bl = meta.blacklist ?: ''
    def blf = bl ? blacklist.toString() : ''
    def layout = meta.layout ?: ''
    // input, output and log of the Snakemake rule
    def mb = "MAPPED/${COMBO}/${sample}_mapped_${type}.bam"
    def ob = "PEAKS/${SCOMBO}/FILTERED/${sample}_mapped_${type}.bam"
    def oi = ob+'.bai'
    def ol = "LOGS/${SCOMBO}/${sample}/PEAKS/${PEAKSENV}/filterpeakbam_${type}.log"
    // from the directory of the filtered BAM to the mapped one, params.link of the rule
    def link = '../' * (ob.tokenize('/').size() - 1) + mb
    def lnbai = bai ? "ln -sfn \"\$PWD/${bai}\" ${mb}.bai; " : ''

    """
    set -o pipefail; mkdir -p TMP \$(dirname ${mb}) \$(dirname ${ob}) \$(dirname ${ol}); ln -sfn "\$PWD/${bam}" ${mb}; ${lnbai}export LC_ALL=C; pfilter=${fq}; if [[ -z "\$pfilter" && -z "${bl}" ]]; then echo "no FILTER and no BLACKLIST, linking ${mb}" > ${ol}; ln -sfn ${link} ${ob}; if [[ -e ${mb}.bai ]]; then ln -sfn ${link}.bai ${oi}; else samtools index ${ob} 2>> ${ol}; fi; else echo "filtering ${mb}, FILTER: \$pfilter, BLACKLIST: ${bl}" > ${ol}; tmpd=\$(mktemp -d -p TMP filterpeakbam.XXXXXX); trap 'rm -rf "\$tmpd"' EXIT; if [[ -n "${bl}" ]]; then chroms=\$(samtools view -H ${mb} | grep '^@SQ' | tr '\\t' '\\n' | grep '^SN:' | cut -c4- || true); gzip -cdf ${blf} | awk '{l = tolower(\$0)} !/^[[:space:]]*\$/ && !/^[#>!]/ && l !~ /^(track|browser|visibility)/ && l !~ /^chrom[[:space:]]/' > "\$tmpd/blacklist.bed"; blchroms=\$(cut -f 1 "\$tmpd/blacklist.bed" | sort -u); if [[ -z "\$blchroms" ]]; then echo "ERROR: blacklist ${bl} holds no interval" | tee -a ${ol} >&2; exit 1; fi; hit=\$(grep -c -x -F -f <(printf '%s\\n' "\$chroms") <<< "\$blchroms" || true); if [[ "\$hit" -lt 1 ]]; then echo "ERROR: no blacklist chromosome found in BAM header" | tee -a ${ol} >&2; exit 1; fi; miss=\$(grep -v -x -F -f <(printf '%s\\n' "\$chroms") <<< "\$blchroms" | tr '\\n' ' ' || true); if [[ -n "\$miss" ]]; then echo "WARNING: blacklist chromosomes that are not in the BAM header, nothing is removed for them: \$miss" | tee -a ${ol} >&2; fi; samtools view -b ${pf} ${mb} 2>> ${ol} | bedtools intersect -v -abam stdin -b "\$tmpd/blacklist.bed" > ${ob} 2>> ${ol}; else samtools view -b ${pf} ${mb} > ${ob} 2>> ${ol}; fi; if ! samtools quickcheck ${ob} 2>> ${ol}; then echo "ERROR: no valid BAM after filtering ${mb}, FILTER has to select reads and must not change what samtools view writes" | tee -a ${ol} >&2; exit 1; fi; if [[ "${layout}" == paired ]]; then samtools view ${ob} 2>> ${ol} | awk -F '\\t' -v OFS='\\t' '{print \$1, \$2, \$3, \$4, \$7, \$8, \$9, NR}' | sort -T "\$tmpd" -t "\$(printf '\\t')" -k1,1 | awk -f "${BINS}/Shells/PairedBamMates.awk" 2>> ${ol} | sort -T "\$tmpd" -n > "\$tmpd/drop.txt"; if [[ -s "\$tmpd/drop.txt" ]]; then samtools view -h ${ob} 2>> ${ol} | awk -v drop="\$tmpd/drop.txt" 'BEGIN {if ((getline skip < drop) < 1) skip = 0} /^@/ {print; next} {i++; if (i == skip) {if ((getline skip < drop) < 1) skip = 0; next} print}' | samtools view -b - > "\$tmpd/pairs.bam" 2>> ${ol}; mv "\$tmpd/pairs.bam" ${ob}; fi; echo "paired-end: alignments removed because their mate alignment is not in the filtered BAM: \$(wc -l < "\$tmpd/drop.txt")" >> ${ol}; fi; samtools index ${ob} 2>> ${ol}; fi
    """
}

// Input of FilterPeakBam for the samples of PEAKSAMPLES (entries "ip" or "ip:control", sample
// keys): (sample key, type, FILTER, BLACKLIST and layout of the sample, mapped BAM, its index
// or nothing, blacklist or nothing) for every IP and every control, each once. A blacklist
// that does not exist is an error.
def peak_filter_inputs(entries, types){
    def mapdir = "MAPPED/${COMBO}"
    def keys = entries.collect{ entry -> entry.tokenize(':') }.flatten().unique()
    return Channel.fromList(keys).map{ sample ->
        def known = sample_meta('PEAKBAMS', sample)
        def meta = [filter: known.filter ?: '', blacklist: known.blacklist ?: '', layout: known.layout ?: '']
        def bl = meta.blacklist
        def blacklist = bl ? file(bl.startsWith('/') ? bl : "${workflow.workDir}/../${bl}", checkIfExists: true) : []
        return types.collect{ type ->
            def bam = sample_files(mapdir, sample, "_mapped_"+type+".bam")[0]
            def bai = file(bam.toString()+'.bai')
            return tuple(sample, type, meta, bam, bai.exists() ? bai : [], blacklist)
        }
    }.flatMap{ found -> found }
}

// Input of FindPeaks from the output of FilterPeakBam: (ip key, type, filtered BAM of the IP,
// key of its control or '', filtered BAM of the control or nothing). One control can
// belong to several IPs, hence combine and not join.
def peak_call_inputs(entries, types, filtered){
    def bykey = filtered.map{ sample, type, bam, bai -> tuple(sample+' '+type, bam) }
    def calls = Channel.fromList(entries.collect{ entry -> entry.tokenize(':') }).flatMap{ parts ->
        return types.collect{ type -> tuple(parts[0]+' '+type, parts[0], type, parts.size() > 1 ? parts[1] : '') }
    }.combine(bykey, by: 0)
    def alone = calls.filter{ call -> !call[3] }.map{ key, sample, type, control, bam -> tuple(sample, type, bam, '', []) }
    def paired = calls.filter{ call -> call[3] }.map{ key, sample, type, control, bam ->
        tuple(control+' '+type, sample, type, control, bam)
    }.combine(bykey, by: 0).map{ key, sample, type, control, bam, controlbam -> tuple(sample, type, bam, control, controlbam) }
    return alone.mix(paired)
}
