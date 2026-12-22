// IDR between the replicates of the PEAKS step, the Nextflow side of peakidr.smk. Included
// by the templates of the MACS tools, which set PEAKIDR, PEAKSENV and PEAKTYPES, call
// FindPeaks and include peakconsensus.nf (peak_run_meta, peak_stage_links and
// peak_files_by_type are defined there). Opt-in with "IDR": true at the top level of
// PEAKS: the processes are part of every generated workflow, the template calls them only
// if PEAKIDR is set.
// The pairs, the type of their peak files and the idr arguments (tool option IDR) are
// resolved by MONSDA.Params when the workflow is generated (PEAKIDRPAIRS, see nf_peak_idr
// in Workflows.py). A pair is named <group>/<a>_vs_<b> as {pair} of the Snakemake rule, its
// result is PEAKS/<combo>/IDR/<group>/<a>_vs_<b>_<type>.idr.txt.gz. What a pair needs
// reaches the process as the input meta and not through a lookup in its script: a value
// that is only looked up there is no part of the task hash, and a run with -resume would
// keep the result of the old arguments.
// The scripts are the shells of the rules PeakIDR and PeakIDRSummary, see peakidr.smk for
// what is skipped and counted: the task puts the staged files at the paths of the Snakemake
// rule below its work directory, so the logs name the same files. Snakemake runs a shell
// with pipefail, Nextflow does not, hence the set -o pipefail. The log of a failed task is
// not published, it is written to stderr instead, which Nextflow shows with the error.
// The plot idr writes with --plot (<result>.idr.txt.png) is no output of the Snakemake
// rule but stays next to the result, it is published here as well.

process PeakIDR{
    conda "idr.yaml"
    container "oras://jfallmann/monsda:"+"idr"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.startsWith("PEAKS/${SCOMBO}/IDR/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(pair), val(type), val(meta), path(peaka, stageAs: 'a/*'), path(peakb, stageAs: 'b/*')

    output:
    tuple val(pair), val(type), path("PEAKS/${SCOMBO}/IDR/${pair}_${type}.idr.txt.gz"), emit: idr
    path "PEAKS/${SCOMBO}/IDR/${pair}_${type}.idr.log", emit: ilog
    path "PEAKS/${SCOMBO}/IDR/${pair}_${type}.idr.txt.png", optional: true, emit: plot
    path "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/IDR/${pair}_${type}.log", emit: log

    script:
    // the published peak files of the two samples as the rule names them
    def pa = "PEAKS/${SCOMBO}/${meta.a}_peak_${type}.bed.gz"
    def pb = "PEAKS/${SCOMBO}/${meta.b}_peak_${type}.bed.gz"
    def links = peak_stage_links([pa, pb], [peaka, peakb])
    // narrowPeak or broadPeak, empty for a pair of one narrow and one broad sample
    def ptype = meta.ptype ?: ''
    def opts = meta.opts ?: ''
    // result, the log idr writes, the result before gzip and the log of the Snakemake rule
    def oz = "PEAKS/${SCOMBO}/IDR/${pair}_${type}.idr.txt.gz"
    def oi = "PEAKS/${SCOMBO}/IDR/${pair}_${type}.idr.log"
    def ot = "PEAKS/${SCOMBO}/IDR/${pair}_${type}.idr.txt"
    def ol = "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/IDR/${pair}_${type}.log"

    """
    set -o pipefail; trap 'rc=\$?; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; mkdir -p \$(dirname ${oz}) \$(dirname ${ol}); ${links}export LC_ALL=C; na=\$(zcat ${pa} | wc -l); nb=\$(zcat ${pb} | wc -l); skip=""; echo "IDR of ${pair}: \$na peaks in ${pa}, \$nb peaks in ${pb}" > ${ol}; if [[ -z "${ptype}" ]]; then skip="one sample has narrow and one has broad peaks"; elif [[ "\$na" -lt 20 || "\$nb" -lt 20 ]]; then skip="fewer than 20 peaks in a sample"; elif idr --samples ${pa} ${pb} --input-file-type ${ptype} --rank signal.value --output-file ${ot} --log-output-file ${oi} ${opts} >> ${ol} 2>&1; then :; elif grep -q "at least 20 peaks" ${ol}; then skip="fewer than 20 peaks left after merging the two samples"; else exit 1; fi; if [[ -n "\$skip" ]]; then echo "IDR skipped for ${pair}: \$skip" | tee -a ${oi} >> ${ol}; : > ${ot}; fi; gzip -c ${ot} > ${oz}
    """
}

// One table per BAM type for MultiQC: a row per pair, in the order of the pairs. Without
// pairs the table has its header only, as in Snakemake.
process PeakIDRSummary{
    conda "base.yaml"
    container "oras://jfallmann/monsda:"+"base"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.startsWith("PEAKS/${SCOMBO}/IDR/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(type), val(pairs), path(idr, stageAs: 'idr/?/*')

    output:
    tuple val(type), path("PEAKS/${SCOMBO}/IDR/idr_${type}_mqc.tsv"), emit: table
    path "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peakidr_${type}.log", emit: log

    script:
    // the results of the pairs as the rule names them, in the order of the pairs
    def results = pairs.collect{ pair -> "PEAKS/${SCOMBO}/IDR/${pair}_${type}.idr.txt.gz" }
    def links = peak_stage_links(results, idr)
    def fl = results.join(' ')
    // table and log of the Snakemake rule
    def ot = "PEAKS/${SCOMBO}/IDR/idr_${type}_mqc.tsv"
    def ol = "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peakidr_${type}.log"

    """
    set -o pipefail; trap 'rc=\$?; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; mkdir -p \$(dirname ${ot}) \$(dirname ${ol}); ${links}export LC_ALL=C; rm -f ${ot}; python3 ${BINS}/Analysis/PeakQCSummary.py idr --type ${type} --out ${ot} 2> ${ol}; for f in ${fl}; do python3 ${BINS}/Analysis/PeakQCSummary.py idr --type ${type} --pair "\$(basename "\$f" _${type}.idr.txt.gz)" --idr "\$f" --out ${ot} 2>> ${ol}; done
    """
}

// Input of PeakIDR from the output of FindPeaks: (name of the pair, type, the two samples
// with file type and idr arguments, peak file of a, peak file of b) for every pair of
// PEAKIDRPAIRS and every BAM type. One sample can be in several pairs, hence combine.
def peak_idr_inputs(types, peaks){
    def pairs = peak_run_meta('PEAKIDRPAIRS').pairs as List
    def bykey = peaks.map{ sample, type, peak -> tuple(sample+' '+type, peak) }
    return Channel.fromList(pairs).flatMap{ entry ->
        return types.collect{ type -> tuple(entry.a+' '+type, entry, type) }
    }.combine(bykey, by: 0).map{ key, entry, type, peaka ->
        tuple(entry.b+' '+type, entry, type, peaka)
    }.combine(bykey, by: 0).map{ key, entry, type, peaka, peakb ->
        tuple(entry.name, type, [a: entry.a, b: entry.b, ptype: entry.ptype ?: '', opts: entry.opts ?: ''], peaka, peakb)
    }
}

// Input of PeakIDRSummary from the output of PeakIDR: (type, names of the pairs, their
// results) per BAM type, in the order of PEAKIDRPAIRS. Without pairs there is one table
// per BAM type from no result.
def peak_idr_tables(types, results){
    def names = (peak_run_meta('PEAKIDRPAIRS').pairs as List).collect{ entry -> entry.name }
    def keyed = results.map{ pair, type, idr -> tuple(type, pair, idr) }
    return peak_files_by_type(types, keyed, names, 'peak_idr_tables').map{ type, found -> tuple(type, names, found) }
}
