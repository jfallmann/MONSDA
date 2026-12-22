// Summary of the peak calls of the PEAKS step, the Nextflow side of peaksummary.smk. Included
// by the templates of the MACS tools, which set PEAKSENV, call FilterPeakBam and FindPeaks
// and include peakconsensus.nf (peak_run_meta and peak_stage_links are defined there).
// Always part of a PEAKS run, with or without CHIPQC.
// One table for the run, PEAKS/<combo>/peak_summary.tsv, one line per IP sample and BAM
// type, see peaksummary.smk for its columns and for what the status says.
// The IP samples, the control FindPeaks gets for each of them, the BAM types and the format
// MACS reads each call in (BAM: the reads are counted, BAMPE: the fragments) are resolved
// by MONSDA.Params when the workflow is generated (PEAKSUMMARY, see nf_peak_summary in
// Workflows.py), as peaksummary.smk resolves them when the Snakemake sub-workflow starts.
// They reach the process as the input meta and not through a lookup in its script: a value
// that is only looked up there is no part of the task hash.
// The script is the shell of the rule PeakSummary: the task puts the staged filtered BAMs,
// their indices and the peak files at the paths of the Snakemake rule below its work
// directory, so the table names the same files. Snakemake runs a shell with pipefail,
// Nextflow does not, hence the set -o pipefail. The log of a failed task is not published,
// it is written to stderr instead, which Nextflow shows with the error; the trap of the
// rule on EXIT (its temporary directory) does both.
// The rule prints a line for every peak call without its control or without fragments on its
// error stream and runs where Snakemake runs (localrules), so the lines are in the output
// of the run. The error stream of a Nextflow task is a file in its work directory: the
// including template hands the lines of the published log to log.warn (peak_summary_lines),
// they are on the console and in the log of the Nextflow run.

process PeakSummary{
    conda "base.yaml"
    container "oras://jfallmann/monsda:"+"base"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename == "PEAKS/${SCOMBO}/peak_summary.tsv")      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(meta), path(bams, stageAs: 'bams/?/*'), path(bais, stageAs: 'bais/?/*'), path(controls, stageAs: 'controls/?/*'), path(controlbais, stageAs: 'controlbais/?/*'), path(peaks, stageAs: 'peaks/?/*')

    output:
    path "PEAKS/${SCOMBO}/peak_summary.tsv", emit: tab
    path "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peaksummary.log", emit: log

    script:
    // PEAKFILTERDIR of peakfilter.smk, params.bamdir of the rule
    def bamdir = "PEAKS/${SCOMBO}/FILTERED"
    // filtered BAMs and peak files of the IP samples as the rule names them: sample by
    // sample, the BAM types of a sample in their order (expand of the rule)
    def ib = meta.samples.collectMany{ sample -> meta.types.collect{ type -> "${bamdir}/${sample}_mapped_${type}.bam" } }
    def pk = meta.samples.collectMany{ sample -> meta.types.collect{ type -> "PEAKS/${SCOMBO}/${sample}_peak_${type}.bed.gz" } }
    // filtered BAMs of the controls, each control once
    def cb = meta.controlbams.collectMany{ sample -> meta.types.collect{ type -> "${bamdir}/${sample}_mapped_${type}.bam" } }
    def links = peak_stage_links(ib, bams)+peak_stage_links(ib.collect{ entry -> entry+'.bai' }, bais)+peak_stage_links(cb, controls)+peak_stage_links(cb.collect{ entry -> entry+'.bai' }, controlbais)+peak_stage_links(pk, peaks)
    def bl = ib.join(' ')
    def pl = pk.join(' ')
    def samples = meta.samples.join(' ')
    // the control of each IP sample in the order of the samples, '-' without one
    def controllist = meta.controls.join(' ')
    def types = meta.types.join(' ')
    // BAM or BAMPE of each peak call, in the order of the BAMs (sample by sample, type by type)
    def formats = meta.formats.join(' ')
    def ot = "PEAKS/${SCOMBO}/peak_summary.tsv"
    def ol = "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peaksummary.log"

    """
    set -o pipefail; trap 'rc=\$?; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; mkdir -p TMP \$(dirname ${ot}) \$(dirname ${ol}); ${links}export LC_ALL=C; rm -f ${ot}; : > ${ol}; tmpd=\$(mktemp -d -p TMP peaksummary.XXXXXX); trap 'rc=\$?; rm -rf "\$tmpd"; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; nreads() { samtools idxstats "\$1" 2>> ${ol} | awk -F '\\t' '{n += \$3 + \$4} END {print n + 0}'; }; nfragments() { samtools view -c -f 3 -F 2956 "\$1" 2>> ${ol}; }; samples=(${samples}); controls=(${controllist}); types=(${types}); formats=(${formats}); bams=(${bl}); peaks=(${pl}); k=0; for i in "\${!samples[@]}"; do for t in "\${types[@]}"; do count=nreads; if [[ "\${formats[\$k]}" == BAMPE ]]; then count=nfragments; fi; c=\${controls[\$i]}; nc=-; if [[ "\$c" != - ]]; then nc=\$(\$count "${bamdir}/\${c}_mapped_\$t.bam"); fi; ni=\$(\$count "\${bams[\$k]}"); printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' "\${samples[\$i]}" "\$t" "\$c" "\$ni" "\$nc" "\${peaks[\$k]}" >> "\$tmpd/rows.tsv"; k=\$((k+1)); done; done; python3 ${BINS}/Analysis/PeakSummary.py table --rows "\$tmpd/rows.tsv" --out ${ot} 2>&1 | tee -a ${ol} >&2
    """
}

// What MONSDA resolved for the summary of the run when the workflow was generated, the
// parameter PEAKSUMMARY (nf_peak_summary in Workflows.py): the IP samples, the control of
// each of them ('-' without one), the controls once, the BAM types and the MACS format of
// each call (BAM or BAMPE, one per sample and BAM type)
def peak_summary_meta(){
    def known = peak_run_meta('PEAKSUMMARY')
    return [samples: known.samples as List, controls: known.controls as List, controlbams: known.controlbams as List, types: known.types as List, formats: known.formats as List]
}

// The files of 'names' out of found (name -> file), in the order of names. A name without
// file is an error and not a job on fewer files.
def peak_summary_pick(found, names, what){
    def missing = names.findAll{ name -> !found.containsKey(name) }
    if (missing){
        throw new Exception("peak_summary_inputs: no "+what+" for "+missing)
    }
    return names.collect{ name -> found[name] }
}

// Input of PeakSummary from the outputs of FilterPeakBam (sample, type, bam, bai) and
// FindPeaks (sample, type, peak file): (samples, controls and types, filtered BAMs of the IP
// samples, their indices, filtered BAMs of the controls, their indices, peak files), every
// list sample by sample and BAM type by BAM type as the rule expands its inputs. The
// channels are collected first, so the task does not depend on the order of arrival.
def peak_summary_inputs(filtered, peaks){
    def meta = peak_summary_meta()
    def ipkeys = meta.samples.collectMany{ sample -> meta.types.collect{ type -> sample+' '+type } }
    def ctlkeys = meta.controlbams.collectMany{ sample -> meta.types.collect{ type -> sample+' '+type } }
    def bams = filtered.map{ sample, type, bam, bai -> [sample+' '+type, [bam, bai]] }.toList().map{ rows -> [rows.collectEntries{ row -> [(row[0]): row[1]] }] }
    def called = peaks.map{ sample, type, peak -> [sample+' '+type, peak] }.toList().map{ rows -> [rows.collectEntries{ row -> [(row[0]): row[1]] }] }
    return bams.combine(called).map{ bybam, bypeak ->
        def ip = peak_summary_pick(bybam, ipkeys, 'filtered BAM')
        def ctl = peak_summary_pick(bybam, ctlkeys, 'filtered BAM of the control')
        return tuple(meta, ip.collect{ entry -> entry[0] }, ip.collect{ entry -> entry[1] }, ctl.collect{ entry -> entry[0] }, ctl.collect{ entry -> entry[1] }, peak_summary_pick(bypeak, ipkeys, 'peak file'))
    }
}

// The lines the rule prints on its error stream, from the published log of the task: one
// for every peak call without its control or without fragments, and what samtools said
def peak_summary_lines(logs){
    return logs.subscribe{ found -> found.readLines().findAll{ line -> line.trim() }.each{ line -> log.warn(line) } }
}
