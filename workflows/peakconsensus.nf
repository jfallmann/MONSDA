// Consensus peak set of the PEAKS step, the Nextflow side of peakconsensus.smk. Included by
// the templates of the MACS tools, which set PEAKSENV and PEAKTYPES and call FindPeaks.
// One set per BAM type from the peaks of the IP samples of all conditions of the
// sub-workflow, see peakconsensus.smk for what is merged and kept.
// The samples, their labels and groups and minreps are resolved by MONSDA.Params when the
// workflow is generated (PEAKCONSENSUS, see nf_peak_consensus in Workflows.py), as
// peakconsensus.smk resolves them when the Snakemake sub-workflow starts. They reach the
// process as the input meta and not through a lookup in its script: a value that is only
// looked up there is no part of the task hash, and a run with -resume would keep the set
// of the old groups or of the old minreps.
// The script is the shell of the rule PeakConsensus: the task puts the staged peak files at
// the paths of the Snakemake rule below its work directory, so the log names the same files.
// Snakemake runs a shell with pipefail, Nextflow does not, hence the set -o pipefail. The
// log of a failed task is not published, it is written to stderr instead, which Nextflow
// shows with the error.

process PeakConsensus{
    conda "base.yaml"
    container "oras://jfallmann/monsda:"+"base"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.startsWith("PEAKS/${SCOMBO}/CONSENSUS/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(type), val(meta), path(peaks, stageAs: 'peaks/?/*')

    output:
    tuple val(type), path("PEAKS/${SCOMBO}/CONSENSUS/consensus_${type}.bed.gz"), path("PEAKS/${SCOMBO}/CONSENSUS/consensus_${type}.saf"), path("PEAKS/${SCOMBO}/CONSENSUS/consensus_${type}.gtf.gz"), path("PEAKS/${SCOMBO}/CONSENSUS/consensus_${type}.boolean.tsv.gz"), emit: consensus
    path "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peakconsensus_${type}.log", emit: log

    script:
    // the peak files of the samples as the rule names them, in the order of the labels
    def pk = meta.samples.collect{ sample -> "PEAKS/${SCOMBO}/${sample}_peak_${type}.bed.gz" }
    def links = peak_stage_links(pk, peaks)
    def pq = shell_quote(pk.join(','))
    def sq = shell_quote(meta.labels.join(','))
    def gq = shell_quote(meta.groups.join(','))
    def minreps = meta.minreps
    // prefix of the four files and log of the Snakemake rule
    def px = "PEAKS/${SCOMBO}/CONSENSUS/consensus_${type}"
    def xq = shell_quote(px)
    def ol = "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peakconsensus_${type}.log"

    """
    set -o pipefail; trap 'rc=\$?; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; mkdir -p \$(dirname ${px}) \$(dirname ${ol}); ${links}python3 ${BINS}/Analysis/PeakConsensus.py --peaks=${pq} --samples=${sq} --groups=${gq} --minreps ${minreps} --prefix ${xq} 2> ${ol}
    """
}

// What MONSDA resolved for the whole run when the workflow was generated, with the
// functions of MONSDA.Params that the Snakemake templates call when they start. The
// parameter 'name' is a JSON object, e.g. PEAKCONSENSUS (nf_peak_consensus in Workflows.py).
// A parameter that is not set is an error, not a run without values.
def peak_run_meta(name){
    def packed = get_always(name)
    if (packed == null){
        throw new Exception("peak_run_meta: parameter '"+name+"' is not set")
    }
    return (packed instanceof Map) ? packed : new groovy.json.JsonSlurperClassic().parseText(packed.toString())
}

// Shell commands that put staged files at the paths a Snakemake rule reads them from,
// below the work directory of the task: one link per path, in the order of the two lists.
// Files of two samples can have the same name, they are staged into numbered directories.
def peak_stage_links(paths, staged){
    def found = (staged instanceof Collection ? staged : [staged]).collect{ entry -> entry.toString() }
    if (paths.size() != found.size()){
        throw new Exception("peak_stage_links: "+found.size()+" staged files for "+paths.size()+" paths: "+paths)
    }
    return [paths, found].transpose().collect{ entry ->
        def target = shell_quote(entry[0])
        return "mkdir -p \"\$(dirname ${target})\"; ln -sfn \"\$PWD\"/${shell_quote(entry[1])} ${target}; "
    }.join('')
}

// Per BAM type the files of all names, in the order of names: keyed holds (type, name,
// file), the result (type, files). There is one result for every type, also for one
// nothing arrives for. A name without file, or a file of a name that is not expected, is
// an error and not a job on fewer files.
def peak_files_by_type(types, keyed, names, what){
    def grouped = keyed.map{ type, name, found -> tuple(type, name.toString(), found) }.groupTuple(by: 0)
    // a type without files leaves the join as (type, true, null)
    return Channel.fromList(types).map{ type -> tuple(type, true) }.join(grouped, remainder: true).map{ row ->
        def type = row[0]
        def got = row.size() > 3 && row[2] != null ? [row[2], row[3]].transpose().collectEntries{ entry -> [(entry[0]): entry[1]] } : [:]
        if ((names as Set) != (got.keySet() as Set)){
            throw new Exception(what+": files of type "+type+" for "+got.keySet().toSorted()+", expected for "+names)
        }
        return tuple(type, names.collect{ name -> got[name] })
    }
}

// Input of PeakConsensus from the output of FindPeaks: (type, samples with labels, groups
// and minreps, peak files) with the peak files of all samples of PEAKCONSENSUS for the BAM
// type, in the order of its samples.
def peak_consensus_inputs(types, peaks){
    def known = peak_run_meta('PEAKCONSENSUS')
    def meta = [samples: known.samples as List, labels: known.labels as List, groups: known.groups as List, minreps: known.minreps as int]
    def keyed = peaks.map{ sample, type, peak -> tuple(type, sample, peak) }
    return peak_files_by_type(types, keyed, meta.samples, 'peak_consensus_inputs').map{ type, beds -> tuple(type, meta, beds) }
}
