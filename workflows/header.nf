#!/usr/bin/env nextflow

// includes
// include {} from "../lib/Collection.groovy" 

// NOTE
// ALWAYS COMMENT LINES WITH '//', DO NOT USE MULTI LINE COMMENTS AS THE PARSER WILL NOT IGNORE MIDDLE LINES AND THIS WILL CAUSE CHAOS

//Version Check
nextflow.enable.dsl=2
//nextflowVersion = '>=20.01.0.5264'

//define unset Params
def get_always(parameter){
    return params.containsKey(parameter) ? params[parameter] : null
}

//Channel element order is arrival order, not read order, so R1/R2 of a collated pair must
//never be taken as [0]/[1] directly. Sorting by file name puts _R1 before _R2 deterministically.
def sort_reads(rds){
    def rdslist = (rds instanceof Collection) ? rds.toList() : [rds]
    return rdslist.toSorted{ a, b -> a.toString().split('/')[-1] <=> b.toString().split('/')[-1] }
}

def reads_for_mode(reads, mode){
    if (mode == 'paired' || !(PAIRED in ['paired', 'singlecell'])) return reads
    return reads.map{ item ->
        def files = (item instanceof Collection) ? item.toList() : [item]
        def read1 = files.find{ read -> file_stem(read) =~ /_R1(_dedup|_trimmed)*$/ }
        if (read1 == null) throw new Exception("reads_for_mode: no R1 found in "+item)
        return read1
    }
}

//The whole name up to the ending: a glob behind it would also match the sample 'x.1' for 'x'
def fastq_patterns(samples, mode){
    return samples.collect{ sample ->
        if (mode == 'paired') return "${workflow.workDir}/../FASTQ/"+sample+"_{R1,R2}.fastq.gz"
        if (PAIRED in ['paired', 'singlecell']) return "${workflow.workDir}/../FASTQ/"+sample+"_R1.fastq.gz"
        return "${workflow.workDir}/../FASTQ/"+sample+".fastq.gz"
    }
}

//Name of a file without its directory and the ending of its format. The simple name Nextflow has
//for a file ends at the first dot, and the name of a sample can have one.
def file_stem(f){
    return f.toString().split('/')[-1].replaceFirst(/\.(fastq|sam|bam|log|junction|fa|fasta|fna|gtf|gff|gff3)(\.b?gz)?$/, '')
}

//The name a trimming tool builds its files from: '_dedup' behind the name of a sample is
//from the extraction of UMIs, without one it belongs to the name
def trim_stem(f){
    return PREDEDUP == 'enabled' ? file_stem(f).replaceFirst(/_dedup$/, '') : file_stem(f)
}

//Name of the sample of a FASTQ file, without the ending of the step that wrote it. A step can read
//only the first of two reads, '_R1' belongs to the name of the sample if the data have one read.
def sample_stem(f, step){
    def name = file_stem(f)
    if (step != '' && name.endsWith(step)) name = name.substring(0, name.size() - step.size())
    return PAIRED in ['paired', 'singlecell'] ? name.replaceFirst(/_R1$/, '') : name
}

//Name of a BAM or count file without the '_mapped_sorted' behind the name of its sample
def unsorted_stem(f){
    return file_stem(f).replaceFirst(/^(.*)_mapped_sorted/, '$1')
}

//build_count_table.py zips the '-r' list positionally with '-c'/'-t'/'-b', so the replicate
//order must always follow the config derived REPS list and must never be taken from the
//order in which staged files arrive on a channel. This rewrites the '-r' list in place with
//the names of the staged files, keeping the configured order, and aborts on any mismatch.
def rep_basename(f){
    return f.toString().split('/')[-1]
}

def rep_key(f){
    return rep_basename(f).replaceFirst(/\.counts\.gz$/, '').replaceFirst(/_dedup$/, '').replaceFirst(/_mapped_sorted(_unique)?$/, '')
}

def rep_args(repsargs, staged){
    def mt = (repsargs =~ /(^|\s)-r\s+(\S+)/)
    if (!mt.find()){
        throw new Exception("rep_args: no '-r' list found in REPS arguments '"+repsargs+"'")
    }
    def have = [:]
    def stagedlist = (staged instanceof Collection) ? staged.toList() : [staged]
    stagedlist.each{ f -> have[rep_key(f)] = rep_basename(f) }
    def ordered = mt.group(2).split(',').collect{ w ->
        def k = rep_key(w.trim())
        if (!have.containsKey(k)){
            throw new Exception("rep_args: no staged count file for replicate '"+w.trim()+"' (key '"+k+"'), staged keys: "+have.keySet())
        }
        return have[k]
    }
    if (ordered.size() != stagedlist.size()){
        throw new Exception("rep_args: "+stagedlist.size()+" staged count files but "+ordered.size()+" replicates in REPS arguments '"+repsargs+"'")
    }
    return repsargs.replaceFirst(/(^|\s)-r\s+\S+/, '$1-r '+ordered.join(','))
}

//Post-processing sub-workflows run once over all conditions, so a sample is identified by
//its key '<condition path>/<sample name>', which is an entry of LONGSAMPLES and what
//Snakemake calls {file}. The key travels through the channels as first tuple element
//(input: tuple val(sample), path(x)) and the publishDir saveAs closure builds the
//Snakemake path from it, e.g. "PEAKS/${SCOMBO}/${sample}_peak_${type}.bed.gz".
//CONDITION is only the first condition there and must not be used in such a template.
def cond_of(sample){
    def parts = sample.toString().tokenize('/')
    return parts.size() > 1 ? parts[0..-2].join('/') : ''
}

def name_of(sample){
    return sample.toString().tokenize('/')[-1]
}

//Files <root>/<sample key><suffix> below the working directory, sorted by name. The suffix
//can be a glob. No existing file is an error, not a silently empty channel.
def sample_files(root, sample, suffix){
    def pattern = "${workflow.workDir}/../${root}/${sample}${suffix}"
    def found = files(pattern).findAll{ f -> f.exists() }
    if (!found){
        throw new Exception("sample_files: no file found for sample '"+sample+"' with '"+pattern+"'")
    }
    return found.toSorted{ a, b -> a.toString() <=> b.toString() }
}

//Channel of tuple(sample key, list of files) for all samples of the step
def sample_inputs(root, suffix, samples = null){
    def keys = (samples == null ? LONGSAMPLES : samples) as List
    return Channel.fromList(keys).map{ sample -> tuple(sample, sample_files(root, sample, suffix)) }
}

//Tool options of the condition of a sample, as tool_params(wildcards.file, ...) in Snakemake.
//'<tool>_condparams' is a JSON map of condition path to OPTIONS, written for the tools in
//NF_CONDPARAMS_TOOLS (Workflows.py). Without it the options '<tool>_params_<key>' of the
//first condition are used for all samples.
def sample_params(tool, key, sample){
    def packed = get_always(tool+'_condparams')
    if (packed == null){
        return get_always(tool+'_params_'+key) ?: ''
    }
    def bycond = (packed instanceof Map) ? packed : new groovy.json.JsonSlurperClassic().parseText(packed.toString())
    def cond = cond_of(sample)
    if (!bycond.containsKey(cond)){
        throw new Exception("sample_params: no "+tool+" options for condition '"+cond+"' of sample '"+sample+"', known: "+bycond.keySet())
    }
    return bycond[cond][key] ?: ''
}

//What MONSDA resolved for a sample when the workflow was generated, with the functions of
//MONSDA.Params that the Snakemake rules call per sample (wildcards.file). The parameter
//'name' is a JSON map of sample key to values, e.g. PEAKBAMS (nf_peak_bams in Workflows.py).
//A sample without an entry is an error, not a sample without values.
def sample_meta(name, sample){
    def packed = get_always(name)
    if (packed == null){
        throw new Exception("sample_meta: parameter '"+name+"' is not set, needed for sample '"+sample+"'")
    }
    def bysample = (packed instanceof Map) ? packed : new groovy.json.JsonSlurperClassic().parseText(packed.toString())
    if (!bysample.containsKey(sample.toString())){
        throw new Exception("sample_meta: no entry for sample '"+sample+"' in "+name+", known: "+bysample.keySet())
    }
    return bysample[sample.toString()]
}

//A string as one word for the shell, as {params.x:q} in a Snakemake shell
def shell_quote(text){
    return "'"+text.toString().replace("'", "'\"'\"'")+"'"
}

//Memory in GB for the sort calls of a task, as get_sortmem of header.smk: 2 GB are kept back for
//the other commands, 4 GB for a run that sets no memory. 'sorts' of them run at the same time.
def get_sortmem(memory, sorts = 1){
    def giga = memory ? Math.max((memory.toGiga() as int) - 2, 1) : 4
    return Math.max(giga.intdiv(sorts), 1)
}

//Params from CL
REFERENCE = "${workflow.workDir}/../"+get_always('REFERENCE')
REFDIR = "${workflow.workDir}/../"+get_always('REFDIR')
BINS = get_always('BINS')
THREADS = get_always('MAXTHREAD')
PAIRED = get_always('PAIRED') ?: null
RUNDEDUP = get_always('RUNDEDUP') ?: null
PREDEDUP = get_always('PREDEDUP') ?: null
STRANDED = get_always('STRANDED') ?: null
// Per-step pairedness/strandedness, default to the global values above and
// overridden by the workflow-specific MONSDA config key SEQUENCING, e.g. a
// quantseq MAPPING step can run 'single' while TRIMMING/DEDUP still see the
// global 'paired' mode needed for UMI extraction from read2.
QCPAIRED = get_always('QCPAIRED') ?: PAIRED
QCSTRANDED = params.containsKey('QCSTRANDED') ? get_always('QCSTRANDED') : STRANDED
TRIMMINGPAIRED = get_always('TRIMMINGPAIRED') ?: PAIRED
TRIMMINGSTRANDED = params.containsKey('TRIMMINGSTRANDED') ? get_always('TRIMMINGSTRANDED') : STRANDED
DEDUPPAIRED = get_always('DEDUPPAIRED') ?: PAIRED
DEDUPSTRANDED = params.containsKey('DEDUPSTRANDED') ? get_always('DEDUPSTRANDED') : STRANDED
MAPPINGPAIRED = get_always('MAPPINGPAIRED') ?: PAIRED
MAPPINGSTRANDED = get_always('MAPPINGSTRANDED') ?: STRANDED
PEAKPAIRED = get_always('PEAKPAIRED') ?: MAPPINGPAIRED
PEAKSTRANDED = get_always('PEAKSTRANDED') ?: MAPPINGSTRANDED
TRACKSPAIRED = get_always('TRACKSPAIRED') ?: MAPPINGPAIRED
TRACKSSTRANDED = get_always('TRACKSSTRANDED') ?: MAPPINGSTRANDED
COUNTINGPAIRED = get_always('COUNTINGPAIRED') ?: MAPPINGPAIRED
COUNTINGSTRANDED = get_always('COUNTINGSTRANDED') ?: MAPPINGSTRANDED
CIRCSPAIRED = get_always('CIRCSPAIRED') ?: MAPPINGPAIRED
CIRCSSTRANDED = get_always('CIRCSSTRANDED') ?: MAPPINGSTRANDED
FUSIONSPAIRED = get_always('FUSIONSPAIRED') ?: MAPPINGPAIRED
FUSIONSSTRANDED = get_always('FUSIONSSTRANDED') ?: MAPPINGSTRANDED
DEPAIRED = get_always('DEPAIRED') ?: MAPPINGPAIRED
DESTRANDED = get_always('DESTRANDED') ?: MAPPINGSTRANDED
DEUPAIRED = get_always('DEUPAIRED') ?: MAPPINGPAIRED
DEUSTRANDED = get_always('DEUSTRANDED') ?: MAPPINGSTRANDED
DASPAIRED = get_always('DASPAIRED') ?: MAPPINGPAIRED
DASSTRANDED = get_always('DASSTRANDED') ?: MAPPINGSTRANDED
// DTU's default salmon path quantifies directly from TRIMMED_FASTQ, independent
// of the MAPPING step, so it falls back to the global layout, not MAPPING's
DTUPAIRED = get_always('DTUPAIRED') ?: PAIRED
DTUSTRANDED = get_always('DTUSTRANDED') ?: STRANDED
IP = get_always('IP') ?: null
CONDITION = get_always('CONDITION') ?: null
COMBO = get_always('COMBO') ?: ''
SCOMBO = get_always('SCOMBO') ?: ''
SAMPLES = get_always('SAMPLES').split(',') ?: null
LONGSAMPLES = get_always('LONGSAMPLES').split(',') ?: null
SHORTSAMPLES = get_always('SHORTSAMPLES').split(',') ?: null
SETS = get_always('SETS') ?: null
//dummy
dummy = Channel.fromPath("${workflow.workDir}/../LOGS/MONSDA.log")

//SAMPLE CHANNELS
RSAMPLES = fastq_patterns(SAMPLES, PAIRED == 'singlecell' ? 'paired' : PAIRED)
samples_ch = Channel.fromPath(RSAMPLES)