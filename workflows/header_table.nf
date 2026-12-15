#!/usr/bin/env nextflow

// Header for table based steps (e.g. DAP): same setup as header.nf, but without
// any FASTQ sample channels, these steps read quantified tables.

// NOTE
// ALWAYS COMMENT LINES WITH '//', DO NOT USE MULTI LINE COMMENTS AS THE PARSER WILL NOT IGNORE MIDDLE LINES AND THIS WILL CAUSE CHAOS

nextflow.enable.dsl=2

//define unset Params
def get_always(parameter){
    return params.containsKey(parameter) ? params[parameter] : null
}

//comma separated MONSDA list parameter, 'none' is the empty list
def table_list(value){
    if (value == null) return []
    def txt = value.toString().trim()
    if (txt == '' || txt == 'none') return []
    return txt.split(',').collect{ v -> v.trim() }.findAll{ v -> v != '' }
}

//Params from CL
BINS = get_always('BINS')
THREADS = get_always('MAXTHREAD')
//dummy
dummy = Channel.fromPath("${workflow.workDir}/../LOGS/MONSDA.log")
