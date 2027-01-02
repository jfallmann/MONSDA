#!/usr/bin/env nextflow
nextflow.enable.dsl=2
def get_always(parameter){
    return params.containsKey(parameter) ? params[parameter] : null
}
params.gREFERENCE = "${workflow.workDir}/../"+get_always('REFERENCE')
params.gREFDIR = "${workflow.workDir}/../"+get_always('REFDIR')
params.gBINS = get_always('BINS')
params.gTHREADS = get_always('MAXTHREAD')
params.gPAIRED = get_always('PAIRED') ?: null
params.gRUNDEDUP = get_always('RUNDEDUP') ?: null
params.gPREDEDUP = get_always('PREDEDUP') ?: null
params.gSTRANDED = get_always('STRANDED') ?: null
params.gQCPAIRED = get_always('QCPAIRED') ?: params.gPAIRED
params.gQCSTRANDED = params.containsKey('QCSTRANDED') ? get_always('QCSTRANDED') : params.gSTRANDED
params.gTRIMMINGPAIRED = get_always('TRIMMINGPAIRED') ?: params.gPAIRED
params.gTRIMMINGSTRANDED = params.containsKey('TRIMMINGSTRANDED') ? get_always('TRIMMINGSTRANDED') : params.gSTRANDED
params.gDEDUPPAIRED = get_always('DEDUPPAIRED') ?: params.gPAIRED
params.gDEDUPSTRANDED = params.containsKey('DEDUPSTRANDED') ? get_always('DEDUPSTRANDED') : params.gSTRANDED
params.gMAPPINGPAIRED = get_always('MAPPINGPAIRED') ?: params.gPAIRED
params.gMAPPINGSTRANDED = get_always('MAPPINGSTRANDED') ?: params.gSTRANDED
params.gPEAKPAIRED = get_always('PEAKPAIRED') ?: params.gMAPPINGPAIRED
params.gPEAKSTRANDED = get_always('PEAKSTRANDED') ?: params.gMAPPINGSTRANDED
params.gTRACKSPAIRED = get_always('TRACKSPAIRED') ?: params.gMAPPINGPAIRED
params.gTRACKSSTRANDED = get_always('TRACKSSTRANDED') ?: params.gMAPPINGSTRANDED
params.gCOUNTINGPAIRED = get_always('COUNTINGPAIRED') ?: params.gMAPPINGPAIRED
params.gCOUNTINGSTRANDED = get_always('COUNTINGSTRANDED') ?: params.gMAPPINGSTRANDED
params.gCIRCSPAIRED = get_always('CIRCSPAIRED') ?: params.gMAPPINGPAIRED
params.gCIRCSSTRANDED = get_always('CIRCSSTRANDED') ?: params.gMAPPINGSTRANDED
params.gFUSIONSPAIRED = get_always('FUSIONSPAIRED') ?: params.gMAPPINGPAIRED
params.gFUSIONSSTRANDED = get_always('FUSIONSSTRANDED') ?: params.gMAPPINGSTRANDED
params.gDEPAIRED = get_always('DEPAIRED') ?: params.gMAPPINGPAIRED
params.gDESTRANDED = get_always('DESTRANDED') ?: params.gMAPPINGSTRANDED
params.gDEUPAIRED = get_always('DEUPAIRED') ?: params.gMAPPINGPAIRED
params.gDEUSTRANDED = get_always('DEUSTRANDED') ?: params.gMAPPINGSTRANDED
params.gDASPAIRED = get_always('DASPAIRED') ?: params.gMAPPINGPAIRED
params.gDASSTRANDED = get_always('DASSTRANDED') ?: params.gMAPPINGSTRANDED
params.gDTUPAIRED = get_always('DTUPAIRED') ?: params.gPAIRED
params.gDTUSTRANDED = get_always('DTUSTRANDED') ?: params.gSTRANDED
params.gIP = get_always('IP') ?: null
params.gCONDITION = get_always('CONDITION') ?: null
params.gCOMBO = get_always('COMBO') ?: ''
params.gSCOMBO = get_always('SCOMBO') ?: ''
params.gSAMPLES = get_always('SAMPLES').split(',') ?: null
params.gLONGSAMPLES = get_always('LONGSAMPLES').split(',') ?: null
params.gSHORTSAMPLES = get_always('SHORTSAMPLES').split(',') ?: null
params.gSETS = get_always('SETS') ?: null
def dummy(){
    def dummy = Channel.fromPath("${workflow.workDir}/../LOGS/MONSDA.log")
    return dummy
}
params.gRSAMPLES = fastq_patterns(params.gSAMPLES, params.gPAIRED == 'singlecell' ? 'paired' : params.gPAIRED)
def samples_ch(){
    def samples_ch = Channel.fromPath(params.gRSAMPLES)
    return samples_ch
}
params.gFUSENV = get_always('FUSIONSENV')
params.gFUSBIN = get_always('FUSIONSBIN')
params.gFUSREF = get_always('FUSIONSREF')
params.gFUSREFDIR = "${workflow.workDir}/../"+get_always('FUSIONSREFDIR')
params.gFUSANNO = get_always('FUSIONSANNO')
params.gFUSLIB = get_always('FUSIONSLIB')
params.gFUSLIBDIR = params.gFUSLIB.startsWith('/') ? params.gFUSLIB : "${workflow.workDir}/../"+params.gFUSLIB
params.gFUSPARAMS = get_always('starfusion_params_FUSION') ?: ''
params.gFUSBUILD = get_always('starfusion_params_BUILD') ?: ''
params.gFUSFASTQ = (get_always('starfusion_params_FASTQ') ?: '').toString().toLowerCase() in ['1', 'true', 'yes']
def sort_reads(rds){
    def rdslist = (rds instanceof Collection) ? rds.toList() : [rds]
    return rdslist.toSorted{ a, b -> a.toString().split('/')[-1] <=> b.toString().split('/')[-1] }
}
def reads_for_mode(reads, mode){
    if (mode == 'paired' || !(params.gPAIRED in ['paired', 'singlecell'])) return reads
    return reads.map{ item ->
        def files = (item instanceof Collection) ? item.toList() : [item]
        def read1 = files.find{ read -> file_stem(read) =~ /_R1(_dedup|_trimmed)*$/ }
        if (read1 == null) throw new Exception("reads_for_mode: no R1 found in "+item)
        return read1
    }
}
def fastq_patterns(samples, mode){
    return samples.collect{ sample ->
        if (mode == 'paired') return "${workflow.workDir}/../FASTQ/"+sample+"_{R1,R2}.fastq.gz"
        if (params.gPAIRED in ['paired', 'singlecell']) return "${workflow.workDir}/../FASTQ/"+sample+"_R1.fastq.gz"
        return "${workflow.workDir}/../FASTQ/"+sample+".fastq.gz"
    }
}
def file_stem(f){
    return f.toString().split('/')[-1].replaceFirst(/\.(fastq|sam|bam|log|junction|fa|fasta|fna|gtf|gff|gff3)(\.b?gz)?$/, '')
}
def trim_stem(f){
    return params.gPREDEDUP == 'enabled' ? file_stem(f).replaceFirst(/_dedup$/, '') : file_stem(f)
}
def sample_stem(f, step){
    def name = file_stem(f)
    if (step != '' && name.endsWith(step)) name = name.substring(0, name.size() - step.size())
    return params.gPAIRED in ['paired', 'singlecell'] ? name.replaceFirst(/_R1$/, '') : name
}
def unsorted_stem(f){
    return file_stem(f).replaceFirst(/^(.*)_mapped_sorted/, '$1')
}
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
def cond_of(sample){
    def parts = sample.toString().tokenize('/')
    return parts.size() > 1 ? parts[0..-2].join('/') : ''
}
def name_of(sample){
    return sample.toString().tokenize('/')[-1]
}
def sample_files(root, sample, suffix){
    def pattern = "${workflow.workDir}/../${root}/${sample}${suffix}"
    def found = files(pattern).findAll{ f -> f.exists() }
    if (!found){
        throw new Exception("sample_files: no file found for sample '"+sample+"' with '"+pattern+"'")
    }
    return found.toSorted{ a, b -> a.toString() <=> b.toString() }
}
def sample_inputs(root, suffix, samples = null){
    def keys = (samples == null ? params.gLONGSAMPLES : samples) as List
    return Channel.fromList(keys).map{ sample -> tuple(sample, sample_files(root, sample, suffix)) }
}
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
def shell_quote(text){
    return "'"+text.toString().replace("'", "'\"'\"'")+"'"
}
def get_sortmem(memory, sorts = 1){
    def giga = memory ? Math.max((memory.toGiga() as int) - 2, 1) : 4
    return Math.max(giga.intdiv(sorts), 1)
}

process starfusion{
    conda "<REPO>/envs/${params.gFUSENV}"+".yaml"
    container "oras://ghcr.io/jfallmann/monsda:"+"${params.gFUSENV}"+"-VERSION"
    cpus params.gTHREADS
	cache 'lenient'
    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf(".log") > 0)        "LOGS/${params.gSCOMBO}/${params.gCONDITION}/FUSIONS/starfusion/${file(filename).getName()}"
        else      "FUSIONS/${params.gSCOMBO}/${params.gCONDITION}/"+filename.toString().replace('_starfusion/', '/')
    }
    input:
    path fls
    output:
    path "${fn}_starfusion/*", emit: fusions
    path "*.log", emit: log
    script:
    ref = fls[0]
    anno = fls[1]
    junction = fls[2]        
    fn = file_stem(junction).replaceAll(/\.Chimeric\.out$/,"")
    od = fn+"_starfusion"
    ol = fn+".log"
    """
    set -o pipefail; if [[ -f \"${params.gFUSLIBDIR}/ref_annot.gtf\" ]]; then CTAT=\"${params.gFUSLIBDIR}\"; elif [[ -f \"${params.gFUSLIBDIR}/ctat_genome_lib_build_dir/ref_annot.gtf\" ]]; then CTAT=\"${params.gFUSLIBDIR}/ctat_genome_lib_build_dir\"; else CTAT=CTAT; ( mkdir -p \$CTAT && zcat ${ref} > ctat_ref.fa && zcat ${anno} > ctat_ref.gtf && prep_genome_lib.pl --genome_fa ctat_ref.fa --gtf ctat_ref.gtf --output_dir \$CTAT --CPU ${task.cpus} ${params.gFUSBUILD} ) &> ${ol}; fi; if [[ -s \"${junction}\" ]]; then ctat_chr=\$(grep -v '^#' \$CTAT/ref_annot.gtf 2>/dev/null | head -1 | cut -f1 | grep -c '^chr' || true); junc_chr=\$(awk '!/^#/ && \$1!=\"chr_donorA\"{print \$1; exit}' ${junction} | grep -c '^chr' || true); if [[ \"\$ctat_chr\" == \"1\" && \"\$junc_chr\" == \"0\" ]]; then echo \"Adding chr prefix to junction to match CTAT lib\" >> ${ol}; awk 'BEGIN{OFS=\"\\t\"} /^#/{print;next} \$1==\"chr_donorA\"{print;next} {if(\$1!~/^chr/)\$1=\"chr\"\$1; if(\$4!~/^chr/)\$4=\"chr\"\$4; if(\$1==\"chrMT\")\$1=\"chrM\"; if(\$4==\"chrMT\")\$4=\"chrM\"; print}' ${junction} > ${fn}.norm.junction; elif [[ \"\$ctat_chr\" == \"0\" && \"\$junc_chr\" == \"1\" ]]; then echo \"Stripping chr prefix from junction to match CTAT lib\" >> ${ol}; awk 'BEGIN{OFS=\"\\t\"} /^#/{print;next} \$1==\"chr_donorA\"{print;next} {sub(/^chr/,\"\",\$1); sub(/^chr/,\"\",\$4); if(\$1==\"M\")\$1=\"MT\"; if(\$4==\"M\")\$4=\"MT\"; print}' ${junction} > ${fn}.norm.junction; else cp ${junction} ${fn}.norm.junction; fi; ${params.gFUSBIN} --genome_lib_dir \$CTAT -J ${fn}.norm.junction --output_dir ${od} --CPU ${task.cpus} ${params.gFUSPARAMS} &>> ${ol}; else mkdir -p ${od}; echo \"File ${junction} empty, no chimeric STAR output found\" >> ${ol}; fi; mkdir -p ${od}; touch ${od}/star-fusion.fusion_predictions.tsv ${od}/star-fusion.fusion_predictions.abridged.tsv
    """
}
process starfusion_fastq{
    conda "<REPO>/envs/${params.gFUSENV}"+".yaml"
    container "oras://ghcr.io/jfallmann/monsda:"+"${params.gFUSENV}"+"-VERSION"
    cpus params.gTHREADS
	cache 'lenient'
    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf(".log") > 0)        "LOGS/${params.gSCOMBO}/${params.gCONDITION}/FUSIONS/starfusion/${file(filename).getName()}"
        else      "FUSIONS/${params.gSCOMBO}/${params.gCONDITION}/"+filename.toString().replace('_starfusion/', '/')
    }
    input:
    path fls
    output:
    path "${fn}_starfusion/*", emit: fusions
    path "*.log", emit: log
    script:
    ref = fls[0]
    anno = fls[1]
    if (params.gPAIRED == 'paired'){
        rs = sort_reads(fls[2..3])
        reads = "--left_fq "+rs[0]+" --right_fq "+rs[1]
        fn = file_stem(rs[0]).replaceAll(/_R[12]_trimmed$/,"")
    } else{
        reads = "--left_fq "+fls[2]
        fn = file_stem(fls[2]).replaceAll(/_trimmed$/,"")
    }
    od = fn+"_starfusion"
    ol = fn+".log"
    """
    if [[ -f \"${params.gFUSLIBDIR}/ref_annot.gtf\" ]]; then CTAT=\"${params.gFUSLIBDIR}\"; elif [[ -f \"${params.gFUSLIBDIR}/ctat_genome_lib_build_dir/ref_annot.gtf\" ]]; then CTAT=\"${params.gFUSLIBDIR}/ctat_genome_lib_build_dir\"; else CTAT=CTAT; ( mkdir -p \$CTAT && zcat ${ref} > ctat_ref.fa && zcat ${anno} > ctat_ref.gtf && prep_genome_lib.pl --genome_fa ctat_ref.fa --gtf ctat_ref.gtf --output_dir \$CTAT --CPU ${task.cpus} ${params.gFUSBUILD} ) &> ${ol}; fi; ${params.gFUSBIN} --genome_lib_dir \$CTAT ${reads} --output_dir ${od} --CPU ${task.cpus} ${params.gFUSPARAMS} &>> ${ol}; mkdir -p ${od}; touch ${od}/star-fusion.fusion_predictions.tsv ${od}/star-fusion.fusion_predictions.abridged.tsv
    """
}
workflow FUSIONS{ 
    take: collection
    main:
    annofile = Channel.fromPath(params.gFUSANNO)
    genomefile = Channel.fromPath(params.gFUSREF)
    if (params.gFUSFASTQ){
        if (params.gPAIRED == 'paired'){
            TRIMSAMPLES = params.gLONGSAMPLES.collect{
                element -> return "${workflow.workDir}/../TRIMMED_FASTQ/${params.gCOMBO}/"+element+"_{R1,R2}_trimmed.fastq.gz"
            }
        } else{
            TRIMSAMPLES = params.gLONGSAMPLES.collect{
                element -> return "${workflow.workDir}/../TRIMMED_FASTQ/${params.gCOMBO}/"+element+"_trimmed.fastq.gz"
            }
        }
        trimsamples_ch = Channel.fromPath(TRIMSAMPLES.sort())
        if (params.gPAIRED == 'paired'){
            starfusion_fastq(genomefile.combine(annofile.combine(trimsamples_ch.collate(2))))
        } else{
            starfusion_fastq(genomefile.combine(annofile.combine(trimsamples_ch.collate(1))))
        }
        outfusions = starfusion_fastq.out.fusions
        outlogs = starfusion_fastq.out.log
    }
    else{
        MAPPEDSAMPLES = params.gLONGSAMPLES.collect{
            element -> return "${workflow.workDir}/../MAPPED/${params.gCOMBO}/"+element+".Chimeric.out.junction"
        }
        mapsamples_ch = Channel.fromPath(MAPPEDSAMPLES.sort())
        starfusion(genomefile.combine(annofile.combine(mapsamples_ch.collate(1))))
        outfusions = starfusion.out.fusions
        outlogs = starfusion.out.log
    }
    emit:
    fusions = outfusions
    logs = outlogs
}




workflow {
    FUSIONS(dummy())
}

