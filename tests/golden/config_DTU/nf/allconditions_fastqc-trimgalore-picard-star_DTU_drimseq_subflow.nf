#!/usr/bin/env nextflow
nextflow.enable.dsl=2
def get_always(parameter){
    return params.containsKey(parameter) ? params[parameter] : null
}
params.gREFERENCE = "${workflow.workDir}/../"+get_always('REFERENCE')
params.gREFDIR = "${workflow.workDir}/../"+get_always('REFDIR')
params.gBINS = { def BINS = get_always('BINS'); BINS = get_always('BINS'); return BINS }()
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
params.gDTUENV = get_always('DTUENV')
params.gDTUBIN = get_always('DTUBIN')
params.gDTUREADS = get_always('DTUREADS')
params.gDTUREF = get_always('DTUREF')
params.gDTUREFDIR = "${workflow.workDir}/../"+get_always('DTUREFDIR')
params.gDTUANNO = get_always('DTUANNO')
params.gDTUDECOY = get_always('DTUDECOY')
params.gDTUIDX = get_always('DTUIDX')
params.gDTUUIDX = get_always('DTUUIDX')
params.gDTUUIDXNAME = get_always('DTUUIDXNAME')+'.idx'
params.gCOUNTTOOL = (get_always('drimseq_DTU_params_COUNTTOOL') ?: get_always('DTUCOUNTTOOL') ?: 'salmon').trim()
params.gCOUNTBIN = params.gCOUNTTOOL
params.gCOUNTENV = params.gCOUNTTOOL
params.gIDXPARAMS = get_always('drimseq_DTU_params_INDEX') ?: ''
params.gCOUNTPARAMS = get_always('drimseq_DTU_params_QUANT') ?: ''
params.gDTUIMPORT = (params.gCOUNTTOOL == 'oarfish') ? ((get_always('drimseq_DTU_params_DTU_IMPORT') ?: 'no').trim()) : 'scaledTPM'
params.gDTUPARAMS = get_always('drimseq_DTU_params_DTU') ?: ''
params.gRUNTERMINUS = (params.gCOUNTTOOL != 'salmon') ? '' : (get_always('drimseq_DTU_params_TERMINUS') ?: '')
params.gDTUREPS = get_always('DTUREPS') ?: ''
params.gDTUCOMP = get_always('DTUCOMP') ?: ''
params.gDTUCOMPS = get_always('DTUCOMPS') ?: ''
params.gPVAL = get_always('DTUPVAL') ?: ''
params.gLFC = get_always('DTULFC') ?: ''
params.gPCOMBO = get_always('COMBO') ?: 'none'
params.g_nf_guard_1 = {
if (params.gCOUNTTOOL != 'salmon' && (get_always('drimseq_DTU_params_TERMINUS') ?: '')?.length() > 0){
    log.warn "TERMINUS grouping is only supported for the salmon quantifier, ignoring TERMINUS option for COUNTTOOL=${params.gCOUNTTOOL}"
}
return true
}()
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

def dtu_reads(){
    def ends = params.gDTUPAIRED == 'paired' ? ['_R1', '_R2'] : [params.gPAIRED == 'paired' ? '_R1' : '']
    def (folder, step, names) = params.gDTUREADS == 'FASTQ' ? ['FASTQ', '', params.gSAMPLES] : ["${params.gDTUREADS}/${params.gCOMBO}", params.gDTUREADS == 'DEDUP_FASTQ' ? '_dedup' : '_trimmed', params.gLONGSAMPLES]
    def reads = names.collect{ name -> ends.collect{ end -> file("${workflow.workDir}/../${folder}/${name}${end}${step}.fastq.gz") } }
    def missing = reads.flatten().findAll{ read -> !read.exists() }
    if (missing){
        throw new Exception("DTU: these reads do not exist: "+missing.collect{ read -> read.normalize() }.join(', '))
    }
    return Channel.fromList([params.gLONGSAMPLES as List, reads].transpose())
}
process salmon_quant{
    conda "<REPO>/envs/${params.gCOUNTENV}"+".yaml"
    container "oras://ghcr.io/jfallmann/monsda:"+"${params.gCOUNTENV}"+"-VERSION"
    cpus params.gTHREADS
	cache 'lenient'
    publishDir "${workflow.workDir}/../" , mode: 'copyNoFollow',
    saveAs: {filename ->
        if (filename.indexOf(".log") >0)        "LOGS/${params.gSCOMBO}/${params.gCONDITION}/DTU/salmon/${file(filename).getName()}"
        else if (filename.endsWith("_counts.gz"))   "DTU/${params.gSCOMBO}/salmon/${sample}_counts.sf.gz"
        else                                    "DTU/${params.gSCOMBO}/salmon/${sample}"
    }
    input:
    tuple path(idx), val(sample), path(reads)
    output:
    path "*_counts.gz", emit: counts
    path "${name_of(sample)}", type: 'dir', emit: quant
    path "*.log", emit: logs
    script:
    fn = name_of(sample)
    if (params.gDTUPAIRED == 'paired'){
        if (params.gDTUSTRANDED == 'fr' || params.gDTUSTRANDED == 'ISF'){
            stranded = '-l ISF'
        }else if (params.gDTUSTRANDED == 'rf' || params.gDTUSTRANDED == 'ISR'){
            stranded = '-l ISR'
        }else{
            stranded = '-l IU'
        }
        rs = sort_reads(reads)
        r1 = rs[0]
        r2 = rs[1]
        lf = "salmon_"+fn+".log"
        of = fn+"/quant.sf"
        oz = fn+"/quant.sf.gz"
        ol = fn+"_counts.gz"
        """
        ${params.gCOUNTBIN} quant -p ${task.cpus} -i $idx $stranded -o $fn ${params.gCOUNTPARAMS} -1 $r1 -2 $r2 &>> $lf && gzip $of && ln -fs $oz $ol
        """
    }else{
        if (params.gDTUSTRANDED == 'fr' || params.gDTUSTRANDED == 'SF'){
            stranded = '-l SF'
        }else if (params.gDTUSTRANDED == 'rf' || params.gDTUSTRANDED == 'SR'){
            stranded = '-l SR'
        }else{
            stranded = '-l U'
        }
        lf = "salmon_"+fn+".log"
        of = fn+"/quant.sf"
        oz = fn+"/quant.sf.gz"
        ol = fn+"_counts.gz"
        """
        ${params.gCOUNTBIN} quant -p ${task.cpus} -i $idx $stranded -o $fn ${params.gCOUNTPARAMS} -r $reads &>> $lf && gzip $of && ln -fs $oz $ol
        """
    }
}
process decompress_annotation_dtu{
    conda "<REPO>/envs/${params.gCOUNTENV}"+".yaml"
    container "oras://ghcr.io/jfallmann/monsda:"+"${params.gCOUNTENV}"+"-VERSION"
    cpus 1
	cache 'lenient'
    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename == "log")        "LOGS/${params.gSCOMBO}/DTU/"+"${params.gCOUNTENV}"+"/decompress_annotation.log"
    }
    input:
    path anno
    output:
    path "annotation.gtf", emit: anno_plain
    path "log", emit: log
    script:
    """
    zcat -f $anno > annotation.gtf 2> log; if [ ! -s annotation.gtf ]; then echo "ERROR: decompressed annotation from $anno is empty, check source file and filesystem" >> log; exit 1; fi
    """
}
process decompress_genome_dtu{
    conda "<REPO>/envs/${params.gCOUNTENV}"+".yaml"
    container "oras://ghcr.io/jfallmann/monsda:"+"${params.gCOUNTENV}"+"-VERSION"
    cpus 1
	cache 'lenient'
    input:
    path genome
    output:
    path "genome.fa", emit: genome_plain
    script:
    """
    zcat -f $genome > genome.fa; if [ ! -s genome.fa ]; then echo "ERROR: decompressed genome from $genome is empty, check source file and filesystem" >&2; exit 1; fi
    """
}
process oarfish_dtu_quant{
    conda "<REPO>/envs/${params.gCOUNTENV}"+".yaml"
    container "oras://ghcr.io/jfallmann/monsda:"+"${params.gCOUNTENV}"+"-VERSION"
    cpus params.gTHREADS
	cache 'lenient'
    publishDir "${workflow.workDir}/../" , mode: 'copyNoFollow',
    saveAs: {filename ->
        if (filename.indexOf(".log") >0)        "LOGS/${params.gSCOMBO}/${params.gCONDITION}/DTU/"+"${params.gCOUNTENV}"+"/${file(filename).getName()}"
        else if (filename.endsWith("_counts.gz"))   "DTU/${params.gSCOMBO}/"+"${params.gCOUNTENV}"+"/${sample}_counts.sf.gz"
        else                                    "DTU/${params.gSCOMBO}/"+"${params.gCOUNTENV}"+"/${sample}"
    }
    input:
    tuple path(anno), path(genomefa), val(sample), path(bam)
    output:
    path "*_counts.gz", emit: counts
    path "${name_of(sample)}", type: 'dir', emit: quant
    path "*.log", emit: logs
    script:
    fn = name_of(sample)
    lf = "${params.gCOUNTENV}_"+fn+".log"
    prefix = fn+"/"+params.gCOUNTENV
    oz = fn+"/quant.sf.gz"
    ol = fn+"_counts.gz"
    """
    mkdir -p $fn; : > $lf; if [ ! -s $anno ]; then echo "ERROR: decompressed annotation $anno is empty, check source file and filesystem" >> $lf; exit 1; fi; samtools collate -@ ${task.cpus} -o namecollated.bam $bam &>> $lf; ${params.gCOUNTBIN} --threads ${task.cpus} --genome-alignments namecollated.bam --annotation $anno --genome-fasta $genomefa ${params.gCOUNTPARAMS} --output $prefix &>> $lf && rm -f namecollated.bam && python3 ${params.gBINS}/Analysis/oarfish_to_salmon.py -i ${prefix}.quant -o $oz &>> $lf && ln -fs $oz $ol
    """
}
process filter_significant_dtu{
    conda "<REPO>/envs/${params.gDTUENV}"+".yaml"
    container "oras://ghcr.io/jfallmann/monsda:"+"${params.gDTUENV}"+"-VERSION"
    cpus 1
	cache 'lenient'
    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename == "log")        "LOGS/${params.gSCOMBO}/DTU/"+"${params.gDTUENV}".split('_')[0]+"/filter_significant.log"
        else                          "DTU/${params.gSCOMBO}/Tables/${filename}"
    }
    input:
    path tabs
    val pcolumn
    output:
    path "Sig*_table_*", emit: sigtbls
    path "log", emit: log
    script:
    """
    shopt -s nullglob; for i in *_table_genes.tsv.gz *_table_transcripts.tsv.gz; do if [[ -s \"\${i}\" ]];then python3 ${params.gBINS}/Analysis/filter_significant.py --effect-column lfc --adjusted-p-column $pcolumn --p-cutoff ${params.gPVAL} --lfc-cutoff ${params.gLFC} --input \"\${i}\" --output-sig Sig_\${i} --output-up SigUP_\${i} --output-down SigDOWN_\${i}; else touch Sig_\${i} SigUP_\${i} SigDOWN_\${i}; fi;done 2> log
    """
}
process create_summary_snippet{
    conda "<REPO>/envs/${params.gDTUENV}"+".yaml"
    container "oras://ghcr.io/jfallmann/monsda:"+"${params.gDTUENV}"+"-VERSION"
    cpus params.gTHREADS
	cache 'lenient'
    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf(".Rmd") > 0)         "REPORTS/SUMMARY/RmdSnippets/${params.gSCOMBO}.Rmd"                               
        else if (filename == "log")        "LOGS/${params.gSCOMBO}/DTU/"+"${params.gDTUENV}".split('_')[0]+"/create_summary_snippet.log"
    }
    input:
    path de
    output:
    path "*.Rmd", emit: snps
    path "log", emit: log
    script:
    inlist = de.toString()
    """
    touch log; python3 ${params.gBINS}/Analysis/RmdCreator.py --files $inlist --dir DTU/${params.gSCOMBO} --output out.Rmd --env ${params.gDTUENV} --loglevel DEBUG 2>> log
    """
}
process terminus_collapse{
    conda "<REPO>/envs/terminus.yaml"
    container "oras://ghcr.io/jfallmann/monsda:terminus"+"-VERSION"
    cpus params.gTHREADS
	cache 'lenient'
    publishDir "${workflow.workDir}/../" , mode: 'copyNoFollow',
    saveAs: {filename ->
        if (filename.indexOf(".log") >0)        "LOGS/${params.gSCOMBO}/${params.gCONDITION}/DTU/terminus/${file(filename).getName()}"
        else                                    "DTU/${params.gSCOMBO}/terminus/${file(filename).getName()}"
    }
    input:
    path counts
    output:
    path "*.gz", emit: counts
    path "*.log", emit: logs
    script:
    lf = "terminus_collapse.log"
    """
    mkdir -p termdirs; for f in *_counts.gz; do b=\${f%_counts.gz}; mkdir -p termdirs/\$b; zcat \$f > termdirs/\$b/quant.sf; done 2> $lf; dirs=\$(ls -d termdirs/*); for d in \$dirs; do terminus group ${params.gRUNTERMINUS} -d \$d -o termout &>> $lf; done; terminus collapse -d \$dirs -o termout &>> $lf; for d in \$dirs; do b=\$(basename \$d); gzip -c termout/\$b/quant.sf > \${b}_counts.gz; done 2>> $lf
    """
}
process salmon_idx{
    conda "<REPO>/envs/${params.gCOUNTENV}"+".yaml"
    container "oras://ghcr.io/jfallmann/monsda:"+"${params.gCOUNTENV}"+"-VERSION"
    cpus params.gTHREADS
	cache 'lenient'
    publishDir "${workflow.workDir}/../" , mode: 'copyNoFollow',
    saveAs: {filename ->
        if (filename.indexOf(".log") >0)    "LOGS/${params.gCOMBO}/${params.gCONDITION}/DTU/drimseq/index.log"
        else if (filename == "drimseq.idx")           "${params.gDTUIDX}"
        else                                          "${params.gDTUUIDX}"
    }
    input:
    path genome
    output:
     path "${params.gDTUUIDXNAME}", emit: idx
    path "*.log", emit: idxlog
    path "*.idx", emit: tmpidx
    script:    
    gen =  genome.getName()
    if (params.gDTUDECOY && params.gDTUDECOY != 'None'){
        decoy = "-d "+"${params.gDTUDECOY}" 
    }else{
        decoy = ''
    }
    """
    ${params.gCOUNTBIN} index ${params.gIDXPARAMS} $decoy -p ${task.cpus} -t $gen -i ${params.gDTUUIDXNAME} &> index.log && ln -fs ${params.gDTUUIDXNAME} drimseq.idx
    """
}
process prepare_dtu_annotation{
    conda "<REPO>/envs/${params.gDTUENV}"+".yaml"
    container "oras://ghcr.io/jfallmann/monsda:"+"${params.gDTUENV}"+"-VERSION"
    cpus params.gTHREADS
	cache 'lenient'
    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf(".gz") > 0)       "DTU/${params.gSCOMBO}/Tables/${file(filename).getName()}"                
        else if (filename.indexOf(".log") > 0)        "LOGS/${params.gSCOMBO}/DTU/drimseq/featurecount_drimseq_annotation.log"
    }
    output:
    path "*.gz", emit: anno
    path "*.log", emit: log
    script:     
    ca = params.gCOMBO+"_ANNOTATION.gz"
    ol = "create_DTU_table.log"
    """
    mkdir -p TMP; ${params.gBINS}/Analysis/build_DTU_table.py ${params.gDTUREPS} --anno $ca --loglevel DEBUG --nextflow 2>> $ol
    """
}
process run_drimseq{
    conda "<REPO>/envs/${params.gDTUENV}"+".yaml"
    container "oras://ghcr.io/jfallmann/monsda:"+"${params.gDTUENV}"+"-VERSION"
    cpus params.gTHREADS
	cache 'lenient'
    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf("_table") > 0)      "DTU/${params.gSCOMBO}/Tables/${file(filename).getName()}"                
        else if (filename.indexOf("_figure") > 0 || filename.indexOf("_list_") > 0)      "DTU/${params.gSCOMBO}/Figures/${file(filename).getName()}" 
        else if (filename.indexOf(".html") > 0)      "DTU/${params.gSCOMBO}/drimseqReport_${params.gCOMBO}_${params.gDTUCOMP}/${file(filename).getName()}"
        else if (filename.indexOf("SESSION") > 0)      "DTU/${params.gSCOMBO}/${file(filename).getName()}"                     
        else if (filename == "log")        "LOGS/${params.gSCOMBO}/DTU/drimseq/run_drimseq.log"
    }
    input:
    path counts
    path anno
    path ref
    output:
    path "*_table*", emit: tbls
    path "*_figure*", emit: figs, optional:true
    path "*_list_*", emit: lists
    path "*.html", emit: html, optional:true
    path "*SESSION.gz", emit: session
    path "log", emit: log
    script:    
    outdir = "DTU"+File.separatorChar+"${params.gSCOMBO}"
    bin = "${params.gBINS}"+File.separatorChar+"${params.gDTUBIN}"
    comp = "${params.gDTUCOMP}".split(':')[0]
    dparams = "'${params.gDTUPARAMS}'"
    imp = "'${params.gDTUIMPORT}'"
    """
    mkdir -p Figures Tables
    Rscript --no-environ --no-restore --no-save $bin $anno $ref . ${params.gDTUCOMP} ${params.gPCOMBO} ${task.cpus} $dparams $imp &> log && ln -f Tables/* . && touch Figures/placeholder && ln -f Figures/* .
    """
}
process collect_drimseq{
    conda "<REPO>/envs/${params.gDTUENV}"+".yaml"
    container "oras://ghcr.io/jfallmann/monsda:"+"${params.gDTUENV}"+"-VERSION"
    cpus params.gTHREADS
	cache 'lenient'
    input:
    path de
    script:
    """
    echo "$de DONE"
    """
}
workflow DTU{ 
    take: collection
    main:
    annofile = Channel.fromPath(params.gDTUANNO)
    if (params.gCOUNTTOOL == 'salmon'){
        checkidx = file(params.gDTUUIDX, checkIfExists: get_always('DTUFINISHED') as boolean)
        if (checkidx.exists()){
            idxfile = Channel.fromPath(params.gDTUUIDX)
            salmon_quant(idxfile.combine(dtu_reads()))
        }
        else{
            genomefile = Channel.fromPath(params.gDTUREF)
            salmon_idx(genomefile)
            salmon_quant(salmon_idx.out.idx.combine(dtu_reads()))
        }
        quantcounts = salmon_quant.out.counts
    }
    else{
        decompress_annotation_dtu(annofile)
        annogtf_dtu = decompress_annotation_dtu.out.anno_plain
        decompress_genome_dtu(Channel.fromPath(params.gDTUREF))
        oarfish_dtu_quant(annogtf_dtu.combine(decompress_genome_dtu.out.genome_plain).combine(sample_inputs("MAPPED/${params.gCOMBO}", "_mapped_sorted.bam")))
        quantcounts = oarfish_dtu_quant.out.counts
    }
    prepare_dtu_annotation()
    if (params.gRUNTERMINUS?.length() > 0){
        terminus_collapse(quantcounts.collect())
        dtucounts = terminus_collapse.out.counts
    }
    else{
        dtucounts = quantcounts
    }
    run_drimseq(dtucounts.collect(), prepare_dtu_annotation.out.anno, annofile)
    filter_significant_dtu(run_drimseq.out.tbls, 'adj_pvalue')
    create_summary_snippet(run_drimseq.out.tbls.concat(filter_significant_dtu.out.sigtbls, run_drimseq.out.figs, run_drimseq.out.lists, run_drimseq.out.session).collect())
    collect_drimseq(run_drimseq.out.tbls.collect().concat(create_summary_snippet.out.snps.collect()))
    emit:
    tbls = run_drimseq.out.tbls
    sigtbls = filter_significant_dtu.out.sigtbls
    figs = run_drimseq.out.figs
    snps = create_summary_snippet.out.snps
}



workflow {
    DTU(dummy())
}

