// DE on the consensus peaks of a PEAKS run with edgeR, the Nextflow side of the peak mode
// of edger_DE.smk (DE.COUNTON "peaks"). MONSDA takes this template instead of edger_DE.nf
// for a run in peak mode, the template of gene mode is not touched.
// The reads are counted with featureCounts on the consensus set (its SAF file) in the
// filtered BAMs of the PEAKS run, R gets the GTF of the same set. These are files of a
// finished PEAKS run, nothing of it is rebuilt here.
// The samples, their read layouts and tool options, the replicates, the comparisons and
// the cutoffs are resolved by MONSDA.Params when the workflow is generated (DEPEAKS, see
// nf_de_peaks in Workflows.py), as edger_DE.smk resolves them when the Snakemake
// sub-workflow starts. They reach a process as its input meta and not through a lookup in
// its script: a value that is only looked up there is no part of the task hash, and a run
// with -resume would keep the tables of the old options.
// The script of a process is the shell of the rule of the same name: the task puts its
// staged inputs at the paths of the Snakemake rule below its work directory and writes
// its outputs and its log at the paths of the rule, they are published as they are.
// Snakemake runs a shell with pipefail, Nextflow does not, hence the set -o pipefail. The
// log of a failed task is not published, it is written to stderr instead, which Nextflow
// shows with the error.
// Published files are overwritten (overwrite: true): without it a run with -resume leaves
// the files of the last run where a task of an earlier run is taken from the cache, e.g.
// after an option was changed and changed back, and the tables would not be the ones of
// the config. Snakemake runs the jobs again in that case.
// No process for decompress_annotation and decompress_genome (not in peak mode) and for
// postde (DE.POSTDE is refused in peak mode, hence MONSDA_POSTDE=0).

DEENV = get_always('DEENV')
DEBIN = get_always('DEBIN')
COUNTBIN = 'featureCounts'
COUNTENV = 'countreads_de'

//DE PROCESSES

process featurecount_unique{
    conda "$COUNTENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$COUNTENV"
    cpus THREADS
    memory { 16.GB * (1 << ((task.attempt ?: 1) - 1)) }
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link', overwrite: true,
    saveAs: {filename ->
        if (filename.startsWith("DE/${SCOMBO}/Featurecounts/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(sample), val(meta), path(reads, stageAs: 'reads/*'), path(anno, stageAs: 'anno/*')

    output:
    tuple val(sample), path("DE/${SCOMBO}/Featurecounts/${sample}_mapped_${meta.type}.counts.gz"), emit: cts
    path "DE/${SCOMBO}/Featurecounts/${sample}_mapped_${meta.type}.counts.gz.summary", emit: summary
    path "LOGS/${SCOMBO}/${sample}/DE/edger/featurecounts_edger_unique.log", emit: log

    script:
    // the filtered BAM of the sample and the SAF of the consensus set, as the rule names them
    def ib = "${meta.dir}/FILTERED/${sample}_mapped_${meta.type}.bam"
    def ia = "${meta.dir}/CONSENSUS/consensus_${meta.type}.saf"
    def links = de_stage_links([ib, ia], [reads, anno])
    def quant = meta.quant ?: ''
    def paired = meta.paired ? '-p --countReadPairs' : ''
    // get_sortmem of header.smk
    def sortmem = Math.max((task.memory.toGiga() as int) - 2, 4)
    def px = "DE/${SCOMBO}/Featurecounts/${sample}"
    // temp() of the rule, not published
    def ot = "${px}_tmp.counts"
    def oh = "${px}_tmp.head.gz"
    def og = "${px}_tmp.count.gz"
    def oc = "${px}_mapped_${meta.type}.counts.gz"
    def ol = "LOGS/${SCOMBO}/${sample}/DE/edger/featurecounts_edger_unique.log"

    """
    set -o pipefail; trap 'rc=\$?; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; mkdir -p TMP \$(dirname ${oc}) \$(dirname ${ol}); ${links}mkdir -p \$(dirname ${px}); if [[ \$(tail -n +2 ${ia} | grep -c . || true) -lt 1 ]]; then echo 'ERROR: consensus peak set is empty, nothing to count' | tee ${ol} >&2; exit 1; fi; dereads=\$(samtools view -c -@ ${task.cpus} ${ib} 2> ${ol}); if [[ \$dereads -lt 1 ]]; then echo 'ERROR: no reads in ${ib}, list the sample ${sample} in DE.EXCLUDE' | tee ${ol} >&2; exit 1; fi; ${COUNTBIN} -T ${task.cpus} ${quant} ${paired} -s 0 -F SAF -a ${ia} -o ${ot} ${ib} 2> ${ol} && head -n2 ${ot} |gzip > ${oh} && export LC_ALL=C; tail -n+3 ${ot}|sort --parallel=${task.cpus} -S ${sortmem}G -T TMP -k1,1 -k2,2n -k3,3n -u |gzip >> ${og} && zcat ${oh} ${og} |gzip > ${oc} && mv ${ot}.summary ${oc}.summary
    """
}

process prepare_count_table{
    conda "$DEENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DEENV"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link', overwrite: true,
    saveAs: {filename ->
        if (filename.startsWith("DE/${SCOMBO}/Tables/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(meta), path(counts, stageAs: 'counts/?/*')

    output:
    tuple path("DE/${SCOMBO}/Tables/${COMBO}_COUNTS.gz"), path("DE/${SCOMBO}/Tables/${COMBO}_ANNOTATION.gz"), emit: tables
    path "DE/${SCOMBO}/Tables/${COMBO}_SampleDict.gz", optional: true, emit: sdict
    path "LOGS/${SCOMBO}/DE/edger/${COMBO}_prepare_count_table.log", emit: log

    script:
    // the count tables of the samples as the rule names them, in the order of the samples
    def ic = meta.samples.collect{ sample -> "DE/${SCOMBO}/Featurecounts/${sample}_mapped_${meta.type}.counts.gz" }
    def links = de_stage_links(ic, counts)
    // the file get_reps_file writes for the rule, with the replicates MONSDA resolved
    def rf = meta.reps.file
    def args = de_args_file(rf, meta.reps.args)
    def ot = "DE/${SCOMBO}/Tables/${COMBO}_COUNTS.gz"
    def oa = "DE/${SCOMBO}/Tables/${COMBO}_ANNOTATION.gz"
    def ol = "LOGS/${SCOMBO}/DE/edger/${COMBO}_prepare_count_table.log"

    """
    set -o pipefail; trap 'rc=\$?; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; mkdir -p TMP \$(dirname ${ot}) \$(dirname ${ol}); ${links}${args}${BINS}/Analysis/build_count_table.py @${rf} --table ${ot} --anno ${oa} 2> ${ol}
    """
}

process run_edger{
    conda "$DEENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DEENV"
    cpus Math.max((THREADS as int) - 1, 1)
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link', overwrite: true,
    saveAs: {filename ->
        if (filename.startsWith("DE/${SCOMBO}/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(meta), path(cnt, stageAs: 'tables/*'), path(anno, stageAs: 'tables/*'), path(pgtf, stageAs: 'peaks/*')

    output:
    path(meta.sort), emit: sort
    // every output of the rule: a missing one fails the task, as the job of Snakemake
    path(meta.declared), emit: declared
    // and what the R script writes besides, Snakemake leaves it next to them
    path "DE/${SCOMBO}/Tables/DE_EDGER_*", emit: tables
    path "DE/${SCOMBO}/Figures/DE_EDGER_*", emit: figures
    path "DE/${SCOMBO}/Rplots.pdf", optional: true, emit: rplots
    path "LOGS/${SCOMBO}/DE/edger/run_edger.log", emit: log

    script:
    def ic = "DE/${SCOMBO}/Tables/${COMBO}_COUNTS.gz"
    def ia = "DE/${SCOMBO}/Tables/${COMBO}_ANNOTATION.gz"
    // the GTF of the consensus set, R gets its absolute path
    def ig = "${meta.dir}/CONSENSUS/consensus_${meta.type}.gtf.gz"
    def links = de_stage_links([ic, ia, ig], [cnt, anno, pgtf])
    def od = "DE/${SCOMBO}"
    def compare = meta.compare
    def pcombo = COMBO ?: 'none'
    def depara = meta.depara ?: ''
    def ol = "LOGS/${SCOMBO}/DE/edger/run_edger.log"

    """
    set -o pipefail; trap 'rc=\$?; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; mkdir -p ${od}/Figures ${od}/Tables \$(dirname ${ol}); ${links}MONSDA_POSTDE=0 Rscript --no-environ --no-restore --no-save ${BINS}/${DEBIN} ${ia} ${ic} "\$PWD/${ig}" ${od} ${compare} ${pcombo} ${task.cpus} '${depara}' 2> ${ol}
    """
}

process filter_significant{
    conda "$DEENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DEENV"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link', overwrite: true,
    saveAs: {filename ->
        if (filename.startsWith("DE/${SCOMBO}/Tables/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(meta), path(tbl, stageAs: 'tbl/?/*')

    output:
    path(meta.sig), emit: sig
    path(meta.sig_d), emit: sig_d
    path(meta.sig_u), emit: sig_u
    path "LOGS/${SCOMBO}/DE/edger/filter_edgerDE.log", emit: log

    script:
    // the result tables of the comparisons as the rule names them, and its three outputs
    // per comparison
    def links = de_stage_links(meta.tbl, tbl)
    def tl = meta.tbl.join(' ')
    def sl = meta.sig.join(' ')
    def dl = meta.sig_d.join(' ')
    def ul = meta.sig_u.join(' ')
    def pv = meta.pv
    def lfc = meta.lfc
    def od = "DE/${SCOMBO}"
    def ol = "LOGS/${SCOMBO}/DE/edger/filter_edgerDE.log"

    """
    set -o pipefail; trap 'rc=\$?; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; mkdir -p ${od}/Tables \$(dirname ${ol}); ${links}set +o pipefail; arr=(${tl}); orr=(${sl}); orrt=(${dl}); orrr=(${ul}); for i in "\${!arr[@]}"; do a="\${arr[\$i]}"; if [[ -s "\$a" ]];then python3 ${BINS}/Analysis/filter_significant.py --effect-column log2FoldChange --adjusted-p-column padj --p-cutoff ${pv} --lfc-cutoff ${lfc} --input "\$a" --output-sig "\${orr[\$i]}" --output-up "\${orrr[\$i]}" --output-down "\${orrt[\$i]}"; else touch "\${orr[\$i]}" "\${orrt[\$i]}" "\${orrr[\$i]}"; fi;done 2> ${ol}
    """
}

process create_summary_snippet{
    conda "$DEENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DEENV"
    cpus Math.max((THREADS as int) - 1, 1)
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link', overwrite: true,
    saveAs: {filename ->
        if (filename.startsWith("REPORTS/SUMMARY/RmdSnippets/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(meta), path(results, stageAs: 'results/?/*')

    output:
    path "REPORTS/SUMMARY/RmdSnippets/${SCOMBO}.Rmd", emit: snps
    path "LOGS/${SCOMBO}/DE/edger/create_summary_snippet.log", emit: log

    script:
    // the snippet names the results where they are published, by their absolute paths as
    // the rule does. The files themselves are not read, the task waits for them.
    def top = workflow.workDir.parent
    def fl = meta.files.collect{ entry -> "${top}/${entry}" }.join(' ')
    def oo = "REPORTS/SUMMARY/RmdSnippets/${SCOMBO}.Rmd"
    def ol = "LOGS/${SCOMBO}/DE/edger/create_summary_snippet.log"

    """
    set -o pipefail; trap 'rc=\$?; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; mkdir -p \$(dirname ${oo}) \$(dirname ${ol}); python3 ${BINS}/Analysis/RmdCreator.py --files ${fl} --output ${oo} --env ${DEENV} --loglevel DEBUG 2>> ${ol}
    """
}

// What MONSDA resolved for DE on consensus peaks when the workflow was generated, with the
// functions of MONSDA.Params that the Snakemake template calls when it starts and in its
// rules: the parameter DEPEAKS, a JSON object (nf_de_peaks in Workflows.py). A run without
// it is an error, nothing of it is guessed here.
def de_peak_meta(){
    def packed = get_always('DEPEAKS')
    if (packed == null){
        throw new Exception("de_peak_meta: parameter 'DEPEAKS' is not set, it holds what MONSDA resolved for DE on consensus peaks")
    }
    def known = (packed instanceof Map) ? packed : new groovy.json.JsonSlurperClassic().parseText(packed.toString())
    return [dir: known.dir, type: known.type, samples: known.samples as List, sample: known.sample ?: [:], reps: [file: known.reps.file, args: known.reps.args as List], compare: known.compare, comps: known.comps as List, spike: known.spike ? true : false, depara: known.depara ?: '', pv: known.pv, lfc: known.lfc]
}

// A file of the consensus peak set of the PEAKS run this DE run reads. Without it the run
// stops while the workflow is built, also with -preview, and says why: a missing file of
// another run is no "No such file or directory" of this one.
def de_peak_file(de, name){
    def found = file("${workflow.workDir}/../${de.dir}/CONSENSUS/${name}")
    if (!found.exists()){
        throw new Exception("DE on consensus peaks: ${de.dir}/CONSENSUS/${name} does not exist. The PEAKS run that writes ${de.dir} has to end before this run starts, also for a preview: please run the PEAKS call of JOBS/MONSDA.commands first")
    }
    return found
}

// What featurecount_unique needs to know about a sample: where the PEAKS run left its
// files, the tool option QUANT of its condition and whether its filtered BAM holds read
// pairs. A sample without an entry is an error, not a sample without options.
def de_count_meta(de, sample){
    if (!de.sample.containsKey(sample.toString())){
        throw new Exception("de_count_meta: no entry for sample '"+sample+"' in DEPEAKS, known: "+de.sample.keySet())
    }
    def known = de.sample[sample.toString()]
    return [dir: de.dir, type: de.type, quant: known.quant ?: '', paired: known.paired ? true : false]
}

// Shell commands that put staged files at the paths a Snakemake rule reads them from,
// below the work directory of the task: one link per path, in the order of the two lists.
def de_stage_links(paths, staged){
    def found = (staged instanceof Collection ? staged : [staged]).collect{ entry -> entry.toString() }
    if (paths.size() != found.size()){
        throw new Exception("de_stage_links: "+found.size()+" staged files for "+paths.size()+" paths: "+paths)
    }
    return [paths, found].transpose().collect{ entry ->
        def target = shell_quote(entry[0])
        return "mkdir -p \"\$(dirname ${target})\"; ln -sfn \"\$PWD\"/${shell_quote(entry[1])} ${target}; "
    }.join('')
}

// Shell command that writes the arguments of build_count_table.py to the file the rule
// hands it (@file, one argument per line), as get_reps_file writes it for Snakemake
def de_args_file(name, args){
    return "printf '%s\\n' "+args.collect{ entry -> shell_quote(entry) }.join(' ')+" > "+shell_quote(name)+"; "
}

// The count tables of all samples in the order of samples, from the output of
// featurecount_unique (sample, count table). A sample without count table, or the table
// of a sample that is not expected, is an error and not a count table of fewer samples.
def de_count_files(counted, samples){
    return counted.map{ sample, cts -> [sample.toString(), cts] }.toList().map{ rows ->
        def got = rows.collectEntries{ entry -> [(entry[0]): entry[1]] }
        if ((samples as Set) != (got.keySet() as Set)){
            throw new Exception("de_count_files: count tables for "+got.keySet().toSorted()+", expected for "+samples)
        }
        return samples.collect{ sample -> got[sample] }
    }
}

// The targets of rule themall of edger_DE.smk by their names there, for the comparisons
// of the run. With control genes for the normalisation (spike) the result tables are the
// normalised ones.
def de_targets(comps, spike){
    def norm = spike ? '_norm' : ''
    def targets = [
        session: ["DE/${SCOMBO}/DE_EDGER_${COMBO}_SESSION.gz"],
        allM: ["DE/${SCOMBO}/Figures/DE_EDGER_${COMBO}_DataSet_figure_AllConditionsMDS.png"],
        allBCV: ["DE/${SCOMBO}/Figures/DE_EDGER_${COMBO}_DataSet_figure_AllConditionsBCV.png"],
        allQLD: ["DE/${SCOMBO}/Figures/DE_EDGER_${COMBO}_DataSet_figure_AllConditionsQLDisp.png"],
        allCorr: ["DE/${SCOMBO}/Figures/DE_EDGER_${COMBO}_DataSet_figure_AllConditionsCorrelation.png"],
        MDplot: comps.collect{ comparison -> "DE/${SCOMBO}/Figures/DE_EDGER_${COMBO}_${comparison}_figure_MD.png" },
        vulcan: comps.collect{ comparison -> "DE/${SCOMBO}/Figures/DE_EDGER_${COMBO}_${comparison}_figure_Volcano.pdf" },
        allN: ["DE/${SCOMBO}/Tables/DE_EDGER_${COMBO}_DataSet_table_AllConditionsNormalized.tsv.gz"],
        res: comps.collect{ comparison -> "DE/${SCOMBO}/Tables/DE_EDGER_${COMBO}_${comparison}_table_results${norm}.tsv.gz" },
        sort: comps.collect{ comparison -> "DE/${SCOMBO}/Tables/DE_EDGER_${COMBO}_${comparison}_table_resultsPValueSorted${norm}.tsv.gz" },
        sig: comps.collect{ comparison -> "DE/${SCOMBO}/Tables/Sig_DE_EDGER_${COMBO}_${comparison}_table_results${norm}.tsv.gz" },
        sig_u: comps.collect{ comparison -> "DE/${SCOMBO}/Tables/SigUP_DE_EDGER_${COMBO}_${comparison}_table_results${norm}.tsv.gz" },
        sig_d: comps.collect{ comparison -> "DE/${SCOMBO}/Tables/SigDOWN_DE_EDGER_${COMBO}_${comparison}_table_results${norm}.tsv.gz" }
    ]
    return targets.collectEntries{ name, found -> [(name): found.collect{ entry -> entry.toString() }] }
}

// The files of the named targets in the order of the names, as the inputs or outputs of a
// rule that lists them
def de_target_files(targets, names){
    return names.collect{ name -> targets[name] }.flatten()
}

workflow DE{
    take: collection

    main:
    de = de_peak_meta()
    // DESAMPLES of the Snakemake template: the DE samples without the controls of the peak calling
    DESAMPLES = de.samples
    targets = de_targets(de.comps, de.spike)
    // DEPEAKSAF and DEPEAKGTF: files of the PEAKS run, a run without them stops here
    saf = de_peak_file(de, "consensus_${de.type}.saf")
    gtf = de_peak_file(de, "consensus_${de.type}.gtf.gz")

    // DEPEAKBAM: the filtered BAM of every DE sample
    featurecount_unique(Channel.fromList(DESAMPLES).map{ sample ->
        tuple(sample, de_count_meta(de, sample), sample_files(de.dir+"/FILTERED", sample, "_mapped_"+de.type+".bam")[0], saf)
    })
    prepare_count_table(de_count_files(featurecount_unique.out.cts, DESAMPLES).map{ found ->
        tuple([samples: DESAMPLES, type: de.type, reps: de.reps], found)
    })
    // the outputs of rule run_edger
    declared = de_target_files(targets, ['session', 'allM', 'allBCV', 'allQLD', 'allCorr', 'MDplot', 'vulcan', 'allN', 'res', 'sort'])
    run_edger(prepare_count_table.out.tables.map{ cnt, anno ->
        tuple([dir: de.dir, type: de.type, compare: de.compare, depara: de.depara, sort: targets.sort, declared: declared], cnt, anno, gtf)
    })
    // the tables sorted by p-value are filtered
    filter_significant(run_edger.out.sort.map{ found ->
        tuple([tbl: targets.sort, sig: targets.sig, sig_d: targets.sig_d, sig_u: targets.sig_u, pv: de.pv, lfc: de.lfc], found)
    })
    // the inputs of rule create_summary_snippet, in its order: the snippet waits for the
    // filtered tables as well
    reported = de_target_files(targets, ['allM', 'allBCV', 'allQLD', 'allCorr', 'MDplot', 'vulcan', 'allN', 'res', 'sort', 'session', 'sig', 'sig_d', 'sig_u'])
    create_summary_snippet(run_edger.out.declared.combine(filter_significant.out.sig.combine(filter_significant.out.sig_d).combine(filter_significant.out.sig_u)).map{ found ->
        tuple([files: reported], found)
    })

    emit:
    tbls = run_edger.out.tables
    sigtbls = filter_significant.out.sig
    figs = run_edger.out.figures
    snps = create_summary_snippet.out.snps
}
