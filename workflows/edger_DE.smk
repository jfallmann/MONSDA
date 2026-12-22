from MONSDA.Params import de_counton, resolve_peak_env, peak_sequencing, de_peak_guard, without_excluded

DEBIN, DEENV = env_bin_from_config(config, 'DE')
# DE on the consensus peaks of a PEAKS run, opt-in with "COUNTON": "peaks" at the top level of DE.
# The reads are counted with featureCounts on the consensus set (its SAF file) in the filtered BAMs
# of the PEAKS run of the MACS tool that resolve_peak_env returns, R gets the GTF of the same set.
# These are files of a finished PEAKS run, nothing of it is rebuilt here. BAM type as in gene mode.
# The controls of the peak calling are no DE samples: SAMPLES of the sub-config comes without them.
# The tool options below are read for the first DE sample: in gene mode that is the first sample of
# SAMPLES as before, in peak mode SAMPLES can start with a sample that is not counted.
# The samples in EXCLUDE of DE (a sample name, or the name with its condition path) are no DE samples
# in both modes: SAMPLES of the header are the samples of SETTINGS, the list is taken out of them here.
DEONPEAKS = de_counton(config) == 'peaks'
DESAMPLES = without_excluded(samplecond(config['SAMPLES'] if DEONPEAKS else SAMPLES, config), config, 'DE')

COUNTTOOL = tool_params(DESAMPLES[0], None, config, "DE", DEENV.split('_')[0])['OPTIONS'].get('COUNTTOOL', 'featureCounts')
if COUNTTOOL == 'featureCounts':
    COUNTBIN, COUNTENV = ['featureCounts', 'countreads_de']#env_bin_from_config(config,'COUNTING') ##PINNING subreads package to version 1.6.4 due to changes in 2.0.1 gene_id length cutoff that interfers
else:
    COUNTBIN, COUNTENV = [COUNTTOOL, COUNTTOOL]

comparison = comparable_as_string(config, 'DE', DESAMPLES)
compstr = [i.split(":")[0] for i in comparison.split(",")]
usededup = config.get('RUNDEDUP', False)
usespike = True if "controlgenes=" in tool_params(DESAMPLES[0], None, config, "DE", DEENV.split('_')[0])['OPTIONS'].get('DE', "") else False
postde_enabled = config.get('DE', {}).get('POSTDE', {}).get('enabled', False)
postde_inputs = config.get('DE', {}).get('POSTDE', {}).get('inputs', '') if postde_enabled else ''
postde_flag = '1' if postde_enabled else '0'

if DEONPEAKS:
    DEPEAKTOOL = resolve_peak_env(config)
    DEPEAKDIR = os.sep.join([x for x in ['PEAKS', scombo, resolve_peak_env(config, rundir=True)] if x])
    DEPEAKTYPE = 'sorted_unique_dedup' if usededup else 'sorted_unique'
    DEPEAKBAM = DEPEAKDIR+"/FILTERED/{file}_mapped_"+DEPEAKTYPE+".bam"
    DEPEAKSAF = DEPEAKDIR+"/CONSENSUS/consensus_"+DEPEAKTYPE+".saf"
    DEPEAKGTF = DEPEAKDIR+"/CONSENSUS/consensus_"+DEPEAKTYPE+".gtf.gz"
    log.info('DE on consensus peaks: '+DEPEAKSAF+', samples: '+str(DESAMPLES))

rule themall:
    input:  session = expand("DE/{combo}/DE_EDGER_{scombo}_SESSION.gz", combo=combo, scombo=scombo),
            allM    = expand("DE/{combo}/Figures/DE_EDGER_{scombo}_DataSet_figure_AllConditionsMDS.png", combo=combo, scombo=scombo),
            allBCV  = expand("DE/{combo}/Figures/DE_EDGER_{scombo}_DataSet_figure_AllConditionsBCV.png", combo=combo, scombo=scombo),
            allQLD  = expand("DE/{combo}/Figures/DE_EDGER_{scombo}_DataSet_figure_AllConditionsQLDisp.png", combo=combo, scombo=scombo),
            allCorr = expand("DE/{combo}/Figures/DE_EDGER_{scombo}_DataSet_figure_AllConditionsCorrelation.png", combo=combo, scombo=scombo),
            MDplot  = expand("DE/{combo}/Figures/DE_EDGER_{scombo}_{comparison}_figure_MD.png", combo=combo, comparison=compstr, scombo=scombo),
            vulcan  = expand("DE/{combo}/Figures/DE_EDGER_{scombo}_{comparison}_figure_Volcano.pdf", combo=combo, comparison=compstr, scombo=scombo),
            allN    = expand("DE/{combo}/Tables/DE_EDGER_{scombo}_DataSet_table_AllConditionsNormalized.tsv.gz", combo=combo, scombo=scombo),
            res     = expand("DE/{combo}/Tables/DE_EDGER_{scombo}_{comparison}_table_results.tsv.gz", combo=combo, comparison = compstr, scombo=scombo) if not usespike else expand("DE/{combo}/Tables/DE_EDGER_{scombo}_{comparison}_table_results_norm.tsv.gz", combo=combo, comparison = compstr, scombo=scombo),
            sort    = expand("DE/{combo}/Tables/DE_EDGER_{scombo}_{comparison}_table_results{sort}.tsv.gz", combo=combo, comparison=compstr, scombo=scombo, sort=["PValueSorted"]) if not usespike else expand("DE/{combo}/Tables/DE_EDGER_{scombo}_{comparison}_table_results{sort}_norm.tsv.gz", combo=combo, comparison=compstr, scombo=scombo, sort=["PValueSorted"]),
            sig     = expand("DE/{combo}/Tables/Sig_DE_EDGER_{scombo}_{comparison}_table_results.tsv.gz", combo=combo, comparison = compstr, scombo=scombo) if not usespike else expand("DE/{combo}/Tables/Sig_DE_EDGER_{scombo}_{comparison}_table_results_norm.tsv.gz", combo=combo, comparison = compstr, scombo=scombo),
            sig_u   = expand("DE/{combo}/Tables/SigUP_DE_EDGER_{scombo}_{comparison}_table_results.tsv.gz", combo=combo, comparison = compstr, scombo=scombo) if not usespike else expand("DE/{combo}/Tables/SigUP_DE_EDGER_{scombo}_{comparison}_table_results_norm.tsv.gz", combo=combo, comparison = compstr, scombo=scombo),
            sig_d   = expand("DE/{combo}/Tables/SigDOWN_DE_EDGER_{scombo}_{comparison}_table_results.tsv.gz", combo=combo, comparison = compstr, scombo=scombo) if not usespike else expand("DE/{combo}/Tables/SigDOWN_DE_EDGER_{scombo}_{comparison}_table_results_norm.tsv.gz", combo=combo, comparison = compstr, scombo=scombo),
            Rmd     = expand("REPORTS/SUMMARY/RmdSnippets/{combo}.Rmd", combo=combo),
            postde = expand("POSTDE/{combo}", combo=combo) if postde_enabled else []

if not DEONPEAKS:
    rule decompress_annotation:
        input:  anno = ANNOTATION
        output: anno = temp("DE/{combo}/Featurecounts/annotation.gtf")
        log:    "LOGS/{combo}/DE/edger/decompress_annotation.log"
        conda:  ""+COUNTENV+".yaml"
        container: "oras://jfallmann/monsda:"+COUNTENV+""
        threads: 1
        shell:  "zcat -f {input.anno} > {output.anno} 2> {log}; if [ ! -s {output.anno} ]; then echo 'ERROR: decompressed annotation from {input.anno} is empty, check source file and filesystem' >> {log}; exit 1; fi"

if COUNTTOOL == 'featureCounts':
    # one rule for both modes: on consensus peaks the SAF is the annotation, the strand is not used
    # (-s 0 after the QUANT options, the last one counts) and single-end or paired-end is what the
    # PEAKS run resolved for the sample, its filtered BAM is counted. The checks of peak mode
    # (de_peak_guard: empty consensus set, BAM without reads) stop before counting; they are a
    # param that is empty in gene mode, so the command there is the one without them
    DECOUNTLOG = "LOGS/{combo}/{file}/DE/edger/featurecounts_edger_unique.log"
    rule featurecount_unique:
        input:  reads = DEPEAKBAM if DEONPEAKS else expand("MAPPED/{scombo}/{{file}}_mapped_sorted_unique.bam", scombo=scombo) if not usededup else expand("MAPPED/{scombo}/{{file}}_mapped_sorted_unique_dedup.bam", scombo=scombo),
                anno  = DEPEAKSAF if DEONPEAKS else rules.decompress_annotation.output.anno
        output: tmp   = temp("DE/{combo}/Featurecounts/{file}_tmp.counts"),
                tmph  = temp("DE/{combo}/Featurecounts/{file}_tmp.head.gz"),
                tmpc  = temp("DE/{combo}/Featurecounts/{file}_tmp.count.gz"),
                cts   = "DE/{combo}/Featurecounts/{file}_mapped_sorted_unique.counts.gz" if not usededup else "DE/{combo}/Featurecounts/{file}_mapped_sorted_unique_dedup.counts.gz"
        log:    DECOUNTLOG
        conda:  ""+COUNTENV+".yaml"
        container: "oras://jfallmann/monsda:"+COUNTENV+""
        threads: MAXTHREAD
        params: countb = COUNTBIN,
                cpara = lambda wildcards: tool_params(wildcards.file, None, config, "DE", DEENV.split('_')[0])['OPTIONS'].get('QUANT', ""),
                paired   = lambda wildcards: '-p --countReadPairs' if (peak_sequencing(wildcards.file, config, DEPEAKTOOL) if DEONPEAKS else DE_PAIRED) == 'paired' else '',
                stranded = lambda x: '-s 0 -F SAF' if DEONPEAKS else '-s 1' if DE_STRANDED == 'fr' else '-s 2' if DE_STRANDED == 'rf' else '',
                peakcheck = lambda wildcards, input, threads: de_peak_guard(input.anno, input.reads, DECOUNTLOG.format(combo=wildcards.combo, file=wildcards.file), threads, wildcards.file) if DEONPEAKS else '',
                sortmem = get_sortmem,
                prefix = lambda wildcards: "DE/"+combo+"/Featurecounts/"+wildcards.file
        shell:  "mkdir -p $(dirname {params.prefix}); {params.peakcheck}{params.countb} -T {threads} {params.cpara} {params.paired} {params.stranded} -a {input.anno} -o {output.tmp} {input.reads} 2> {log} && head -n2 {output.tmp} |gzip > {output.tmph} && export LC_ALL=C; tail -n+3 {output.tmp}|sort --parallel={threads} -S {params.sortmem}G -T TMP -k1,1 -k2,2n -k3,3n -u |gzip >> {output.tmpc} && zcat {output.tmph} {output.tmpc} |gzip > {output.cts} && mv {output.tmp}.summary {output.cts}.summary"
else:
    rule decompress_genome:
        input:  fa = REFERENCE
        output: fa = temp("DE/{combo}/Featurecounts/genome.fa")
        log:    "LOGS/{combo}/DE/edger/decompress_genome.log"
        conda:  ""+COUNTENV+".yaml"
        container: "oras://jfallmann/monsda:"+COUNTENV+""
        threads: 1
        shell:  "zcat -f {input.fa} > {output.fa} 2> {log}; if [ ! -s {output.fa} ]; then echo 'ERROR: decompressed genome from {input.fa} is empty, check source file and filesystem' >> {log}; exit 1; fi"

    # Long-read quantifiers (e.g. oarfish) quantify directly from the
    # genome-mapped BAM and are aggregated to gene level afterwards.
    rule featurecount_unique:
        input:  reads = expand("MAPPED/{scombo}/{{file}}_mapped_sorted.bam", scombo=scombo),
                anno  = rules.decompress_annotation.output.anno,
                gfa   = rules.decompress_genome.output.fa
        output: cts   = "DE/{combo}/Featurecounts/{file}_mapped_sorted_unique.counts.gz" if not usededup else "DE/{combo}/Featurecounts/{file}_mapped_sorted_unique_dedup.counts.gz"
        log:    "LOGS/{combo}/{file}/DE/edger/"+COUNTENV+"_edger_unique.log"
        conda:  ""+COUNTENV+".yaml"
        container: "oras://jfallmann/monsda:"+COUNTENV+""
        threads: MAXTHREAD
        params: countb = COUNTBIN,
                origanno = ANNOTATION,
                ref = REFERENCE,
                cpara = lambda wildcards: tool_params(wildcards.file, None, config, "DE", DEENV.split('_')[0])['OPTIONS'].get('QUANT', ""),
                bins = BINS,
                prefix = lambda wildcards: "DE/"+combo+"/Featurecounts/"+wildcards.file
        shell:  "mkdir -p $(dirname {params.prefix}); samtools collate -@ {threads} -o {params.prefix}_namecollated.bam {input.reads} 2> {log}; {params.countb} --threads {threads} --genome-alignments {params.prefix}_namecollated.bam --annotation {input.anno} --genome-fasta {input.gfa} {params.cpara} --output {params.prefix} 2>> {log} && rm -f {params.prefix}_namecollated.bam && python3 {params.bins}/Analysis/oarfish_to_featurecounts.py -i {params.prefix}.quant -g {params.origanno} -s {wildcards.file}_mapped_sorted.bam -o {output.cts} 2>> {log}"

rule prepare_count_table:
    input:   cnd  = expand(rules.featurecount_unique.output.cts, combo=combo, file=DESAMPLES)
    output:  tbl  = "DE/{combo}/Tables/{scombo}_COUNTS.gz",
             anno = "DE/{combo}/Tables/{scombo}_ANNOTATION.gz"
    log:     "LOGS/{combo}/DE/edger/{scombo}_prepare_count_table.log"
    conda:   ""+DEENV+".yaml"
    container: "oras://jfallmann/monsda:"+DEENV+""
    threads: 1
    params:  dereps = lambda wildcards, input: get_reps_file(input.cnd, config, 'DE'),
             bins = BINS
    shell: "{params.bins}/Analysis/build_count_table.py {params.dereps} --table {output.tbl} --anno {output.anno} 2> {log}"

rule run_edger:
    input:  tbl  = expand(rules.prepare_count_table.output.tbl, combo=combo, scombo=scombo),
            anno = expand(rules.prepare_count_table.output.anno, combo=combo, scombo=scombo),
            pgtf = DEPEAKGTF if DEONPEAKS else []
    output: session = rules.themall.input.session,
            allM    = rules.themall.input.allM,
            allBCV  = rules.themall.input.allBCV,
            allQLD  = rules.themall.input.allQLD,
            allCorr = rules.themall.input.allCorr,
            MDplot  = rules.themall.input.MDplot,
            vulcan  = rules.themall.input.vulcan,
            allN    = rules.themall.input.allN,
            res     = rules.themall.input.res,
            sort    = rules.themall.input.sort,
            bundle = expand("DE/{combo}/DE_edger_{scombo}_postde.rds", combo=combo, scombo=scombo) if postde_enabled else []
    log:    expand("LOGS/{combo}/DE/edger/run_edger.log", combo=combo)
    conda:  ""+DEENV+".yaml"
    container: "oras://jfallmann/monsda:"+DEENV+""
    threads: int(MAXTHREAD-1) if int(MAXTHREAD-1) >= 1 else 1
    params: bins   = str.join(os.sep,[BINS, DEBIN]),
            outdir = 'DE/'+combo,
            compare = comparison,
            pcombo = scombo if scombo != '' else 'none',
            ref = os.path.abspath(DEPEAKGTF) if DEONPEAKS else ANNOTATION,
            depara = lambda wildcards: tool_params(DESAMPLES[0], None, config, "DE", DEENV.split('_')[0])['OPTIONS'].get('DE', "")
    shell: "MONSDA_POSTDE={postde_flag} Rscript --no-environ --no-restore --no-save {params.bins} {input.anno} {input.tbl} {params.ref} {params.outdir} {params.compare} {params.pcombo} {threads} \'{params.depara}\' 2> {log}"

rule filter_significant:
    input:  tbl = rules.run_edger.output.sort
    output: sig = rules.themall.input.sig,
            sig_d = rules.themall.input.sig_d,
            sig_u = rules.themall.input.sig_u
    log:    expand("LOGS/{combo}/DE/edger/filter_edgerDE.log", combo=combo)
    conda:  ""+DEENV+".yaml"
    container: "oras://jfallmann/monsda:"+DEENV+""
    threads: 1
    params: pv_cut = get_cutoff_as_string(config, 'DE', 'padj'),
            lfc_cut = get_cutoff_as_string(config, 'DE', 'lfc'),
            bins = BINS
    shell: "set +o pipefail; arr=({input.tbl}); orr=({output.sig}); orrt=({output.sig_d}); orrr=({output.sig_u}); for i in \"${{!arr[@]}}\"; do a=\"${{arr[$i]}}\"; if [[ -s \"$a\" ]];then python3 {params.bins}/Analysis/filter_significant.py --effect-column log2FoldChange --adjusted-p-column padj --p-cutoff {params.pv_cut} --lfc-cutoff {params.lfc_cut} --input \"$a\" --output-sig \"${{orr[$i]}}\" --output-up \"${{orrr[$i]}}\" --output-down \"${{orrt[$i]}}\"; else touch \"${{orr[$i]}}\" \"${{orrt[$i]}}\" \"${{orrr[$i]}}\"; fi;done 2> {log}"


rule create_summary_snippet:
    input:  rules.run_edger.output.allM,
            rules.run_edger.output.allBCV,
            rules.run_edger.output.allQLD,
            rules.run_edger.output.allCorr,
            rules.run_edger.output.MDplot,
            rules.run_edger.output.vulcan,
            rules.run_edger.output.allN,
            rules.run_edger.output.res,
            rules.run_edger.output.sort,
            rules.run_edger.output.session,
            rules.filter_significant.output.sig,
            rules.filter_significant.output.sig_d,
            rules.filter_significant.output.sig_u
    output: rules.themall.input.Rmd
    log:    expand("LOGS/{combo}/DE/edger/create_summary_snippet.log", combo=combo)
    conda:  ""+DEENV+".yaml"
    container: "oras://jfallmann/monsda:"+DEENV+""
    threads: int(MAXTHREAD-1) if int(MAXTHREAD-1) >= 1 else 1
    params: bins = BINS,
            abspathfiles = lambda w, input: [os.path.abspath(x) for x in input]
    shell:  "python3 {params.bins}/Analysis/RmdCreator.py --files {params.abspathfiles} --output {output} --env {DEENV} --loglevel DEBUG 2>> {log}"

if postde_enabled:
    rule postde:
        input:  bundle = rules.run_edger.output.bundle,
                staged = postde_inputs,
                config = os.path.join(postde_inputs, "config.json")
        output: outdir = directory(expand("POSTDE/{combo}", combo=combo))
        log:    os.path.abspath(os.path.join("LOGS", combo, "DE", "edger", "postde.log"))
        conda:  "postde.yaml"
        container: "oras://jfallmann/monsda:postde"
        threads: 1
        params: bundle = lambda w, input: os.path.abspath(input.bundle[0]),
                outdir = lambda w: os.path.abspath(os.path.join("POSTDE", combo)),
                script = os.path.join(BINS, "Analysis", "PostDE", "run.R")
        shell:  "(cd {input.staged:q} && Rscript {params.script:q} --bundle {params.bundle:q} --config config.json --output {params.outdir:q}) 2> {log:q} && test -s {params.outdir:q}/manifest.json"
