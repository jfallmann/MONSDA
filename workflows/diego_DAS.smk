DASBIN, DASENV = env_bin_from_config(config, 'DAS')
COUNTTOOL = tool_params(samplecond(SAMPLES, config)[0], None, config, "DAS", DASENV.split('_')[0])['OPTIONS'].get('COUNTTOOL', 'featureCounts')
if COUNTTOOL != 'featureCounts':
    raise ValueError(f"COUNTTOOL {COUNTTOOL!r} is not supported for DAS: only 'featureCounts' is valid (oarfish is DE-only, via gene-level aggregation)")
COUNTBIN, COUNTENV = [COUNTTOOL,'countreads_de']#env_bin_from_config(config,'COUNTING') ##PINNING subreads package to version 1.6.4 due to changes in 2.0.1 gene_id length cutoff that interfers

comparison = comparable_as_string(config,'DAS')
compstr = [i.split(":")[0] for i in comparison.split(",")]
usededup = config.get('RUNDEDUP', False)

rule themall:
    input:  dendrogram = expand("DAS/{combo}/Figures/DAS_DIEGO_{scombo}_{comparison}_figure_dendrogram.pdf", combo=combo, scombo=scombo, comparison=compstr),
            csv = expand("DAS/{combo}/Tables/DAS_DIEGO_{scombo}_{comparison}_table_results.csv", combo=combo, scombo=scombo, comparison=compstr),
            sig = expand("DAS/{combo}/Tables/Sig_DAS_DIEGO_{scombo}_{comparison}_table_results.csv", combo=combo, scombo=scombo, comparison=compstr),
            # sig_d = expand("DAS/{combo}/Tables/SigDOWN_DAS_DIEGO_{scombo}_{comparison}_table.csv", combo=combo, scombo=scombo, comparison=compstr),
            # sig_u = expand("DAS/{combo}/Tables/SigUP_DAS_DIEGO_{scombo}_{comparison}_table.csv", combo=combo, scombo=scombo, comparison=compstr),
            Rmd = expand("REPORTS/SUMMARY/RmdSnippets/{combo}.Rmd", combo=combo)


rule featurecount_unique:
    input:  reads = expand("MAPPED/{scombo}/{{file}}_mapped_sorted_unique.bam", scombo=scombo) if not usededup else expand("MAPPED/{scombo}/{{file}}_mapped_sorted_unique_dedup.bam", scombo=scombo)
    output: tmp   = temp("DAS/{combo}/Featurecounts/{file}_tmp.counts"),
            tmph = temp("DAS/{combo}/Featurecounts/{file}_tmp.head.gz"),
            tmpc = temp("DAS/{combo}/Featurecounts/{file}_tmp.count.gz"),
            cts   = "DAS/{combo}/Featurecounts/{file}_mapped_sorted_unique.counts.gz" if not usededup else "DAS/{combo}/Featurecounts/{file}_mapped_sorted_unique_dedup.counts.gz"
    log:    "LOGS/{combo}/{file}/DAS/diego/featurecounts_diego_unique.log"
    conda:  ""+COUNTENV+".yaml"
    container: "oras://jfallmann/monsda:"+COUNTENV+""
    threads: MAXTHREAD
    params: countb = COUNTBIN,
            anno = ANNOTATION,
            cpara = lambda wildcards: tool_params(wildcards.file, None, config, "DAS", DASENV.split('_')[0])['OPTIONS'].get('QUANT', ""),
            paired   = lambda x: '-p --countReadPairs' if DAS_PAIRED == 'paired' else '',
            stranded = lambda x: '-s 1' if DAS_STRANDED == 'fr' else '-s 2' if DAS_STRANDED == 'rf' else '',
            sortmem = get_sortmem
    shell:  "zcat {params.anno} | {params.countb} -T {threads} {params.cpara} {params.paired} {params.stranded} -a /dev/stdin -o {output.tmp} {input.reads} 2> {log} && head -n2 {output.tmp} |gzip > {output.tmph} && export LC_ALL=C && tail -n+3 {output.tmp}|sort --parallel={threads} -S {params.sortmem}G -T TMP -k1,1 -k2,2n -k3,3n -u |gzip >> {output.tmpc} && zcat {output.tmph} {output.tmpc} |gzip > {output.cts} && mv {output.tmp}.summary {output.cts}.summary"


rule create_samplemaps:
    input:  cnd  = expand(rules.featurecount_unique.output.cts, combo=combo, file=samplecond(SAMPLES, config))
    output: smap = "DAS/{combo}/Tables/{scombo}_samplemap.txt",
            cmap = "DAS/{combo}/Tables/{scombo}_groupings.txt"
    log:    "LOGS/{combo}/DAS/diego/{scombo}_create_samplemaps.log"
    conda:  ""+DASENV+".yaml"
    container: "oras://jfallmann/monsda:"+DASENV+""
    threads: 1
    params: slist = lambda wildcards, input: get_diego_samples(input.cnd, config, 'DAS'),
            clist = lambda wildcards, input: get_diego_groups(input.cnd, config, 'DAS'),
            bins = BINS
    shell:  "echo \'{params.slist}\' 1> {output.smap} 2>> {log} && echo \'{params.clist}\' 1> {output.cmap} 2>> {log}"


rule prepare_junction_usage_matrix:
    input:  smap = rules.create_samplemaps.output.smap,
            cnd  = expand(rules.featurecount_unique.output.cts, combo=combo, file=samplecond(SAMPLES, config))
    output: tbl = "DAS/{combo}/Tables/{scombo}_junction_table_dexdas.txt.gz",
            anno = "DAS/{combo}/Tables/{scombo}_ANNOTATION.gz"
    log:    "LOGS/{combo}/DAS/diego/prepare_{scombo}_junction_usage_matrix.log"
    conda:  ""+DASENV+".yaml"
    container: "oras://jfallmann/monsda:"+DASENV+""
    threads: 1
    params: bins = BINS,
            dereps = lambda wildcards, input: get_reps_file(input.cnd, config,'DAS'),
    shell:  "{params.bins}/Analysis/DAS/FeatureCounts2DIEGO.py {params.dereps} --table {output.tbl} --anno {output.anno} 2> {log}"


rule create_contrast_files:
    input:  anno = expand(rules.prepare_junction_usage_matrix.output.anno, combo=combo, scombo=scombo)
    output: contrast = expand("DAS/{combo}/Tables/{scombo}_{comparison}_contrast.txt", combo=combo, scombo=scombo, comparison=compstr)
    log:    expand("LOGS/{combo}/DAS/diego/create_contrast_files.log", combo=combo)
    conda:  ""+DASENV+".yaml"
    container: "oras://jfallmann/monsda:"+DASENV+""
    threads: 1
    params: bins = BINS,
            compare=comparison,
            outdir = 'DAS/'+combo+'/Tables',
            pcombo = scombo if scombo != '' else 'none'
    shell:  "zcat {input.anno} | python3 {params.bins}/Analysis/DAS/diego_contrast_files.py -a /dev/stdin -b {params.pcombo} -c {params.compare} -o {params.outdir} 2> {log}"


rule run_diego:
    input:  tbl = expand(rules.prepare_junction_usage_matrix.output.tbl, combo=combo, scombo=scombo),
            contrast = expand(rules.create_contrast_files.output.contrast, combo=combo, scombo=scombo)
    output: dendrogram = rules.themall.input.dendrogram,
            csv = rules.themall.input.csv
    log:    expand("LOGS/{combo}_{scombo}_{comparison}/DAS/diego/run_diego.log", combo=combo, comparison=compstr, scombo=scombo)
    conda:  ""+DASENV+".yaml"
    container: "oras://jfallmann/monsda:"+DASENV+""
    threads: MAXTHREAD
    params: bins   = str.join(os.sep, [BINS, DASBIN]),
            dpara = lambda x: tool_params(samplecond(SAMPLES, config)[0], None, config, "DAS", DASENV.split('_')[0])['OPTIONS'].get('DAS', ""),
            compare = compstr,
            outfile = [i.replace(".pdf","") for i in expand("DAS/{combo}/Figures/DAS_DIEGO_{scombo}_{comparison}_figure_dendrogram.pdf", combo=combo, scombo=scombo, comparison=compstr)]
    shell:  "arr=({input.contrast}); orr=({params.outfile}); orrt=({log}); for i in ${{!arr[@]}}; do basecond=$(head -n 1 ${{arr[$i]}} | awk \'{{print $1}}\'); zcat {input.tbl} | {params.bins} -a /dev/stdin -b ${{arr[$i]}} -x $basecond -e -f ${{orr[$i]}} &> ${{orrt[$i]}};done; arr=({input.contrast}); orr=({output.csv}); orrt=({log}); for i in ${{!arr[@]}}; do basecond=$(head -n 1 ${{arr[$i]}} | awk \'{{print $1}}\'); zcat {input.tbl} | {params.bins} -a /dev/stdin -b ${{arr[$i]}} -x $basecond {params.dpara} 1> ${{orr[$i]}} 2>> ${{orrt[$i]}};done"


rule filter_significant:
    input:  csv = rules.run_diego.output.csv
    output: sig = rules.themall.input.sig
    log:    expand("LOGS/{combo}/DAS/diego/filter_diegoDAS.log", combo=combo)
    conda:  ""+DASENV+".yaml"
    container: "oras://jfallmann/monsda:"+DASENV+""
    threads: 1
    params: pv_cut = get_cutoff_as_string(config, 'DAS', 'padj'),
            lfc_cut = get_cutoff_as_string(config, 'DAS', 'lfc'),
            bins = BINS
    shell: "arr=({input.csv}); orr=({output.sig}); for i in \"${{!arr[@]}}\"; do a=\"${{arr[$i]}}\"; if [[ -s \"$a\" ]];then python3 {params.bins}/Analysis/filter_significant.py --flag-column significant --flag-value yes --input \"$a\" --output-sig \"${{orr[$i]}}\"; else touch \"${{orr[$i]}}\"; fi; done 2> {log}"


rule convertPDF:
    input: rules.run_diego.output.dendrogram
    output: dendrogram = expand("DAS/{combo}/Figures/DAS_DIEGO_{scombo}_{comparison}_figure_dendrogram.png", combo=combo, scombo=scombo, comparison=compstr)
    log:    expand("LOGS/{combo}_{scombo}_{comparison}/DAS/diego/convertPDF.log", combo=combo, comparison=compstr, scombo=scombo)
    conda:  ""+DASENV+".yaml"
    container: "oras://jfallmann/monsda:"+DASENV+""
    threads: MAXTHREAD
    shell: "for pdfile in {input} ; do convert -verbose -density 500 -resize '800' $pdfile ${{pdfile%pdf}}png; done"


rule create_summary_snippet:
    input:  rules.convertPDF.output.dendrogram,
            rules.themall.input.csv,
            rules.themall.input.sig
            #rules.run_diego.output.sig_d,
            #rules.run_diego.output.sig_u
    output: rules.themall.input.Rmd
    log:    expand("LOGS/{combo}/DAS/diego/create_summary_snippet.log", combo=combo)
    conda:  ""+DASENV+".yaml"
    container: "oras://jfallmann/monsda:"+DASENV+""
    threads: int(MAXTHREAD-1) if int(MAXTHREAD-1) >= 1 else 1
    params: bins = BINS,
            abspathfiles = lambda w, input: [os.path.abspath(x) for x in input]
    shell:  "python3 {params.bins}/Analysis/RmdCreator.py --files {params.abspathfiles} --output {output} --env {DASENV} --loglevel DEBUG 2>> {log}"
