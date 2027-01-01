COUNTBIN, COUNTENV = env_bin_from_config(config,'COUNTING')
keydict = sub_dict(tool_params(SAMPLES[0], None, config, 'COUNTING', COUNTENV)['OPTIONS'], ['INDEX'])
keydict["REF"] = REFERENCE
keydict["DECOY"] = path_for_name(DECOY, REFERENCE)
keydict["ENV"] = COUNTENV
# the annotation as the config has it, header.smk makes ANNOTATION absolute
keydict["ANNOTATION"] = path_for_name(XANNO or ANNO.get('GTF') or ANNO.get('GFF'), REFERENCE)
unik = get_dict_hash(keydict)

rule themall:
    input:  expand("COUNTS/{combo}/{file}/af_quant/alevin/quants_mat.mtx.gz", combo=combo, file=samplecond(SAMPLES, config))

if not FINISHED_INDEX:
    rule generate_index:
        input:  fa = REFERENCE,
                anno = ANNOTATION
        output: idx = directory(expand("{refd}/INDICES/{cenv}_{unikey}", refd=REFDIR, cenv=COUNTENV, unikey=unik)),
                idxfile = expand("{refd}/INDICES/{cenv}_{unikey}/index/simpleaf_index.json", refd=REFDIR, cenv=COUNTENV, unikey=unik),
                tmpfa = temp(expand("TMP/{cenv}/ref.fa", cenv=COUNTENV)),
                tmpanno = temp(expand("TMP/{cenv}/ref.gtf", cenv=COUNTENV))
        log:    expand("LOGS/{sets}/COUNTING/{cenv}/idx.log", sets=SETS, cenv=COUNTENV)
        conda:  ""+COUNTENV+".yaml"
        container: "oras://jfallmann/monsda:"+COUNTENV+""
        threads: MAXTHREAD
        params: mapp = COUNTBIN,
                ipara = lambda wildcards, input: tool_params(SAMPLES[0], None, config, 'COUNTING', COUNTENV)['OPTIONS'].get('INDEX', "--ref-type spliced+unspliced"),
                afhome = lambda wildcards, output: os.path.join(os.path.dirname(str(output.idx[0])), "af_home")
        shell:  "if [[ -f \"{output.idxfile}\" ]]; then touch {output.idxfile} && echo \"Found index, continue with quant\" ; else export ALEVIN_FRY_HOME={params.afhome}; mkdir -p {params.afhome}; {params.mapp} set-paths &>> {log}; zcat {input.fa} > {output.tmpfa} && zcat {input.anno} > {output.tmpanno} && {params.mapp} index --fasta {output.tmpfa} --gtf {output.tmpanno} -t {threads} {params.ipara} -o {output.idx} &> {log};fi"

if paired == 'paired' or paired == 'singlecell':
    rule counting:
        input:  r1 = expand("TRIMMED_FASTQ/{scombo}/{{file}}_R1_trimmed.fastq.gz", scombo=scombo),
                r2 = expand("TRIMMED_FASTQ/{scombo}/{{file}}_R2_trimmed.fastq.gz", scombo=scombo),
                idx = FINISHED_INDEX or rules.generate_index.output.idx[0],
                dummy = [] if FINISHED_INDEX else rules.generate_index.output.idxfile
        output: cnts = report("COUNTS/{combo}/{file}/af_quant/alevin/quants_mat.mtx.gz", category="COUNTING"),
                ctsdir = report(directory("COUNTS/{combo}/{file}"), category="COUNTING")
        log:    "LOGS/{combo}/{file}/COUNTING/simpleaf/simpleafquant.log"
        conda:  ""+COUNTENV+".yaml"
        container: "oras://jfallmann/monsda:"+COUNTENV+""
        threads: MAXTHREAD
        params: cpara = lambda wildcards: tool_params(wildcards.file, None, config, 'COUNTING', COUNTENV)['OPTIONS'].get('QUANT', "--chemistry 10xv3 --resolution cr-like --expected-ori fw --unfiltered-pl"),
                mapp = COUNTBIN,
                # a finished index comes without the home that generate_index sets up
                afhome = os.path.join(REFDIR, "INDICES", "af_home"),
                # simpleaf writes to af_quant below the directory it is given
                quantdir = lambda wildcards, output: str(output.ctsdir)
        shell: "export ALEVIN_FRY_HOME={params.afhome}; mkdir -p {output.ctsdir} {params.afhome}; [[ -f {params.afhome}/simpleaf_info.json ]] || {params.mapp} set-paths &> {log}; {params.mapp} quant --index {input.idx}/index --reads1 {input.r1} --reads2 {input.r2} -t {threads} {params.cpara} -o {params.quantdir} &>> {log} && gzip -c {params.quantdir}/af_quant/alevin/quants_mat.mtx > {output.cnts} 2>> {log}"
