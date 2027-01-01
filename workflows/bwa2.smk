MAPPERBIN, MAPPERENV = env_bin_from_config(config,'MAPPING')
keydict = sub_dict(tool_params(SAMPLES[0], None, config, "MAPPING", MAPPERENV)["OPTIONS"],["INDEX"],)
keydict["REF"] = REFERENCE
keydict["DECOY"] = DECOY
keydict["ENV"] = MAPPERENV
unik = get_dict_hash(keydict)

rule generate_index:
    input:  ref = REFERENCE
    output: idx = directory(INDEX),
            uidx = expand("{refd}/INDICES/{mape}_{unikey}/{pref}", refd=REFDIR, mape=MAPPERENV, unikey=unik, pref=PREFIX)
    log:    expand("LOGS/{sets}/MAPPING/{mape}/idx.log", sets=SETS, mape=MAPPERENV)
    conda:  ""+MAPPERENV+".yaml"
    container: "oras://jfallmann/monsda:"+MAPPERENV+""
    threads: 1
    params: indexer = MAPPERBIN.split(' ')[0],
            ipara = lambda wildcards, input: tool_params(SAMPLES[0], None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('INDEX', ""),
            linkidx = lambda wildcards, output: str(os.path.abspath(str.join(os.sep, str(output.uidx[0]).split(os.sep)[:-1]))) if PREFIX != '' else str(os.path.abspath(str(output.uidx[0]))),
            tolink = lambda wildcards, output: str(os.path.abspath(str.join(os.sep, str(output.idx).split(os.sep)[:-1])))
    shell:  "if [[ -f \"{output.uidx}\\/*\" ]]; then ln -fs {params.linkidx} {output.idx} && touch {output.uidx} && echo \"Found bwa index, continue with mapping\" ; else {params.indexer} index -p {output.uidx} {params.ipara} {input.ref} 2> {log} && ln -fs {params.linkidx} {output.idx} && touch {output.uidx};fi"

if MAPPING_PAIRED == 'paired':
	rule mapping:
		input:  r1 = "TRIMMED_FASTQ/{combo}/{file}_R1_trimmed.fastq.gz",
				r2 = "TRIMMED_FASTQ/{combo}/{file}_R2_trimmed.fastq.gz",
				index = rules.generate_index.output.uidx,
				ref = REFERENCE
		output: mapped = temp(report("MAPPED/{combo}/{file}_mapped.sam.gz", category="MAPPING")),
				unmapbam = temp("UNMAPPED/{combo}/{file}_unmapped.bam"),
				unmapped1 = "UNMAPPED/{combo}/{file}_R1_unmapped.fastq.gz",
				unmapped2 = "UNMAPPED/{combo}/{file}_R2_unmapped.fastq.gz"
		log:    "LOGS/{combo}/{file}/MAPPING/bwa2/mapping.log"
		conda:  ""+MAPPERENV+".yaml"
		container: "oras://jfallmann/monsda:"+MAPPERENV+""
		threads: MAXTHREAD
		params: mpara = lambda wildcards: tool_params(wildcards.file, None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get("MAP", ""),
				mapp = MAPPERBIN
				#idx = lambda wildcards, input: str.join(os.sep,[str(input.index), PREFIX]) if PREFIX != '' else input.index
		shell: "{params.mapp} mem {params.mpara} -t {threads} {input.index} {input.r1} {input.r2}  2> {log}| samtools view -h -F 4 -U {output.unmapbam} - | gzip > {output.mapped} && samtools collate -u -O {output.unmapbam} | samtools fastq -n -c 6 -1 {output.unmapped1} -2 {output.unmapped2} -"

else:
	rule mapping:
		input:  query = ("TRIMMED_FASTQ/{combo}/{file}_R1_trimmed.fastq.gz" if (MAPPING_PAIRED != 'paired' and paired == 'paired') else "TRIMMED_FASTQ/{combo}/{file}_trimmed.fastq.gz"),
				uidx = rules.generate_index.output.uidx[0],
				ref = REFERENCE
		output: mapped = temp(report("MAPPED/{combo}/{file}_mapped.sam.gz", category="MAPPING")),
				unmapbam = temp("UNMAPPED/{combo}/{file}_unmapped.bam"),
				unmapped = "UNMAPPED/{combo}/{file}_unmapped.fastq.gz"
		log:    "LOGS/{combo}/{file}/MAPPING/bwa2/mapping.log"
		conda:  ""+MAPPERENV+".yaml"
		container: "oras://jfallmann/monsda:"+MAPPERENV+""
		threads: MAXTHREAD
		params: mpara = lambda wildcards: tool_params(wildcards.file, None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('MAP', ""),
				mapp = MAPPERBIN
				#idx = lambda wildcards, input: str.join(os.sep,[str(input.index), PREFIX]) if PREFIX != '' else input.index
		shell:  "{params.mapp} mem {params.mpara} -t {threads} {input.uidx} {input.query} 2> {log}| samtools view -h -F 4 -U {output.unmapbam} - | gzip > {output.mapped} && samtools fastq -n {output.unmapbam} | pigz > {output.unmapped}"