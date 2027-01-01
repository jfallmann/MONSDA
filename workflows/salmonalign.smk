MAPPERBIN, MAPPERENV = env_bin_from_config(config,'MAPPING')
MAPPERYAML = MAPPERBIN
keydict = sub_dict(tool_params(SAMPLES[0], None, config, 'MAPPING', MAPPERENV)['OPTIONS'], ['INDEX'])
keydict["REF"] = REFERENCE
keydict["DECOY"] = DECOY
keydict["ENV"] = MAPPERENV
unik = get_dict_hash(keydict)

rule generate_index:
    input:  fa = REFERENCE
    output: idx = directory(INDEX),
            uidx = directory(expand("{refd}/INDICES/{mape}_{unikey}", refd=REFDIR, mape=MAPPERENV, unikey=unik))
    log:    expand("LOGS/{sets}/MAPPING/{mape}/idx.log", sets=SETS, mape=MAPPERENV)
    conda:  ""+MAPPERYAML+".yaml"
    container: "oras://jfallmann/monsda:"+MAPPERYAML+""
    threads: MAXTHREAD
    params: indexer=MAPPERBIN,
            ipara = lambda wildcards, input: tool_params(SAMPLES[0], None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('INDEX', ""),
            decoy = f"-d {os.path.abspath(DECOY)}" if DECOY else '',
            linkidx = lambda wildcards, output: str(os.path.abspath(output.uidx[0]))
    shell: "{params.indexer} index {params.ipara} {params.decoy} -p {threads} -t {input.fa} -i {output.uidx} &>> {log} && ln -fs {params.linkidx} {output.idx}"

# salmon ends with an error for a sample without reads
if MAPPING_PAIRED == 'paired':
    rule mapping:
        input:  q1 = "TRIMMED_FASTQ/{combo}/{file}_R1_trimmed.fastq.gz",
                q2 = "TRIMMED_FASTQ/{combo}/{file}_R2_trimmed.fastq.gz",
                uidx = rules.generate_index.output.uidx[0]
        output: mapped = temp(report("MAPPED/{combo}/{file}_mapped.sam.gz", category="MAPPING")),
                unmapbam = temp("UNMAPPED/{combo}/{file}_unmapped.bam"),
                unmapped1 = "UNMAPPED/{combo}/{file}_R1_unmapped.fastq.gz",
                unmapped2 = "UNMAPPED/{combo}/{file}_R2_unmapped.fastq.gz"
        log:    "LOGS/{combo}/{file}/MAPPING/salmon/mapping.log"
        conda:  ""+MAPPERYAML+".yaml"
        container: "oras://jfallmann/monsda:"+MAPPERYAML+""
        threads: MAXTHREAD
        params: mpara = lambda wildcards: tool_params(wildcards.file, None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('MAP', ""),
                mapp = MAPPERBIN,
                stranded = lambda x: '-l ISF' if (MAPPING_STRANDED == 'fr' or MAPPING_STRANDED == 'ISF') else '-l ISR' if (MAPPING_STRANDED == 'rf' or MAPPING_STRANDED == 'ISR') else '-l IU',
                outdir = lambda wildcards: "MAPPED/"+wildcards.combo+"/"+wildcards.file+"_salmonalign"
        shell: "first=$(zcat {input.q1} | head -c 1 | tr '\\0\\n' __) || [[ -n $first ]]; {{ {params.mapp} quant -p {threads} -i {input.uidx} {params.stranded} {params.mpara} --writeMappings=/dev/stdout -o {params.outdir} -1 {input.q1} -2 {input.q2} 2> {log} || [[ -z $first ]]; }} | samtools view -h -F 4 -U {output.unmapbam} - | gzip > {output.mapped} && samtools collate -u -O {output.unmapbam} | samtools fastq -n -c 6 -1 {output.unmapped1} -2 {output.unmapped2} -"

else:
    rule mapping:
        input:  query = ("TRIMMED_FASTQ/{combo}/{file}_R1_trimmed.fastq.gz" if (MAPPING_PAIRED != 'paired' and paired == 'paired') else "TRIMMED_FASTQ/{combo}/{file}_trimmed.fastq.gz"),
                uidx = rules.generate_index.output.uidx[0]
        output: mapped = temp(report("MAPPED/{combo}/{file}_mapped.sam.gz", category="MAPPING")),
                unmapbam = temp("UNMAPPED/{combo}/{file}_unmapped.bam"),
                unmapped = "UNMAPPED/{combo}/{file}_unmapped.fastq.gz"
        log:    "LOGS/{combo}/{file}/MAPPING/salmon/mapping.log"
        conda:  ""+MAPPERYAML+".yaml"
        container: "oras://jfallmann/monsda:"+MAPPERYAML+""
        threads: MAXTHREAD
        params: mpara = lambda wildcards: tool_params(wildcards.file, None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('MAP', ""),
                mapp = MAPPERBIN,
                stranded = lambda x: '-l SF' if (MAPPING_STRANDED == 'fr' or MAPPING_STRANDED == 'SF') else '-l SR' if (MAPPING_STRANDED == 'rf' or MAPPING_STRANDED == 'SR') else '-l U',
                outdir = lambda wildcards: "MAPPED/"+wildcards.combo+"/"+wildcards.file+"_salmonalign"
        shell: "first=$(zcat {input.query} | head -c 1 | tr '\\0\\n' __) || [[ -n $first ]]; {{ {params.mapp} quant -p {threads} -i {input.uidx} {params.stranded} {params.mpara} --writeMappings=/dev/stdout -o {params.outdir} -r {input.query} 2> {log} || [[ -z $first ]]; }} | samtools view -h -F 4 -U {output.unmapbam} - | gzip > {output.mapped} && samtools fastq -n {output.unmapbam} | pigz > {output.unmapped}"
