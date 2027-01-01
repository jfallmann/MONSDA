MAPPERBIN, MAPPERENV = env_bin_from_config(config,'MAPPING')
keydict = sub_dict(tool_params(SAMPLES[0], None, config, 'MAPPING', MAPPERENV)['OPTIONS'], ['INDEX'])
keydict["REF"] = REFERENCE
keydict["DECOY"] = DECOY
keydict["ENV"] = MAPPERENV
unik = get_dict_hash(keydict)

rule generate_index:
    input:  fa = REFERENCE
    output: idx = INDEX,
            uidx = expand("{refd}/INDICES/{mape}_{unikey}.idx", refd=REFDIR, mape=MAPPERENV, unikey=unik),
            tmpfa = temp(expand("TMP/{mape}/ref.fa", mape=MAPPERENV))
    log:    expand("LOGS/{sets}/MAPPING/{mape}/idx.log", sets=SETS, mape=MAPPERENV)
    conda:  ""+MAPPERENV+".yaml"
    container: "oras://jfallmann/monsda:"+MAPPERENV+""
    threads: MAXTHREAD
    params: indexer=MAPPERBIN,
            ipara = lambda wildcards, input: tool_params(SAMPLES[0], None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('INDEX', ""),
            linkidx = lambda wildcards, output: str(os.path.abspath(output.uidx[0]))
    shell: "gzip -cdfq {input.fa} > {output.tmpfa} && {params.indexer} -t {threads} -d {output.uidx} {params.ipara} {output.tmpfa} 2> {log} && ln -s {params.linkidx} {output.idx}"

if MAPPING_PAIRED == 'paired':
    rule mapping:
        input:  q1 = "TRIMMED_FASTQ/{combo}/{file}_R1_trimmed.fastq.gz",
                q2 = "TRIMMED_FASTQ/{combo}/{file}_R2_trimmed.fastq.gz",
                uidx = rules.generate_index.output.uidx[0]
        output: mapped = temp(report("MAPPED/{combo}/{file}_mapped.sam.gz", category="MAPPING")),
                unmapbam = temp("UNMAPPED/{combo}/{file}_unmapped.bam"),
                unmapped1 = "UNMAPPED/{combo}/{file}_R1_unmapped.fastq.gz",
                unmapped2 = "UNMAPPED/{combo}/{file}_R2_unmapped.fastq.gz"
        log:    "LOGS/{combo}/{file}/MAPPING/rammap/mapping.log"
        conda:  ""+MAPPERENV+".yaml"
        container: "oras://jfallmann/monsda:"+MAPPERENV+""
        threads: MAXTHREAD
        params: mpara = lambda wildcards: tool_params(wildcards.file, None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('MAP', ""),
                mapp = MAPPERBIN
        shell: "{params.mapp} -t {threads} {params.mpara} {input.uidx} {input.q1} {input.q2} 2> {log}| samtools view -h -F 4 -U {output.unmapbam} - | gzip > {output.mapped} && samtools collate -u -O {output.unmapbam} | samtools fastq -n -c 6 -1 {output.unmapped1} -2 {output.unmapped2} -"

else:
    rule mapping:
        input:  query = ("TRIMMED_FASTQ/{combo}/{file}_R1_trimmed.fastq.gz" if (MAPPING_PAIRED != 'paired' and paired == 'paired') else "TRIMMED_FASTQ/{combo}/{file}_trimmed.fastq.gz"),
                uidx = rules.generate_index.output.uidx[0]
        output: mapped = temp(report("MAPPED/{combo}/{file}_mapped.sam.gz", category="MAPPING")),
                unmapbam = temp("UNMAPPED/{combo}/{file}_unmapped.bam"),
                unmapped = "UNMAPPED/{combo}/{file}_unmapped.fastq.gz"
        log:    "LOGS/{combo}/{file}/MAPPING/rammap/mapping.log"
        conda:  ""+MAPPERENV+".yaml"
        container: "oras://jfallmann/monsda:"+MAPPERENV+""
        threads: MAXTHREAD
        params: mpara = lambda wildcards: tool_params(wildcards.file, None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('MAP', ""),
                mapp = MAPPERBIN
        shell: "{params.mapp} -t {threads} {params.mpara} {input.uidx} {input.query} 2> {log}| samtools view -h -F 4 -U {output.unmapbam} - | gzip > {output.mapped} && samtools fastq -n {output.unmapbam} | pigz > {output.unmapped}"
