MAPPERBIN, MAPPERENV = env_bin_from_config(config, 'MAPPING')
keydict = sub_dict(tool_params(SAMPLES[0], None, config, 'MAPPING', MAPPERENV)['OPTIONS'], ['INDEX'])
keydict["REF"] = REFERENCE
keydict["DECOY"] = DECOY
keydict["ENV"] = MAPPERENV
unik = get_dict_hash(keydict)

rule generate_index:
    input:  fa = REFERENCE
    output: idx = INDEX,
            uidx = expand("{refd}/INDICES/{mape}_{unikey}.idx", refd=REFDIR, mape=MAPPERENV, unikey=unik)
    log:    expand("LOGS/{sets}/MAPPING/{mape}/idx.log", sets=SETS, mape=MAPPERENV)
    conda:  ""+MAPPERENV+".yaml"
    container: "oras://jfallmann/monsda:"+MAPPERENV+""
    threads: MAXTHREAD
    params: indexer = MAPPERBIN,
            ipara = lambda wildcards, input: tool_params(SAMPLES[0], None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('INDEX', ""),
            linkidx = lambda wildcards, output: str(os.path.abspath(output.uidx[0]))
    shell: "{params.indexer} --threads {threads} {params.ipara} -d {input.fa} -x {output.uidx} &> {log} && ln -fs {params.linkidx} {output.idx}"

if MAPPING_PAIRED == 'paired':
    rule mapping:
        input:  r1 = "TRIMMED_FASTQ/{combo}/{file}_R1_trimmed.fastq.gz",
                r2 = "TRIMMED_FASTQ/{combo}/{file}_R2_trimmed.fastq.gz",
                uidx = rules.generate_index.output.uidx[0],
                ref = REFERENCE
        output: mapped = temp(report("MAPPED/{combo}/{file}_mapped.sam.gz", category="MAPPING")),
                unmapbam = temp("UNMAPPED/{combo}/{file}_unmapped.bam"),
                unmapped1 = "UNMAPPED/{combo}/{file}_R1_unmapped.fastq.gz",
                unmapped2 = "UNMAPPED/{combo}/{file}_R2_unmapped.fastq.gz",
                mult = report("MAPPED/{combo}/{file}.mult.bed", category="MAPPING"),
                sngl = report("MAPPED/{combo}/{file}.sngl.bed", category="MAPPING"),
                txt = report("MAPPED/{combo}/{file}.trns.txt", category="MAPPING")
        log:    "LOGS/{combo}/{file}/MAPPING/segemehl3/mapping.log"
        conda:  ""+MAPPERENV+".yaml"
        container: "oras://jfallmann/monsda:"+MAPPERENV+""
        threads: MAXTHREAD
        params: mpara = lambda wildcards: tool_params(wildcards.file, None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('MAP', ""),
                mapp=MAPPERBIN,
                split = lambda wildcards, output: f"&& mv -f {os.path.basename(output.txt).replace('.trns.txt', '*.trns.txt')} {output.txt} && mv -f {os.path.basename(output.mult).replace('.mult.bed', '*.mult.bed')} {output.mult} && mv -f {os.path.basename(output.sngl).replace('.sngl.bed', '*.sngl.bed')} {output.sngl}" if any( x in tool_params(wildcards.file, None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('MAP', "") for x in ['-S', '--split']) else ''
        shell: "{params.mapp} {params.mpara} -d {input.ref} -i {input.uidx} -q {input.r1} -p {input.r2} --threads {threads} 2> {log}| samtools view -h -F 4 -U {output.unmapbam} - | gzip > {output.mapped} && samtools collate -u -O {output.unmapbam} | samtools fastq -n -c 6 -1 {output.unmapped1} -2 {output.unmapped2} - && touch {output.txt} {output.sngl} {output.mult} {params.split}"

else:
    rule mapping:
        input:  query = ("TRIMMED_FASTQ/{combo}/{file}_R1_trimmed.fastq.gz" if (MAPPING_PAIRED != 'paired' and paired == 'paired') else "TRIMMED_FASTQ/{combo}/{file}_trimmed.fastq.gz"),
                uidx = rules.generate_index.output.uidx[0],
                ref = REFERENCE
        output: mapped = temp(report("MAPPED/{combo}/{file}_mapped.sam.gz", category="MAPPING")),
                unmapbam = temp("UNMAPPED/{combo}/{file}_unmapped.bam"),
                unmapped = "UNMAPPED/{combo}/{file}_unmapped.fastq.gz",
                mult = report("MAPPED/{combo}/{file}.mult.bed", category="MAPPING"),
                sngl = report("MAPPED/{combo}/{file}.sngl.bed", category="MAPPING"),
                txt = report("MAPPED/{combo}/{file}.trns.txt", category="MAPPING")
        log:    "LOGS/{combo}/{file}/MAPPING/segemehl3/mapping.log"
        conda:  ""+MAPPERENV+".yaml"
        container: "oras://jfallmann/monsda:"+MAPPERENV+""
        threads: MAXTHREAD
        params: mpara = lambda wildcards: tool_params(wildcards.file, None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('MAP', ""),
                mapp=MAPPERBIN,
                split = lambda wildcards, output: f"&& mv -f {os.path.basename(output.txt).replace('.trns.txt', '*.trns.txt')} {output.txt} && mv -f {os.path.basename(output.mult).replace('.mult.bed', '*.mult.bed')} {output.mult} && mv -f {os.path.basename(output.sngl).replace('.sngl.bed', '*.sngl.bed')} {output.sngl}" if any( x in tool_params(wildcards.file, None, config, 'MAPPING', MAPPERENV)['OPTIONS'].get('MAP', "") for x in ['-S', '--split']) else ''  
        shell: "{params.mapp} {params.mpara} -d {input.ref} -i {input.uidx} -q {input.query} --threads {threads} 2> {log}| samtools view -h -F 4 -U {output.unmapbam} - | gzip > {output.mapped} && samtools fastq -n {output.unmapbam} | pigz > {output.unmapped} && touch {output.txt} {output.sngl} {output.mult} {params.split}"
