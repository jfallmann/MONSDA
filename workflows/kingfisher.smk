FETCHBIN, FETCHENV = env_bin_from_config(config,'FETCH')

KFDEFAULT = "-m ena-ftp aws-http prefetch"

if paired in ('paired', 'singlecell'):
    log.info('Downloading paired fastq files with kingfisher')
    rule themall:
        input: expand("FASTQ/{srafile}_{read}.fastq.gz", srafile=SAMPLES, read=['R1','R2'])

    rule get_with_kingfisher:
        output: fq = expand("FASTQ/{{srafile}}_{read}.fastq.gz", read=['R1','R2'])
        log:    "LOGS/{srafile}/FETCH/kingfisher/run.log"
        conda:  ""+FETCHENV+".yaml"
        container: "oras://jfallmann/monsda:"+FETCHENV+""
        threads: min(MAXTHREAD, 6)
        params: ids = lambda wildcards: os.path.splitext(os.path.basename(wildcards.srafile))[0],
                spara = lambda wildcards: (lambda p: p if ' -m ' in ' '+p+' ' or '--download-methods' in p else (KFDEFAULT+' '+p).strip())(tool_params(SAMPLES[0], None, config, 'FETCH', FETCHENV)['OPTIONS'].get('DOWNLOAD', "")),
                wd = lambda wildcards: os.getcwd()+os.sep
        shell: "KFDIR=$(mktemp -d) && cd $KFDIR && kingfisher get -r {params.ids} {params.spara} -f fastq.gz -t {threads} --download-threads {threads} --hide-download-progress &> {params.wd}{log} && mv {params.ids}_1.fastq.gz {params.wd}{output.fq[0]} && mv {params.ids}_2.fastq.gz {params.wd}{output.fq[1]} && cd {params.wd} && rm -rf $KFDIR"

else:
    log.info('Downloading single-end fastq files with kingfisher')
    rule themall:
        input: expand("FASTQ/{srafile}.fastq.gz", srafile=SAMPLES)

    rule get_with_kingfisher:
        output: fq = "FASTQ/{srafile}.fastq.gz"
        log:    "LOGS/{srafile}/FETCH/kingfisher/run.log"
        conda:  ""+FETCHENV+".yaml"
        container: "oras://jfallmann/monsda:"+FETCHENV+""
        threads: min(MAXTHREAD, 6)
        params: ids = lambda wildcards: os.path.splitext(os.path.basename(wildcards.srafile))[0],
                spara = lambda wildcards: (lambda p: p if ' -m ' in ' '+p+' ' or '--download-methods' in p else (KFDEFAULT+' '+p).strip())(tool_params(SAMPLES[0], None, config, 'FETCH', FETCHENV)['OPTIONS'].get('DOWNLOAD', "")),
                wd = lambda wildcards: os.getcwd()+os.sep
        shell: "KFDIR=$(mktemp -d) && cd $KFDIR && kingfisher get -r {params.ids} {params.spara} -f fastq.gz -t {threads} --download-threads {threads} --hide-download-progress &> {params.wd}{log} && mv {params.ids}.fastq.gz {params.wd}{output.fq} && cd {params.wd} && rm -rf $KFDIR"
