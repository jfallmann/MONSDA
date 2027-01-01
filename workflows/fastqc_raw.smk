QCBIN, QCENV = env_bin_from_config(config, 'PREQC')

if QC_PAIRED == 'paired':
    log.info('Running paired mode QC')
    rule qc_raw:
        input:  r1 = lambda wildcards: raw_fastq_input(wildcards)
        output: o1 = report("QC/{combo}/{rawfile}_{read}_fastqc.zip")
        log:    "LOGS/{combo}/{rawfile}/QC/fastqc/fastqc_{read}_raw.log"
        conda:  ""+QCENV+".yaml"
        container: "oras://jfallmann/monsda:"+QCENV+""
        threads: MAXTHREAD
        params:  qpara = lambda wildcards: tool_params(SAMPLES[0], None, config, 'QC', QCENV)['OPTIONS'].get('QC', "")
        shell: "OUT=$(dirname {output.o1});fastqc --quiet --outdir $OUT -t {threads} {params.qpara} -f fastq {input.r1} 2> {log}"

else:
    rule qc_raw:
        input:  r1 = lambda wildcards: raw_fastq_input(wildcards)
        output: o1 = report("QC/{combo}/{rawfile}_fastqc.zip", category="QC")
        log:    "LOGS/{combo}/{rawfile}/QC/fastqc/fastqc_raw.log"
        conda:  ""+QCENV+".yaml"
        container: "oras://jfallmann/monsda:"+QCENV+""
        threads: MAXTHREAD
        params:  qpara = lambda wildcards: tool_params(SAMPLES[0], None, config, 'QC', QCENV)['OPTIONS'].get('QC', "")
        shell: "OUT=$(dirname {output.o1});fastqc --quiet --outdir $OUT -t {threads} {params.qpara} -f fastq {input.r1} 2> {log}"
