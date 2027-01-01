TRIMBIN, TRIMENV = env_bin_from_config(config,'TRIMMING')

if TRIMMING_PAIRED == 'paired':
    rule fastp_trim:
        input:  r1 = lambda wildcards: raw_fastq_input(wildcards, 'R1') if not prededup else dedup_fastq_input(wildcards, 'R1'),
                r2 = lambda wildcards: raw_fastq_input(wildcards, 'R2') if not prededup else dedup_fastq_input(wildcards, 'R2')
        output: o1 = "TRIMMED_FASTQ/{combo}/{file}_R1_val_1.fq.gz" if not prededup else "TRIMMED_FASTQ/{combo}/{file}_R1_dedup_val_1.fq.gz",
                o2 = "TRIMMED_FASTQ/{combo}/{file}_R2_val_2.fq.gz" if not prededup else "TRIMMED_FASTQ/{combo}/{file}_R2_dedup_val_2.fq.gz",
                js = "TRIMMED_FASTQ/{combo}/{file}_fastp.json",
                html = "TRIMMED_FASTQ/{combo}/{file}_fastp.html"
        log:    "LOGS/{combo}/{file}/TRIMMING/fastp/trim.log"
        conda: ""+TRIMENV+".yaml"
        container: "oras://jfallmann/monsda:"+TRIMENV+""
        threads: MAXTHREAD
        params: odir = lambda wildcards, output:os.path.dirname(output.o1),
                tpara = lambda wildcards: tool_params(wildcards.file, None, config, "TRIMMING", TRIMENV)['OPTIONS'].get('TRIM', ""),
                trim=TRIMBIN
        shell:  "{params.trim} --thread {threads} --in1 {input.r1} --in2 {input.r2} --out1 {output.o1} --out2 {output.o2} --json {output.js} --html {output.html} {params.tpara} &> {log}"

    rule fastp_rename:
        input:  o1 = rules.fastp_trim.output.o1,
                o2 = rules.fastp_trim.output.o2
        output: r1 = "TRIMMED_FASTQ/{combo}/{file}_R1_trimmed.fastq.gz",
                r2 = "TRIMMED_FASTQ/{combo}/{file}_R2_trimmed.fastq.gz"
        conda: ""+TRIMENV+".yaml"
        container: "oras://jfallmann/monsda:"+TRIMENV+""
        threads: 1
        shell:  "mv {input.o1} {output.r1} && mv {input.o2} {output.r2}"
else:
    rule fastp_trim:
        input:  r1 = lambda wildcards: raw_fastq_input(wildcards) if not prededup else dedup_fastq_input(wildcards)
        output: o1 = "TRIMMED_FASTQ/{combo}/{file}_trimmed.fq.gz" if not prededup else "TRIMMED_FASTQ/{combo}/{file}_dedup_trimmed.fq.gz",
                js = "TRIMMED_FASTQ/{combo}/{file}_fastp.json",
                html = "TRIMMED_FASTQ/{combo}/{file}_fastp.html"
        log:    "LOGS/{combo}/{file}/TRIMMING/fastp/trim.log"
        conda: ""+TRIMENV+".yaml"
        container: "oras://jfallmann/monsda:"+TRIMENV+""
        threads: MAXTHREAD
        params: odir = lambda wildcards, output: os.path.dirname(output.o1),
                tpara = lambda wildcards: tool_params(wildcards.file, None, config, "TRIMMING", TRIMENV)['OPTIONS'].get('TRIM', ""),
                trim = TRIMBIN,
        shell:  "{params.trim} --thread {threads} -i {input.r1} -o {output.o1} --json {output.js} --html {output.html} {params.tpara} &> {log}"

    rule fastp_rename:
        input:  o1 = rules.fastp_trim.output.o1
        output: r1 = "TRIMMED_FASTQ/{combo}/{file}_trimmed.fastq.gz"
        conda: ""+TRIMENV+".yaml"
        container: "oras://jfallmann/monsda:"+TRIMENV+""
        threads: 1
        shell:  "mv {input.o1} {output.r1}"
