## multx.smk: DEMUX with fastq-multx, one job per pool, input FASTQs (one per read
## structure) or an unaligned BAM that is converted with samtools fastq first.
## Barcodes are whole index reads or the start of R1; an inline R1 barcode gets a
## second pass on the unmatched reads with one base trimmed off (MONSDA.Demux.multx_cmd).
## The template contract is described in demux_common.smk.

include: "demux_common.smk"

rule demux_multx:
    input:  lambda wildcards: POOLS[wildcards.pool]["inputs"]
    output: touch("DEMUX/{pool}/.done")
    log:    "LOGS/DEMUX/{pool}/multx.log"
    conda:  ""+DEMUXENV+".yaml"
    container: "oras://jfallmann/monsda:"+DEMUXENV+""
    threads: MAXTHREAD
    params: multx = DEMUXBIN,
            odir = lambda wildcards: "DEMUX/" + wildcards.pool,
            barcodes = lambda wildcards: POOLS[wildcards.pool]["multx_barcodes"],
            bam = lambda wildcards, input: input[0],
            bam2fastq = lambda wildcards: POOLS[wildcards.pool].get("bam2fastq", ""),
            inputs = lambda wildcards, input: demux_inputs(wildcards.pool, input),
            demux = lambda wildcards: POOLS[wildcards.pool]["multx_cmd"],
            finish = lambda wildcards: demux_finish(wildcards.pool, "{id}.R{read}.fq.gz")
    shell:
        """
        out={params.odir:q}
        log={log:q}
        multx={params.multx}
        mkdir -p "$out"
        : > "$log"
        printf '%s' {params.barcodes:q} > "$out/barcodes.txt"
        bam={params.bam:q}; fqdir="$out/bam2fastq"; threads={threads}
        {params.bam2fastq}
        set -- {params.inputs}
        {params.demux}
        {params.finish}
        rm -rf "$fqdir"
        """
