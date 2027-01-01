## fqtk.smk: DEMUX with fqtk, one job per pool, input FASTQs (one per read
## structure) or an unaligned BAM that is converted with samtools fastq first.
## The template contract is described in demux_common.smk.

include: "demux_common.smk"

rule demux_fqtk:
    input:  lambda wildcards: POOLS[wildcards.pool]["inputs"]
    output: touch("DEMUX/{pool}/.done")
    log:    "LOGS/DEMUX/{pool}/fqtk.log"
    conda:  ""+DEMUXENV+".yaml"
    container: "oras://jfallmann/monsda:"+DEMUXENV+""
    threads: MAXTHREAD
    params: fqtk = DEMUXBIN,
            odir = lambda wildcards: "DEMUX/" + wildcards.pool,
            sheet = lambda wildcards: fqtk_samplesheet(POOLS[wildcards.pool]),
            bam = lambda wildcards, input: input[0],
            bam2fastq = lambda wildcards: POOLS[wildcards.pool].get("bam2fastq", ""),
            check = lambda wildcards: POOLS[wildcards.pool]["input_check"],
            inputs = lambda wildcards, input: demux_inputs(wildcards.pool, input),
            structures = lambda wildcards: " ".join(POOLS[wildcards.pool]["read_structures"]),
            mm = lambda wildcards: POOLS[wildcards.pool]["mismatches"],
            extra = lambda wildcards: POOLS[wildcards.pool]["extra"],
            # fqtk refuses to run with fewer than 5 threads, also if the job has fewer cores
            fqthreads = lambda wildcards, threads: max(5, threads),
            finish = lambda wildcards: demux_finish(wildcards.pool, "{id}.R{read}.fq.gz")
    shell:
        """
        out={params.odir:q}
        log={log:q}
        mkdir -p "$out"
        : > "$log"
        printf '%s' {params.sheet:q} > "$out/samples.tsv"
        bam={params.bam:q}; fqdir="$out/bam2fastq"; threads={threads}
        {params.bam2fastq}
        {params.check}
        start_check {params.inputs}
        rc=0
        {params.fqtk} demux --inputs {params.inputs} --read-structures {params.structures} --sample-metadata "$out/samples.tsv" --output "$out" --max-mismatches {params.mm} --threads {params.fqthreads} {params.extra} >> "$log" 2>&1 || rc=$?
        finish_check fqtk {params.inputs}
        keep_unmatched "$out"
        {params.finish}
        rm -rf "$fqdir"
        """
