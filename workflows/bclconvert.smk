## bclconvert.smk: DEMUX with bcl-convert, one job per pool, input an Illumina run
## folder and the sample sheet MONSDA generated for the pool (samples named by tool id).
## Undetermined reads, Reports and Logs end up in DEMUX/<pool>/, the index read FASTQs
## stay in DEMUX/<pool>/out/. The template contract is described in demux_common.smk.

include: "demux_common.smk"

rule demux_bclconvert:
    input:  runfolder = lambda wildcards: POOLS[wildcards.pool]["inputs"][0],
            sheet = lambda wildcards: POOLS[wildcards.pool]["samplesheet"]
    output: touch("DEMUX/{pool}/.done")
    log:    "LOGS/DEMUX/{pool}/bclconvert.log"
    conda:  ""+DEMUXENV+".yaml"
    container: "oras://jfallmann/monsda:"+DEMUXENV+""
    threads: MAXTHREAD
    params: odir = lambda wildcards: "DEMUX/" + wildcards.pool,
            demux = lambda wildcards, input: demux_bcl(wildcards.pool, input.runfolder, input.sheet)
    shell:
        """
        out={params.odir:q}
        log={log:q}
        mkdir -p "$out"
        : > "$log"
        {params.demux}
        """
