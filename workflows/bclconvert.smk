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
    params: bcl = DEMUXBIN,
            odir = lambda wildcards: "DEMUX/" + wildcards.pool,
            extra = lambda wildcards: POOLS[wildcards.pool]["extra"],
            finish = lambda wildcards: demux_finish(wildcards.pool, "out/{id}_S*_R{read}_001.fastq.gz")
    shell:
        """
        out={params.odir:q}
        log={log:q}
        mkdir -p "$out"
        : > "$log"
        rm -rf "$out/out"
        {params.bcl} --bcl-input-directory {input.runfolder:q} --output-directory "$out/out" --sample-sheet {input.sheet:q} --no-lane-splitting true --fastq-gzip-compression-level 4 {params.extra} >> "$log" 2>&1
        for f in "$out"/out/Undetermined_* "$out/out/Reports" "$out/out/Logs"; do if [ -e "$f" ]; then rm -rf "$out/$(basename "$f")"; mv "$f" "$out/"; fi; done
        {params.finish}
        """
