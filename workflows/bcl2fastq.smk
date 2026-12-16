## bcl2fastq.smk: DEMUX with bcl2fastq, one job per pool, input an Illumina run
## folder and the sample sheet MONSDA generated for the pool (samples named by tool id).
## Undetermined reads, Reports and Stats end up in DEMUX/<pool>/, the index read FASTQs
## stay in DEMUX/<pool>/out/. The template contract is described in demux_common.smk.

include: "demux_common.smk"

rule demux_bcl2fastq:
    input:  runfolder = lambda wildcards: POOLS[wildcards.pool]["inputs"][0],
            sheet = lambda wildcards: POOLS[wildcards.pool]["samplesheet"]
    output: touch("DEMUX/{pool}/.done")
    log:    "LOGS/DEMUX/{pool}/bcl2fastq.log"
    conda:  ""+DEMUXENV+".yaml"
    container: "oras://jfallmann/monsda:"+DEMUXENV+""
    threads: MAXTHREAD
    params: bcl = DEMUXBIN,
            odir = lambda wildcards: "DEMUX/" + wildcards.pool,
            mm = lambda wildcards: POOLS[wildcards.pool]["mismatches"],
            mask = lambda wildcards: POOLS[wildcards.pool]["bases_mask"],
            extra = lambda wildcards: POOLS[wildcards.pool]["extra"],
            finish = lambda wildcards: demux_finish(wildcards.pool, "out/{id}_S*_R{read}_001.fastq.gz")
    shell:
        """
        out={params.odir:q}
        log={log:q}
        mkdir -p "$out"
        : > "$log"
        rm -rf "$out/out"
        {params.bcl} --runfolder-dir {input.runfolder:q} --output-dir "$out/out" --sample-sheet {input.sheet:q} --barcode-mismatches {params.mm} --use-bases-mask {params.mask} --no-lane-splitting --create-fastq-for-index-reads {params.extra} >> "$log" 2>&1
        for f in "$out"/out/Undetermined_* "$out/out/Reports" "$out/out/Stats"; do if [ -e "$f" ]; then rm -rf "$out/$(basename "$f")"; mv "$f" "$out/"; fi; done
        {params.finish}
        """
