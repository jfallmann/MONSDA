from MONSDA.Params import peak_filter, peak_blacklist

# Filtered BAMs of the PEAKS step, included by the templates of the MACS tools, which set
# PEAKENV. One BAM per sample and BAM type: for every IP and for every control, also for the
# control taken from a condition that is skipped for the tool.
# FILTER (tool option, arguments of samtools view) and BLACKLIST (BED file, condition level
# before step level) are read for the condition of the sample, the sub-workflow covers all
# conditions. Without both the filtered BAM is a relative link to the mapped BAM.
# A blacklist that shares no chromosome name with the BAM would remove nothing, that stops
# the rule. A filter that leaves no read gives a BAM with the header only.
PEAKFILTERDIR = "PEAKS/"+combo+"/FILTERED"

rule FilterPeakBam:
    input:  bam = expand("MAPPED/{scombo}/{{file}}_mapped_{{type}}.bam", scombo=scombo),
            blacklist = lambda wildcards: peak_blacklist(wildcards.file, config) or []
    output: bam = "PEAKS/{combo}/FILTERED/{file}_mapped_{type}.bam",
            bai = "PEAKS/{combo}/FILTERED/{file}_mapped_{type}.bam.bai"
    log:    "LOGS/{combo}/{file}/PEAKS/"+PEAKENV+"/filterpeakbam_{type}.log"
    conda:  "bedtools.yaml"
    container: "oras://jfallmann/monsda:bedtools"
    threads: 1
    params: filter = lambda wildcards: peak_filter(wildcards.file, config, PEAKENV),
            link = lambda wildcards, input, output: os.path.relpath(str(input.bam), os.path.dirname(output.bam))
    shell:  "export LC_ALL=C; pfilter={params.filter:q}; "
            "if [[ -z \"$pfilter\" && -z \"{input.blacklist}\" ]]; then "
            "echo \"no FILTER and no BLACKLIST, linking {input.bam}\" > {log}; "
            "ln -sfn {params.link} {output.bam}; "
            "if [[ -e {input.bam}.bai ]]; then ln -sfn {params.link}.bai {output.bai}; else samtools index {output.bam} 2>> {log}; fi; "
            "else "
            "echo \"filtering {input.bam}, FILTER: $pfilter, BLACKLIST: {input.blacklist}\" > {log}; "
            "if [[ -n \"{input.blacklist}\" ]]; then "
            "hit=$(gzip -cdf {input.blacklist} | cut -f1 | sort -u | grep -c -x -F -f <(samtools view -H {input.bam} | grep '^@SQ' | tr '\\t' '\\n' | grep '^SN:' | cut -c4-) || true); "
            "if [[ \"$hit\" -lt 1 ]]; then echo \"ERROR: no blacklist chromosome found in BAM header\" | tee -a {log} >&2; exit 1; fi; "
            "samtools view -b {params.filter} {input.bam} 2>> {log} | bedtools intersect -v -abam stdin -b {input.blacklist} > {output.bam} 2>> {log}; "
            "else samtools view -b {params.filter} {input.bam} > {output.bam} 2>> {log}; fi; "
            "if ! samtools quickcheck {output.bam} 2>> {log}; then echo \"no valid BAM after filtering, writing the header only\" >> {log}; samtools view -b -H {input.bam} > {output.bam} 2>> {log}; fi; "
            "samtools index {output.bam} 2>> {log}; "
            "fi"
