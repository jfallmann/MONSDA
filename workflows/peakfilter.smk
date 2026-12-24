from MONSDA.Params import peak_filter, peak_blacklist, peak_sequencing

# Filtered BAMs of the PEAKS step, included by the templates of the MACS tools, which set
# PEAKENV and PEAKCONTROLPOOL. One BAM per sample and BAM type: for every IP and for every
# control, also for the control taken from a condition that is skipped for the tool.
# FILTER (tool option, arguments of samtools view) and BLACKLIST (BED file, condition level
# before step level) are read for the condition of the sample, the sub-workflow covers all
# conditions. Without both the filtered BAM is a relative link to the mapped BAM.
# A blacklist that shares no chromosome name with the BAM would remove nothing, that stops
# the rule; chromosomes of the blacklist that the BAM does not have are named in the log and
# on the error stream of the rule (a WARNING, nothing is removed for them).
# For both, the header lines of the BED file are no intervals, a file with nothing else
# holds none. A header line is what bedtools (2.31.1) skips as one, wherever it stands: a
# line that starts with #, > or !, with track, browser or visibility, or with the word
# chrom and a blank or tab (a line of column names), the words in any case. Empty lines too.
# bedtools reads the intervals only, a copy of the blacklist without these lines in the
# temporary directory of the job: bedtools 2.31.1 crashes on a header or comment line at
# the end of the file and stops on a line of blanks.
# A filter that leaves no read gives a BAM with the header only, samtools and bedtools write
# it themselves. No valid BAM after filtering is an error: FILTER then holds an argument that
# changes what samtools view writes, not one that selects reads. MONSDA refuses -c, -o and
# -U in FILTER at startup (peak_filter), the check of the BAM here stays for what is left.
# Paired-end samples (peak_sequencing, the layout of the condition of the sample) keep whole
# pairs only: FILTER and the blacklist remove single alignments, so every alignment whose
# mate alignment is not left in the BAM is removed as well. That is decided for each pair of
# alignments (scripts/Shells/PairedBamMates.awk, by the positions of the two mates), not by
# the number of alignments of a read name: a multi-mapped pair has a pair of alignments for
# every locus and keeps the ones that are whole. The alignments to remove are named by their
# number in the BAM, so the BAM keeps its order and is only written again if there are any.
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
            layout = lambda wildcards: peak_sequencing(wildcards.file, config, PEAKENV, PEAKCONTROLPOOL),
            link = lambda wildcards, input, output: os.path.relpath(str(input.bam), os.path.dirname(output.bam)),
            bins = BINS
    shell:  "export LC_ALL=C; pfilter={params.filter:q}; "
            "if [[ -z \"$pfilter\" && -z \"{input.blacklist}\" ]]; then "
            "echo \"no FILTER and no BLACKLIST, linking {input.bam}\" > {log}; "
            "ln -sfn {params.link} {output.bam}; "
            "if [[ -e {input.bam}.bai ]]; then ln -sfn {params.link}.bai {output.bai}; else samtools index {output.bam} 2>> {log}; fi; "
            "else "
            "echo \"filtering {input.bam}, FILTER: $pfilter, BLACKLIST: {input.blacklist}\" > {log}; "
            "tmpd=$(mktemp -d -p TMP filterpeakbam.XXXXXX); trap 'rm -rf \"$tmpd\"' EXIT; "
            "if [[ -n \"{input.blacklist}\" ]]; then "
            "chroms=$(samtools view -H {input.bam} | grep '^@SQ' | tr '\\t' '\\n' | grep '^SN:' | cut -c4- || true); "
            "gzip -cdf {input.blacklist} | awk '{{l = tolower($0)}} !/^[[:space:]]*$/ && !/^[#>!]/ && l !~ /^(track|browser|visibility)/ && l !~ /^chrom[[:space:]]/' > \"$tmpd/blacklist.bed\"; "
            "blchroms=$(cut -f 1 \"$tmpd/blacklist.bed\" | sort -u); "
            "if [[ -z \"$blchroms\" ]]; then echo \"ERROR: blacklist {input.blacklist} holds no interval\" | tee -a {log} >&2; exit 1; fi; "
            "hit=$(grep -c -x -F -f <(printf '%s\\n' \"$chroms\") <<< \"$blchroms\" || true); "
            "if [[ \"$hit\" -lt 1 ]]; then echo \"ERROR: no blacklist chromosome found in BAM header\" | tee -a {log} >&2; exit 1; fi; "
            "miss=$(grep -v -x -F -f <(printf '%s\\n' \"$chroms\") <<< \"$blchroms\" | tr '\\n' ' ' || true); "
            "if [[ -n \"$miss\" ]]; then echo \"WARNING: blacklist chromosomes that are not in the BAM header, nothing is removed for them: $miss\" | tee -a {log} >&2; fi; "
            "samtools view -b {params.filter} {input.bam} 2>> {log} | bedtools intersect -v -abam stdin -b \"$tmpd/blacklist.bed\" > {output.bam} 2>> {log}; "
            "else samtools view -b {params.filter} {input.bam} > {output.bam} 2>> {log}; fi; "
            "if ! samtools quickcheck {output.bam} 2>> {log}; then echo \"ERROR: no valid BAM after filtering {input.bam}, FILTER has to select reads and must not change what samtools view writes\" | tee -a {log} >&2; exit 1; fi; "
            "if [[ \"{params.layout}\" == paired ]]; then "
            "samtools view {output.bam} 2>> {log} | awk -F '\\t' -v OFS='\\t' '{{print $1, $2, $3, $4, $7, $8, $9, NR}}' "
            "| sort -T \"$tmpd\" -t \"$(printf '\\t')\" -k1,1 "
            "| awk -f \"{params.bins}/Shells/PairedBamMates.awk\" 2>> {log} | sort -T \"$tmpd\" -n > \"$tmpd/drop.txt\"; "
            "if [[ -s \"$tmpd/drop.txt\" ]]; then samtools view -h {output.bam} 2>> {log} "
            "| awk -v drop=\"$tmpd/drop.txt\" 'BEGIN {{if ((getline skip < drop) < 1) skip = 0}} /^@/ {{print; next}} {{i++; if (i == skip) {{if ((getline skip < drop) < 1) skip = 0; next}} print}}' "
            "| samtools view -b - > \"$tmpd/pairs.bam\" 2>> {log}; mv \"$tmpd/pairs.bam\" {output.bam}; fi; "
            "echo \"paired-end: alignments removed because their mate alignment is not in the filtered BAM: $(wc -l < \"$tmpd/drop.txt\")\" >> {log}; "
            "fi; "
            "samtools index {output.bam} 2>> {log}; "
            "fi"
