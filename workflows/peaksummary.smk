from MONSDA.Params import peak_summary_controls, peak_summary_formats

# Summary of the peak calls of the PEAKS step, included by the templates of the MACS tools,
# which set PEAKENV and PEAKCONTROLPOOL and include peakfilter.smk (PEAKFILTERDIR) and
# peakconsensus.smk (PEAKIPS) before. Always part of a PEAKS run, with or without CHIPQC.
# One table for the run, PEAKS/{combo}/peak_summary.tsv, one line per IP sample and BAM type:
# sample, bam_type, control, fragments_ip, fragments_control, peaks, status. Sample and
# control are named with their condition (the form EXCLUDE takes). The fragments are those of
# the filtered BAMs, the BAMs FindPeaks reads, counted as MACS counts them for the call:
#   format BAM (single-end sample)    the reads, every alignment record of the BAM. Taken from
#                                     its index (samtools idxstats, mapped and unmapped
#                                     alignments of every chromosome and the reads without
#                                     one, which is the number samtools view -c gives)
#   format BAMPE (paired-end sample)  the read pairs MACS builds a fragment from, the number it
#                                     prints as "total fragments": the alignments of the first
#                                     mates of proper pairs, without secondary, supplementary
#                                     and QC-failed alignments (samtools view -c -f 3 -F 2956).
#                                     MACS reads a BAMPE file with the filter
#                                     (flag & 2820) == 0 and ((flag & 1) == 0 or
#                                     ((flag & 136) == 0 and (flag & 2) != 0)); the count
#                                     differs from it only for alignments without the flag
#                                     "paired", which a BAM of paired-end reads does not hold
# The format of a call is the one FindPeaks gives MACS (peak_bam_format of MONSDA.Params).
# The status says in words what the peak caller was given:
#   called with control
#   called without control: none assigned                            (no entry in COMPARABLE)
#   WARNING: called without control: the control has no fragments    (FindPeaks leaves -c out)
#   WARNING: not called: the IP has no fragments                     (empty peak file)
# FindPeaks decides both with the same filter, so table and peak call cannot disagree.
# An IP with fewer than 1000 fragments is called like every other, on next to nothing: its
# status is the one of its call as a WARNING that ends with "the IP has fewer than 1000
# fragments" (MIN_IP_FRAGMENTS of scripts/Analysis/PeakSummary.py, the only place of the limit).
# The WARNING cases stop no run, and the line FindPeaks writes for the first two is one line in
# the log of one job of many. So this rule prints a line for each of them on its error
# stream as well. On a cluster the error stream of a job is a file of the scheduler, hence
# the rule runs where Snakemake runs (localrules) and its lines are in the output of the run,
# the console and the log of MONSDA. The reads of a single-end sample cost nothing (index of
# the BAM), the fragments of a paired-end sample are one pass of samtools over each filtered
# BAM of an IP and of its control; the rest is one small script. A BAM samtools cannot read
# fails the rule, it is no sample without fragments.
# The table is computed from the filtered BAMs and the peak files, FindPeaks keeps its outputs.
# With CHIPQC the lines of the BAM type of the QC are a table of the MultiQC report (peakqc.smk).
PEAKSUMMARYTYPES = ['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup'] if rundedup else ['sorted', 'sorted_unique']
PEAKSUMMARYCONTROLS = peak_summary_controls(PEAKIPS, config, PEAKCONTROLPOOL)
PEAKSUMMARYFORMATS = peak_summary_formats(PEAKIPS, PEAKSUMMARYTYPES, config, PEAKENV, PEAKCONTROLPOOL)

rule PeakSummary:
    input:  bams = expand("PEAKS/{combo}/FILTERED/{file}_mapped_{type}.bam", combo=combo, file=PEAKIPS, type=PEAKSUMMARYTYPES),
            bais = expand("PEAKS/{combo}/FILTERED/{file}_mapped_{type}.bam.bai", combo=combo, file=PEAKIPS, type=PEAKSUMMARYTYPES),
            controls = expand("PEAKS/{combo}/FILTERED/{file}_mapped_{type}.bam", combo=combo, file=sorted(set(PEAKSUMMARYCONTROLS) - {'-'}), type=PEAKSUMMARYTYPES),
            controlbais = expand("PEAKS/{combo}/FILTERED/{file}_mapped_{type}.bam.bai", combo=combo, file=sorted(set(PEAKSUMMARYCONTROLS) - {'-'}), type=PEAKSUMMARYTYPES),
            peaks = expand("PEAKS/{combo}/{file}_peak_{type}.bed.gz", combo=combo, file=PEAKIPS, type=PEAKSUMMARYTYPES)
    output: tab = "PEAKS/{combo}/peak_summary.tsv"
    log:    "LOGS/{combo}/PEAKS/"+PEAKENV+"/peaksummary.log"
    conda:  "base.yaml"
    container: "oras://jfallmann/monsda:base"
    threads: 1
    params: bins = BINS,
            samples = ' '.join(PEAKIPS),
            controls = ' '.join(PEAKSUMMARYCONTROLS),
            types = ' '.join(PEAKSUMMARYTYPES),
            formats = ' '.join(PEAKSUMMARYFORMATS),
            bamdir = PEAKFILTERDIR
    shell:  "export LC_ALL=C; rm -f {output.tab}; : > {log}; tmpd=$(mktemp -d -p TMP peaksummary.XXXXXX); trap 'rm -rf \"$tmpd\"' EXIT; "
            "nreads() {{ samtools idxstats \"$1\" 2>> {log} | awk -F '\\t' '{{n += $3 + $4}} END {{print n + 0}}'; }}; "
            "nfragments() {{ samtools view -c -f 3 -F 2956 \"$1\" 2>> {log}; }}; "
            "samples=({params.samples}); controls=({params.controls}); types=({params.types}); formats=({params.formats}); bams=({input.bams}); peaks=({input.peaks}); k=0; "
            "for i in \"${{!samples[@]}}\"; do for t in \"${{types[@]}}\"; do "
            "count=nreads; if [[ \"${{formats[$k]}}\" == BAMPE ]]; then count=nfragments; fi; "
            "c=${{controls[$i]}}; nc=-; if [[ \"$c\" != - ]]; then nc=$($count \"{params.bamdir}/${{c}}_mapped_$t.bam\"); fi; ni=$($count \"${{bams[$k]}}\"); "
            "printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' \"${{samples[$i]}}\" \"$t\" \"$c\" \"$ni\" \"$nc\" \"${{peaks[$k]}}\" >> \"$tmpd/rows.tsv\"; k=$((k+1)); "
            "done; done; "
            "python3 {params.bins}/Analysis/PeakSummary.py table --rows \"$tmpd/rows.tsv\" --out {output.tab} 2>&1 | tee -a {log} >&2"

# the rule is run by the process of Snakemake itself, also when the jobs go to a cluster
localrules: PeakSummary
