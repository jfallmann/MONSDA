from MONSDA.Params import peak_summary_controls

# Summary of the peak calls of the PEAKS step, included by the templates of the MACS tools,
# which set PEAKENV and PEAKCONTROLPOOL and include peakfilter.smk (PEAKFILTERDIR) and
# peakconsensus.smk (PEAKIPS) before. Always part of a PEAKS run, with or without CHIPQC.
# One table for the run, PEAKS/{combo}/peak_summary.tsv, one line per IP sample and BAM type:
# sample, bam_type, control, reads_ip, reads_control, peaks, status. Sample and control are
# named with their condition (the form EXCLUDE takes), reads are those of the filtered BAMs,
# the BAMs FindPeaks reads. The status says in words what the peak caller was given:
#   called with control
#   called without control: none assigned                        (no entry in COMPARABLE)
#   WARNING: called without control: the control has no reads    (FindPeaks leaves -c out)
#   WARNING: not called: the IP has no reads                     (empty peak file)
# The two WARNING cases stop no run, and the line FindPeaks writes for them is one line in
# the log of one job of many. So this rule prints a line for each of them on its error
# stream as well. On a cluster the error stream of a job is a file of the scheduler, hence
# the rule runs where Snakemake runs (localrules) and its lines are in the output of the run,
# the console and the log of MONSDA. It is light enough for that: the reads are taken from
# the index of the BAM (samtools idxstats, mapped and unmapped alignments of every
# chromosome and the reads without one, which is the number samtools view -c gives), the rest
# is one small script. A BAM samtools cannot read fails the rule, it is no sample without reads.
# The table is computed from the filtered BAMs and the peak files, FindPeaks keeps its outputs.
# With CHIPQC the lines of the BAM type of the QC are a table of the MultiQC report (peakqc.smk).
PEAKSUMMARYTYPES = ['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup'] if rundedup else ['sorted', 'sorted_unique']
PEAKSUMMARYCONTROLS = peak_summary_controls(PEAKIPS, config, PEAKCONTROLPOOL)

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
            bamdir = PEAKFILTERDIR
    shell:  "export LC_ALL=C; rm -f {output.tab}; : > {log}; tmpd=$(mktemp -d -p TMP peaksummary.XXXXXX); trap 'rm -rf \"$tmpd\"' EXIT; "
            "nreads() {{ samtools idxstats \"$1\" 2>> {log} | awk -F '\\t' '{{n += $3 + $4}} END {{print n + 0}}'; }}; "
            "samples=({params.samples}); controls=({params.controls}); types=({params.types}); bams=({input.bams}); peaks=({input.peaks}); k=0; "
            "for i in \"${{!samples[@]}}\"; do for t in \"${{types[@]}}\"; do "
            "c=${{controls[$i]}}; nc=-; if [[ \"$c\" != - ]]; then nc=$(nreads \"{params.bamdir}/${{c}}_mapped_$t.bam\"); fi; ni=$(nreads \"${{bams[$k]}}\"); "
            "printf '%s\\t%s\\t%s\\t%s\\t%s\\t%s\\n' \"${{samples[$i]}}\" \"$t\" \"$c\" \"$ni\" \"$nc\" \"${{peaks[$k]}}\" >> \"$tmpd/rows.tsv\"; k=$((k+1)); "
            "done; done; "
            "python3 {params.bins}/Analysis/PeakSummary.py table --rows \"$tmpd/rows.tsv\" --out {output.tab} 2>&1 | tee -a {log} >&2"

# the rule is run by the process of Snakemake itself, also when the jobs go to a cluster
localrules: PeakSummary
