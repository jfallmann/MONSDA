from MONSDA.Params import get_peak_controls, peak_labels, peak_qc_option, peak_qc_run_option, peak_sequencing, peak_all_paired

# ChIP QC of the PEAKS step, included by the templates of the MACS tools, which set
# PEAKCHIPQC, PEAKPOOL, PEAKCONTROLPOOL, PEAKENV and include peakfilter.smk and
# peakconsensus.smk before. Opt-in with "CHIPQC": true at the top level of PEAKS. An include
# is copied into the generated workflow as it is, so the condition is part of this file and
# not of the including template.
# The QC runs on one BAM type, the filtered BAMs of PEAKQCTYPE: sorted_unique_dedup with
# DEDUP, sorted_unique without. Preseq is the exception, it estimates the complexity of a
# library from its duplicates and reads the sorted_unique BAM.
# Samples are the IP samples and their controls. Files of one sample keep its path below
# QC/PEAKS/{combo}/, files of the run sit directly in that directory. Where one file holds
# several samples (fingerprint, profile, tables) a sample is named by its label, as in the
# consensus peak set.
#   PeakQC_samtools      flagstat, idxstats and stats
#   PeakQC_preseq        preseq lc_extrap, tool option PRESEQ (e.g. "-seg_len 1000000000" for
#                        paired-end reads whose mates are more than 5000 nt apart, without it
#                        preseq stops for such a library and so does the rule); a library
#                        preseq cannot extrapolate gives an empty file
#   PeakQC_crosscorr     run_spp.R of phantompeakqualtools (NSC, RSC), tool option CROSSCORR; a
#                        library run_spp.R fails for (a handful of reads, reads of one strand
#                        only) gives empty files. A few hundred reads do give a result
#   PeakQC_bigwig        bamCoverage, CPM
#   PeakQC_fingerprint   one plotFingerprint call for all samples, tool option FINGERPRINT
#   PeakQC_correlation   read counts in bins for all samples (multiBamSummary bins, tool option
#                        CORRELATION) and their correlation as heatmap and matrix (plotCorrelation,
#                        Spearman, tool option CORRPLOT); needs two BAMs with reads. The matrix
#                        gets the first line MultiQC finds it by, deepTools 4 does not write it
#   PeakQC_profile       computeMatrix scale-regions over the genes of the annotation and
#                        plotProfile, tool option PROFILE (arguments of computeMatrix)
#   PeakQC_annotate      HOMER annotatePeaks.pl for the peaks of every IP sample,
#   PeakQC_annotate_consensus  and for the consensus peak set of every BAM type, tool option ANNOTATE
#   PeakQC_tables        tables for MultiQC: FRiP, number of peaks, peaks per annotation category,
#                        and the summary of the peak calls (peaksummary.smk: control and reads
#                        of every IP, which IP was called without its control) for the BAM type
#                        of the QC
#   PeakQC_multiqc      one report for the run, QC/Multi/PEAKS/{combo}/multiqc_report.html,
#                        tool option MULTI
# Profile and annotation need an annotation and are left out without one.
# CROSSCORR, PRESEQ and ANNOTATE are read for the condition of the sample. FINGERPRINT,
# CORRELATION, CORRPLOT, PROFILE, MULTI and ANNOTATE for the consensus set are used in one
# call for all conditions and have to agree.
# The read layout is that of the condition of the sample (peak_sequencing): preseq -P and
# bamCoverage --extendReads for a paired-end sample. plotFingerprint reads all BAMs in one
# call and gets --extendReads only if every sample is paired-end.
# A BAM without reads and a sample without peaks give empty files, they stop no rule.
# A tool that fails gives empty files only if it failed because of the data, which is read
# from its message: preseq that has read the library and cannot extrapolate (too few reads or
# no duplicates: "max count before zero is less than min required count"; "too many defects in
# the approximation"; "Saturation expected at double initial sample size"), run_spp.R that
# gets no cross-correlation from the reads (the error of its test on
# crosscorr$rel.phantom.coeff; "no lines available in input"), plotCorrelation on counts
# without variation. Every other failure, e.g. an argument in PRESEQ or CROSSCORR that the tool
# does not know, fails the rule with the message of the tool in the log.
# HOMER ends some of its errors (an argument it does not know) with exit status 0 and no
# output. It is only called for a peak file with peaks, so no annotation line is an error.
# MultiQC reads a directory of its own and nothing else, made for each run below TMP and
# removed afterwards: links to the inputs of the rule that MultiQC has a use for. A file of
# an earlier run in the same directory (a sample that is excluded now) is no input and so not
# in the report.
# Every module names a sample by its label, the name the tables and deepTools use. samtools,
# preseq and phantompeakqualtools take the name from the file name, the link of a sample is
# {label}.{what it is}. MultiQC cleans such a name with a list of its own (it cuts a name at
# "ccs", "_fastqc", "Aligned" and many more), so that list is replaced: a name ends at the
# first dot, a label has none, and nothing is trimmed. The macs2 module is the exception, it
# takes the name from the line "# name = ..." inside the report MACS writes next to the peaks
# (_peaks.xls), which is the file name of the sample without its condition. MultiQC therefore
# gets a copy of that report with the label in this line, not a link. The report of MACS is
# no declared output of FindPeaks, it is looked for next to the peak file the rule got.
# The table of the IDR step is left out if it holds no pair.
# The names of the report and of its data are set after the tool option MULTI: with a title
# MultiQC would put it in front of the file name and the report of the rule would be missing.
if PEAKCHIPQC:
    PEAKQCTYPE = 'sorted_unique_dedup' if rundedup else 'sorted_unique'
    PEAKQCTYPES = ['sorted', 'sorted_unique', 'sorted_dedup', 'sorted_unique_dedup'] if rundedup else ['sorted', 'sorted_unique']
    PEAKQCSAMPLES = sorted(set(PEAKIPS) | set(get_peak_controls(config, PEAKPOOL, PEAKCONTROLPOOL)))
    PEAKQCLABELS = peak_labels(PEAKQCSAMPLES)
    PEAKQCANNO = ANNOTATION if ANNOTATION and isinstance(ANNOTATION, str) else None
    PEAKQCANNOFMT = '-gff3' if PEAKQCANNO and re.search(r'\.gff3?(\.gz)?$', PEAKQCANNO, flags=re.IGNORECASE) else '-gtf'
    PEAKQCEXTEND = '--extendReads' if peak_all_paired(PEAKQCSAMPLES, config, PEAKENV, PEAKCONTROLPOOL) else ''

    log.info('PEAKQC: BAM type '+PEAKQCTYPE+', samples: '+str(PEAKQCLABELS)+', annotation: '+str(PEAKQCANNO))

    rule PeakQC_samtools:
        input:  bam = "PEAKS/{combo}/FILTERED/{file}_mapped_"+PEAKQCTYPE+".bam",
                bai = "PEAKS/{combo}/FILTERED/{file}_mapped_"+PEAKQCTYPE+".bam.bai"
        output: flagstat = "QC/PEAKS/{combo}/{file}_"+PEAKQCTYPE+".flagstat",
                idxstats = "QC/PEAKS/{combo}/{file}_"+PEAKQCTYPE+".idxstats",
                stats = "QC/PEAKS/{combo}/{file}_"+PEAKQCTYPE+".stats"
        log:    "LOGS/{combo}/{file}/PEAKS/"+PEAKENV+"/peakqc_samtools.log"
        conda:  "samtools.yaml"
        container: "oras://jfallmann/monsda:samtools"
        threads: 1
        shell:  "samtools flagstat {input.bam} > {output.flagstat} 2> {log}; samtools idxstats {input.bam} > {output.idxstats} 2>> {log}; samtools stats {input.bam} > {output.stats} 2>> {log}"

    rule PeakQC_preseq:
        input:  bam = "PEAKS/{combo}/FILTERED/{file}_mapped_sorted_unique.bam"
        output: lc = "QC/PEAKS/{combo}/{file}.lc_extrap.txt"
        log:    "LOGS/{combo}/{file}/PEAKS/"+PEAKENV+"/peakqc_preseq.log"
        conda:  "preseq.yaml"
        container: "oras://jfallmann/monsda:preseq"
        threads: 1
        params: paired = lambda wildcards: '-P' if peak_sequencing(wildcards.file, config, PEAKENV, PEAKCONTROLPOOL) == 'paired' else '',
                ppara = lambda wildcards: peak_qc_option(wildcards.file, config, PEAKENV, 'PRESEQ')
        shell:  "if preseq lc_extrap -B {params.paired} -o {output.lc} {params.ppara} {input.bam} 2> {log}; then :; "
                "elif grep -q -E 'max count before zero is less than min required count|too many defects in the approximation|Saturation expected at double initial sample size' {log}; then "
                "echo \"preseq lc_extrap failed for {input.bam}, writing an empty file\" >> {log}; : > {output.lc}; "
                "else echo \"ERROR: preseq lc_extrap failed for {input.bam}, see its message above. Arguments of preseq are set with the tool option PRESEQ, e.g. -seg_len <n> for paired-end reads whose mates are more than 5000 nt apart\" | tee -a {log} >&2; exit 1; fi"

    rule PeakQC_crosscorr:
        input:  bam = "PEAKS/{combo}/FILTERED/{file}_mapped_"+PEAKQCTYPE+".bam"
        output: spp = "QC/PEAKS/{combo}/{file}_"+PEAKQCTYPE+".spp.out",
                pdf = "QC/PEAKS/{combo}/{file}_"+PEAKQCTYPE+".spp.pdf"
        log:    "LOGS/{combo}/{file}/PEAKS/"+PEAKENV+"/peakqc_crosscorr.log"
        conda:  "phantompeakqualtools.yaml"
        container: "oras://jfallmann/monsda:phantompeakqualtools"
        threads: 1
        params: cpara = lambda wildcards: peak_qc_option(wildcards.file, config, PEAKENV, 'CROSSCORR')
        shell:  "first=$(samtools view {input.bam} | head -c 1 | tr '\\0\\n' __) || [[ -n $first ]]; if [[ -n $first ]]; then "
                "if run_spp.R -c={input.bam} -savp={output.pdf} -out={output.spp} -tmpdir=TMP {params.cpara} > {log} 2>&1; then :; "
                "elif grep -q -F -e 'crosscorr$rel.phantom.coeff' -e 'no lines available in input' {log}; then "
                "echo \"run_spp.R failed for {input.bam}, writing empty files\" >> {log}; : > {output.spp}; : > {output.pdf}; "
                "else echo \"ERROR: run_spp.R failed for {input.bam}, see its message above. Arguments of run_spp.R are set with the tool option CROSSCORR\" | tee -a {log} >&2; exit 1; fi; "
                "else echo \"File {input.bam} empty\" > {log}; : > {output.spp}; : > {output.pdf}; fi"

    rule PeakQC_bigwig:
        input:  bam = "PEAKS/{combo}/FILTERED/{file}_mapped_"+PEAKQCTYPE+".bam",
                bai = "PEAKS/{combo}/FILTERED/{file}_mapped_"+PEAKQCTYPE+".bam.bai"
        output: bw = "QC/PEAKS/{combo}/{file}_"+PEAKQCTYPE+".bw"
        log:    "LOGS/{combo}/{file}/PEAKS/"+PEAKENV+"/peakqc_bigwig.log"
        conda:  "deeptools.yaml"
        container: "oras://jfallmann/monsda:deeptools"
        threads: MAXTHREAD
        params: pext = lambda wildcards: '--extendReads' if peak_sequencing(wildcards.file, config, PEAKENV, PEAKCONTROLPOOL) == 'paired' else ''
        shell:  "first=$(samtools view {input.bam} | head -c 1 | tr '\\0\\n' __) || [[ -n $first ]]; if [[ -n $first ]]; then bamCoverage -b {input.bam} -o {output.bw} --normalizeUsing CPM {params.pext} -p {threads} > {log} 2>&1; else echo \"File {input.bam} empty\" > {log}; : > {output.bw}; fi"

    rule PeakQC_fingerprint:
        input:  bams = expand("PEAKS/{combo}/FILTERED/{file}_mapped_{type}.bam", combo=combo, file=PEAKQCSAMPLES, type=PEAKQCTYPE),
                bais = expand("PEAKS/{combo}/FILTERED/{file}_mapped_{type}.bam.bai", combo=combo, file=PEAKQCSAMPLES, type=PEAKQCTYPE)
        output: raw = "QC/PEAKS/{combo}/fingerprint_"+PEAKQCTYPE+".raw.txt",
                metrics = "QC/PEAKS/{combo}/fingerprint_"+PEAKQCTYPE+".qcmetrics.txt",
                pdf = "QC/PEAKS/{combo}/fingerprint_"+PEAKQCTYPE+".pdf"
        log:    "LOGS/{combo}/PEAKS/"+PEAKENV+"/peakqc_fingerprint.log"
        conda:  "deeptools.yaml"
        container: "oras://jfallmann/monsda:deeptools"
        threads: MAXTHREAD
        params: labels = ' '.join(PEAKQCLABELS),
                pext = PEAKQCEXTEND,
                fpara = peak_qc_run_option(PEAKQCSAMPLES, config, PEAKENV, 'FINGERPRINT')
        shell:  ": > {log}; all=({params.labels}); bams=(); labels=(); i=0; "
                "for f in {input.bams}; do first=$(samtools view $f | head -c 1 | tr '\\0\\n' __) || [[ -n $first ]]; if [[ -n $first ]]; then bams+=($f); labels+=(${{all[$i]}}); else echo \"File $f empty, left out\" >> {log}; fi; i=$((i+1)); done; "
                "if [[ ${{#bams[@]}} -gt 0 ]]; then plotFingerprint -b ${{bams[@]}} --labels ${{labels[@]}} --outRawCounts {output.raw} --outQualityMetrics {output.metrics} --plotFile {output.pdf} {params.pext} -p {threads} {params.fpara} >> {log} 2>&1; "
                "else echo \"no BAM with reads, nothing to plot\" >> {log}; : > {output.raw}; : > {output.metrics}; : > {output.pdf}; fi"

    rule PeakQC_correlation:
        input:  bams = expand("PEAKS/{combo}/FILTERED/{file}_mapped_{type}.bam", combo=combo, file=PEAKQCSAMPLES, type=PEAKQCTYPE),
                bais = expand("PEAKS/{combo}/FILTERED/{file}_mapped_{type}.bam.bai", combo=combo, file=PEAKQCSAMPLES, type=PEAKQCTYPE)
        output: npz = "QC/PEAKS/{combo}/correlation_"+PEAKQCTYPE+".npz",
                tab = "QC/PEAKS/{combo}/correlation_"+PEAKQCTYPE+".tab",
                pdf = "QC/PEAKS/{combo}/correlation_"+PEAKQCTYPE+".pdf"
        log:    "LOGS/{combo}/PEAKS/"+PEAKENV+"/peakqc_correlation.log"
        conda:  "deeptools.yaml"
        container: "oras://jfallmann/monsda:deeptools"
        threads: MAXTHREAD
        params: labels = ' '.join(PEAKQCLABELS),
                cpara = peak_qc_run_option(PEAKQCSAMPLES, config, PEAKENV, 'CORRELATION'),
                ppara = peak_qc_run_option(PEAKQCSAMPLES, config, PEAKENV, 'CORRPLOT')
        shell:  ": > {log}; all=({params.labels}); bams=(); labels=(); i=0; "
                "for f in {input.bams}; do first=$(samtools view $f | head -c 1 | tr '\\0\\n' __) || [[ -n $first ]]; if [[ -n $first ]]; then bams+=($f); labels+=(${{all[$i]}}); else echo \"File $f empty, left out\" >> {log}; fi; i=$((i+1)); done; "
                "if [[ ${{#bams[@]}} -gt 1 ]]; then multiBamSummary bins --bamfiles ${{bams[@]}} --labels ${{labels[@]}} --outFileName {output.npz} -p {threads} {params.cpara} >> {log} 2>&1; "
                "if plotCorrelation --corData {output.npz} --corMethod spearman --whatToPlot heatmap --plotNumbers --skipZeros --plotFile {output.pdf} --outFileCorMatrix {output.tab} {params.ppara} >> {log} 2>&1; "
                "then awk 'NR == 1 && $0 != \"#plotCorrelation --outFileCorMatrix\" {{print \"#plotCorrelation --outFileCorMatrix\"}} {{print}}' {output.tab} > {output.tab}.tmp; mv {output.tab}.tmp {output.tab}; "
                "elif grep -q 'must contain only finite values' {log}; then echo \"correlation is not defined for these BAMs (too few reads), no heatmap\" >> {log}; : > {output.tab}; : > {output.pdf}; "
                "else exit 1; fi; "
                "else echo \"fewer than two BAMs with reads, no correlation\" >> {log}; : > {output.npz}; : > {output.tab}; : > {output.pdf}; fi"

    if PEAKQCANNO:
        rule PeakQC_profile:
            input:  bw = expand("QC/PEAKS/{combo}/{file}_{type}.bw", combo=combo, file=PEAKQCSAMPLES, type=PEAKQCTYPE)
            output: mat = "QC/PEAKS/{combo}/profile_"+PEAKQCTYPE+".mat.gz",
                    tab = "QC/PEAKS/{combo}/profile_"+PEAKQCTYPE+".tab",
                    pdf = "QC/PEAKS/{combo}/profile_"+PEAKQCTYPE+".pdf"
            log:    "LOGS/{combo}/PEAKS/"+PEAKENV+"/peakqc_profile.log"
            conda:  "deeptools.yaml"
            container: "oras://jfallmann/monsda:deeptools"
            threads: MAXTHREAD
            params: anno = PEAKQCANNO,
                    labels = ' '.join(PEAKQCLABELS),
                    ppara = peak_qc_run_option(PEAKQCSAMPLES, config, PEAKENV, 'PROFILE')
            shell:  "export LC_ALL=C; : > {log}; tmpd=$(mktemp -d -p TMP peakqc_profile.XXXXXX); trap 'rm -rf \"$tmpd\"' EXIT; "
                    "gzip -cdf {params.anno} | awk -F '\\t' 'BEGIN{{OFS=\"\\t\"}} !/^#/ && $3 == \"gene\" && $5 >= $4 {{print $1, $4-1, $5, \"gene_\" NR, 0, ($7 == \"+\" || $7 == \"-\" ? $7 : \".\")}}' > \"$tmpd/genes.bed\" 2>> {log}; "
                    "all=({params.labels}); bws=(); labels=(); i=0; "
                    "for f in {input.bw}; do if [[ -s $f ]]; then bws+=($f); labels+=(${{all[$i]}}); else echo \"File $f empty, left out\" >> {log}; fi; i=$((i+1)); done; "
                    "if [[ ${{#bws[@]}} -gt 0 && -s \"$tmpd/genes.bed\" ]]; then computeMatrix scale-regions -S ${{bws[@]}} -R \"$tmpd/genes.bed\" --samplesLabel ${{labels[@]}} -o {output.mat} -p {threads} {params.ppara} >> {log} 2>&1; plotProfile -m {output.mat} -o {output.pdf} --outFileNameData {output.tab} --regionsLabel genes >> {log} 2>&1; "
                    "else echo \"no signal track with reads or no gene in {params.anno}, nothing to plot\" >> {log}; : > {output.mat}; : > {output.tab}; : > {output.pdf}; fi"

        rule PeakQC_annotate:
            input:  pk = "PEAKS/{combo}/{file}_peak_"+PEAKQCTYPE+".bed.gz",
                    fa = rules.UnzipGenome.output.fa
            output: anno = "QC/PEAKS/{combo}/{file}_peak_"+PEAKQCTYPE+".annotatePeaks.txt"
            log:    "LOGS/{combo}/{file}/PEAKS/"+PEAKENV+"/peakqc_annotate.log"
            conda:  "homer.yaml"
            container: "oras://jfallmann/monsda:homer"
            threads: 1
            params: anno = PEAKQCANNO,
                    fmt = PEAKQCANNOFMT,
                    fa = lambda wildcards, input: os.path.abspath(str(input.fa)),
                    apara = lambda wildcards: peak_qc_option(wildcards.file, config, PEAKENV, 'ANNOTATE')
            shell:  "export LC_ALL=C; first=$(zcat {input.pk} | head -c 1 | tr '\\0\\n' __) || [[ -n $first ]]; if [[ -n $first ]]; then "
                    "tmpd=$(mktemp -d -p TMP peakqc_annotate.XXXXXX); trap 'rm -rf \"$tmpd\"' EXIT; "
                    "zcat {input.pk} > \"$tmpd/peaks.bed\" 2> {log}; gzip -cdf {params.anno} > \"$tmpd/annotation\" 2>> {log}; "
                    "(cd \"$tmpd\" && annotatePeaks.pl peaks.bed {params.fa} {params.fmt} annotation {params.apara}) > {output.anno} 2>> {log}; "
                    "if [[ ! -s {output.anno} ]]; then echo \"ERROR: annotatePeaks.pl wrote no annotation for {input.pk}, see its messages above\" | tee -a {log} >&2; exit 1; fi; "
                    "else echo \"File {input.pk} empty\" > {log}; : > {output.anno}; fi"

        rule PeakQC_annotate_consensus:
            input:  pk = "PEAKS/{combo}/CONSENSUS/consensus_{type}.bed.gz",
                    fa = rules.UnzipGenome.output.fa
            output: anno = "PEAKS/{combo}/CONSENSUS/consensus_{type}.annotatePeaks.txt"
            log:    "LOGS/{combo}/PEAKS/"+PEAKENV+"/peakqc_annotate_consensus_{type}.log"
            conda:  "homer.yaml"
            container: "oras://jfallmann/monsda:homer"
            threads: 1
            params: anno = PEAKQCANNO,
                    fmt = PEAKQCANNOFMT,
                    fa = lambda wildcards, input: os.path.abspath(str(input.fa)),
                    apara = peak_qc_run_option(PEAKIPS, config, PEAKENV, 'ANNOTATE')
            shell:  "export LC_ALL=C; first=$(zcat {input.pk} | head -c 1 | tr '\\0\\n' __) || [[ -n $first ]]; if [[ -n $first ]]; then "
                    "tmpd=$(mktemp -d -p TMP peakqc_annotate.XXXXXX); trap 'rm -rf \"$tmpd\"' EXIT; "
                    "zcat {input.pk} > \"$tmpd/peaks.bed\" 2> {log}; gzip -cdf {params.anno} > \"$tmpd/annotation\" 2>> {log}; "
                    "(cd \"$tmpd\" && annotatePeaks.pl peaks.bed {params.fa} {params.fmt} annotation {params.apara}) > {output.anno} 2>> {log}; "
                    "if [[ ! -s {output.anno} ]]; then echo \"ERROR: annotatePeaks.pl wrote no annotation for {input.pk}, see its messages above\" | tee -a {log} >&2; exit 1; fi; "
                    "else echo \"File {input.pk} empty\" > {log}; : > {output.anno}; fi"

    rule PeakQC_tables:
        input:  bams = expand("PEAKS/{combo}/FILTERED/{file}_mapped_{type}.bam", combo=combo, file=PEAKIPS, type=PEAKQCTYPE),
                peaks = expand("PEAKS/{combo}/{file}_peak_{type}.bed.gz", combo=combo, file=PEAKIPS, type=PEAKQCTYPE),
                homer = expand("QC/PEAKS/{combo}/{file}_peak_{type}.annotatePeaks.txt", combo=combo, file=PEAKIPS, type=PEAKQCTYPE) if PEAKQCANNO else [],
                summary = "PEAKS/{combo}/peak_summary.tsv"
        output: frip = "QC/PEAKS/{combo}/frip_mqc.tsv",
                peakcount = "QC/PEAKS/{combo}/peakcount_mqc.tsv",
                summary = "QC/PEAKS/{combo}/peak_summary_mqc.tsv",
                anno = ["QC/PEAKS/{combo}/annotation_mqc.tsv"] if PEAKQCANNO else []
        log:    "LOGS/{combo}/PEAKS/"+PEAKENV+"/peakqc_tables.log"
        conda:  "base.yaml"
        container: "oras://jfallmann/monsda:base"
        threads: 1
        params: bins = BINS,
                labels = ' '.join(PEAKLABELS),
                qctype = PEAKQCTYPE
        shell:  "export LC_ALL=C; rm -f {output}; : > {log}; tmpd=$(mktemp -d -p TMP peakqc_tables.XXXXXX); trap 'rm -rf \"$tmpd\"' EXIT; "
                "labels=({params.labels}); bams=({input.bams}); peaks=({input.peaks}); homer=({input.homer}); "
                "for i in \"${{!labels[@]}}\"; do "
                "gzip -cdf ${{peaks[$i]}} | cut -f1-3 > \"$tmpd/peaks.bed\"; "
                "if [[ -s \"$tmpd/peaks.bed\" ]]; then inpeaks=$(samtools view -c -L \"$tmpd/peaks.bed\" ${{bams[$i]}} 2>> {log}); else inpeaks=0; fi; "
                "total=$(samtools view -c ${{bams[$i]}} 2>> {log}); "
                "python3 {params.bins}/Analysis/PeakQCSummary.py frip --sample ${{labels[$i]}} --reads-in-peaks $inpeaks --reads-total $total --out {output.frip} 2>> {log}; "
                "python3 {params.bins}/Analysis/PeakQCSummary.py peakcount --sample ${{labels[$i]}} --peaks ${{peaks[$i]}} --out {output.peakcount} 2>> {log}; "
                "if [[ ${{#homer[@]}} -gt 0 ]]; then python3 {params.bins}/Analysis/PeakQCSummary.py annotation --sample ${{labels[$i]}} --homer ${{homer[$i]}} --out {output.anno} 2>> {log}; fi; "
                "done; "
                "python3 {params.bins}/Analysis/PeakSummary.py mqc --summary {input.summary} --type {params.qctype} --out {output.summary} 2>> {log}"

    PEAKQCFILES = (
        expand("QC/PEAKS/{combo}/{file}_{type}.{ext}", combo=combo, file=PEAKQCSAMPLES, type=PEAKQCTYPE, ext=['flagstat', 'idxstats', 'stats', 'spp.out', 'bw'])
        + expand("QC/PEAKS/{combo}/{file}.lc_extrap.txt", combo=combo, file=PEAKQCSAMPLES)
        + expand("QC/PEAKS/{combo}/fingerprint_{type}.{ext}", combo=combo, type=PEAKQCTYPE, ext=['raw.txt', 'qcmetrics.txt', 'pdf'])
        + expand("QC/PEAKS/{combo}/correlation_{type}.{ext}", combo=combo, type=PEAKQCTYPE, ext=['npz', 'tab', 'pdf'])
        + expand("QC/PEAKS/{combo}/{table}_mqc.tsv", combo=combo, table=['frip', 'peakcount', 'peak_summary'])
    )
    if PEAKQCANNO:
        PEAKQCFILES += (
            expand("QC/PEAKS/{combo}/profile_{type}.{ext}", combo=combo, type=PEAKQCTYPE, ext=['mat.gz', 'tab', 'pdf'])
            + expand("QC/PEAKS/{combo}/{file}_peak_{type}.annotatePeaks.txt", combo=combo, file=PEAKIPS, type=PEAKQCTYPE)
            + expand("PEAKS/{combo}/CONSENSUS/consensus_{type}.annotatePeaks.txt", combo=combo, type=PEAKQCTYPES)
            + expand("QC/PEAKS/{combo}/annotation_mqc.tsv", combo=combo)
        )
    else:
        log.warning('PEAKQC: no annotation, the profile over genes and the annotation of the peaks are left out')

    rule PeakQC_multiqc:
        input:  qc = PEAKQCFILES,
                flagstat = expand("QC/PEAKS/{combo}/{file}_{type}.flagstat", combo=combo, file=PEAKQCSAMPLES, type=PEAKQCTYPE),
                idxstats = expand("QC/PEAKS/{combo}/{file}_{type}.idxstats", combo=combo, file=PEAKQCSAMPLES, type=PEAKQCTYPE),
                stats = expand("QC/PEAKS/{combo}/{file}_{type}.stats", combo=combo, file=PEAKQCSAMPLES, type=PEAKQCTYPE),
                spp = expand("QC/PEAKS/{combo}/{file}_{type}.spp.out", combo=combo, file=PEAKQCSAMPLES, type=PEAKQCTYPE),
                lc = expand("QC/PEAKS/{combo}/{file}.lc_extrap.txt", combo=combo, file=PEAKQCSAMPLES),
                runqc = expand("QC/PEAKS/{combo}/{name}", combo=combo, name=['fingerprint_'+PEAKQCTYPE+'.raw.txt', 'fingerprint_'+PEAKQCTYPE+'.qcmetrics.txt', 'correlation_'+PEAKQCTYPE+'.tab', 'frip_mqc.tsv', 'peakcount_mqc.tsv', 'peak_summary_mqc.tsv'] + (['profile_'+PEAKQCTYPE+'.tab', 'annotation_mqc.tsv'] if PEAKQCANNO else [])),
                peaks = expand("PEAKS/{combo}/{file}_peak_{type}.bed.gz", combo=combo, file=PEAKIPS, type=PEAKQCTYPE),
                idr = expand("PEAKS/{combo}/IDR/idr_{type}_mqc.tsv", combo=combo, type=PEAKQCTYPE) if PEAKIDR else []
        output: html = report("QC/Multi/PEAKS/{combo}/multiqc_report.html", category="QC")
        log:    "LOGS/{combo}/PEAKS/"+PEAKENV+"/peakqc_multiqc.log"
        conda:  "qc.yaml"
        container: "oras://jfallmann/monsda:qc"
        threads: 1
        params: mpara = peak_qc_run_option(PEAKQCSAMPLES, config, PEAKENV, 'MULTI'),
                labels = ' '.join(PEAKQCLABELS),
                iplabels = ' '.join(PEAKLABELS)
        shell:  "export LC_ALL=C.UTF-8; TOP=$(pwd); OUT=$TOP/$(dirname {output.html}); mkdir -p \"$OUT\"; : > {log}; "
                "SCAN=$(mktemp -d -p \"$TOP/TMP\" peakqc_multiqc.XXXXXX); trap 'rm -rf \"$SCAN\"' EXIT; lnk() {{ ln -s \"$TOP/$1\" \"$SCAN/$2\"; }}; "
                "labels=({params.labels}); flagstat=({input.flagstat}); idxstats=({input.idxstats}); stats=({input.stats}); spp=({input.spp}); lc=({input.lc}); "
                "for i in \"${{!labels[@]}}\"; do l=${{labels[$i]}}; lnk ${{flagstat[$i]}} $l.flagstat; lnk ${{idxstats[$i]}} $l.idxstats; lnk ${{stats[$i]}} $l.stats; lnk ${{spp[$i]}} $l.spp.out; lnk ${{lc[$i]}} $l.lc_extrap.txt; done; "
                "for f in {input.runqc}; do lnk $f $(basename $f); done; "
                "for f in {input.idr}; do if awk '!/^#/{{n++}} END{{exit !(n > 1)}}' $f; then lnk $f $(basename $f); else echo \"no pair in $f, left out\" >> {log}; fi; done; "
                "iplabels=({params.iplabels}); peaks=({input.peaks}); "
                "for i in \"${{!iplabels[@]}}\"; do l=${{iplabels[$i]}}; x=${{peaks[$i]%.bed.gz}}_peaks.xls; if [[ -s $x ]]; then sed \"s/^# name = .*/# name = $l/\" $x > \"$SCAN/$l.macs_peaks.xls\"; else echo \"no report of MACS for ${{peaks[$i]}}\" >> {log}; fi; done; "
                "cd \"$SCAN\" && multiqc -f {params.mpara} --cl-config \"fn_clean_exts: ['.']\" --cl-config \"fn_clean_trim: []\" -m samtools -m preseq -m phantompeakqualtools -m deeptools -m macs2 -m custom_content -n multiqc_report.html --cl-config \"data_dir_name: multiqc_data\" -k json -z -o \"$OUT\" . >> \"$TOP/{log}\" 2>&1"

    # what the including template asks for
    PEAKQCTARGETS = PEAKQCFILES + expand("QC/Multi/PEAKS/{combo}/multiqc_report.html", combo=combo)
