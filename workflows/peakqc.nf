// ChIP QC of the PEAKS step, the Nextflow side of peakqc.smk. Included by the templates of
// the MACS tools, which set PEAKCHIPQC, PEAKIDR, PEAKSENV and PEAKTYPES, call FilterPeakBam,
// FindPeaks and PeakConsensus and include peakfilter.nf and peakconsensus.nf (peak_run_meta,
// peak_stage_links and peak_files_by_type are defined there). Opt-in with "CHIPQC": true at
// the top level of PEAKS: the processes are part of every generated workflow, the template
// calls the workflow PEAKQC only if PEAKCHIPQC is set.
// See peakqc.smk for what the rules do, which BAMs they read and which samples they cover.
// The BAM type of the QC, its samples and labels, the annotation, the read layouts and the
// tool options (PRESEQ, CROSSCORR, ANNOTATE per sample; FINGERPRINT, CORRELATION, CORRPLOT,
// PROFILE, MULTI and ANNOTATE for the consensus set once) are resolved by MONSDA.Params when
// the workflow is generated (PEAKQCMETA, see nf_peak_qc in Workflows.py). The IP samples
// and their labels are those of the consensus peak set (PEAKCONSENSUS). What a task needs
// reaches the process as the input meta and not through a lookup in its script: a value
// that is only looked up there is no part of the task hash, and a run with -resume would
// keep the result of the old option.
// The scripts are the shells of the rules: the task puts the staged files at the paths of
// the Snakemake rule below its work directory, so the logs and the tables name the same
// files, and writes to the paths of the rule, which are published as they are. Snakemake
// runs a shell with pipefail, Nextflow does not, hence the set -o pipefail. The log of a
// failed task is not published, it is written to stderr instead, which Nextflow shows with
// the error; where a rule sets a trap on EXIT itself (its temporary directory), that trap
// does both.
// The annotation is staged and read from there, a message names it by its path.
// A tool that fails gives empty files only if it failed because of the data, which is read
// from its message (preseq, run_spp.R, plotCorrelation, see peakqc.smk). Every other failure
// fails the task with the message of the tool in the log.
// MultiQC reads a directory of its own, made for the task below TMP in its work directory
// and removed afterwards: links to the QC files the rule names as inputs, a sample under its
// label, and a copy of the report of MACS with the label as its name (see peakqc.smk for
// why). The task is inside that directory when it ends, its trap names the log by its
// absolute path. Nothing but the report, its data and the log is published.
// The summary of the peak calls (PeakSummary of peaksummary.nf, always part of a PEAKS run)
// is an input of the QC: PeakQC_tables writes its lines for the BAM type of the QC as a
// table for MultiQC.

process PeakQC_samtools{
    conda "samtools.yaml"
    container "oras://jfallmann/monsda:"+"samtools"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.startsWith("QC/PEAKS/${SCOMBO}/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(sample), val(type), path(bam, stageAs: 'filtered/*'), path(bai, stageAs: 'filtered/*')

    output:
    tuple val(sample), val(type), path("QC/PEAKS/${SCOMBO}/${sample}_${type}.flagstat"), path("QC/PEAKS/${SCOMBO}/${sample}_${type}.idxstats"), path("QC/PEAKS/${SCOMBO}/${sample}_${type}.stats"), emit: qc
    path "LOGS/${SCOMBO}/${sample}/PEAKS/${PEAKSENV}/peakqc_samtools.log", emit: log

    script:
    // filtered BAM and index as the rule names them
    def ib = "PEAKS/${SCOMBO}/FILTERED/${sample}_mapped_${type}.bam"
    def links = peak_stage_links([ib, ib+'.bai'], [bam, bai])
    def of = "QC/PEAKS/${SCOMBO}/${sample}_${type}.flagstat"
    def oi = "QC/PEAKS/${SCOMBO}/${sample}_${type}.idxstats"
    def ot = "QC/PEAKS/${SCOMBO}/${sample}_${type}.stats"
    def ol = "LOGS/${SCOMBO}/${sample}/PEAKS/${PEAKSENV}/peakqc_samtools.log"

    """
    set -o pipefail; trap 'rc=\$?; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; mkdir -p \$(dirname ${of}) \$(dirname ${ol}); ${links}samtools flagstat ${ib} > ${of} 2> ${ol}; samtools idxstats ${ib} > ${oi} 2>> ${ol}; samtools stats ${ib} > ${ot} 2>> ${ol}
    """
}

// preseq reads the BAM of the uniquely mapped reads with their duplicates
process PeakQC_preseq{
    conda "preseq.yaml"
    container "oras://jfallmann/monsda:"+"preseq"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.startsWith("QC/PEAKS/${SCOMBO}/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(sample), val(meta), path(bam, stageAs: 'filtered/*')

    output:
    tuple val(sample), path("QC/PEAKS/${SCOMBO}/${sample}.lc_extrap.txt"), emit: qc
    path "LOGS/${SCOMBO}/${sample}/PEAKS/${PEAKSENV}/peakqc_preseq.log", emit: log

    script:
    def ib = "PEAKS/${SCOMBO}/FILTERED/${sample}_mapped_sorted_unique.bam"
    def links = peak_stage_links([ib], bam)
    def paired = meta.paired ? '-P' : ''
    def opts = meta.opts ?: ''
    def oc = "QC/PEAKS/${SCOMBO}/${sample}.lc_extrap.txt"
    def ol = "LOGS/${SCOMBO}/${sample}/PEAKS/${PEAKSENV}/peakqc_preseq.log"

    """
    set -o pipefail; trap 'rc=\$?; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; mkdir -p \$(dirname ${oc}) \$(dirname ${ol}); ${links}if preseq lc_extrap -B ${paired} -o ${oc} ${opts} ${ib} 2> ${ol}; then :; elif grep -q -E 'max count before zero is less than min required count|too many defects in the approximation|Saturation expected at double initial sample size' ${ol}; then echo "preseq lc_extrap failed for ${ib}, writing an empty file" >> ${ol}; : > ${oc}; else echo "ERROR: preseq lc_extrap failed for ${ib}, see its message above. Arguments of preseq are set with the tool option PRESEQ, e.g. -seg_len <n> for paired-end reads whose mates are more than 5000 nt apart" | tee -a ${ol} >&2; exit 1; fi
    """
}

process PeakQC_crosscorr{
    conda "phantompeakqualtools.yaml"
    container "oras://jfallmann/monsda:"+"phantompeakqualtools"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.startsWith("QC/PEAKS/${SCOMBO}/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(sample), val(type), val(meta), path(bam, stageAs: 'filtered/*')

    output:
    tuple val(sample), val(type), path("QC/PEAKS/${SCOMBO}/${sample}_${type}.spp.out"), path("QC/PEAKS/${SCOMBO}/${sample}_${type}.spp.pdf"), emit: qc
    path "LOGS/${SCOMBO}/${sample}/PEAKS/${PEAKSENV}/peakqc_crosscorr.log", emit: log

    script:
    def ib = "PEAKS/${SCOMBO}/FILTERED/${sample}_mapped_${type}.bam"
    def links = peak_stage_links([ib], bam)
    def opts = meta.opts ?: ''
    def os = "QC/PEAKS/${SCOMBO}/${sample}_${type}.spp.out"
    def op = "QC/PEAKS/${SCOMBO}/${sample}_${type}.spp.pdf"
    def ol = "LOGS/${SCOMBO}/${sample}/PEAKS/${PEAKSENV}/peakqc_crosscorr.log"

    """
    set -o pipefail; trap 'rc=\$?; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; mkdir -p TMP \$(dirname ${os}) \$(dirname ${ol}); ${links}first=\$(samtools view ${ib} | head -c 1 | tr '\\0\\n' __) || [[ -n \$first ]]; if [[ -n \$first ]]; then if run_spp.R -c=${ib} -savp=${op} -out=${os} -tmpdir=TMP ${opts} > ${ol} 2>&1; then :; elif grep -q -F -e 'crosscorr\$rel.phantom.coeff' -e 'no lines available in input' ${ol}; then echo "run_spp.R failed for ${ib}, writing empty files" >> ${ol}; : > ${os}; : > ${op}; else echo "ERROR: run_spp.R failed for ${ib}, see its message above. Arguments of run_spp.R are set with the tool option CROSSCORR" | tee -a ${ol} >&2; exit 1; fi; else echo "File ${ib} empty" > ${ol}; : > ${os}; : > ${op}; fi
    """
}

process PeakQC_bigwig{
    conda "deeptools.yaml"
    container "oras://jfallmann/monsda:"+"deeptools"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.startsWith("QC/PEAKS/${SCOMBO}/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(sample), val(type), val(meta), path(bam, stageAs: 'filtered/*'), path(bai, stageAs: 'filtered/*')

    output:
    tuple val(sample), val(type), path("QC/PEAKS/${SCOMBO}/${sample}_${type}.bw"), emit: qc
    path "LOGS/${SCOMBO}/${sample}/PEAKS/${PEAKSENV}/peakqc_bigwig.log", emit: log

    script:
    def ib = "PEAKS/${SCOMBO}/FILTERED/${sample}_mapped_${type}.bam"
    def links = peak_stage_links([ib, ib+'.bai'], [bam, bai])
    def extend = meta.paired ? '--extendReads' : ''
    def ow = "QC/PEAKS/${SCOMBO}/${sample}_${type}.bw"
    def ol = "LOGS/${SCOMBO}/${sample}/PEAKS/${PEAKSENV}/peakqc_bigwig.log"

    """
    set -o pipefail; trap 'rc=\$?; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; mkdir -p \$(dirname ${ow}) \$(dirname ${ol}); ${links}first=\$(samtools view ${ib} | head -c 1 | tr '\\0\\n' __) || [[ -n \$first ]]; if [[ -n \$first ]]; then bamCoverage -b ${ib} -o ${ow} --normalizeUsing CPM ${extend} -p ${task.cpus} > ${ol} 2>&1; else echo "File ${ib} empty" > ${ol}; : > ${ow}; fi
    """
}

// One call for the BAMs of all samples of the QC, in the order of the labels
process PeakQC_fingerprint{
    conda "deeptools.yaml"
    container "oras://jfallmann/monsda:"+"deeptools"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.startsWith("QC/PEAKS/${SCOMBO}/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(type), val(meta), path(bams, stageAs: 'bams/?/*'), path(bais, stageAs: 'bais/?/*')

    output:
    tuple val(type), path("QC/PEAKS/${SCOMBO}/fingerprint_${type}.raw.txt"), path("QC/PEAKS/${SCOMBO}/fingerprint_${type}.qcmetrics.txt"), path("QC/PEAKS/${SCOMBO}/fingerprint_${type}.pdf"), emit: qc
    path "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peakqc_fingerprint.log", emit: log

    script:
    def ib = meta.samples.collect{ sample -> "PEAKS/${SCOMBO}/FILTERED/${sample}_mapped_${type}.bam" }
    def links = peak_stage_links(ib, bams)+peak_stage_links(ib.collect{ entry -> entry+'.bai' }, bais)
    def fl = ib.join(' ')
    def labels = meta.labels.join(' ')
    def extend = meta.extend ?: ''
    def opts = meta.opts ?: ''
    def ow = "QC/PEAKS/${SCOMBO}/fingerprint_${type}.raw.txt"
    def om = "QC/PEAKS/${SCOMBO}/fingerprint_${type}.qcmetrics.txt"
    def op = "QC/PEAKS/${SCOMBO}/fingerprint_${type}.pdf"
    def ol = "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peakqc_fingerprint.log"

    """
    set -o pipefail; trap 'rc=\$?; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; mkdir -p \$(dirname ${ow}) \$(dirname ${ol}); ${links}: > ${ol}; all=(${labels}); bams=(); labels=(); i=0; for f in ${fl}; do first=\$(samtools view \$f | head -c 1 | tr '\\0\\n' __) || [[ -n \$first ]]; if [[ -n \$first ]]; then bams+=(\$f); labels+=(\${all[\$i]}); else echo "File \$f empty, left out" >> ${ol}; fi; i=\$((i+1)); done; if [[ \${#bams[@]} -gt 0 ]]; then plotFingerprint -b \${bams[@]} --labels \${labels[@]} --outRawCounts ${ow} --outQualityMetrics ${om} --plotFile ${op} ${extend} -p ${task.cpus} ${opts} >> ${ol} 2>&1; else echo "no BAM with reads, nothing to plot" >> ${ol}; : > ${ow}; : > ${om}; : > ${op}; fi
    """
}

process PeakQC_correlation{
    conda "deeptools.yaml"
    container "oras://jfallmann/monsda:"+"deeptools"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.startsWith("QC/PEAKS/${SCOMBO}/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(type), val(meta), path(bams, stageAs: 'bams/?/*'), path(bais, stageAs: 'bais/?/*')

    output:
    tuple val(type), path("QC/PEAKS/${SCOMBO}/correlation_${type}.npz"), path("QC/PEAKS/${SCOMBO}/correlation_${type}.tab"), path("QC/PEAKS/${SCOMBO}/correlation_${type}.pdf"), emit: qc
    path "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peakqc_correlation.log", emit: log

    script:
    def ib = meta.samples.collect{ sample -> "PEAKS/${SCOMBO}/FILTERED/${sample}_mapped_${type}.bam" }
    def links = peak_stage_links(ib, bams)+peak_stage_links(ib.collect{ entry -> entry+'.bai' }, bais)
    def fl = ib.join(' ')
    def labels = meta.labels.join(' ')
    // arguments of multiBamSummary and of plotCorrelation
    def opts = meta.opts ?: ''
    def plot = meta.plot ?: ''
    def on = "QC/PEAKS/${SCOMBO}/correlation_${type}.npz"
    def ot = "QC/PEAKS/${SCOMBO}/correlation_${type}.tab"
    def op = "QC/PEAKS/${SCOMBO}/correlation_${type}.pdf"
    def ol = "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peakqc_correlation.log"

    """
    set -o pipefail; trap 'rc=\$?; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; mkdir -p \$(dirname ${on}) \$(dirname ${ol}); ${links}: > ${ol}; all=(${labels}); bams=(); labels=(); i=0; for f in ${fl}; do first=\$(samtools view \$f | head -c 1 | tr '\\0\\n' __) || [[ -n \$first ]]; if [[ -n \$first ]]; then bams+=(\$f); labels+=(\${all[\$i]}); else echo "File \$f empty, left out" >> ${ol}; fi; i=\$((i+1)); done; if [[ \${#bams[@]} -gt 1 ]]; then multiBamSummary bins --bamfiles \${bams[@]} --labels \${labels[@]} --outFileName ${on} -p ${task.cpus} ${opts} >> ${ol} 2>&1; if plotCorrelation --corData ${on} --corMethod spearman --whatToPlot heatmap --plotNumbers --skipZeros --plotFile ${op} --outFileCorMatrix ${ot} ${plot} >> ${ol} 2>&1; then awk 'NR == 1 && \$0 != "#plotCorrelation --outFileCorMatrix" {print "#plotCorrelation --outFileCorMatrix"} {print}' ${ot} > ${ot}.tmp; mv ${ot}.tmp ${ot}; elif grep -q 'must contain only finite values' ${ol}; then echo "correlation is not defined for these BAMs (too few reads), no heatmap" >> ${ol}; : > ${ot}; : > ${op}; else exit 1; fi; else echo "fewer than two BAMs with reads, no correlation" >> ${ol}; : > ${on}; : > ${ot}; : > ${op}; fi
    """
}

// Only with an annotation: the signal tracks of all samples of the QC over its genes
process PeakQC_profile{
    conda "deeptools.yaml"
    container "oras://jfallmann/monsda:"+"deeptools"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.startsWith("QC/PEAKS/${SCOMBO}/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(type), val(meta), path(bws, stageAs: 'bw/?/*'), path(annotation, stageAs: 'annotation/*')

    output:
    tuple val(type), path("QC/PEAKS/${SCOMBO}/profile_${type}.mat.gz"), path("QC/PEAKS/${SCOMBO}/profile_${type}.tab"), path("QC/PEAKS/${SCOMBO}/profile_${type}.pdf"), emit: qc
    path "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peakqc_profile.log", emit: log

    script:
    // the signal tracks of PeakQC_bigwig as the rule names them
    def iw = meta.samples.collect{ sample -> "QC/PEAKS/${SCOMBO}/${sample}_${type}.bw" }
    def links = peak_stage_links(iw, bws)
    def fl = iw.join(' ')
    def labels = meta.labels.join(' ')
    // the annotation as the config names it (message) and the staged file
    def anno = meta.anno
    def af = annotation.toString()
    def opts = meta.opts ?: ''
    def om = "QC/PEAKS/${SCOMBO}/profile_${type}.mat.gz"
    def ot = "QC/PEAKS/${SCOMBO}/profile_${type}.tab"
    def op = "QC/PEAKS/${SCOMBO}/profile_${type}.pdf"
    def ol = "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peakqc_profile.log"

    """
    set -o pipefail; trap 'rc=\$?; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; mkdir -p TMP \$(dirname ${om}) \$(dirname ${ol}); ${links}export LC_ALL=C; : > ${ol}; tmpd=\$(mktemp -d -p TMP peakqc_profile.XXXXXX); trap 'rc=\$?; rm -rf "\$tmpd"; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; gzip -cdf ${af} | awk -F '\\t' 'BEGIN{OFS="\\t"} !/^#/ && \$3 == "gene" && \$5 >= \$4 {print \$1, \$4-1, \$5, "gene_" NR, 0, (\$7 == "+" || \$7 == "-" ? \$7 : ".")}' > "\$tmpd/genes.bed" 2>> ${ol}; all=(${labels}); bws=(); labels=(); i=0; for f in ${fl}; do if [[ -s \$f ]]; then bws+=(\$f); labels+=(\${all[\$i]}); else echo "File \$f empty, left out" >> ${ol}; fi; i=\$((i+1)); done; if [[ \${#bws[@]} -gt 0 && -s "\$tmpd/genes.bed" ]]; then computeMatrix scale-regions -S \${bws[@]} -R "\$tmpd/genes.bed" --samplesLabel \${labels[@]} -o ${om} -p ${task.cpus} ${opts} >> ${ol} 2>&1; plotProfile -m ${om} -o ${op} --outFileNameData ${ot} --regionsLabel genes >> ${ol} 2>&1; else echo "no signal track with reads or no gene in ${anno}, nothing to plot" >> ${ol}; : > ${om}; : > ${ot}; : > ${op}; fi
    """
}

// Only with an annotation: HOMER for the peaks of an IP sample. It runs in a directory of
// its own and gets the genome by its absolute path.
process PeakQC_annotate{
    conda "homer.yaml"
    container "oras://jfallmann/monsda:"+"homer"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.startsWith("QC/PEAKS/${SCOMBO}/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(sample), val(type), val(meta), path(peak, stageAs: 'peak/*'), path(fa), path(annotation, stageAs: 'annotation/*')

    output:
    tuple val(sample), val(type), path("QC/PEAKS/${SCOMBO}/${sample}_peak_${type}.annotatePeaks.txt"), emit: qc
    path "LOGS/${SCOMBO}/${sample}/PEAKS/${PEAKSENV}/peakqc_annotate.log", emit: log

    script:
    // the published peak file of the sample as the rule names it
    def pk = "PEAKS/${SCOMBO}/${sample}_peak_${type}.bed.gz"
    def links = peak_stage_links([pk], peak)
    def af = annotation.toString()
    def fmt = meta.annofmt
    def opts = meta.opts ?: ''
    def oa = "QC/PEAKS/${SCOMBO}/${sample}_peak_${type}.annotatePeaks.txt"
    def ol = "LOGS/${SCOMBO}/${sample}/PEAKS/${PEAKSENV}/peakqc_annotate.log"

    """
    set -o pipefail; trap 'rc=\$?; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; mkdir -p TMP \$(dirname ${oa}) \$(dirname ${ol}); ${links}genome="\$PWD/${fa}"; export LC_ALL=C; first=\$(zcat ${pk} | head -c 1 | tr '\\0\\n' __) || [[ -n \$first ]]; if [[ -n \$first ]]; then tmpd=\$(mktemp -d -p TMP peakqc_annotate.XXXXXX); trap 'rc=\$?; rm -rf "\$tmpd"; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; zcat ${pk} > "\$tmpd/peaks.bed" 2> ${ol}; gzip -cdf ${af} > "\$tmpd/annotation" 2>> ${ol}; (cd "\$tmpd" && annotatePeaks.pl peaks.bed "\$genome" ${fmt} annotation ${opts}) > ${oa} 2>> ${ol}; if [[ ! -s ${oa} ]]; then echo "ERROR: annotatePeaks.pl wrote no annotation for ${pk}, see its messages above" | tee -a ${ol} >&2; exit 1; fi; else echo "File ${pk} empty" > ${ol}; : > ${oa}; fi
    """
}

// Only with an annotation: HOMER for the consensus peak set of every BAM type
process PeakQC_annotate_consensus{
    conda "homer.yaml"
    container "oras://jfallmann/monsda:"+"homer"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.startsWith("PEAKS/${SCOMBO}/CONSENSUS/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(type), val(meta), path(peak, stageAs: 'peak/*'), path(fa), path(annotation, stageAs: 'annotation/*')

    output:
    tuple val(type), path("PEAKS/${SCOMBO}/CONSENSUS/consensus_${type}.annotatePeaks.txt"), emit: anno
    path "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peakqc_annotate_consensus_${type}.log", emit: log

    script:
    // the consensus peak set of PeakConsensus as the rule names it
    def pk = "PEAKS/${SCOMBO}/CONSENSUS/consensus_${type}.bed.gz"
    def links = peak_stage_links([pk], peak)
    def af = annotation.toString()
    def fmt = meta.annofmt
    def opts = meta.opts ?: ''
    def oa = "PEAKS/${SCOMBO}/CONSENSUS/consensus_${type}.annotatePeaks.txt"
    def ol = "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peakqc_annotate_consensus_${type}.log"

    """
    set -o pipefail; trap 'rc=\$?; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; mkdir -p TMP \$(dirname ${oa}) \$(dirname ${ol}); ${links}genome="\$PWD/${fa}"; export LC_ALL=C; first=\$(zcat ${pk} | head -c 1 | tr '\\0\\n' __) || [[ -n \$first ]]; if [[ -n \$first ]]; then tmpd=\$(mktemp -d -p TMP peakqc_annotate.XXXXXX); trap 'rc=\$?; rm -rf "\$tmpd"; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; zcat ${pk} > "\$tmpd/peaks.bed" 2> ${ol}; gzip -cdf ${af} > "\$tmpd/annotation" 2>> ${ol}; (cd "\$tmpd" && annotatePeaks.pl peaks.bed "\$genome" ${fmt} annotation ${opts}) > ${oa} 2>> ${ol}; if [[ ! -s ${oa} ]]; then echo "ERROR: annotatePeaks.pl wrote no annotation for ${pk}, see its messages above" | tee -a ${ol} >&2; exit 1; fi; else echo "File ${pk} empty" > ${ol}; : > ${oa}; fi
    """
}

// Tables for MultiQC, a row per IP sample in the order of the labels: filtered BAMs, peak
// files and, with an annotation, the files of PeakQC_annotate. And the summary of the peak
// calls (PeakSummary of peaksummary.nf) with its lines for the BAM type of the QC.
process PeakQC_tables{
    conda "base.yaml"
    container "oras://jfallmann/monsda:"+"base"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.startsWith("QC/PEAKS/${SCOMBO}/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(type), val(meta), path(bams, stageAs: 'bams/?/*'), path(peaks, stageAs: 'peaks/?/*'), path(homer, stageAs: 'homer/?/*'), path(summary, stageAs: 'summary/*')

    output:
    tuple val(type), path("QC/PEAKS/${SCOMBO}/frip_mqc.tsv"), path("QC/PEAKS/${SCOMBO}/peakcount_mqc.tsv"), path("QC/PEAKS/${SCOMBO}/peak_summary_mqc.tsv"), emit: qc
    path "QC/PEAKS/${SCOMBO}/annotation_mqc.tsv", optional: true, emit: anno
    path "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peakqc_tables.log", emit: log

    script:
    def ib = meta.samples.collect{ sample -> "PEAKS/${SCOMBO}/FILTERED/${sample}_mapped_${type}.bam" }
    def pk = meta.samples.collect{ sample -> "PEAKS/${SCOMBO}/${sample}_peak_${type}.bed.gz" }
    // empty without annotation, as input.homer and output.anno of the rule
    def ih = meta.anno ? meta.samples.collect{ sample -> "QC/PEAKS/${SCOMBO}/${sample}_peak_${type}.annotatePeaks.txt" } : []
    // the summary of the peak calls as the rule names it
    def ps = "PEAKS/${SCOMBO}/peak_summary.tsv"
    def links = peak_stage_links(ib, bams)+peak_stage_links(pk, peaks)+peak_stage_links(ih, homer)+peak_stage_links([ps], summary)
    def bl = ib.join(' ')
    def pl = pk.join(' ')
    def hl = ih.join(' ')
    def labels = meta.labels.join(' ')
    def of = "QC/PEAKS/${SCOMBO}/frip_mqc.tsv"
    def oc = "QC/PEAKS/${SCOMBO}/peakcount_mqc.tsv"
    def om = "QC/PEAKS/${SCOMBO}/peak_summary_mqc.tsv"
    def oa = meta.anno ? "QC/PEAKS/${SCOMBO}/annotation_mqc.tsv" : ''
    def outs = [of, oc, om, oa].findAll{ entry -> entry }.join(' ')
    def ol = "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peakqc_tables.log"

    """
    set -o pipefail; trap 'rc=\$?; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; mkdir -p TMP \$(dirname ${of}) \$(dirname ${ol}); ${links}export LC_ALL=C; rm -f ${outs}; : > ${ol}; tmpd=\$(mktemp -d -p TMP peakqc_tables.XXXXXX); trap 'rc=\$?; rm -rf "\$tmpd"; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; labels=(${labels}); bams=(${bl}); peaks=(${pl}); homer=(${hl}); for i in "\${!labels[@]}"; do gzip -cdf \${peaks[\$i]} | cut -f1-3 > "\$tmpd/peaks.bed"; if [[ -s "\$tmpd/peaks.bed" ]]; then inpeaks=\$(samtools view -c -L "\$tmpd/peaks.bed" \${bams[\$i]} 2>> ${ol}); else inpeaks=0; fi; total=\$(samtools view -c \${bams[\$i]} 2>> ${ol}); python3 ${BINS}/Analysis/PeakQCSummary.py frip --sample \${labels[\$i]} --reads-in-peaks \$inpeaks --reads-total \$total --out ${of} 2>> ${ol}; python3 ${BINS}/Analysis/PeakQCSummary.py peakcount --sample \${labels[\$i]} --peaks \${peaks[\$i]} --out ${oc} 2>> ${ol}; if [[ \${#homer[@]} -gt 0 ]]; then python3 ${BINS}/Analysis/PeakQCSummary.py annotation --sample \${labels[\$i]} --homer \${homer[\$i]} --out ${oa} 2>> ${ol}; fi; done; python3 ${BINS}/Analysis/PeakSummary.py mqc --summary ${ps} --type ${type} --out ${om} 2>> ${ol}
    """
}

// One report for the run from the QC files of its tasks, the table of the IDR step and the
// reports of MACS. The QC files of the run are staged at the paths of the rules; the script
// links those the rule names as inputs for MultiQC, a sample under its label, into the
// directory MultiQC reads. A file the rule names that no task wrote is an error and not a
// report without it.
process PeakQC_multiqc{
    conda "qc.yaml"
    container "oras://jfallmann/monsda:"+"qc"
    cpus 1
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.startsWith("QC/Multi/PEAKS/${SCOMBO}/"))      filename
        else if (filename.startsWith("LOGS/${SCOMBO}/"))        filename
    }

    input:
    tuple val(type), val(meta), path(qc, stageAs: 'qc/?/*'), path(idr, stageAs: 'idr/?/*'), path(macs, stageAs: 'macs/?/*')

    output:
    path "QC/Multi/PEAKS/${SCOMBO}/multiqc_report.html", emit: html
    path "QC/Multi/PEAKS/${SCOMBO}/multiqc_data.zip", optional: true, emit: data
    path "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peakqc_multiqc.log", emit: log

    script:
    // the files of the samples of the QC in the order of their labels (input.flagstat,
    // idxstats, stats, spp and lc of the rule) and the files of the run (input.runqc)
    def fs = meta.qcsamples.collect{ sample -> "QC/PEAKS/${SCOMBO}/${sample}_${type}.flagstat" }
    def xs = meta.qcsamples.collect{ sample -> "QC/PEAKS/${SCOMBO}/${sample}_${type}.idxstats" }
    def ss = meta.qcsamples.collect{ sample -> "QC/PEAKS/${SCOMBO}/${sample}_${type}.stats" }
    def cs = meta.qcsamples.collect{ sample -> "QC/PEAKS/${SCOMBO}/${sample}_${type}.spp.out" }
    def ls = meta.qcsamples.collect{ sample -> "QC/PEAKS/${SCOMBO}/${sample}.lc_extrap.txt" }
    def rs = (["fingerprint_${type}.raw.txt", "fingerprint_${type}.qcmetrics.txt", "correlation_${type}.tab", 'frip_mqc.tsv', 'peakcount_mqc.tsv', 'peak_summary_mqc.tsv'] + (meta.anno ? ["profile_${type}.tab", 'annotation_mqc.tsv'] : [])).collect{ name -> "QC/PEAKS/${SCOMBO}/${name}".toString() }
    def missing = (fs+xs+ss+cs+ls+rs).collect{ entry -> entry.toString() }.findAll{ entry -> !meta.files.contains(entry) }
    if (missing){
        throw new Exception("PeakQC_multiqc: no QC file "+missing)
    }
    // the table of the IDR step if IDR is switched on, the peak files of the IP samples and
    // the reports MACS wrote next to them, all as the rule names them
    def idrs = meta.idr ? ["PEAKS/${SCOMBO}/IDR/idr_${type}_mqc.tsv"] : []
    def pk = meta.samples.collect{ sample -> "PEAKS/${SCOMBO}/${sample}_peak_${type}.bed.gz" }
    def xls = meta.reports.collect{ sample -> "PEAKS/${SCOMBO}/${sample}_peak_${type}_peaks.xls" }
    def links = peak_stage_links(meta.files, qc)+peak_stage_links(idrs, idr)+peak_stage_links(xls, macs)
    def fl = fs.join(' ')
    def xl = xs.join(' ')
    def sl = ss.join(' ')
    def cl = cs.join(' ')
    def ll = ls.join(' ')
    def rl = rs.join(' ')
    def il = idrs.join(' ')
    def pl = pk.join(' ')
    // PEAKQCLABELS and PEAKLABELS of the Snakemake templates
    def labels = meta.labels.join(' ')
    def iplabels = meta.iplabels.join(' ')
    def opts = meta.opts ?: ''
    def oh = "QC/Multi/PEAKS/${SCOMBO}/multiqc_report.html"
    def ol = "LOGS/${SCOMBO}/PEAKS/${PEAKSENV}/peakqc_multiqc.log"

    """
    set -o pipefail; trap 'rc=\$?; if [[ \$rc -ne 0 && -s ${ol} ]]; then cat ${ol} >&2; fi' EXIT; mkdir -p TMP \$(dirname ${oh}) \$(dirname ${ol}); ${links}export LC_ALL=C.UTF-8; TOP=\$(pwd); OUT=\$TOP/\$(dirname ${oh}); mkdir -p "\$OUT"; : > ${ol}; SCAN=\$(mktemp -d -p "\$TOP/TMP" peakqc_multiqc.XXXXXX); trap 'rc=\$?; rm -rf "\$SCAN"; if [[ \$rc -ne 0 && -s "\$TOP/${ol}" ]]; then cat "\$TOP/${ol}" >&2; fi' EXIT; lnk() { ln -s "\$TOP/\$1" "\$SCAN/\$2"; }; labels=(${labels}); flagstat=(${fl}); idxstats=(${xl}); stats=(${sl}); spp=(${cl}); lc=(${ll}); for i in "\${!labels[@]}"; do l=\${labels[\$i]}; lnk \${flagstat[\$i]} \$l.flagstat; lnk \${idxstats[\$i]} \$l.idxstats; lnk \${stats[\$i]} \$l.stats; lnk \${spp[\$i]} \$l.spp.out; lnk \${lc[\$i]} \$l.lc_extrap.txt; done; for f in ${rl}; do lnk \$f \$(basename \$f); done; for f in ${il}; do if awk '!/^#/{n++} END{exit !(n > 1)}' \$f; then lnk \$f \$(basename \$f); else echo "no pair in \$f, left out" >> ${ol}; fi; done; iplabels=(${iplabels}); peaks=(${pl}); for i in "\${!iplabels[@]}"; do l=\${iplabels[\$i]}; x=\${peaks[\$i]%.bed.gz}_peaks.xls; if [[ -s \$x ]]; then sed "s/^# name = .*/# name = \$l/" \$x > "\$SCAN/\$l.macs_peaks.xls"; else echo "no report of MACS for \${peaks[\$i]}" >> ${ol}; fi; done; cd "\$SCAN" && multiqc -f ${opts} --cl-config "fn_clean_exts: ['.']" --cl-config "fn_clean_trim: []" -m samtools -m preseq -m phantompeakqualtools -m deeptools -m macs2 -m custom_content -n multiqc_report.html --cl-config "data_dir_name: multiqc_data" -k json -z -o "\$OUT" . >> "\$TOP/${ol}" 2>&1
    """
}

// What MONSDA resolved for the QC of the run when the workflow was generated, the
// parameter PEAKQCMETA (nf_peak_qc in Workflows.py)
def peak_qc_meta(){
    def known = peak_run_meta('PEAKQCMETA')
    return [type: known.type, samples: known.samples as List, labels: known.labels as List, extend: known.extend ?: '',
            anno: known.anno ?: '', annofmt: known.annofmt ?: '', run: known.run ?: [:], sample: known.sample ?: [:],
            filteronly: (known.filteronly ?: []) as List]
}

// Read layout of a sample of the QC and its tool option 'key', what a per sample task gets
def peak_qc_sample_meta(qc, sample, key = null){
    def known = qc.sample[sample.toString()] ?: [:]
    return [paired: known.paired ? true : false, opts: key ? (known[key] ?: '') : '']
}

// Input of FilterPeakBam for the samples of the QC that are neither an IP nor the control
// of one: Snakemake filters their BAMs for the QC only, the BAM type of the QC and the one
// preseq reads. Nothing without the QC, and in the usual run with it.
def peak_qc_filter_inputs(){
    if (!PEAKCHIPQC){
        return Channel.empty()
    }
    def qc = peak_qc_meta()
    return peak_filter_inputs(qc.filteronly, [qc.type, 'sorted_unique'].unique())
}

// Filtered BAMs of the samples of the QC for one BAM type, from the output of
// FilterPeakBam: (sample, type, bam, bai)
def peak_qc_bams(filtered, samples, type){
    def wanted = samples as Set
    return filtered.filter{ sample, bamtype, bam, bai -> bamtype == type && wanted.contains(sample.toString()) }
}

// Path of an output below the work directory of its task, the path of the Snakemake rule:
// <work directory>/<2 characters>/<hash>/<path>
def peak_qc_task_path(found){
    if (!found.startsWith(workflow.workDir)){
        throw new Exception("peak_qc_task_path: "+found+" is not below the work directory "+workflow.workDir)
    }
    def below = workflow.workDir.relativize(found)
    return below.subpath(2, below.getNameCount()).toString()
}

// Input of PeakQC_multiqc: (type, what the script needs to know, QC files, table of the IDR
// step or nothing, reports of MACS). qcfiles holds the outputs of the QC tasks, tuples with
// sample or type in front; idrtables (type, table) of PeakIDRSummary or nothing; macs
// (sample, type, files MACS wrote) of FindPeaks. The QC files are sorted by their path, the
// reports by their sample, so the task does not depend on the order of arrival. The script
// needs the samples of the QC and their labels, the IP samples and theirs, and whether
// there is an annotation (the files of the run the rule names as inputs).
def peak_qc_report_inputs(qc, ips, iplabels, qcfiles, idrtables, macs){
    def found = qcfiles.flatMap{ row -> (row instanceof Collection ? row : [row]).flatten().findAll{ entry -> entry instanceof java.nio.file.Path } }.toList().map{ rows ->
        return [rows.collect{ entry -> [peak_qc_task_path(entry), entry] }.toSorted{ a, b -> a[0] <=> b[0] }]
    }
    def tables = idrtables.filter{ type, table -> type == qc.type }.map{ type, table -> table }.toList().map{ rows -> [rows] }
    def reports = macs.filter{ sample, type, written -> type == qc.type }.flatMap{ sample, type, written ->
        return (written instanceof Collection ? written : [written]).findAll{ entry -> entry.getName().endsWith('_peaks.xls') }.collect{ entry -> [sample.toString(), entry] }
    }.toList().map{ rows -> [rows.toSorted{ a, b -> a[0] <=> b[0] }] }
    return found.combine(tables).combine(reports).map{ files, idr, xls ->
        def meta = [files: files.collect{ entry -> entry[0] }, qcsamples: qc.samples, labels: qc.labels, samples: ips, iplabels: iplabels, reports: xls.collect{ entry -> entry[0] }, idr: idr ? true : false, anno: qc.anno ? true : false, opts: qc.run.MULTI ?: '']
        return tuple(qc.type, meta, files.collect{ entry -> entry[1] }, idr, xls.collect{ entry -> entry[1] })
    }
}

// The QC of a PEAKS run. filtered: FilterPeakBam.out.bam, peaks: FindPeaks.out.peak, macs:
// FindPeaks.out.macs, consensus: PeakConsensus.out.consensus, idrtables:
// PeakIDRSummary.out.table or an empty channel without IDR, summary: PeakSummary.out.tab,
// genome: UnzipGenome.out.unzipped
workflow PEAKQC{
    take:
    filtered
    peaks
    macs
    consensus
    idrtables
    summary
    genome

    main:
    qc = peak_qc_meta()
    // PEAKIPS and PEAKLABELS of peakconsensus.smk
    ips = peak_run_meta('PEAKCONSENSUS').samples as List
    iplabels = peak_run_meta('PEAKCONSENSUS').labels as List
    qctype = [qc.type]

    bams = peak_qc_bams(filtered, qc.samples, qc.type)
    PeakQC_samtools(bams)
    PeakQC_preseq(peak_qc_bams(filtered, qc.samples, 'sorted_unique').map{ sample, type, bam, bai -> tuple(sample, peak_qc_sample_meta(qc, sample, 'PRESEQ'), bam) })
    PeakQC_crosscorr(bams.map{ sample, type, bam, bai -> tuple(sample, type, peak_qc_sample_meta(qc, sample, 'CROSSCORR'), bam) })
    PeakQC_bigwig(bams.map{ sample, type, bam, bai -> tuple(sample, type, peak_qc_sample_meta(qc, sample), bam, bai) })

    // the BAMs of all samples of the QC with their indices, in the order of the samples
    allbams = peak_files_by_type(qctype, bams.map{ sample, type, bam, bai -> tuple(type, sample, [bam, bai]) }, qc.samples, 'PEAKQC BAMs')
    PeakQC_fingerprint(allbams.map{ type, found -> tuple(type, [samples: qc.samples, labels: qc.labels, extend: qc.extend, opts: qc.run.FINGERPRINT ?: ''], found.collect{ entry -> entry[0] }, found.collect{ entry -> entry[1] }) })
    PeakQC_correlation(allbams.map{ type, found -> tuple(type, [samples: qc.samples, labels: qc.labels, opts: qc.run.CORRELATION ?: '', plot: qc.run.CORRPLOT ?: ''], found.collect{ entry -> entry[0] }, found.collect{ entry -> entry[1] }) })

    // filtered BAMs and peak files of the IP samples, in the order of their labels
    ipbams = peak_files_by_type(qctype, peak_qc_bams(filtered, ips, qc.type).map{ sample, type, bam, bai -> tuple(type, sample, bam) }, ips, 'PEAKQC BAMs of the tables')
    ippeaks = peak_files_by_type(qctype, peaks.filter{ sample, type, peak -> type == qc.type }.map{ sample, type, peak -> tuple(type, sample, peak) }, ips, 'PEAKQC peaks of the tables')
    if (qc.anno){
        annotation = file(qc.anno, checkIfExists: true)
        PeakQC_profile(peak_files_by_type(qctype, PeakQC_bigwig.out.qc.map{ sample, type, bw -> tuple(type, sample, bw) }, qc.samples, 'PEAKQC signal tracks').map{ type, found ->
            tuple(type, [samples: qc.samples, labels: qc.labels, anno: qc.anno, opts: qc.run.PROFILE ?: ''], found, annotation)
        })
        PeakQC_annotate(peaks.filter{ sample, type, peak -> type == qc.type }.combine(genome).map{ sample, type, peak, fa ->
            tuple(sample, type, [annofmt: qc.annofmt, opts: peak_qc_sample_meta(qc, sample, 'ANNOTATE').opts], peak, fa, annotation)
        })
        PeakQC_annotate_consensus(consensus.combine(genome).map{ type, bed, saf, gtf, tab, fa ->
            tuple(type, [annofmt: qc.annofmt, opts: qc.run.ANNOTATE ?: ''], bed, fa, annotation)
        })
        homer = peak_files_by_type(qctype, PeakQC_annotate.out.qc.map{ sample, type, anno -> tuple(type, sample, anno) }, ips, 'PEAKQC annotation of the tables')
        annofiles = PeakQC_profile.out.qc.mix(PeakQC_annotate.out.qc)
    } else {
        homer = Channel.fromList(qctype).map{ type -> tuple(type, []) }
        annofiles = Channel.empty()
    }
    // with the summary of the peak calls of the run, one file
    PeakQC_tables(ipbams.join(ippeaks).join(homer).combine(summary.map{ table -> [table] }).map{ type, found, called, annotated, table ->
        tuple(type, [samples: ips, labels: iplabels, anno: qc.anno ? true : false], found, called, annotated, table)
    })
    // every file the QC writes below QC/PEAKS/<combo>, PEAKQCFILES of peakqc.smk
    qcfiles = PeakQC_samtools.out.qc.mix(PeakQC_preseq.out.qc, PeakQC_crosscorr.out.qc, PeakQC_bigwig.out.qc, PeakQC_fingerprint.out.qc, PeakQC_correlation.out.qc, annofiles, PeakQC_tables.out.qc, PeakQC_tables.out.anno)
    PeakQC_multiqc(peak_qc_report_inputs(qc, ips, iplabels, qcfiles, idrtables, macs))

    emit:
    report = PeakQC_multiqc.out.html
}
