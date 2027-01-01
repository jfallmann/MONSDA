# The MultiQC rule of every run with QC. It waits for the QC rules the run has: which ones
# there are depends on the steps, the QC tools and the mapper.
_mqcrules = ['qc_raw', 'qc_trimmed'] + (['qc_dedup'] if prededup else [])
# Mappers that do not emit SAM (e.g. piscem writing RAD) have no sam2bam step, so neither
# the BAMs nor any QC running on them are part of the workflow.
if rules.has('sam2bam'):
    _mqcrules += ['sam2bam', 'sam2bamuniq', 'qc_mapped', 'qc_uniquemapped', 'rustqc_mapped', 'rustqc_uniquemapped']
    if rundedup:
        _mqcrules += ['dedupbam', 'qc_dedupmapped', 'qc_uniquededup', 'rustqc_dedupmapped']

def _mqcfiles(rulename):
    """The file of a rule for every sample, of RustQC its summary in the output directory."""
    output = getattr(rules, rulename).output
    return expand(getattr(output, 'js', output[0]), rawfile=list(SAMPLES), file=samplecond(SAMPLES, config),
                  read=['R1', 'R2'], type=['sorted', 'sorted_unique'], combo=combo)

# the tool for reads first: its environment runs MultiQC, and its option MULTI is used if it has one
_mqctools = [config[x] for x in ('PREQCENV', 'POSTQCENV') if config.get(x)]

# fn_clean_trim is the list of MultiQC without '_trimmed' and '.trimmed'. With them raw and trimmed
# reads have one name, and only one of their FastQC results is in the report.
rule multiqc:
    input:  [_mqcfiles(x) for x in _mqcrules if rules.has(x)],
            versions = "LOGS/versions.txt"
    output: html = report("QC/Multi/{combo}/{condition}/multiqc_report.html", category="QC")
    log:    "LOGS/{combo}/MULTIQC/multiqc/{condition}_multiqc.log"
    conda:  ""+_mqctools[0]+".yaml"
    container: "oras://jfallmann/monsda:"+_mqctools[0]+""
    threads: 1
    params: qpara = lambda wildcards: next(filter(None, (tool_params(SAMPLES[0], None, config, 'QC', x)['OPTIONS'].get('MULTI', "") for x in _mqctools)), "")
    shell:  "OUT=$(dirname {output.html}); mkdir -p $OUT; SCAN=\"\"; for d in LOGS/{wildcards.combo}/{wildcards.condition} TRIMMED_FASTQ/{wildcards.combo}/{wildcards.condition} QC/{wildcards.combo}/{wildcards.condition}; do if [[ -d \"$d\" ]]; then SCAN=\"$SCAN $d\"; fi; done; MODS=$(awk -F '\\t' '!/^#/ {{n = split($3, m, \",\"); for (i = 1; i <= n; i++) if (m[i] != \"-\" && !seen[m[i]]++) printf \"-m %s \", m[i]}}' {input.versions}); export LC_ALL=C.UTF-8; multiqc -f --cl-config \"fn_clean_trim: ['.', ':', '_', '-', '.r', '_val', '.idxstats', '.csv', '.yaml', '.yml', '.json', '_mqc', 'short_summary_', '_summary', '.summary', '.align', '.h5', '_matrix', '.stats', '.hist', '.phased', '.tar', 'runs_', '.qc']\" {params.qpara} $MODS -n multiqc_report.html --cl-config \"data_dir_name: multiqc_data\" -k json -z -o $OUT $SCAN 2>> {log}; cp -f {input.versions} $OUT/"
