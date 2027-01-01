// The MultiQC process of every run with QC. The tool for reads comes first: its environment
// runs MultiQC, and its option MULTI is used if it has one.
MQCENV = get_always('PREQCENV') ?: get_always('POSTQCENV')
MQCPARAMS = get_always('fastqc_params_MULTI') ?: get_always('rastqc_params_MULTI') ?: get_always('rustqc_params_MULTI') ?: ''

// The names of the report and of its data are set after the tool option MULTI, as in the
// Snakemake rule: with a title MultiQC would put it in front of the file name.
// fn_clean_trim is the list of MultiQC without '_trimmed' and '.trimmed'. With them raw and
// trimmed reads have one name, and only one of their FastQC results is in the report.
process mqc{
    conda "$MQCENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$MQCENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf("zip") > 0)          "QC/Multi/${COMBO}/${CONDITION}/${file(filename).getSimpleName()}.zip"
        else if (filename.indexOf("html") > 0)    "QC/Multi/${COMBO}/${CONDITION}/${file(filename).getSimpleName()}.html"
        else "QC/Multi/${COMBO}/${CONDITION}/${file(filename).getName()}"
    }

    input:
    path others, stageAs: 'mqc_input??/*'

    output:
    path "*.zip", emit: mqc
    path "*.html", emit: html
    path "versions.txt", emit: versions, optional: true

    script:
    """
    touch $others
    OUT=\${PWD}
    ROOT="${workflow.workDir}/.."
    VERSIONS="\${ROOT}/LOGS/versions.txt"

    # All logs, trimming reports and QC results of this condition are reported, no need to
    # collect them first. MultiQC rejects a path that does not exist.
    SCAN=""
    for d in "\${ROOT}/LOGS/${COMBO}/${CONDITION}" "\${ROOT}/TRIMMED_FASTQ/${COMBO}/${CONDITION}" "\${ROOT}/QC/${COMBO}/${CONDITION}"; do
        if [[ -d "\$d" ]]; then SCAN="\$SCAN \$d"; fi
    done

    MODS=""
    if [[ -f "\$VERSIONS" ]]; then
        MODS=\$(awk -F '\\t' '!/^#/ {n = split(\$3, m, ","); for (i = 1; i <= n; i++) if (m[i] != "-" && !seen[m[i]]++) printf "-m %s ", m[i]}' "\$VERSIONS")
        cp -f "\$VERSIONS" "\$OUT"/
    fi
    export LC_ALL=C.UTF-8
    multiqc -f --cl-config "fn_clean_trim: ['.', ':', '_', '-', '.r', '_val', '.idxstats', '.csv', '.yaml', '.yml', '.json', '_mqc', 'short_summary_', '_summary', '.summary', '.align', '.h5', '_matrix', '.stats', '.hist', '.phased', '.tar', 'runs_', '.qc']" $MQCPARAMS \$MODS -n multiqc_report.html --cl-config "data_dir_name: multiqc_data" -k json -z -o "\$OUT" \$SCAN
    """
}

workflow MULTIQC{
    take:
    otherqcs

    main:

    mqc(otherqcs.collect())

    emit:
    mqcres = mqc.out.mqc
}
