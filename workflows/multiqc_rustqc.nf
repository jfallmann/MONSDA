MQCENV=get_always('POSTQCENV')
MQCBIN=get_always('POSTQCBIN')
MQCPARAMS = get_always('rustqc_params_MULTI') ?: ''
PREQCENV = get_always('PREQCENV') ?: 'fastqc'

// The names of the report and of its data are set after the tool option MULTI, as in the
// Snakemake rule: with a title MultiQC would put it in front of the file name.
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
    //path samples

    output:
    path "*.zip", emit: mqc
    path "*.html", emit: html
    path "versions.txt", emit: versions, optional: true

    script:
    """
    touch $others
    OUT=\${PWD}
    LOGDIR="${workflow.workDir}/../LOGS"
    BASE_QC_DIR="${workflow.workDir}/../QC"
    COMBO_VAL="${COMBO}"
    CONDITION_VAL="${CONDITION}"
    VERSIONS="\${LOGDIR}/versions.txt"
    SCAN="\${LOGDIR}/\${COMBO_VAL}/\${CONDITION_VAL}"

    # All QC results of this combo are reported, no need to collect them first.
    QC_DIR="\${BASE_QC_DIR}/\${COMBO_VAL}/\${CONDITION_VAL}"
    if [[ -d "\$QC_DIR" ]]; then
        SCAN="\$SCAN \$QC_DIR"
    fi

    # If the corresponding pre-QC combo (fastqc/rastqc/...) exists, include its output in the MultiQC report.
    FQ_DIR="\${BASE_QC_DIR}/\${COMBO_VAL/rustqc/${PREQCENV}}/\${CONDITION_VAL}"
    if [[ "\$FQ_DIR" != "\$QC_DIR" && -d "\$FQ_DIR" ]]; then
        SCAN="\$SCAN \$FQ_DIR"
    fi

    MODS=""
    if [[ -f "\$VERSIONS" ]]; then
        MODS=\$(grep -v '^#' "\$VERSIONS" | cut -f3 | tr ',' '\\n' | grep -vx '-' | sort -u | sed 's/^/-m /' | tr '\\n' ' ')
        cp -f "\$VERSIONS" "\$OUT"/
    fi
    export LC_ALL=C.UTF-8
    multiqc -f $MQCPARAMS \$MODS -n multiqc_report.html --cl-config "data_dir_name: multiqc_data" -k json -z -o "\$OUT" \$SCAN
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
