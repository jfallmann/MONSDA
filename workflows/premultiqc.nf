// MultiQC of a preprocessing run without a processing combo (e.g. QC only):
// multiqc.nf without the combo path segment.
// The names of the report and of its data are set after the tool option MULTI, as in the
// Snakemake rules: with a title MultiQC would put it in front of the file name.
MQCENV=get_always('PREQCENV')
MQCBIN=get_always('PREQCBIN')
MQCPARAMS = get_always('fastqc_params_MULTI') ?: ''

process mqc{
    conda "$MQCENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$MQCENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf("zip") > 0)          "QC/Multi/${CONDITION}/${file(filename).getSimpleName()}.zip"
        else if (filename.indexOf("html") > 0)    "QC/Multi/${CONDITION}/${file(filename).getSimpleName()}.html"
        else "QC/Multi/${CONDITION}/${file(filename).getName()}"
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
    LOGDIR="${workflow.workDir}/../LOGS"
    VERSIONS="\${LOGDIR}/versions.txt"

    # Logs of this condition exist only if a first stage step (e.g. FETCH) wrote
    # some, MultiQC rejects a path that does not exist.
    SCAN=""
    if [[ -d "\${LOGDIR}/${CONDITION}" ]]; then
        SCAN="\${LOGDIR}/${CONDITION}"
    fi
    # All QC results of this condition are reported, no need to collect them first.
    SCAN="\$SCAN ${workflow.workDir}/../QC/${CONDITION}"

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
