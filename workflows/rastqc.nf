QCENV=get_always('PREQCENV')
QCBIN=get_always('PREQCBIN')
QCPARAMS = get_always('rastqc_params_QC') ?: ''

//QC RAW
process qc_raw{
    conda "$QCENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$QCENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf("zip") > 0)          "QC/${COMBO}/${CONDITION}/${file(filename).getSimpleName()}.zip"
        else if (filename.indexOf("html") > 0)    "QC/${COMBO}/${CONDITION}/${file(filename).getSimpleName()}.html"
        else null
    }

    input:
    path read

    output:
    path "*.{zip,html}", emit: fastqc_results

    script:
    """
    rastqc --quiet --extract -t ${task.cpus} $QCPARAMS $read
    for FILE in $read; do
        BASE=\${FILE%.gz}
        BASE=\${BASE%.*}_fastqc
        sed -i -E '/^>>.*\t(PASS|WARN|FAIL)\$/ s/\tPASS\$/\tpass/; /^>>.*\t(PASS|WARN|FAIL)\$/ s/\tWARN\$/\twarn/; /^>>.*\t(PASS|WARN|FAIL)\$/ s/\tFAIL\$/\tfail/' "\$BASE/fastqc_data.txt"
        rm "\$BASE.zip"
        python -m zipfile -c "\$BASE.zip" "\$BASE"
    done
    """
}

workflow QC_RAW{
    take:
    collection

    main:
    
    qc_raw(reads_for_mode(samples_ch, QCPAIRED))

    emit:
    qc = qc_raw.out.fastqc_results
}

//QC TRIM

process qc_trimmed{
    conda "$QCENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$QCENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf("zip") > 0)          "QC/${COMBO}/${CONDITION}/${file(filename).getSimpleName()}.zip"
        else if (filename.indexOf("html") > 0)    "QC/${COMBO}/${CONDITION}/${file(filename).getSimpleName()}.html"
        else null
    }

    input:
    path read

    output:
    path "*.{zip,html}", emit: fastqc_results

    script:
    """
    rastqc --quiet --extract -t ${task.cpus} $QCPARAMS $read
    for FILE in $read; do
        BASE=\${FILE%.gz}
        BASE=\${BASE%.*}_fastqc
        sed -i -E '/^>>.*\t(PASS|WARN|FAIL)\$/ s/\tPASS\$/\tpass/; /^>>.*\t(PASS|WARN|FAIL)\$/ s/\tWARN\$/\twarn/; /^>>.*\t(PASS|WARN|FAIL)\$/ s/\tFAIL\$/\tfail/' "\$BASE/fastqc_data.txt"
        rm "\$BASE.zip"
        python -m zipfile -c "\$BASE.zip" "\$BASE"
    done
    """
}

workflow QC_TRIMMING{
    take: collection

    main:
    
    qc_trimmed(reads_for_mode(collection, QCPAIRED))

    emit:
    qc = qc_trimmed.out.fastqc_results
}


//QC MAP

process qc_mapped{
    conda "$QCENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$QCENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf("zip") > 0)          "QC/${COMBO}/${CONDITION}/${file(filename).getSimpleName()}.zip"
        else if (filename.indexOf("html") > 0)    "QC/${COMBO}/${CONDITION}/${file(filename).getSimpleName()}.html"
        else null
    }

    input:
    path map

    output:
    path "*.{zip,html}", emit: fastqc_results

    script:
    """
    rastqc --quiet --extract -t ${task.cpus} $QCPARAMS $map
    for FILE in $map; do
        BASE=\${FILE%.gz}
        BASE=\${BASE%.*}_fastqc
        sed -i -E '/^>>.*\t(PASS|WARN|FAIL)\$/ s/\tPASS\$/\tpass/; /^>>.*\t(PASS|WARN|FAIL)\$/ s/\tWARN\$/\twarn/; /^>>.*\t(PASS|WARN|FAIL)\$/ s/\tFAIL\$/\tfail/' "\$BASE/fastqc_data.txt"
        rm "\$BASE.zip"
        python -m zipfile -c "\$BASE.zip" "\$BASE"
    done
    """
}

workflow QC_MAPPING{
    take: collection
    main:
   
    qc_mapped(collection)

    emit:
    qc = qc_mapped.out.fastqc_results
}

// DEDUP QC

process qc_dedup{
    conda "$QCENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$QCENV"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.indexOf("zip") > 0)          "QC/${COMBO}/${CONDITION}/${file(filename).getSimpleName()}.zip"
        else if (filename.indexOf("html") > 0)    "QC/${COMBO}/${CONDITION}/${file(filename).getSimpleName()}.html"
        else null
    }

    input:
    path read

    output:
    path "*.{zip,html}", emit: fastqc_results

    script:
    """
    rastqc --quiet --extract -t ${task.cpus} $QCPARAMS $read
    for FILE in $read; do
        BASE=\${FILE%.gz}
        BASE=\${BASE%.*}_fastqc
        sed -i -E '/^>>.*\t(PASS|WARN|FAIL)\$/ s/\tPASS\$/\tpass/; /^>>.*\t(PASS|WARN|FAIL)\$/ s/\tWARN\$/\twarn/; /^>>.*\t(PASS|WARN|FAIL)\$/ s/\tFAIL\$/\tfail/' "\$BASE/fastqc_data.txt"
        rm "\$BASE.zip"
        python -m zipfile -c "\$BASE.zip" "\$BASE"
    done
    """
}

workflow QC_DEDUP{
    take: collection

    main:
   
    qc_dedup(reads_for_mode(collection, QCPAIRED))

    emit:
    qc = qc_dedup.out.fastqc_results
}
