// The report is rendered from summary.Rmd, as with Snakemake, with or without figures. It
// names them by the path where they are published. They are staged as well, each in a
// directory of its own since two analysis sets have files of the same name: a figure that
// is missing stops the run, one that changed renders the report again.
process make_rmd{
    conda "summary.yaml"
    container "oras://jfallmann/monsda:"+"summary"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        // the name of the log of the rule make_rmd of Snakemake
        if (filename == "log")        "LOGS/REPORTS/SUMMARY/SUMMARY/summary/make_rmd.log"
        else                          "REPORTS/SUMMARY/${filename}"
    }

    input:
    path rmd
    path figs, stageAs: 'figs/?/*'

    output:
    path "SUMMARY.html", emit: report
    path "SUMMARY_files", emit: libs
    path "log", emit: log

    script:
    """
    touch log;
    Rscript --vanilla -e \"rmarkdown::render('$rmd', params=list(root='.'), output_file='SUMMARY.html', quiet=TRUE)\" 2> log
    """
}


workflow SUMMARY{
    take: collection

    main:

    rmd = file("${projectDir}/../REPORTS/SUMMARY/summary.Rmd", checkIfExists: true)
    figs = rmd.text.findAll(/(?m)^fig\.\d+ <- '([^']+)'/){ it[1] }.unique()

    make_rmd(rmd, figs.collect{ file(it, checkIfExists: true, glob: false) })

    emit:
    rmds = make_rmd.out.report
}

workflow{
    SUMMARY(dummy)
}