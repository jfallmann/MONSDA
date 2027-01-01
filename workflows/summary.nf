// The report is assembled from the snippets the analyses have written for the combinations of
// the config, those that are there when this workflow starts: an analysis without a snippet
// stops nothing. The step runs with the python of MONSDA, as the rule of Snakemake. Both steps
// compare the content of their files (cache): those have the same path in every run.
process assemble_rmd{
    cpus 1
	cache 'deep'

    publishDir "${workflow.workDir}/../" , mode: 'link', overwrite: true,
    saveAs: {filename ->
        if (filename == "log")        "LOGS/REPORTS/SUMMARY/SUMMARY/summary/assemble_rmd.log"
        else                          "REPORTS/SUMMARY/${filename}"
    }

    input:
    path snippets, stageAs: 'snippets/?/*'

    output:
    path "summary.Rmd", emit: rmd
    path "log", emit: log

    script:
    """
    python3 $BINS/Analysis/SummaryReport.py --snippets $snippets --output summary.Rmd 2> log
    """
}

// The report names its figures by the path where they are published and holds them itself. They
// are staged as well, each in a directory of its own since two analysis sets have files of the
// same name: a figure that is missing stops the run, one that changed renders the report again.
process make_rmd{
    conda "summary.yaml"
    container "oras://jfallmann/monsda:"+"summary"
    cpus THREADS
	cache 'deep'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link', overwrite: true,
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
    path "log", emit: log

    script:
    """
    Rscript --vanilla -e \"rmarkdown::render('$rmd', params=list(root='${workflow.workDir.parent}'), output_file='SUMMARY.html', quiet=TRUE)\" 2> log
    """
}


workflow SUMMARY{
    take: collection

    main:

    top = workflow.workDir.parent
    combis = (get_always('SUMMARYCOMBOS') ?: '').toString().split(',')
    snippets = combis.collectMany{ combi -> files("${top}/REPORTS/SUMMARY/RmdSnippets/${combi}/*.Rmd") }.toSorted{ it.toString() }
    figs = snippets.collectMany{ it.text.findAll('(?m)^show_figure\\((".+")\\)$'){ new groovy.json.JsonSlurperClassic().parseText("[${it[1]}]")[0] } }.unique()

    assemble_rmd(snippets)
    make_rmd(assemble_rmd.out.rmd, figs.collect{ file("${top}/${it}", checkIfExists: true, glob: false) })

    emit:
    rmds = make_rmd.out.report
}

workflow{
    SUMMARY(dummy)
}
