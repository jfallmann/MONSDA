// The result files of all runs of DE, DEU, DAS and DTU are staged for the report. Two
// analysis sets write files of the same names below their own directories
// (<tool>-<set>), so every file is staged in a directory of its own (figs/<n>/,
// tables/<n>/): none replaces the one of another set and the task does not stop on a name
// that comes twice. A snippet of the summary names a result either by its path where it
// is published (DE on consensus peaks) or by the name of the file alone, read in the
// directory of the task (the other templates): that name is linked there if exactly one
// staged file has it. A name that several runs share is not linked, so that a snippet
// cannot show the file of another run under it.
process make_rmd{
    conda "summary.yaml"
    container "oras://jfallmann/monsda:"+"summary"
    cpus THREADS
	cache 'lenient'
    //validExitStatus 0,1

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename == 'SUMMARY.html')         "REPORTS/SUMMARY/SUMMARY.html"                               
        // the name of the log of the rule make_rmd of Snakemake
        else if (filename == "log")        "LOGS/REPORTS/SUMMARY/SUMMARY/summary/make_rmd.log"
    }

    input:
    path figs, stageAs: 'figs/?/*'
    path tables, stageAs: 'tables/?/*'

    output:
    path "*.html", emit: report
    path "log", emit: log

    script:
    """
    ln -f \"${projectDir}/../REPORTS/SUMMARY/summary.Rmd\" .;
    find figs tables -mindepth 2 -maxdepth 2 | awk -F/ '{cnt[\$NF]++; last[\$NF]=\$0} END{for (name in cnt) if (cnt[name] == 1) print last[name]}' | while IFS= read -r staged; do ln -sfn \"\$staged\" \"\$(basename \"\$staged\")\"; done;
    touch log;
    Rscript --vanilla -e \"rmarkdown::render('summary.Rmd', params=list(root='.'), output_file='SUMMARY.html', quiet=TRUE)\" 2> log
    """
}


workflow SUMMARY{
    take: collection

    main:

    png_ch =  Channel.fromPath("${projectDir}/../D{E,EU,AS,TU}/**/Figures/*.{png,pdf}")
    tab_ch =  Channel.fromPath("${projectDir}/../D{E,EU,AS,TU}/**/Tables/*.tsv.gz")
    //png_ch.subscribe {  println "PNG: $it"  }
    //tab_ch.subscribe {  println "TABLE: $it"  }

    make_rmd(png_ch.collect(), tab_ch.collect())
    
    emit:
    rmds = make_rmd.out.report
}

workflow{
    SUMMARY(dummy)
}