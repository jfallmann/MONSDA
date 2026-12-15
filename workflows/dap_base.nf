// DAP shared processes, included by <tool>_DAP.nf after DAPSCRIPT/DAPINSTALL are set.
// Everything about the analysis is in the staged config.json (DAPCONFIG),
// written by MONSDA/extras/DAP.py; the processes only wire files together.
DAPCONFIG = get_always('DAPCONFIG')
DAPTOOL = get_always('DAPTOOL')
DAPENV = get_always('DAPENV')
DAPOUT = get_always('DAPOUT')
DAPLOG = get_always('DAPLOG')
DAPARMS = get_always('DAPARMS') ?: 'none'
DAPSITEARMS = get_always('DAPSITEARMS') ?: 'none'
DAPENRICH = (get_always('DAPENRICH') ?: 'false').toString() == 'true'
DAPCLUSTERARMS = get_always('DAPCLUSTERARMS') ?: 'none'
DAPKINASEARMS = get_always('DAPKINASEARMS') ?: 'none'
DAPMQCENV = 'qc'

process dap_install{
    conda "$DAPENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DAPENV"
    cpus 1
    cache 'lenient'

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename == "install_dep2.log")      "${DAPLOG}/install_dep2.log"
    }

    input:
    path conf

    output:
    path "dep2_installed", emit: flag
    path "install_dep2.log", emit: log

    script:
    """
    ref=\$(python3 -c "import json; print(json.load(open('$conf'))['dep2_ref'])") && Rscript --no-environ --no-restore --no-save ${BINS}/Analysis/DAP/install_dep2.R --ref \$ref > install_dep2.log 2>&1 && touch dep2_installed
    """
}

process dap_sites{
    conda "$DAPENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DAPENV"
    cpus 1
    cache 'lenient'

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".log"))      "${DAPLOG}/${filename}"
        else      "${DAPOUT}/${filename}"
    }

    input:
    tuple val(arm), path(conf)

    output:
    tuple val(arm), path("Sites/DAP_${arm}_site_positions.tsv"), emit: sites
    path "Sites/DAP_${arm}_site_positions_report.txt", emit: report
    path "${arm}_site_positions.log", emit: log

    script:
    """
    mkdir -p Sites && python3 ${BINS}/Analysis/DAP/site_positions.py --config $conf --arm $arm --out Sites/DAP_${arm}_site_positions.tsv --report Sites/DAP_${arm}_site_positions_report.txt 2> ${arm}_site_positions.log
    """
}

process dap_arm{
    conda "$DAPENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DAPENV"
    cpus 1
    cache 'lenient'

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".log"))      "${DAPLOG}/${filename}"
        else      "${DAPOUT}/${filename}"
    }

    input:
    tuple val(arm), path(sites, stageAs: 'sites_input/*'), path(conf), path(flag, stageAs: 'install_flag/*')

    output:
    tuple val(arm), path("Tables/DAP_${arm}_results.tsv.gz"), emit: res
    tuple val(arm), path("Tables/DAP_${arm}_normalized.tsv.gz"), emit: norm
    tuple val(arm), path("DAP_${arm}_objects.rds"), emit: rds
    path "Tables/DAP_${arm}_duplicate_groups.tsv", emit: dup
    path "Figures/DAP_${arm}_volcano.pdf", emit: volcano
    path "QC/DAP_${arm}_QC.pdf", emit: qcpdf
    path "QC/${arm}", type: 'dir', emit: qc
    path "${arm}_dap.log", emit: log

    script:
    sitesopt = (arm in table_list(DAPSITEARMS)) ? "--sites ${sites}" : ""
    """
    Rscript --no-environ --no-restore --no-save ${BINS}/Analysis/DAP/${DAPSCRIPT} --config $conf --arm $arm --outdir . $sitesopt > ${arm}_dap.log 2>&1
    """
}

process dap_enrichment{
    conda "$DAPENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DAPENV"
    cpus 1
    cache 'lenient'

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".log"))      "${DAPLOG}/${filename}"
        else      "${DAPOUT}/${filename}"
    }

    input:
    tuple val(arm), path(res, stageAs: 'Tables/*'), path(conf)

    output:
    path "Enrichment/${arm}", type: 'dir', emit: enrich
    path "${arm}_enrichment.log", emit: log

    script:
    """
    Rscript --no-environ --no-restore --no-save ${BINS}/Analysis/DAP/enrichment.R --config $conf --arm $arm --outdir . > ${arm}_enrichment.log 2>&1
    """
}

process dap_cluster{
    conda "$DAPENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DAPENV"
    cpus 1
    cache 'lenient'

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".log"))      "${DAPLOG}/${filename}"
        else      "${DAPOUT}/${filename}"
    }

    input:
    tuple val(arm), path(res, stageAs: 'Tables/*'), path(norm, stageAs: 'Tables/*'), path(rds), path(conf)

    output:
    path "Clusters/${arm}", type: 'dir', emit: clusters
    path "${arm}_cluster.log", emit: log

    script:
    """
    Rscript --no-environ --no-restore --no-save ${BINS}/Analysis/DAP/cluster.R --config $conf --arm $arm --outdir . > ${arm}_cluster.log 2>&1
    """
}

process dap_kinase{
    conda "$DAPENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DAPENV"
    cpus 1
    cache 'lenient'

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".log"))      "${DAPLOG}/${filename}"
        else      "${DAPOUT}/${filename}"
    }

    input:
    tuple val(arm), path(res, stageAs: 'Tables/*'), path(conf)

    output:
    path "Kinase/${arm}", type: 'dir', emit: kinase
    path "${arm}_kinase.log", emit: log

    script:
    """
    Rscript --no-environ --no-restore --no-save ${BINS}/Analysis/DAP/kinase.R --config $conf --arm $arm --outdir . > ${arm}_kinase.log 2>&1
    """
}

process dap_summary{
    conda "$DAPENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DAPENV"
    cpus 1
    cache 'lenient'

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".log"))      "${DAPLOG}/${filename}"
        else      "${DAPOUT}/${filename}"
    }

    input:
    path res, stageAs: 'Tables/*'

    output:
    path "DAP_summary.tsv", emit: tsv
    path "summary.log", emit: log

    script:
    """
    python3 ${BINS}/Analysis/DAP/dap_summary.py --outdir . --arms $DAPARMS --out DAP_summary.tsv 2> summary.log
    """
}

process dap_multiqc{
    conda "$DAPMQCENV"+".yaml"
    container "oras://jfallmann/monsda:"+"$DAPMQCENV"
    cpus 1
    cache 'lenient'

    publishDir "${workflow.workDir}/../" , mode: 'link',
    saveAs: {filename ->
        if (filename.endsWith(".log"))      "${DAPLOG}/${filename}"
        else      "${DAPOUT}/${filename}"
    }

    input:
    path qc, stageAs: 'QC/*'
    path summary

    output:
    path "MultiQC/multiqc_report.html", emit: html
    path "multiqc.log", emit: log

    script:
    """
    export LC_ALL=C.UTF-8; multiqc -f --title 'DAP ${DAPTOOL}' -n multiqc_report.html -o MultiQC QC 2> multiqc.log
    """
}

workflow DAP{
    take: collection

    main:
    arms = table_list(DAPARMS)
    sitearms = table_list(DAPSITEARMS)
    clusterarms = table_list(DAPCLUSTERARMS)
    kinasearms = table_list(DAPKINASEARMS)
    placeholder = collection.first()
    conf = channel.fromPath(DAPCONFIG, checkIfExists: true).first()

    if (DAPINSTALL){
        dap_install(conf)
        flag = dap_install.out.flag.first()
    }else{
        flag = placeholder
    }

    dap_sites(channel.fromList(sitearms).combine(conf))
    nosites = channel.fromList(arms.findAll{ a -> !(a in sitearms) }).combine(placeholder)
    dap_arm(dap_sites.out.sites.mix(nosites).combine(conf).combine(flag))

    if (DAPENRICH){
        dap_enrichment(dap_arm.out.res.combine(conf))
    }
    dap_cluster(dap_arm.out.res.join(dap_arm.out.norm).join(dap_arm.out.rds).filter{ t -> t[0] in clusterarms }.combine(conf))
    dap_kinase(dap_arm.out.res.filter{ t -> t[0] in kinasearms }.combine(conf))

    dap_summary(dap_arm.out.res.map{ t -> t[1] }.collect())
    dap_multiqc(dap_arm.out.qc.collect(), dap_summary.out.tsv)

    emit:
    res = dap_arm.out.res
    summary = dap_summary.out.tsv
}
