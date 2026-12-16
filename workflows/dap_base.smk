## DAP shared rules, included by <tool>_DAP.smk after DAPSCRIPT/DAPINSTALL are set.
## Everything about the analysis is in the staged config.json (DAPCONF),
## written by MONSDA/extras/DAP.py; the rules only wire files together.
DAPCFG = config["DAP"]
DAPCONF = DAPCFG["CONFIG"]
DAPTOOL = DAPCFG["TOOL"]
DAPENV = DAPCFG["ENV"]
DAPOUT = DAPCFG["OUTDIR"]
DAPLOG = DAPCFG["LOGDIR"]
DAPARMS = DAPCFG["ARMS"]
DAPSITEARMS = DAPCFG["SITE_ARMS"]
DAPENRICH = DAPCFG["ENRICH"]
DAPCLUSTERARMS = DAPCFG["CLUSTER_ARMS"]
DAPKINASEARMS = DAPCFG["KINASE_ARMS"]
DAPBIN = os.path.join(BINS, "Analysis", "DAP")
with open(DAPCONF) as _fh:
    DAPLEAF = json.load(_fh)

wildcard_constraints:
    arm = "|".join(DAPARMS)

rule themall:
    input:  res     = expand("{out}/Tables/DAP_{arm}_results.tsv.gz", out=DAPOUT, arm=DAPARMS),
            enrich  = expand("{out}/Enrichment/{arm}/status.txt", out=DAPOUT, arm=DAPARMS) if DAPENRICH else [],
            cluster = expand("{out}/Clusters/{arm}/DAP_{arm}_clusters.tsv", out=DAPOUT, arm=DAPCLUSTERARMS),
            kinase  = expand("{out}/Kinase/{arm}/DAP_{arm}_kinase_activity.tsv", out=DAPOUT, arm=DAPKINASEARMS),
            summary = DAPOUT+"/DAP_summary.tsv",
            mqc     = DAPOUT+"/MultiQC/multiqc_report.html"

if DAPINSTALL:
    rule dap_install:
        output: flag = touch(DAPOUT+"/.dep2_installed")
        log:    DAPLOG+"/install_dep2.log"
        conda:  ""+DAPENV+".yaml"
        container: "oras://jfallmann/monsda:"+DAPENV+""
        threads: 1
        params: script = os.path.join(DAPBIN, "install_dep2.R"),
                ref = DAPLEAF["dep2_ref"]
        shell:  "Rscript --no-environ --no-restore --no-save {params.script} --ref {params.ref} > {log} 2>&1"

rule dap_sites:
    input:  config = DAPCONF,
            table = lambda wildcards: DAPLEAF["arms"][wildcards.arm]["table"],
            fasta = lambda wildcards: DAPLEAF["arms"][wildcards.arm]["sites"]["fasta"]
    output: tsv = DAPOUT+"/Sites/DAP_{arm}_site_positions.tsv",
            report = DAPOUT+"/Sites/DAP_{arm}_site_positions_report.txt"
    log:    DAPLOG+"/{arm}_site_positions.log"
    conda:  ""+DAPENV+".yaml"
    container: "oras://jfallmann/monsda:"+DAPENV+""
    threads: 1
    params: script = os.path.join(DAPBIN, "site_positions.py")
    shell:  "python3 {params.script} --config {input.config} --arm {wildcards.arm} --out {output.tsv} --report {output.report} 2> {log}"

def dap_arm_inputs(wildcards):
    arm = DAPLEAF["arms"][wildcards.arm]
    ret = {"config": DAPCONF, "table": arm["table"]}
    if DAPLEAF.get("annotation"):
        ret["annotation"] = DAPLEAF["annotation"]
    if wildcards.arm in DAPSITEARMS:
        ret["sites"] = DAPOUT+"/Sites/DAP_"+wildcards.arm+"_site_positions.tsv"
    if arm.get("protein_arm"):
        ret["protein"] = DAPLEAF["arms"][arm["protein_arm"]]["table"]
    if DAPINSTALL:
        ret["flag"] = DAPOUT+"/.dep2_installed"
    return ret

rule dap_arm:
    input:  unpack(dap_arm_inputs)
    output: res = DAPOUT+"/Tables/DAP_{arm}_results.tsv.gz",
            norm = DAPOUT+"/Tables/DAP_{arm}_normalized.tsv.gz",
            dup = DAPOUT+"/Tables/DAP_{arm}_duplicate_groups.tsv",
            rds = DAPOUT+"/DAP_{arm}_objects.rds",
            volcano = DAPOUT+"/Figures/DAP_{arm}_volcano.pdf",
            qcpdf = DAPOUT+"/QC/DAP_{arm}_QC.pdf",
            qc = directory(DAPOUT+"/QC/{arm}")
    log:    DAPLOG+"/{arm}_dap.log"
    conda:  ""+DAPENV+".yaml"
    container: "oras://jfallmann/monsda:"+DAPENV+""
    threads: 1
    resources: mem_mb = 16000
    params: script = os.path.join(DAPBIN, DAPSCRIPT),
            out = DAPOUT,
            sites = lambda wildcards, input: "--sites "+input.sites if "sites" in input.keys() else ""
    shell:  "Rscript --no-environ --no-restore --no-save {params.script} --config {input.config} --arm {wildcards.arm} --outdir {params.out} {params.sites} > {log} 2>&1"

rule dap_enrichment:
    input:  config = DAPCONF,
            res = rules.dap_arm.output.res
    output: status = DAPOUT+"/Enrichment/{arm}/status.txt"
    log:    DAPLOG+"/{arm}_enrichment.log"
    conda:  ""+DAPENV+".yaml"
    container: "oras://jfallmann/monsda:"+DAPENV+""
    threads: 1
    params: script = os.path.join(DAPBIN, "enrichment.R"),
            out = DAPOUT
    shell:  "Rscript --no-environ --no-restore --no-save {params.script} --config {input.config} --arm {wildcards.arm} --outdir {params.out} > {log} 2>&1"

rule dap_cluster:
    input:  config = DAPCONF,
            res = rules.dap_arm.output.res,
            norm = rules.dap_arm.output.norm,
            rds = rules.dap_arm.output.rds
    output: tsv = DAPOUT+"/Clusters/{arm}/DAP_{arm}_clusters.tsv",
            genes = DAPOUT+"/Clusters/{arm}/DAP_{arm}_cluster_genes.tsv"
    log:    DAPLOG+"/{arm}_cluster.log"
    conda:  ""+DAPENV+".yaml"
    container: "oras://jfallmann/monsda:"+DAPENV+""
    threads: 1
    resources: mem_mb = 16000
    params: script = os.path.join(DAPBIN, "cluster.R"),
            out = DAPOUT
    shell:  "Rscript --no-environ --no-restore --no-save {params.script} --config {input.config} --arm {wildcards.arm} --outdir {params.out} > {log} 2>&1"

rule dap_kinase:
    input:  config = DAPCONF,
            res = rules.dap_arm.output.res
    output: tsv = DAPOUT+"/Kinase/{arm}/DAP_{arm}_kinase_activity.tsv"
    log:    DAPLOG+"/{arm}_kinase.log"
    conda:  ""+DAPENV+".yaml"
    container: "oras://jfallmann/monsda:"+DAPENV+""
    threads: 1
    params: script = os.path.join(DAPBIN, "kinase.R"),
            out = DAPOUT
    shell:  "Rscript --no-environ --no-restore --no-save {params.script} --config {input.config} --arm {wildcards.arm} --outdir {params.out} > {log} 2>&1"

rule dap_summary:
    input:  res = expand("{out}/Tables/DAP_{arm}_results.tsv.gz", out=DAPOUT, arm=DAPARMS)
    output: tsv = DAPOUT+"/DAP_summary.tsv"
    log:    DAPLOG+"/summary.log"
    conda:  ""+DAPENV+".yaml"
    container: "oras://jfallmann/monsda:"+DAPENV+""
    threads: 1
    params: script = os.path.join(DAPBIN, "dap_summary.py"),
            out = DAPOUT,
            arms = ",".join(DAPARMS)
    shell:  "python3 {params.script} --outdir {params.out} --arms {params.arms} --out {output.tsv} 2> {log}"

rule dap_multiqc:
    input:  qc = expand("{out}/QC/{arm}", out=DAPOUT, arm=DAPARMS),
            summary = rules.dap_summary.output.tsv
    output: html = DAPOUT+"/MultiQC/multiqc_report.html"
    log:    DAPLOG+"/multiqc.log"
    conda:  "qc.yaml"
    container: "oras://jfallmann/monsda:qc"
    threads: 1
    params: title = "DAP "+DAPTOOL+" "+DAPLEAF["condition"]
    shell:  "export LC_ALL=C.UTF-8; multiqc -f --title '{params.title}' -n multiqc_report.html -o $(dirname {output.html}) {input.qc} 2> {log}"
