// DAP with DEP2 (GitHub only, installed once at a pinned commit by dap_install)
DAPSCRIPT = 'run_dep2.R'
DAPINSTALL = true

include { dap_install; dap_sites; dap_arm; dap_enrichment; dap_cluster; dap_kinase; dap_summary; dap_multiqc } from "dap_base.nf"
