// DAP with the bioconda only limma backend (DEP2 equivalent statistics)
DAPSCRIPT = 'run_limma.R'
DAPINSTALL = false

include { dap_install; dap_sites; dap_arm; dap_enrichment; dap_cluster; dap_kinase; dap_summary; dap_multiqc } from "dap_base.nf"
