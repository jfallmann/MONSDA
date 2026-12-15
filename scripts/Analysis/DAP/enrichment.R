#!/usr/bin/env Rscript
###############################################################################
## enrichment.R - GO/pathway enrichment of the significant features of one arm
## with g:Profiler, against the DETECTED features as background (enrichment
## against the genome mostly rediscovers what is abundant enough to be
## detected). A missing network or a server error is logged, never fatal.
##
##   enrichment.R --config config.json --arm proteome --outdir DAP/limma/ID/COND
###############################################################################
.args <- commandArgs(trailingOnly = FALSE)
.here <- dirname(normalizePath(sub("^--file=", "", .args[grep("^--file=", .args)])))
source(file.path(.here, "dap_lib.R"))

cli <- parse_cli()
need_cli(cli, c("config", "arm", "outdir"))
leaf <- read_leaf(cli$config)
arm <- cli$arm
ecfg <- leaf$enrichment
edir <- file.path(cli$outdir, "Enrichment", arm)
dir.create(edir, recursive = TRUE, showWarnings = FALSE)
status <- file.path(edir, "status.txt")

tbl <- readr::read_tsv(file.path(cli$outdir, "Tables", paste0("DAP_", arm, "_results.tsv.gz")),
                       show_col_types = FALSE, progress = FALSE)
gid <- ecfg$gene_id_col %||% "ensembl_gene"
if (!isTRUE(ecfg$allow_network)) {
    msg <- "skipped: ENRICHMENT.allow_network is false, g:Profiler is a web service"
} else if (!gid %in% colnames(tbl) || all(is.na(tbl[[gid]]))) {
    msg <- paste0("skipped: gene id column '", gid, "' missing or empty, configure ANNOTATION or ENRICHMENT.gene_id_col")
} else {
    sig <- tbl$significant %in% TRUE
    res <- run_go(tbl[[gid]][sig], tbl[[gid]], paste0(arm, "_significant"), ecfg$organism, edir,
                  min_genes = ecfg$min_genes %||% 5)
    msg <- paste0(arm, "_significant: ", res, " (", sum(sig), " significant of ", nrow(tbl), " detected)")
}
say("GO ", msg)
writeLines(msg, status)
