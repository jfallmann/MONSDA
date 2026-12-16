#!/usr/bin/env Rscript
###############################################################################
## cluster.R - time-course clustering (fuzzy c-means, TCseq) of the features
## significant in any contrast, groups ordered by LEVELS, plus per-cluster GO.
##
## limma tool: TCseq::timeclust on the row-centred group means, as DEP2's
##             get_tc_cluster builds them.
## dep2 tool:  DEP2::get_tc_cluster itself.
##
##   cluster.R --config config.json --arm phospho --outdir DAP/limma/ID/COND
###############################################################################
.args <- commandArgs(trailingOnly = FALSE)
.here <- dirname(normalizePath(sub("^--file=", "", .args[grep("^--file=", .args)])))
source(file.path(.here, "dap_lib.R"))

cli <- parse_cli()
need_cli(cli, c("config", "arm", "outdir"))
leaf <- read_leaf(cli$config)
arm <- cli$arm
ccfg <- leaf$cluster
k <- as.integer(ccfg$k %||% 6)
seed <- as.integer(ccfg$seed %||% 42)
levels <- unlist(leaf$levels)
design <- design_df(leaf)
cdir <- file.path(cli$outdir, "Clusters", arm)
dir.create(cdir, recursive = TRUE, showWarnings = FALSE)
out_tsv <- file.path(cdir, paste0("DAP_", arm, "_clusters.tsv"))
genes_tsv <- file.path(cdir, paste0("DAP_", arm, "_cluster_genes.tsv"))

tbl <- readr::read_tsv(file.path(cli$outdir, "Tables", paste0("DAP_", arm, "_results.tsv.gz")),
                       show_col_types = FALSE, progress = FALSE)
sig <- tbl$name[tbl$significant %in% TRUE]
say("cluster ", arm, ": ", length(sig), " significant features, k = ", k, ", seed = ", seed)

empty <- function(msg) {
    say(msg)
    readr::write_tsv(data.frame(name = character(0), cluster = integer(0), membership = numeric(0)), out_tsv)
    readr::write_tsv(data.frame(gene = character(0), gene_id = character(0), cluster = integer(0),
                                feature = character(0), membership = numeric(0)), genes_tsv)
    writeLines(msg, file.path(cdir, "status.txt"))
    quit(save = "no", status = 0)
}
if (length(sig) <= k) empty(paste0("skipped: ", length(sig), " significant features for k = ", k))

## Euclidean distance in every TCseq release: newer ones split the metric off
## 'dist' (now "distance" or "correlation") into 'dist.method', older ones
## took the metric in 'dist'. Only TCseq::timeclust (limma tool) needs this,
## DEP2 ships its own copy of timeclust from TCseq 1.16 (metric in 'dist').
tc_split <- "dist.method" %in% names(formals(TCseq::timeclust))
tc_dist <- if (tc_split) "distance" else "euclidean"

if (identical(leaf$tool, "dep2")) {
    suppressPackageStartupMessages({
        library(DEP2)
        library(SummarizedExperiment)
    })
    obj <- readRDS(file.path(cli$outdir, paste0("DAP_", arm, "_objects.rds")))
    sigse <- DEP2::get_signicant(obj$dep)
    ## DEP2 passes condition labels through make.names(), so "1_hpf" becomes
    ## "X1_hpf" inside the object; raw levels as group_order match nothing.
    cond_obj <- unique(as.character(SummarizedExperiment::colData(obj$imp)$condition))
    grp_order <- cond_obj[match(make.names(levels), cond_obj)]
    grp_order <- grp_order[!is.na(grp_order)]
    tc <- tryCatch(DEP2::get_tc_cluster(sigse, group_order = grp_order, k = k, seed = seed),
                   error = function(e) { say("DEP2::get_tc_cluster failed: ", conditionMessage(e)); NULL })
    if (is.null(tc)) empty("clustering failed in DEP2::get_tc_cluster, differential results are unaffected")
    hmat <- tc$mat  # per sample, row centred, as DEP2 draws it
    clu <- tc$timeclust_res@cluster
    memb <- TCseq::clustMembership(tc$timeclust_res)
    prof <- tc$timeclust_res@data
    colnames(prof) <- levels[match(colnames(prof), make.names(levels))]
} else {
    norm <- readr::read_tsv(file.path(cli$outdir, "Tables", paste0("DAP_", arm, "_normalized.tsv.gz")),
                            show_col_types = FALSE, progress = FALSE)
    m <- as.matrix(norm[, design$label])
    rownames(m) <- norm$name
    ## keep the matrix (= DEP2 object) row order: cmeans draws its start
    ## centres by row index, so the order decides the clusters for a seed
    m <- m[rownames(m) %in% sig, , drop = FALSE]
    m <- m - rowMeans(m)
    hmat <- m
    means <- sapply(levels, function(g) rowMeans(m[, design$condition == g, drop = FALSE]))
    rownames(means) <- rownames(m)
    set.seed(seed)
    tcargs <- list(means, algo = "cm", k = k, standardize = TRUE, dist = tc_dist)
    if (tc_split) tcargs$dist.method <- "euclidean"
    tca <- tryCatch(do.call(TCseq::timeclust, tcargs),
                    error = function(e) { say("TCseq failed: ", conditionMessage(e)); NULL })
    if (is.null(tca)) empty("clustering failed in TCseq::timeclust, differential results are unaffected")
    clu <- TCseq::clustCluster(tca)
    memb <- TCseq::clustMembership(tca)
    prof <- TCseq::clustData(tca)
}

membership <- vapply(seq_along(clu), function(i) memb[names(clu)[i], clu[i]], 0)
res <- data.frame(name = names(clu), cluster = as.integer(clu), membership = membership,
                  prof[names(clu), , drop = FALSE], check.names = FALSE, stringsAsFactors = FALSE)
res <- res[order(res$cluster, -res$membership), ]
readr::write_tsv(res, out_tsv)
readr::write_tsv(cluster_gene_table(res, tbl), genes_tsv)

## heatmap: samples ordered by LEVELS, rows labelled by cluster only
## limma: design labels; DEP2: make.names(condition)_replicate (its SE colnames)
j <- match(colnames(hmat), design$label)
if (anyNA(j)) j <- match(colnames(hmat), paste0(make.names(design$condition), "_", design$replicate))
if (!anyNA(j)) {
    colnames(hmat) <- design$label[j]
    hmat <- hmat[, order(match(design$condition[j], levels), j), drop = FALSE]
}
cluster_heatmap_pdf(hmat, res, file.path(cdir, paste0("DAP_", arm, "_cluster_heatmap.pdf")))

## cluster profiles: one panel per cluster, standardized group means
grDevices::pdf(file.path(cdir, paste0("DAP_", arm, "_cluster_profiles.pdf")), width = 12, height = 8)
nc <- max(res$cluster)
graphics::par(mfrow = c(ceiling(nc / 3), min(3, nc)), mar = c(6, 4, 3, 1))
for (cl in sort(unique(res$cluster))) {
    sub <- res[res$cluster == cl, levels, drop = FALSE]
    w <- res$membership[res$cluster == cl]
    graphics::matplot(t(sub), type = "l", lty = 1, xaxt = "n", ylab = "standardized mean",
                      col = grDevices::rgb(1 - w, 0.2, w, 0.4), main = paste0("cluster ", cl, " (n=", nrow(sub), ")"))
    graphics::axis(1, seq_along(levels), levels, las = 2, cex.axis = 0.8)
}
grDevices::dev.off()

msg <- paste0("clusters: ", paste(names(table(res$cluster)), table(res$cluster), sep = ":", collapse = " "))
ecfg <- leaf$enrichment
gid <- ecfg$gene_id_col %||% "ensembl_gene"
if (isTRUE(ecfg$enabled) && isTRUE(ecfg$allow_network) && gid %in% colnames(tbl)) {
    for (cl in sort(unique(res$cluster))) {
        ids <- tbl[[gid]][match(res$name[res$cluster == cl], tbl$name)]
        st <- run_go(ids, tbl[[gid]], paste0(arm, "_cluster", cl), ecfg$organism, cdir,
                     min_genes = ecfg$min_genes %||% 5)
        msg <- c(msg, paste0("GO cluster ", cl, ": ", st))
    }
}
writeLines(msg, file.path(cdir, "status.txt"))
say(paste(msg, collapse = "\n"))
