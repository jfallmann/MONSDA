#!/usr/bin/env Rscript
###############################################################################
## kinase.R - kinase activity inference from phosphosite statistics with
## decoupleR, one score per kinase and contrast.
##
## Input statistic: the moderated t of every site per contrast. Composite
## feature names (GENE_S12+T15) are split into single sites; a site measured
## by several peptides gets the mean t of those peptides. Sites without a
## statistic in a contrast count as 0 (no evidence).
##
## Network: a TSV with columns source (kinase), target (GENE_<aa><pos>, same
## format as the site names) and optional mor (+1/-1), or 'omnipath' (human
## kinase-substrate network from OmniPath, needs network access). For other
## organisms provide a network whose targets use this organism's gene symbols
## and protein positions.
##
##   kinase.R --config config.json --arm phospho --outdir DAP/limma/ID/COND
###############################################################################
.args <- commandArgs(trailingOnly = FALSE)
.here <- dirname(normalizePath(sub("^--file=", "", .args[grep("^--file=", .args)])))
source(file.path(.here, "dap_lib.R"))

cli <- parse_cli()
need_cli(cli, c("config", "arm", "outdir"))
leaf <- read_leaf(cli$config)
arm <- cli$arm
kcfg <- leaf$kinase
kdir <- file.path(cli$outdir, "Kinase", arm)
dir.create(kdir, recursive = TRUE, showWarnings = FALSE)
out_tsv <- file.path(kdir, paste0("DAP_", arm, "_kinase_activity.tsv"))

finish <- function(msg, acts = NULL) {
    if (is.null(acts)) {
        acts <- data.frame(statistic = character(0), source = character(0), condition = character(0),
                           score = numeric(0), p_value = numeric(0))
    }
    readr::write_tsv(acts, out_tsv)
    writeLines(msg, file.path(kdir, "status.txt"))
    say(msg)
    quit(save = "no", status = 0)
}

tbl <- readr::read_tsv(file.path(cli$outdir, "Tables", paste0("DAP_", arm, "_results.tsv.gz")),
                       show_col_types = FALSE, progress = FALSE)
contrasts <- vapply(contrasts_of(leaf), function(x) x$name, "")

## site level t statistics
sitepat <- "^(.*)_([A-Z][0-9]+(\\+[A-Z][0-9]+)*)$"
placed <- grepl(sitepat, tbl$name) & !grepl("_unplaced_", tbl$name)
nm <- sub("\\.[0-9]+$", "", tbl$name[placed])  # make.unique suffixes
gene <- sub(sitepat, "\\1", nm)
sites <- strsplit(sub(sitepat, "\\2", nm), "+", fixed = TRUE)
long <- data.frame(row = rep(which(placed), lengths(sites)),
                   site = paste0(rep(gene, lengths(sites)), "_", unlist(sites)),
                   stringsAsFactors = FALSE)
if (!nrow(long)) finish("skipped: no feature name in GENE_<aa><pos> format, are sites enabled for this arm?")
mat <- sapply(contrasts, function(cn) {
    tt <- tbl[[paste0(cn, "_t")]][long$row]
    v <- tapply(tt, long$site, function(x) if (all(is.na(x))) NA_real_ else mean(x, na.rm = TRUE))
    v
})
if (is.null(dim(mat))) mat <- matrix(mat, ncol = length(contrasts), dimnames = list(sort(unique(long$site)), contrasts))
mat[is.na(mat)] <- 0
say("kinase ", arm, ": ", nrow(mat), " sites x ", ncol(mat), " contrasts")

if (identical(kcfg$network, "omnipath")) {
    net <- tryCatch(decoupleR::get_ksn_omnipath(), error = function(e) {
        finish(paste0("failed: OmniPath kinase-substrate network could not be downloaded (", conditionMessage(e), ")"))
    })
} else {
    net <- readr::read_tsv(kcfg$network, show_col_types = FALSE, progress = FALSE)
}
net <- as.data.frame(net)
if (!all(c("source", "target") %in% colnames(net))) finish("failed: network needs columns source and target")
if (!"mor" %in% colnames(net)) net$mor <- 1
if (!"likelihood" %in% colnames(net)) net$likelihood <- 1
net <- unique(net[net$target %in% rownames(mat), c("source", "target", "mor", "likelihood")])
minsize <- as.integer(kcfg$minsize %||% 5)
nsub <- table(net$source)
if (!any(nsub >= minsize)) {
    finish(paste0("skipped: no kinase has >= ", minsize, " measured substrates in the network (",
                  length(unique(net$target)), " of ", nrow(mat), " sites in the network)"))
}

acts <- list()
for (m in unlist(kcfg$methods %||% list("ulm"))) {
    fun <- get(paste0("run_", m), envir = asNamespace("decoupleR"))
    r <- tryCatch(fun(mat = mat, network = net, .source = "source", .target = "target",
                      .mor = "mor", minsize = minsize),
                  error = function(e) { say(m, " failed: ", conditionMessage(e)); NULL })
    if (!is.null(r)) acts[[m]] <- as.data.frame(r)
}
if (!length(acts)) finish("failed: no decoupleR method succeeded")
acts <- do.call(rbind, acts)
acts <- acts[, intersect(c("statistic", "source", "condition", "score", "p_value"), colnames(acts))]
readr::write_tsv(acts, out_tsv)

## heatmap of the 30 kinases with the largest absolute score (first method)
first <- acts[acts$statistic == acts$statistic[1], ]
wide <- stats::xtabs(score ~ source + condition, data = first)
top <- utils::head(names(sort(apply(abs(wide), 1, max), decreasing = TRUE)), 30)
if (length(top) > 1) {
    w <- wide[top, , drop = FALSE]
    lim <- max(abs(w))
    grDevices::pdf(file.path(kdir, paste0("DAP_", arm, "_kinase_heatmap.pdf")), width = 10, height = 10)
    graphics::par(mar = c(10, 8, 3, 1))
    graphics::image(seq_len(ncol(w)), seq_len(nrow(w)), t(w), axes = FALSE, xlab = "", ylab = "",
                    zlim = c(-lim, lim), col = grDevices::hcl.colors(51, "Blue-Red 3"),
                    main = paste(arm, "kinase activity,", first$statistic[1]))
    graphics::axis(1, seq_len(ncol(w)), colnames(w), las = 2, cex.axis = 0.7)
    graphics::axis(2, seq_len(nrow(w)), rownames(w), las = 2, cex.axis = 0.7)
    grDevices::dev.off()
}
finish(paste0("ok: ", length(unique(acts$source)), " kinases scored with ",
              paste(unique(acts$statistic), collapse = ","), " on ", length(unique(net$target)), " sites"), acts)
