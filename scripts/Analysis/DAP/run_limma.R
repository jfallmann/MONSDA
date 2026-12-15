#!/usr/bin/env Rscript
###############################################################################
## run_limma.R - DAP backend 'limma' (bioconda only).
##
## Reproduces the DEP2 protein workflow with its building blocks:
##   zeros -> NA, log2 -> filter (DEP2 filter_se semantics) -> VSN ->
##   impute only if values are missing -> limma ~0+condition(+batch) ->
##   significance = padj <= CUTOFFS.padj & |log2FC| >= CUTOFFS.lfc
##
##   run_limma.R --config config.json --arm proteome --outdir DAP/limma/ID/COND [--sites sites.tsv]
###############################################################################
.args <- commandArgs(trailingOnly = FALSE)
.here <- dirname(normalizePath(sub("^--file=", "", .args[grep("^--file=", .args)])))
source(file.path(.here, "dap_lib.R"))

cli <- parse_cli()
need_cli(cli, c("config", "arm", "outdir"))
leaf <- read_leaf(cli$config)
arm <- cli$arm
outdir <- cli$outdir
sites <- if (!is.null(cli$sites) && !identical(cli$sites, "none")) cli$sites else NULL
if (is.null(leaf$arms[[arm]])) stop("arm '", arm, "' not configured")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
say("==================== DAP limma, arm: ", arm, " (", leaf$condition, ", ",
    leaf$massspec$chemistry, ") ====================")

prep <- prepare_arm(leaf, arm, sites)
design <- prep$design
say("design: ", nrow(design), " samples, ", nlevels(design$condition), " groups (",
    paste(levels(design$condition), collapse = ", "), "), ", length(unique(design$batch)), " batch(es)")

raw <- log2_matrix(prep$pd, prep$qcols, design$label)
filt <- filter_like_dep2(raw, design$condition, leaf$filter$thr, leaf$filter$fraction)
say(arm, ": ", nrow(raw), " features -> ", nrow(filt), " after filter(thr=",
    leaf$filter$thr %||% "NULL", ", fraction=", leaf$filter$fraction %||% "NULL", ")")
norm <- normalize_vsn_matrix(filt)
nas_row <- rowSums(is.na(norm))
imp <- impute_if_needed(norm, leaf$impute)
final <- imp$m

if (identical(leaf$arms[[arm]]$protein_correction, "subtract")) {
    parm <- leaf$arms[[arm]]$protein_arm
    say("protein correction: subtracting log2 abundance of arm '", parm, "' (same samples, same processing)")
    pprep <- prepare_arm(leaf, parm, NULL)
    praw <- log2_matrix(pprep$pd, pprep$qcols, design$label)
    pfilt <- filter_like_dep2(praw, design$condition, leaf$filter$thr, leaf$filter$fraction)
    pfin <- impute_if_needed(normalize_vsn_matrix(pfilt), leaf$impute)$m
    acc <- prep$pd$accession[match(rownames(final), prep$pd$name)]
    prow <- pprep$pd$name[match(acc, pprep$pd$accession)]
    keep <- !is.na(prow) & prow %in% rownames(pfin)
    say("protein correction: ", sum(keep), " of ", length(keep),
        " features matched a quantified protein, unmatched features are dropped")
    final <- final[keep, , drop = FALSE] - pfin[prow[keep], , drop = FALSE]
    rownames(final) <- rownames(filt)[keep]
    filt <- filt[rownames(final), , drop = FALSE]
}

contrasts <- contrasts_of(leaf)
say("contrasts: ", paste(vapply(contrasts, function(x) x$name, ""), collapse = ", "))
lim <- limma_like_dep2(final, design, contrasts, leaf$fdr)
tbl <- assemble_results(prep$pd, lim$results, filt, final, design, leaf$cutoffs, nas_row)
write_tables(tbl, final, prep$pd, outdir, arm)
readr::write_tsv(prep$dup, file.path(outdir, "Tables", paste0("DAP_", arm, "_duplicate_groups.tsv")))

counts <- c(prep$counts, list(after_filter = nrow(filt), missing_values_after_vsn = sum(is.na(norm)),
                              imputed_values = imp$n, imputation = imp$method, tested = nrow(tbl)))
for (x in contrasts) counts[[paste0("significant_", x$name)]] <- sum(tbl[[paste0(x$name, "_significant")]])
counts$significant_any <- sum(tbl$significant)
qc_plots(raw, filt, norm, final, design, arm, outdir, counts)
dir.create(file.path(outdir, "Figures"), showWarnings = FALSE)
volcano_pdf(tbl, contrasts, leaf$cutoffs, file.path(outdir, "Figures", paste0("DAP_", arm, "_volcano.pdf")))

saveRDS(list(raw = raw, filtered = filt, normalized = norm, final = final, design = design,
             fit = lim$fit, imputation = imp$method, n_imputed = imp$n, config = leaf),
        file.path(outdir, paste0("DAP_", arm, "_objects.rds")))
say(arm, " significant (any contrast): ", sum(tbl$significant), " of ", nrow(tbl))
say("imputation: ", imp$method, ", ", imp$n, " values imputed")
say("arm ", arm, " done")
