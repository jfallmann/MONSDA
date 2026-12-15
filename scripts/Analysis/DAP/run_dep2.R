#!/usr/bin/env Rscript
###############################################################################
## run_dep2.R - DAP backend 'dep2' (DEP2 from GitHub, pinned commit).
##
## Same table preparation as the limma backend (dap_lib.R), statistics by
##   DEP2::make_se -> filter_se -> normalize_vsn -> impute (only if values are
##   missing) -> test_diff -> add_rejections
## written to the same result schema, so downstream steps do not care which
## backend ran.
##
##   run_dep2.R --config config.json --arm proteome --outdir DAP/dep2/ID/COND [--sites sites.tsv]
###############################################################################
.args <- commandArgs(trailingOnly = FALSE)
.here <- dirname(normalizePath(sub("^--file=", "", .args[grep("^--file=", .args)])))
suppressPackageStartupMessages({
    library(DEP2)
    library(SummarizedExperiment)
})
source(file.path(.here, "dap_lib.R"))

cli <- parse_cli()
need_cli(cli, c("config", "arm", "outdir"))
leaf <- read_leaf(cli$config)
arm <- cli$arm
outdir <- cli$outdir
sites <- if (!is.null(cli$sites) && !identical(cli$sites, "none")) cli$sites else NULL
if (is.null(leaf$arms[[arm]])) stop("arm '", arm, "' not configured")
if (identical(leaf$arms[[arm]]$protein_correction, "subtract")) {
    stop("protein_correction 'subtract' is only implemented for the limma tool")
}
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
say("==================== DAP DEP2 ", as.character(utils::packageVersion("DEP2")), ", arm: ", arm,
    " (", leaf$condition, ") ====================")

prep <- prepare_arm(leaf, arm, sites)
design <- prep$design
pd <- prep$pd
ecols <- match(prep$qcols, colnames(pd))
expdesign <- data.frame(label = prep$qcols, condition = as.character(design$condition),
                        replicate = design$replicate, stringsAsFactors = FALSE)
formula <- stats::formula(~ 0 + condition)
if (length(unique(design$batch)) > 1) {
    expdesign$batch <- design$batch
    formula <- stats::formula(~ 0 + condition + batch)
}

se <- DEP2::make_se(pd, columns = ecols, expdesign = expdesign)
say(arm, ": ", nrow(se), " features x ", ncol(se), " samples")
filt <- DEP2::filter_se(se, thr = leaf$filter$thr, fraction = leaf$filter$fraction)
say(arm, ": ", nrow(filt), " after filter_se(thr=", leaf$filter$thr %||% "NULL",
    ", fraction=", leaf$filter$fraction %||% "NULL", ")")
norm <- DEP2::normalize_vsn(filt)
nmiss <- sum(is.na(SummarizedExperiment::assay(norm)))
if (nmiss > 0 && !identical(leaf$impute, "none")) {
    say(arm, ": imputing ", nmiss, " missing values (", leaf$impute, ")")
    set.seed(42)
    imp <- DEP2::impute(norm, fun = leaf$impute)
    imputation <- leaf$impute
} else {
    say(arm, ": ", if (nmiss) paste(nmiss, "missing values kept (IMPUTE none)") else "no missing values, imputation skipped")
    imp <- norm
    imputation <- if (nmiss) "none" else "skipped (no missing values)"
}

contrasts <- contrasts_of(leaf)
multi <- vapply(contrasts, function(x) length(x$A) > 1 || length(x$B) > 1, TRUE)
if (any(multi)) stop("the dep2 tool supports single group contrasts only, use the limma tool for pooled groups")
tests <- vapply(contrasts, function(x) paste0(make.names(x$A), "_vs_", make.names(x$B)), "")
diff <- DEP2::test_diff(imp, type = "manual", test = tests, design_formula = formula, fdr.type = leaf$fdr)
dep <- DEP2::add_rejections(diff, alpha = leaf$cutoffs$padj, lfc = leaf$cutoffs$lfc)

## back to the shared schema: matrices with design labels as column names
relabel <- function(x) {
    m <- SummarizedExperiment::assay(x)
    lab <- as.character(SummarizedExperiment::colData(x)$label)
    colnames(m) <- design$label[match(lab, make.names(prep$qcols))]
    m[, design$label, drop = FALSE]
}
raw <- relabel(se)
filtered <- relabel(filt)
normalized <- relabel(norm)
final <- relabel(dep)
nas_row <- rowSums(is.na(normalized))
rd <- as.data.frame(SummarizedExperiment::rowData(dep, use.names = FALSE))
res <- lapply(tests, function(t) {
    data.frame(name = rd$name, log2FC = rd[[paste0(t, "_diff")]], CI.L = rd[[paste0(t, "_CI.L")]],
               CI.R = rd[[paste0(t, "_CI.R")]], t = rd[[paste0(t, "_t.stastic")]],
               pvalue = rd[[paste0(t, "_p.val")]], padj = rd[[paste0(t, "_p.adj")]],
               stringsAsFactors = FALSE)
})
names(res) <- vapply(contrasts, function(x) x$name, "")
tbl <- assemble_results(pd, res, filtered, final, design, leaf$cutoffs, nas_row)
write_tables(tbl, final, pd, outdir, arm)
readr::write_tsv(prep$dup, file.path(outdir, "Tables", paste0("DAP_", arm, "_duplicate_groups.tsv")))

counts <- c(prep$counts, list(after_filter = nrow(filt), missing_values_after_vsn = sum(is.na(normalized)),
                              imputed_values = if (imputation %in% c("none", "skipped (no missing values)")) 0L else sum(is.na(normalized)),
                              imputation = imputation, tested = nrow(tbl)))
for (x in contrasts) counts[[paste0("significant_", x$name)]] <- sum(tbl[[paste0(x$name, "_significant")]])
counts$significant_any <- sum(tbl$significant)
qc_plots(raw, filtered, normalized, final, design, arm, outdir, counts)
dir.create(file.path(outdir, "Figures"), showWarnings = FALSE)
volcano_pdf(tbl, contrasts, leaf$cutoffs, file.path(outdir, "Figures", paste0("DAP_", arm, "_volcano.pdf")))

saveRDS(list(se = se, filt = filt, norm = norm, imp = imp, dep = dep, design = design,
             tests = tests, imputation = imputation, config = leaf),
        file.path(outdir, paste0("DAP_", arm, "_objects.rds")))
say(arm, " significant (any contrast): ", sum(tbl$significant), " of ", nrow(tbl))
say("arm ", arm, " done")
