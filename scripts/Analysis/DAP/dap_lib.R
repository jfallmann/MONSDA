###############################################################################
## dap_lib.R - shared code of the MONSDA DAP step (differential abundance of
## proteins / PTM sites from quantified core-facility tables).
##
## Everything project specific comes from the staged config.json that MONSDA
## writes per table leaf and tool (MONSDA/extras/DAP.py). This file only holds
## operations that are the same for every experiment and both backends
## (run_limma.R, run_dep2.R), so their result tables share one schema.
###############################################################################

suppressPackageStartupMessages({
    library(jsonlite)
})

`%||%` <- function(a, b) if (is.null(a) || length(a) == 0) b else a

say <- function(...) cat(format(Sys.time(), "[%H:%M:%S] "), ..., "\n", sep = "", file = stderr())

## ----------------------------------------------------------------- CLI ----
parse_cli <- function(args = commandArgs(trailingOnly = TRUE)) {
    out <- list()
    i <- 1
    while (i <= length(args)) {
        key <- sub("^--", "", args[i])
        if (i == length(args) || startsWith(args[i + 1], "--")) {
            out[[key]] <- TRUE
            i <- i + 1
        } else {
            out[[key]] <- args[i + 1]
            i <- i + 2
        }
    }
    out
}

need_cli <- function(cli, keys) {
    miss <- setdiff(keys, names(cli))
    if (length(miss)) stop("missing command line argument(s): --", paste(miss, collapse = ", --"))
    invisible(TRUE)
}

## ------------------------------------------------------------- CONFIG ----
read_leaf <- function(path) {
    leaf <- jsonlite::fromJSON(path, simplifyVector = FALSE)
    if (!identical(as.integer(leaf$schema_version), 1L)) {
        stop("unsupported DAP config schema_version ", leaf$schema_version)
    }
    leaf
}

design_df <- function(leaf) {
    d <- do.call(rbind, lapply(leaf$design, function(r) {
        data.frame(sample = as.character(r$sample), label = as.character(r$label),
                   condition = as.character(r$condition), replicate = as.integer(r$replicate),
                   batch = as.character(r$batch), stringsAsFactors = FALSE)
    }))
    d$condition <- factor(d$condition, levels = unlist(leaf$levels))
    d
}

contrasts_of <- function(leaf) {
    lapply(leaf$test$contrasts, function(x) {
        list(name = as.character(x$name), A = unlist(x$A), B = unlist(x$B))
    })
}

## ------------------------------------------------------------ READING ----
## Facility exports use several spellings for "no value", and a numeric column
## that starts with thousands of blanks is guessed as logical unless guess_max
## is raised - both have silently produced all-NA intensity columns before.
read_facility_table <- function(path, guess_max = 50000) {
    readr::read_tsv(path, show_col_types = FALSE, guess_max = guess_max,
                    na = c("", "NA", "NaN", "-Inf", "Inf"), progress = FALSE)
}

expand_template <- function(template, samples) {
    vapply(samples, function(s) gsub("{sample}", s, template, fixed = TRUE), "")
}

## Rename the per-sample intensity columns to <prefix><label> so downstream
## code never sees the facility's naming.
rename_channels <- function(df, template, samples, labels, prefix) {
    src <- expand_template(template, samples)
    missing <- setdiff(src, colnames(df))
    if (length(missing)) {
        stop("intensity columns absent from the table: ", paste(head(missing, 5), collapse = ", "),
             "\n  template was '", template, "'")
    }
    for (i in seq_along(src)) {
        v <- df[[src[i]]]
        if (!is.numeric(v)) v <- suppressWarnings(as.numeric(as.character(v)))
        df[[paste0(prefix, labels[i])]] <- v
    }
    df
}

first_token <- function(x, split) {
    if (is.null(split) || identical(split, "")) return(as.character(x))
    sub(paste0("\\Q", split, "\\E.*$"), "", as.character(x), perl = TRUE)
}

## DEP2::make_unique: first identifier per row, empty names fall back to the
## ID, then make.unique().
make_unique_names <- function(df, names = "name", ids = "ID", delim = ";") {
    both_na <- is.na(df[[names]]) & is.na(df[[ids]])
    if (any(both_na)) stop("NAs in both the '", names, "' and '", ids, "' columns")
    nm <- gsub(paste0(delim, ".*"), "", df[[names]])
    id <- gsub(paste0(delim, ".*"), "", df[[ids]])
    df$ID <- id
    df$name <- make.unique(ifelse(nm == "" | is.na(nm), id, nm))
    df
}

## Two protein groups reaching the same gene are distinct groups with
## distinct peptide evidence. Nothing here sums: summing two reports of one
## measurement inflates signal with no physical meaning.
apply_duplicate_policy <- function(df, policy, qcols, weight_col = "nPeps") {
    if (policy == "flag") return(df)
    num <- function(x) suppressWarnings(as.numeric(x))
    if (policy == "best") {
        w <- if (weight_col %in% colnames(df)) num(df[[weight_col]]) else rep(1, nrow(df))
        out <- dplyr::ungroup(dplyr::slice_max(dplyr::group_by(dplyr::mutate(df, .w = w), gene_key),
                                               order_by = .w, n = 1, with_ties = FALSE))
        out$.w <- NULL
        say("duplicate policy 'best': ", nrow(out), " rows kept")
        return(out)
    }
    if (policy == "mean") {
        w_all <- if (weight_col %in% colnames(df)) num(df[[weight_col]]) else rep(1, nrow(df))
        w_all[is.na(w_all)] <- 1
        df$.w <- w_all
        out <- dplyr::summarise(dplyr::group_by(df, gene_key),
            dplyr::across(dplyr::all_of(qcols), ~ {
                v <- log2(.x); keep <- is.finite(v)
                if (!any(keep)) NA_real_ else 2^(stats::weighted.mean(v[keep], .w[keep]))
            }),
            dplyr::across(dplyr::any_of(c("accession", "gene_symbol", "ensembl_gene", "gene_length",
                                          "branch", "name", "ID")), ~ dplyr::first(.x)),
            n_groups_merged = dplyr::n(), .groups = "drop")
        say("duplicate policy 'mean': ", nrow(out), " rows after weighted-mean merge on the log scale")
        return(out)
    }
    stop("duplicate_policy must be flag, best or mean (never sum)")
}

## Table of one arm, renamed, filtered, annotated and labelled, ready for the
## statistics: list(pd = data.frame(name, ID, meta..., qcols), qcols, design,
## counts, dup).
prepare_arm <- function(leaf, arm, sites_file = NULL) {
    acfg <- leaf$arms[[arm]]
    design <- design_df(leaf)
    prefix <- paste0(arm, "_")
    qcols <- paste0(prefix, design$label)
    counts <- list()

    ann <- NULL
    if (!is.null(leaf$annotation)) {
        ann <- readr::read_tsv(leaf$annotation, show_col_types = FALSE, progress = FALSE)
        say("annotation: ", nrow(ann), " accessions")
    }

    df <- read_facility_table(acfg$table)
    df <- rename_channels(df, acfg$intensity_template, design$sample, design$label, prefix)
    counts$rows_read <- nrow(df)
    say("table: ", nrow(df), " rows")

    ccol <- acfg$contaminant_col
    if (!is.null(ccol)) {
        if (ccol %in% colnames(df)) {
            n0 <- nrow(df)
            ## case-insensitive: readr reads a True/False column as logical,
            ## which as.character() turns into "TRUE"
            cv <- toupper(as.character(acfg$contaminant_value %||% "True"))
            df <- df[is.na(df[[ccol]]) | toupper(as.character(df[[ccol]])) != cv, ]
            say("dropped ", n0 - nrow(df), " contaminant rows")
        } else {
            say("contaminant_col '", ccol, "' not in the table, no contaminant filter applied")
        }
    }
    counts$after_contaminants <- nrow(df)

    for (col in names(acfg$require_min %||% list())) {
        if (!col %in% colnames(df)) stop("require_min column absent: ", col)
        n0 <- nrow(df)
        v <- suppressWarnings(as.numeric(df[[col]]))
        df <- df[!is.na(v) & v >= acfg$require_min[[col]], ]
        say("kept ", nrow(df), " rows with ", col, " >= ", acfg$require_min[[col]],
            " (dropped ", n0 - nrow(df), ")")
    }
    counts$after_require_min <- nrow(df)

    acc_col <- acfg$accession_col
    if (!acc_col %in% colnames(df)) stop("accession_col absent from the table: ", acc_col)
    df$accession <- first_token(df[[acc_col]], acfg$accession_split)

    if (!is.null(ann)) {
        ann$accession <- as.character(ann$accession)
        clash <- setdiff(intersect(colnames(ann), colnames(df)), "accession")
        if (length(clash)) df <- df[, setdiff(colnames(df), clash), drop = FALSE]
        df <- dplyr::left_join(df, ann, by = "accession")
    }
    for (cl in c("ensembl_gene", "gene_symbol", "gene_length", "branch", "zfin")) {
        if (!cl %in% colnames(df)) df[[cl]] <- NA_character_
    }
    if (!is.null(acfg$gene_col) && acfg$gene_col %in% colnames(df)) {
        df$gene_symbol <- dplyr::coalesce(dplyr::na_if(as.character(df$gene_symbol), ""),
                                          first_token(df[[acfg$gene_col]], ";"))
    }
    df$gene_key <- dplyr::coalesce(dplyr::na_if(as.character(df$ensembl_gene), ""),
                                   dplyr::na_if(as.character(df$gene_symbol), ""), df$accession)

    if (!is.null(sites_file)) {
        sites <- readr::read_tsv(sites_file, show_col_types = FALSE, progress = FALSE,
                                 col_types = readr::cols(.default = readr::col_character(),
                                                         pos_in_protein = readr::col_integer()))
        ord <- order(sites$accession, sites$peptide_id, sites$pos_in_protein, method = "radix")
        sites <- sites[ord, ]
        site_lab <- dplyr::summarise(
            dplyr::group_by(sites, peptide_id, accession),
            site_label = paste0(dplyr::coalesce(dplyr::first(dplyr::na_if(gene_symbol, "")), dplyr::first(accession)),
                                "_", paste0(site_aa, pos_in_protein, collapse = "+")),
            site_ids = paste(site_id, collapse = "+"),
            n_sites = dplyr::n(),
            min_loc_prob = suppressWarnings(min(as.numeric(localisation_prob), na.rm = TRUE)),
            .groups = "drop")
        site_lab$min_loc_prob <- ifelse(is.finite(site_lab$min_loc_prob), site_lab$min_loc_prob, NA_real_)

        pid <- acfg$peptide_id_col
        if (!pid %in% colnames(df)) stop("peptide_id_col absent from the table: ", pid)
        if (anyDuplicated(df[[pid]])) {
            stop("peptide id column '", pid, "' is not unique; the table would need ",
                 "de-duplication, which this step deliberately does not guess at")
        }
        df[[pid]] <- as.character(df[[pid]])
        df <- dplyr::left_join(df, site_lab, by = stats::setNames(c("peptide_id", "accession"), c(pid, "accession")))
        ## Sites that could not be placed (contaminants are the usual reason) get
        ## a peptide scoped label, keyed on the peptide id, stable across runs.
        df$name <- dplyr::coalesce(df$site_label,
                                   paste0(dplyr::coalesce(df$gene_key, "unknown"), "_unplaced_", df[[pid]]))
        df$ID <- paste0(df$accession, "_", df[[pid]])
        counts$sites_placed <- sum(!is.na(df$site_label))
        say("sites placed in protein coordinates: ", counts$sites_placed, " of ", nrow(df))
        say("distinct protein sites: ", dplyr::n_distinct(df$site_label, na.rm = TRUE), " (",
            sum(duplicated(df$site_label) & !is.na(df$site_label)),
            " peptides land on a residue another peptide already covers)")

        agg <- acfg$sites$aggregation %||% "none"
        if (agg == "mean") {
            ## distinct measurements of one residue: averaged on the LOG scale, never added
            df <- dplyr::summarise(dplyr::group_by(df, name),
                dplyr::across(dplyr::all_of(qcols), ~ 2^mean(log2(.x[.x > 0]), na.rm = TRUE)),
                ID = paste(ID, collapse = ";"),
                accession = dplyr::first(accession),
                gene_key = dplyr::first(gene_key),
                gene_symbol = dplyr::first(stats::na.omit(gene_symbol)),
                ensembl_gene = dplyr::first(stats::na.omit(ensembl_gene)),
                gene_length = dplyr::first(stats::na.omit(gene_length)),
                site_ids = dplyr::first(stats::na.omit(site_ids)),
                n_sites = dplyr::first(stats::na.omit(n_sites)),
                min_loc_prob = suppressWarnings(min(min_loc_prob, na.rm = TRUE)),
                n_peptides = dplyr::n(), .groups = "drop")
            df$min_loc_prob[!is.finite(df$min_loc_prob)] <- NA_real_
            say("site aggregation 'mean': ", nrow(df), " features")
        } else if (agg == "best") {
            df$.lp <- dplyr::coalesce(df$min_loc_prob, -1)
            df <- dplyr::ungroup(dplyr::slice_max(dplyr::group_by(df, name), order_by = .lp, n = 1, with_ties = FALSE))
            df$.lp <- NULL
            say("site aggregation 'best': ", nrow(df), " features")
        }
    } else {
        df$name <- df$gene_key
        df$ID <- df$accession
    }

    pol <- acfg$duplicate_policy %||% "flag"
    keyed <- df[!is.na(df$gene_key), , drop = FALSE]
    tab <- table(keyed$gene_key)
    dupkeys <- names(tab)[tab > 1]
    df$dup_group <- df$gene_key %in% dupkeys
    say("gene keys with >1 row: ", length(dupkeys), " covering ", sum(df$dup_group), " of ", nrow(df), " rows")
    dup <- df[df$dup_group, intersect(c("accession", "branch", "gene_key", "gene_symbol", "zfin",
                                        "nPeps", "nPsms", "name"), colnames(df)), drop = FALSE]
    if (pol != "flag") df <- apply_duplicate_policy(df, pol, qcols)

    keep_meta <- intersect(c("name", "ID", "accession", "gene_symbol", "ensembl_gene", "gene_length",
                             "branch", "site_ids", "min_loc_prob", "n_sites"), colnames(df))
    pd <- as.data.frame(df[, c(keep_meta, qcols), drop = FALSE])
    pd <- make_unique_names(pd, "name", "ID", ";")
    counts$features <- nrow(pd)
    list(pd = pd, qcols = qcols, design = design, counts = counts, dup = dup, prefix = prefix)
}

## --------------------------------------------------- DEP2-EQUIVALENT CORE ----
## Matrix as DEP2::make_se builds it: zeros are missing, then log2.
log2_matrix <- function(pd, qcols, labels) {
    m <- as.matrix(pd[, qcols, drop = FALSE])
    storage.mode(m) <- "double"
    m[!is.na(m) & m == 0] <- NA
    m <- log2(m)
    rownames(m) <- pd$name
    colnames(m) <- labels
    m
}

## DEP2::filter_se(thr, fraction): keep a feature if at least one condition
## has <= thr missing values, and if the valid fraction over all samples is
## >= fraction.
filter_like_dep2 <- function(m, condition, thr = NULL, fraction = NULL) {
    keep <- rep(TRUE, nrow(m))
    if (!is.null(thr)) {
        maxrep <- max(table(condition))
        if (thr < 0 || thr > maxrep) stop("FILTER.thr must be between 0 and ", maxrep)
        miss <- sapply(levels(droplevels(condition)), function(g) rowSums(is.na(m[, condition == g, drop = FALSE])))
        if (is.null(dim(miss))) miss <- matrix(miss, nrow = nrow(m))
        keep <- keep & apply(miss <= thr, 1, any)
    }
    if (!is.null(fraction)) {
        keep <- keep & (rowSums(!is.na(m)) / ncol(m) >= fraction)
    }
    m[keep, , drop = FALSE]
}

## DEP2::normalize_vsn
normalize_vsn_matrix <- function(m) {
    fit <- vsn::vsnMatrix(2^m)
    out <- vsn::predict(fit, newdata = 2^m)
    dimnames(out) <- dimnames(m)
    out
}

## DEP2::impute -> MSnbase::impute -> MsCoreUtils::impute_matrix, but only if
## there is anything to impute.
impute_if_needed <- function(m, fun, seed = 42) {
    nmiss <- sum(is.na(m))
    if (nmiss == 0) {
        say("no missing values, imputation skipped")
        return(list(m = m, n = 0L, method = "skipped (no missing values)"))
    }
    if (identical(fun, "none")) {
        say(nmiss, " missing values kept, no imputation (IMPUTE none), limma uses the observed values")
        return(list(m = m, n = 0L, method = "none"))
    }
    say("imputing ", nmiss, " missing values (", fun, ")")
    set.seed(seed)
    out <- MsCoreUtils::impute_matrix(m, method = fun)
    dimnames(out) <- dimnames(m)
    list(m = out, n = as.integer(nmiss), method = fun)
}

## Contrast as makeContrasts expression on make.names() coefficients.
contrast_expr <- function(A, B) {
    side <- function(x) {
        x <- make.names(x)
        if (length(x) == 1) x else paste0("(", paste(x, collapse = "+"), ")/", length(x))
    }
    paste(side(A), "-", side(B))
}

## limma exactly as DEP2::test_diff does it: ~0 + condition (+ batch), with
## missing values every contrast is re-estimated on its own conditions'
## coefficients, eBayes(trend = FALSE), BH per contrast over the rows with a
## statistic.
limma_like_dep2 <- function(m, design, contrasts, fdr = "BH") {
    condition <- factor(make.names(as.character(design$condition)))
    batch <- factor(design$batch)
    if (nlevels(batch) > 1) {
        X <- stats::model.matrix(~ 0 + condition + batch)
    } else {
        X <- stats::model.matrix(~ 0 + condition)
    }
    colnames(X) <- gsub("^condition", "", colnames(X))
    fit <- limma::lmFit(m, design = X)
    exprs <- vapply(contrasts, function(x) contrast_expr(x$A, x$B), "")
    cm <- limma::makeContrasts(contrasts = exprs, levels = X)
    cfit <- limma::contrasts.fit(fit, cm)
    if (any(is.na(m))) {
        for (i in seq_along(exprs)) {
            cov <- make.names(c(contrasts[[i]]$A, contrasts[[i]]$B))
            single <- limma::makeContrasts(contrasts = exprs[i], levels = X[, cov, drop = FALSE])
            sfit <- limma::contrasts.fit(fit[, cov], single)
            cfit$coefficients[, exprs[i]] <- sfit$coefficients[, 1]
            cfit$stdev.unscaled[, exprs[i]] <- sfit$stdev.unscaled[, 1]
        }
    }
    eb <- limma::eBayes(cfit, trend = FALSE)
    res <- lapply(seq_along(exprs), function(i) {
        tt <- limma::topTable(eb, coef = exprs[i], sort.by = "none", number = Inf, confint = TRUE)
        ok <- !is.na(tt$t)
        padj <- rep(NA_real_, nrow(tt))
        padj[ok] <- stats::p.adjust(tt$P.Value[ok], method = fdr)
        data.frame(name = rownames(tt), log2FC = tt$logFC, CI.L = tt$CI.L, CI.R = tt$CI.R,
                   t = tt$t, pvalue = tt$P.Value, padj = padj, stringsAsFactors = FALSE)
    })
    names(res) <- vapply(contrasts, function(x) x$name, "")
    list(fit = eb, results = res)
}

## Standard result table shared by both backends.
##   per contrast: <c>_log2FC <c>_CI.L <c>_CI.R <c>_t <c>_pvalue <c>_padj <c>_significant
##   significant: any contrast; LFC filters computed statistics, it is no test
assemble_results <- function(pd, res, filtered, final, design, cutoffs, n_imputed_row) {
    base <- pd[match(rownames(final), pd$name), setdiff(colnames(pd), grep("_rep[0-9]+$", colnames(pd), value = TRUE)), drop = FALSE]
    base <- base[, intersect(c("name", "ID", "accession", "gene_symbol", "ensembl_gene", "gene_length",
                               "branch", "site_ids", "min_loc_prob", "n_sites"), colnames(base)), drop = FALSE]
    rownames(base) <- NULL
    for (g in levels(design$condition)) {
        base[[paste0("n_valid_", g)]] <- rowSums(!is.na(filtered[base$name, design$condition == g, drop = FALSE]))
    }
    base$n_imputed <- as.integer(n_imputed_row[base$name])
    anysig <- rep(FALSE, nrow(base))
    for (cn in names(res)) {
        r <- res[[cn]][match(base$name, res[[cn]]$name), ]
        for (col in c("log2FC", "CI.L", "CI.R", "t", "pvalue", "padj")) {
            base[[paste0(cn, "_", col)]] <- r[[col]]
        }
        sig <- !is.na(r$padj) & r$padj <= cutoffs$padj & !is.na(r$log2FC) & abs(r$log2FC) >= cutoffs$lfc
        base[[paste0(cn, "_significant")]] <- sig
        anysig <- anysig | sig
    }
    base$significant <- anysig
    for (g in levels(design$condition)) {
        base[[paste0(g, "_mean")]] <- rowMeans(final[base$name, design$condition == g, drop = FALSE], na.rm = TRUE)
    }
    base
}

write_tables <- function(tbl, final, pd, outdir, arm) {
    tdir <- file.path(outdir, "Tables")
    dir.create(tdir, recursive = TRUE, showWarnings = FALSE)
    readr::write_tsv(tbl, file.path(tdir, paste0("DAP_", arm, "_results.tsv.gz")), na = "NA")
    norm <- data.frame(name = rownames(final), ID = pd$ID[match(rownames(final), pd$name)],
                       final, check.names = FALSE, stringsAsFactors = FALSE)
    readr::write_tsv(norm, file.path(tdir, paste0("DAP_", arm, "_normalized.tsv.gz")), na = "NA")
}

## ------------------------------------------------------------ PLOTS ----
open_png <- function(path, width = 1000, height = 800) {
    if (isTRUE(capabilities("cairo"))) {
        grDevices::png(path, width = width, height = height, res = 110, type = "cairo")
    } else {
        grDevices::png(path, width = width, height = height, res = 110)
    }
}

## Writes QC plots as MultiQC custom content (*_mqc.png / *_mqc.tsv) plus one
## multi-page PDF, for raw (log2, filtered), normalized and final matrices.
qc_plots <- function(raw, filtered, norm, final, design, arm, outdir, counts) {
    qdir <- file.path(outdir, "QC", arm)
    dir.create(qdir, recursive = TRUE, showWarnings = FALSE)
    cols <- grDevices::hcl.colors(nlevels(design$condition), "Dark 3")[as.integer(design$condition)]
    pfx <- file.path(qdir, paste0("dap_", arm, "_"))
    draw <- list(
        intensity = function() {
            graphics::par(mfrow = c(1, 2), mar = c(9, 4, 3, 1))
            graphics::boxplot(filtered, las = 2, col = cols, main = paste(arm, "log2 intensity (filtered)"), outline = FALSE)
            graphics::boxplot(norm, las = 2, col = cols, main = paste(arm, "VSN normalized"), outline = FALSE)
        },
        missing = function() {
            graphics::par(mfrow = c(1, 2), mar = c(9, 4, 3, 1))
            graphics::barplot(colSums(!is.na(raw)), las = 2, col = cols, main = paste(arm, "quantified features per sample"))
            nas <- rowSums(is.na(raw))
            mu <- rowMeans(raw, na.rm = TRUE)
            graphics::boxplot(mu ~ factor(pmin(nas, ncol(raw))), xlab = "missing values per feature",
                              ylab = "mean log2 intensity", main = "missingness vs intensity (MNAR check)")
        },
        meansd = function() {
            graphics::par(mar = c(5, 4, 3, 1))
            rk <- rank(rowMeans(norm, na.rm = TRUE))
            sdv <- apply(norm, 1, stats::sd, na.rm = TRUE)
            ok <- is.finite(sdv)
            graphics::plot(rk[ok], sdv[ok], pch = ".", col = grDevices::adjustcolor("grey30", 0.4),
                           xlab = "rank(mean)", ylab = "sd", main = paste(arm, "mean-sd after VSN (trend should be flat)"))
            lo <- stats::lowess(rk[ok], sdv[ok])
            graphics::lines(lo, col = "red", lwd = 2)
        },
        pca = function() {
            graphics::par(mar = c(5, 4, 3, 1))
            cc <- final[stats::complete.cases(final), , drop = FALSE]
            if (nrow(cc) > 2) {
                p <- stats::prcomp(t(cc), center = TRUE, scale. = FALSE)
                ve <- round(100 * p$sdev^2 / sum(p$sdev^2), 1)
                graphics::plot(p$x[, 1], p$x[, 2], col = cols, pch = 19, cex = 1.5,
                               xlab = paste0("PC1 (", ve[1], "%)"), ylab = paste0("PC2 (", ve[2], "%)"),
                               main = paste(arm, "PCA of final values"))
                graphics::text(p$x[, 1], p$x[, 2], colnames(cc), pos = 3, cex = 0.6)
            }
        },
        correlation = function() {
            graphics::par(mar = c(9, 9, 3, 1))
            cm <- stats::cor(final, use = "pairwise.complete.obs")
            n <- ncol(cm)
            graphics::image(seq_len(n), seq_len(n), cm, axes = FALSE, xlab = "", ylab = "",
                            col = grDevices::hcl.colors(50, "YlOrRd", rev = TRUE),
                            main = paste(arm, "sample correlation (Pearson)"))
            graphics::axis(1, seq_len(n), colnames(cm), las = 2, cex.axis = 0.6)
            graphics::axis(2, seq_len(n), colnames(cm), las = 2, cex.axis = 0.6)
        },
        cv = function() {
            graphics::par(mar = c(9, 4, 3, 1))
            lin <- 2^norm
            cvs <- lapply(levels(design$condition), function(g) {
                x <- lin[, design$condition == g, drop = FALSE]
                apply(x, 1, stats::sd, na.rm = TRUE) / rowMeans(x, na.rm = TRUE) * 100
            })
            names(cvs) <- levels(design$condition)
            graphics::boxplot(cvs, las = 2, outline = FALSE, ylab = "CV %", main = paste(arm, "within-group CV"))
        }
    )
    grDevices::pdf(file.path(outdir, "QC", paste0("DAP_", arm, "_QC.pdf")), width = 12, height = 8)
    for (nm in names(draw)) try(draw[[nm]](), silent = TRUE)
    grDevices::dev.off()
    for (nm in names(draw)) {
        open_png(paste0(pfx, nm, "_mqc.png"))
        try(draw[[nm]](), silent = TRUE)
        grDevices::dev.off()
    }
    ## counts as MultiQC custom table
    lines <- c(
        paste0("# id: 'dap_", arm, "_counts'"),
        paste0("# section_name: 'DAP ", arm, ": features per step'"),
        "# description: 'Rows kept after each processing step of the DAP step (MONSDA).'",
        "# plot_type: 'table'",
        "step\tcount",
        paste(names(counts), unlist(counts), sep = "\t")
    )
    writeLines(lines, paste0(pfx, "counts_mqc.tsv"))
    invisible(qdir)
}

## Human readable plot labels. `name` stays the feature key (tables, clusters
## and joins use it); for a gene keyed proteome it is the Ensembl gene id, so a
## leading Ensembl id is swapped for the gene symbol where one is known:
## ENSDARG...(.1) -> symbol(.1), ENSDARG..._unplaced_<pep> -> symbol_unplaced_<pep>.
## Site labels already start with the symbol and stay as they are.
display_labels <- function(tbl) {
    nm <- as.character(tbl$name)
    sym <- if ("gene_symbol" %in% colnames(tbl)) dplyr::na_if(as.character(tbl$gene_symbol), "") else NA_character_
    ens <- if ("ensembl_gene" %in% colnames(tbl)) dplyr::na_if(as.character(tbl$ensembl_gene), "") else NA_character_
    swap <- (!is.na(sym) & startsWith(nm, ens)) %in% TRUE
    nm[swap] <- paste0(sym[swap], substring(nm[swap], nchar(ens[swap]) + 1L))
    nm
}

## One page per contrast. The n_label most significant features per direction
## (by padj) are labelled with display_labels(); ggrepel keeps labels apart.
volcano_pdf <- function(tbl, contrasts, cutoffs, path, n_label = 10) {
    lab <- display_labels(tbl)
    grDevices::pdf(path, width = 9, height = 8)
    for (x in contrasts) {
        cn <- x$name
        d <- data.frame(fc = tbl[[paste0(cn, "_log2FC")]], pa = tbl[[paste0(cn, "_padj")]],
                        sig = tbl[[paste0(cn, "_significant")]] %in% TRUE, label = lab,
                        stringsAsFactors = FALSE)
        nsig <- sum(d$sig)
        d <- d[is.finite(d$fc) & is.finite(d$pa), , drop = FALSE]
        d$y <- -log10(pmax(d$pa, .Machine$double.xmin))
        d <- d[order(d$sig, -d$pa), , drop = FALSE]  # significant points drawn on top
        hits <- d[d$sig & !is.na(d$label), , drop = FALSE]
        hits <- hits[order(hits$pa), , drop = FALSE]
        hits <- rbind(utils::head(hits[hits$fc > 0, , drop = FALSE], n_label),
                      utils::head(hits[hits$fc < 0, , drop = FALSE], n_label))
        p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$fc, y = .data$y)) +
            ggplot2::geom_point(ggplot2::aes(colour = .data$sig), size = 0.8, show.legend = FALSE) +
            ggplot2::scale_colour_manual(values = c(`FALSE` = "grey60", `TRUE` = "firebrick")) +
            ggplot2::geom_vline(xintercept = c(-1, 1) * cutoffs$lfc, linetype = 2, colour = "grey40") +
            ggplot2::geom_hline(yintercept = -log10(cutoffs$padj), linetype = 2, colour = "grey40") +
            ggrepel::geom_text_repel(data = hits, ggplot2::aes(label = .data$label), size = 2.6,
                                     max.overlaps = Inf, min.segment.length = 0, box.padding = 0.4,
                                     segment.colour = "grey40", segment.size = 0.3, seed = 42) +
            ggplot2::labs(x = "log2 fold change", y = "-log10 adjusted p",
                          title = paste0(cn, "  (", nsig, " significant)")) +
            ggplot2::theme_bw() +
            ggplot2::theme(panel.grid.minor = ggplot2::element_blank(),
                           plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"))
        print(p)
    }
    grDevices::dev.off()
}

## Lookup table for a clustering result: gene, gene id and cluster per feature
## (feature = the `name` key, a site label for site arms).
cluster_gene_table <- function(res, tbl) {
    i <- match(res$name, tbl$name)
    col <- function(cl) if (cl %in% colnames(tbl)) dplyr::na_if(as.character(tbl[[cl]][i]), "") else rep(NA_character_, length(i))
    acc <- col("accession")
    out <- data.frame(gene = dplyr::coalesce(col("gene_symbol"), acc),
                      gene_id = dplyr::coalesce(col("ensembl_gene"), acc),
                      cluster = as.integer(res$cluster), feature = res$name,
                      membership = res$membership, stringsAsFactors = FALSE)
    out[order(out$cluster, tolower(out$gene), out$gene, out$feature, method = "radix"), , drop = FALSE]
}

## Heatmap of the clustered features: rows grouped by cluster in `res` order
## (cluster, then membership), labelled by cluster rather than per row (the
## features are listed in DAP_<arm>_cluster_genes.tsv), columns as in `mat`.
cluster_heatmap_pdf <- function(mat, res, path) {
    keep <- res$name[res$name %in% rownames(mat)]
    if (!length(keep)) return(invisible(NULL))
    m <- mat[keep, , drop = FALSE]
    clu <- res$cluster[match(keep, res$name)]
    n <- table(clu)
    strip <- paste0("cluster ", clu, "\n(n=", n[as.character(clu)], ")")
    lim <- max(0.5, signif(stats::quantile(abs(m), 0.99, na.rm = TRUE, names = FALSE), 2))
    d <- data.frame(row = rep(seq_len(nrow(m)), ncol(m)),
                    sample = factor(rep(colnames(m), each = nrow(m)), levels = colnames(m)),
                    value = pmax(pmin(as.vector(m), lim), -lim),
                    cluster = factor(rep(strip, ncol(m)), levels = unique(strip)))
    p <- ggplot2::ggplot(d, ggplot2::aes(x = .data$sample, y = .data$row, fill = .data$value)) +
        ggplot2::geom_raster() +
        ggplot2::facet_grid(rows = ggplot2::vars(.data$cluster), scales = "free_y", space = "free_y",
                            switch = "y") +
        ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0,
                                      limits = c(-lim, lim), na.value = "grey85", name = "centred\nvalue") +
        ggplot2::scale_y_reverse(expand = c(0, 0)) +
        ggplot2::scale_x_discrete(expand = c(0, 0)) +
        ggplot2::labs(x = NULL, y = NULL, title = paste0(nrow(m), " features in ", length(n), " clusters")) +
        ggplot2::theme_minimal() +
        ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank(),
                       panel.grid = ggplot2::element_blank(),
                       panel.spacing.y = grid::unit(1.5, "mm"),
                       strip.placement = "outside",
                       strip.text.y.left = ggplot2::element_text(angle = 0, hjust = 1),
                       axis.text.x = ggplot2::element_text(angle = 90, hjust = 1, vjust = 0.5, size = 7))
    grDevices::pdf(path, width = max(7, 3 + 0.18 * ncol(m)), height = 10)
    print(p)
    grDevices::dev.off()
}

## ---------------------------------------------------------- ENRICHMENT ----
## g:Profiler is a web service. A node without outbound access, or a transient
## server error, must never discard a completed differential analysis.
run_go <- function(gene_ids, background, tag, organism, outdir, min_genes = 5) {
    gene_ids <- unique(stats::na.omit(gene_ids)); gene_ids <- gene_ids[nzchar(gene_ids)]
    background <- unique(stats::na.omit(background)); background <- background[nzchar(background)]
    if (length(gene_ids) < min_genes) {
        say("GO ", tag, ": fewer than ", min_genes, " genes, skipped")
        return(invisible("skipped"))
    }
    res <- tryCatch(
        gprofiler2::gost(query = gene_ids, organism = organism, significant = FALSE,
                         user_threshold = 0.05, correction_method = "g_SCS",
                         domain_scope = "custom", custom_bg = background),
        error = function(e) {
            say("GO ", tag, " FAILED (", conditionMessage(e), ") - differential results are unaffected")
            NULL
        })
    if (is.null(res)) return(invisible("failed"))
    if (is.null(res$result) || !nrow(res$result)) return(invisible("no terms"))
    out <- res$result[, c("term_name", "term_id", "source", "term_size", "query_size",
                          "intersection_size", "p_value", "significant")]
    out <- out[order(out$p_value), ]
    dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
    readr::write_tsv(out, file.path(outdir, paste0("GO_", tag, ".tsv")))
    grDevices::pdf(file.path(outdir, paste0("GO_", tag, "_Manhattan.pdf")), width = 12, height = 8)
    try(print(gprofiler2::gostplot(res, capped = FALSE, interactive = FALSE)), silent = TRUE)
    grDevices::dev.off()
    invisible("ok")
}
