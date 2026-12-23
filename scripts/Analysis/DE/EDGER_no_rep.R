suppressPackageStartupMessages({
    require(utils)
    require(BiocParallel)
    require(edgeR)
    require(rtracklayer)
    require(RUVSeq)
    require(dplyr)
    require(EnhancedVolcano)
})

options(echo = TRUE)

## ARGS
args <- commandArgs(trailingOnly = TRUE)
argsLen <- length(args)
anname <- args[1]
countfile <- args[2]
gtf <- args[3]
outdir <- args[4]
cmp <- args[5]
combi <- args[6]
availablecores <- as.integer(args[7])
deopts_raw <- if (argsLen > 7) args[8:argsLen] else character(0)
## Legacy call form passed the BCV as a bare positional number before the
## options, accept it so existing invocations keep working.
if (length(deopts_raw) > 0 && !grepl("^[A-Za-z_][A-Za-z0-9_.]*=", deopts_raw[1])) {
    deopts_raw <- c(paste0("bcv=", deopts_raw[1]), deopts_raw[-1])
}

print(args)

## FUNCS
## the _lib.R that ships with this script wins, the one of an installed MONSDA
## is only taken for a script that was copied without its lib directory
postde_args <- commandArgs(trailingOnly = FALSE)
postde_file <- sub("^--file=", "", postde_args[grep("^--file=", postde_args)])
libp <- if (length(postde_file) > 0) {
    file.path(dirname(normalizePath(postde_file[1])), "..", "..", "lib", "_lib.R")
} else {
    ""
}
if (!file.exists(libp)) {
    libp <- paste0(gsub("/bin/conda", "/envs/monsda", Sys.getenv("CONDA_EXE")), "/share/MONSDA/scripts/lib/_lib.R")
}
if (!file.exists(libp)) {
    stop("_lib.R not found, neither in ../../lib of this script nor in an installed MONSDA")
}
source(libp)

de_opts <- parse_de_options(deopts_raw)
bcv_raw <- de_option(de_opts, "bcv", "0.2")
bcv <- suppressWarnings(as.numeric(bcv_raw))
if (is.na(bcv) || bcv <= 0) {
    stop(paste0("DE option bcv must be a positive number, got '", bcv_raw, "'"))
}
spike <- de_option(de_opts, "controlgenes")
## model formula for the per-contrast fit, over condition/type/batch, e.g.
## design=batch+condition. Empty means MONSDA derives it from the annotation.
design_spec <- de_option(de_opts, "design")

print(paste0("Typical values for the common BCV (square-root-dispersion) for datasets arising from well-controlled experiments are 0.4 for human data, 0.1 for data on genetically identical model organisms or 0.01 for technical replicates. You selected ", bcv, sep = ""))

## This script is a workaround, not a test. It says so at its start and at its end: a block
## in the output and in the log and an R warning, and it leaves a marker file next to the
## result tables of every comparison. At the start (no `markers`) the block says that the
## files will be written, at the end it lists those that were: a comparison that was
## skipped has no result tables and no marker, and is named as skipped.
NO_REP_TEST <- "EDGER_no_rep.R, the workaround for data without replicates,"
no_rep_notice <- function(markers = NULL, skipped = character(0)) {
    said <- paste0("EDGER_no_rep.R is a workaround for data without any replicate: every comparison is tested with a fixed BCV of ", bcv, " (DE option bcv, default 0.2), no dispersion is estimated.")
    warning_block(
        "DE WITHOUT REPLICATES, EDGER_no_rep.R is a workaround, its p-values and FDR are NOT valid statistics",
        c(
            said,
            FIXED_BCV_STATEMENT,
            "Groups with replicates are tested in the same way, their replicates are not used for the dispersion: EDGER.R and DESEQ2.R are the scripts for such data.",
            if (is.null(markers)) {
                paste0("A marker file is written next to the result tables of every comparison (", basename(fixed_bcv_marker_path("<combo>", "<comparison>")), ").")
            } else if (length(markers) > 0) {
                paste0("Marker file(s) next to the result tables: ", paste(markers, collapse = ", "))
            },
            fixed_bcv_skipped_line(skipped, "See the error of the comparison further up in this log.")
        )
    )
    warning(paste(said, FIXED_BCV_STATEMENT), call. = FALSE)
}
no_rep_notice()
## the comparisons with a result table and their marker files, kept in the session file as well
fixed_bcv_comparisons <- character(0)
fixed_bcv_markers <- character(0)

## With a fixed BCV edgeR cannot run glmQLFTest, but it can still fit a GLM, and that
## is the only way to honour covariates: exactTest compares two groups and ignores the
## design completely. Use the GLM whenever the design carries more than the condition,
## and keep the exact test when it does not, or when the design is not fittable for
## this contrast, which is the usual case with a single sample per group.
fixed_bcv_test <- function(dge_obj, design_mat, A, B, bcv, label) {
    coef_name <- paste0("condition", A)
    extra <- setdiff(colnames(design_mat), c("(Intercept)", coef_name))
    if (length(extra) == 0) {
        return(exactTest(dge_obj, pair = c(B, A), dispersion = bcv^2, prior.count = 2))
    }
    if (!coef_name %in% colnames(design_mat)) {
        stop(paste0("Design for ", label, " has no column '", coef_name, "' (columns: ", paste(colnames(design_mat), collapse = ", "), ")"))
    }
    if (ncol(design_mat) > nrow(design_mat) || qr(design_mat)$rank < ncol(design_mat)) {
        warning(paste0("Design for ", label, " is not fittable with ", nrow(design_mat), " samples and ", ncol(design_mat), " coefficients, falling back to the exact test, which ignores ", paste(extra, collapse = ", ")), call. = FALSE)
        return(exactTest(dge_obj, pair = c(B, A), dispersion = bcv^2, prior.count = 2))
    }
    print(paste0("Testing ", label, " with a fixed-BCV GLM (glmFit/glmLRT) on coefficient ", coef_name, ", covariates: ", paste(extra, collapse = ", ")))
    glmLRT(glmFit(dge_obj, design_mat, dispersion = bcv^2), coef = coef_name)
}

### SCRIPT
print(paste("Run EdgeR DE with ", availablecores, " cores", sep = ""))

# set thread-usage
BPPARAM <- MulticoreParam(workers = availablecores)

# load gtf
gtf.rtl <- rtracklayer::import(gtf)
gtf.df <- as.data.frame(gtf.rtl)
gtf_gene <- droplevels(subset(gtf.df, type == "gene"))

## Annotation
sampleData_all <- as.data.frame(read.table(gzfile(anname), row.names = 1, check.names = FALSE, sep = "\t"))
colnames(sampleData_all) <- c("condition", "type", "batch")
sampleData_all$condition <- as.factor(sampleData_all$condition)
sampleData_all$batch <- as.factor(sampleData_all$batch)
sampleData_all$type <- as.factor(sampleData_all$type)
samples <- rownames(sampleData_all)

## Combinations of conditions
comparison <- parse_comparisons(cmp)
validate_comparisons(comparison, levels(sampleData_all$condition))

## check combi
if (combi == "none") {
    combi <- ""
}

## readin counttable
countData_all <- read.table(countfile, header = TRUE, row.names = 1, check.names = FALSE)

# Check if names are consistent
if (!all(rownames(sampleData_all) %in% colnames(countData_all))) {
    stop("Count file does not correspond to the annotation file")
}

comparison_objs <- list()

WD <- getwd()
setwd(outdir)

# Same for all samples without design specific normalization
## name types and levels for design

## Create design-table considering different types (paired, unpaired) and batches
des <- ~ 0 + condition
design <- model.matrix(des, data = sampleData_all)
colnames(design) <- levels(sampleData_all$condition)
print(design)

genes <- rownames(countData_all)
samples <- rownames(sampleData_all)

dge <- DGEList(counts = countData_all, group = sampleData_all$condition, samples = samples, genes = genes)

## filter low counts
keep <- filterByExpr(dge)
dge <- dge[keep, , keep.lib.sizes = FALSE]

## normalize with TMM
dge <- calcNormFactors(dge, method = "TMM", BPPARAM = BPPARAM)

## create file normalized table
tmm <- as.data.frame(cpm(dge))
colnames(tmm) <- t(dge$samples$samples)
tmm$ID <- dge$genes$genes
tmm <- tmm[c(ncol(tmm), 1:ncol(tmm) - 1)]

tmm <- add_gene_coordinates(tmm, tmm$ID, gtf_gene, after = "ID")
write.table(as.data.frame(tmm), gzfile(paste("Tables/DE", "EDGER", combi, "DataSet", "table", "AllConditionsNormalized.tsv.gz", sep = "_")), sep = "\t", quote = F, row.names = FALSE)

## create dummy file MDS-plot with and without summarized replicates
out <- paste("Figures/DE", "EDGER", combi, "DataSet", "figure", "AllConditionsMDS.png", sep = "_")
png::writePNG(array(0, dim = c(1,1,4)), out)

## create dummy file BCV-plot - visualizing estimated dispersions
out <- paste("Figures/DE", "EDGER", combi, "DataSet", "figure", "AllConditionsBCV.png", sep = "_")
png::writePNG(array(0, dim = c(1,1,4)), out)

## create dummy file quasi-likelihood-dispersion-plot
out <- paste("Figures/DE", "EDGER", combi, "DataSet", "figure", "AllConditionsQLDisp.png", sep = "_")
png::writePNG(array(0, dim = c(1,1,4)), out)

## sample-to-sample Pearson correlation on log-CPM, the figure EDGER.R writes
## and the rule of the workflow waits for. It needs no replicates
plot_sample_correlation_heatmap(
    cpm(dge, log = TRUE),
    paste("Figures/DE", "EDGER", combi, "DataSet", "figure", "AllConditionsCorrelation.png", sep = "_"),
    group = dge$samples$group,
    title = "Sample-to-sample Pearson correlation (log2 CPM)"
)

## Analyze according to comparison groups
for (contrast in comparison) {
    contrast_name <- contrast$name

    print(paste("Comparing ", contrast_name, sep = ""))

    # determine contrast
    A <- contrast$A
    B <- contrast$B

    # subset Datasets for pairwise comparison: metadata-based selection, B then A order
    sel <- select_contrast_samples(sampleData_all, countData_all, A, B)
    sampleData <- sel$sampleData
    countData <- sel$countData
    sampleData$condition <- relevel(sampleData$condition, ref = B)

    samples <- rownames(sampleData)
    ## name types and levels for design
    bl <- sapply("batch", paste0, levels(sampleData$batch)[1:length(levels(sampleData$batch)) - 1])
    tl <- sapply("type", paste0, levels(sampleData$type)[1:length(levels(sampleData$type)) - 1])

    ## Design for this contrast: `design=` from the config if set, otherwise derived
    ## from the types and batches present in the two groups. The dispersion is fixed
    ## here rather than estimated, so a term only has to be fittable and needs no
    ## residual degree of freedom of its own.
    des <- build_de_design(design_spec, sampleData, A, B, contrast_name, min_residual_df = 0)
    design <- model.matrix(des, data = sampleData)
    print(design)

    ## the marker file of this comparison, written with its result table further down
    marker <- fixed_bcv_marker_path(combi, contrast_name)

    ## check genes and spike-ins
    if (spike != "") {
        print("Spike-in used, data will be normalized to spike in separately")
        spiken <- spike
        setwd(WD)
        ctrlgenes <- trimws(readLines(spiken))
        ctrlgenes <- ctrlgenes[nzchar(ctrlgenes)]
        setwd(outdir)
        missing_ctrlgenes <- setdiff(ctrlgenes, rownames(countData))
        if (length(missing_ctrlgenes) > 0) {
            warning(paste0("Control genes not found in count table and will be ignored: ", paste(missing_ctrlgenes, collapse = ", ")))
        }
        ctrlgenes <- intersect(ctrlgenes, rownames(countData))
        if (length(ctrlgenes) == 0) {
            stop(paste0("None of the control genes in ", spiken, " are present in the count table, cannot normalize by spike-in"))
        }
        counts_norm <- RUVg(newSeqExpressionSet(as.matrix(countData)), ctrlgenes, k = 1)
        ctrl_idx <- rownames(counts(counts_norm)) %in% ctrlgenes # for spike-in-derived normalization factors
        counts_norm_mat <- counts(counts_norm)[!ctrl_idx, , drop = FALSE] # removing spike-ins for actual DE testing
        genes <- rownames(counts_norm_mat)
        countData <- countData %>% subset(!row.names(countData) %in% ctrlgenes) # removing spike-ins for standard analysis

        sampleData_norm <- cbind(sampleData, pData(counts_norm))
        design_norm <- model.matrix(ruv_add_w_terms(des, colnames(pData(counts_norm))), data = sampleData_norm)
        # colnames(design_norm) <- c(colnames(design),"W_1")

        dge_norm <- DGEList(counts = counts_norm_mat, group = sampleData$condition, samples = samples, genes = genes)

        ## filter low counts; keep original (pre-filter) lib sizes since the spike-in-derived
        ## normalization factors below are only valid relative to them
        keep <- filterByExpr(dge_norm)
        dge_norm <- dge_norm[keep, , keep.lib.sizes = TRUE]

        # relevel to base condition B
        dge_norm$samples$group <- relevel(dge_norm$samples$group, ref = B[[1]])

        ## normalize using the spike-in (control gene) counts rather than TMM on the endogenous
        ## genes: this is what actually puts the spike-in scale into the normalized results, the
        ## W_1 covariate alone only adjusts for unwanted variation, not scale.
        spike_counts <- counts(counts_norm)[ctrl_idx, , drop = FALSE]
        dge_spike <- calcNormFactors(DGEList(counts = spike_counts), method = "TMM")
        dge_norm$samples$norm.factors <- dge_spike$samples$norm.factors

        eff_lib_norm <- dge_norm$samples$lib.size * dge_norm$samples$norm.factors
        scaling_factors <- eff_lib_norm / exp(mean(log(eff_lib_norm)))
        write_scaling_log(scaling_factors, dge_norm$samples$samples, paste("Tables/DE", "EDGER", combi, contrast_name, "table", "scaling.log", sep = "_"))

        ## create file normalized table
        tmm_norm <- as.data.frame(cpm(dge_norm))
        colnames(tmm_norm) <- t(dge_norm$samples$samples)
        tmm_norm$ID <- dge_norm$genes$genes
        tmm_norm <- tmm_norm[c(ncol(tmm_norm), 1:ncol(tmm_norm) - 1)]

        tmm_norm <- add_gene_coordinates(tmm_norm, tmm_norm$ID, gtf_gene, after = "ID")
        write.table(as.data.frame(tmm_norm), gzfile(paste("Tables/DE", "EDGER", combi, contrast_name, "DataSet", "table", "Normalized_norm.tsv.gz", sep = "_")), sep = "\t", quote = F, row.names = FALSE)

        ## create dummy file MDS-plot with and without summarized replicates
        out <- paste("Figures/DE", "EDGER", combi, contrast_name, "DataSet", "figure", "MDS_norm.png", sep = "_")
        png(out, width=1900, height=1200, res=300)        
        dev.off()

        ## create dummy file BCV-plot - visualizing estimated dispersions
        out <- paste("Figures/DE", "EDGER", combi, contrast_name, "DataSet", "figure", "BCV_norm.png", sep = "_")
        png(out, width=1900, height=1200, res=300)
        dev.off()

        ## create dummy file quasi-likelihood-dispersion-plot
        out <- paste("Figures/DE", "EDGER", combi, contrast_name, "DataSet", "figure", "QLDisp_norm.png", sep = "_")
        png(out, width=1900, height=1200, res=300)
        dev.off()
    }

    # Same without spike-in normalization
    genes <- rownames(countData)
    dge <- DGEList(counts = countData, group = sampleData$condition, samples = samples, genes = genes)

    ## filter low counts
    keep <- filterByExpr(dge)
    dge <- dge[keep, , keep.lib.sizes = FALSE]

    # relevel to base condition B
    dge$samples$group <- relevel(dge$samples$group, ref = B[[1]])

    ## normalize with TMM
    dge <- calcNormFactors(dge, method = "TMM", BPPARAM = BPPARAM)

    ## create file normalized table
    tmm <- as.data.frame(cpm(dge))
    colnames(tmm) <- t(dge$samples$samples)
    tmm$ID <- dge$genes$genes
    tmm <- tmm[c(ncol(tmm), 1:ncol(tmm) - 1)]

    tmm <- add_gene_coordinates(tmm, tmm$ID, gtf_gene, after = "ID")
    write.table(as.data.frame(tmm), gzfile(paste("Tables/DE", "EDGER", combi, contrast_name, "DataSet", "table", "Normalized.tsv.gz", sep = "_")), sep = "\t", quote = F, row.names = FALSE)

    ## create dummy file MDS-plot with and without summarized replicates
    out <- paste("Figures/DE", "EDGER", combi, contrast_name, "DataSet", "figure", "MDS.png", sep = "_")
    png(out, width=1900, height=1200, res=300)
    dev.off()

    ## create dummy file BCV-plot - visualizing estimated dispersions
    out <- paste("Figures/DE", "EDGER", combi, contrast_name, "DataSet", "figure", "BCV.png", sep = "_")
    png(out, width=1900, height=1200, res=300)
    dev.off()

    ## create dummy file quasi-likelihood-dispersion-plot
    out <- paste("Figures/DE", "EDGER", combi, contrast_name, "DataSet", "figure", "QLDisp.png", sep = "_")
    png(out, width=1900, height=1200, res=300)
    dev.off()

    tryCatch({
        # determine contrast, only for complex cases, not needed for our pairwise comparisons now
        # A <- strsplit(contrast_groups[[1]][1], "\\+")
        # B <- strsplit(contrast_groups[[1]][2], "\\+")
        # minus <- 1/length(A[[1]])*(-1)
        # plus <- 1/length(B[[1]])
        # contrast <- cbind(integer(dim(design)[2]), colnames(design))
        # for(i in A[[1]]){
        #    contrast[which(contrast[,2]==i)]<- minus
        # }
        # for(i in B[[1]]){
        #    contrast[which(contrast[,2]==i)]<- plus
        # }
        # contrast <- as.numeric(contrast[,1])

        ## Testing
        # qlf <- glmQLFTest(fit, contrast=contrast) ## glm quasi-likelihood-F-Test
        #AvsB <- makeContrasts(TreatvsUntreat = paste("condition", A, sep = ""), levels = design)
        ## estimate Dispersion, THIS IS SKIPPED AS WE HAVE TO SET BCV MANUALLY WITHOUT REPLICATES
        # dge <- estimateDisp(dge, design, robust = TRUE)
        # AS WE HAVE TO SET BCV MANUALLY WITHOUT REPLICATES => no glmQLFTest possible
        # qlf <- glmQLFTest(fit, contrast = AvsB) ## glm quasi-likelihood-F-Test
        qlf <- fixed_bcv_test(dge, design, A, B, bcv, contrast_name)

        # add comp object to list for image
        comparison_objs[[contrast_name]] <- qlf

        # # Add gene names  (check how gene_id col is named )
        res <- format_edger_results(qlf$table, gtf_gene)

        # plotVolcano
        pdf(
            file = paste("Figures/DE", "EDGER", combi, contrast_name, "figure_Volcano.pdf", sep = "_"), width = 15, height = 10
        )
        print(EnhancedVolcano(res,
            lab = res$Gene,
            x = "log2FoldChange",
            y = "padj",
            title = paste0(contrast_name, "_p005_lfc15", sep = ""),
            pCutoff = 0.05,
            FCcutoff = 1.5,
            pointSize = 3.0,
            labSize = 5.0,
            colAlpha = .3,
            legendLabels = c(
                "Not sig.", "Log (base 2) FC", "p-value",
                "p-value & Log (base 2) FC"
            ),
            legendPosition = "right",
            legendLabSize = 10,
            legendIconSize = 5.0,
            drawConnectors = TRUE,
            widthConnectors = 0.75
        ))
        dev.off()

        res <- as.data.frame(apply(res, 2, as.character))

        # create results table
        write.table(as.data.frame(res), gzfile(paste("Tables/DE", "EDGER", combi, contrast_name, "table", "results.tsv.gz", sep = "_")), sep = "\t", quote = F, row.names = FALSE)

        ## from here on there is a result table of this comparison: the marker file next to it
        write_fixed_bcv_marker(marker, contrast_name, sampleData, A, B, NO_REP_TEST, bcv,
            more = if (nrow(sampleData) > 2) "The replicates of this comparison were not used to estimate the dispersion: EDGER.R and DESEQ2.R are the scripts for data with replicates." else character(0))
        fixed_bcv_comparisons <- c(fixed_bcv_comparisons, contrast_name)
        fixed_bcv_markers <- c(fixed_bcv_markers, marker)
        message(paste0("WARNING: comparison ", contrast_name, " is tested with a fixed BCV of ", bcv, ", its p-values and FDR are not valid statistics, see ", marker))

        # create sorted results Tables
        tops <- topTags(qlf, n = nrow(qlf$table), sort.by = "logFC")
        tops <- format_edger_results(tops$table, gtf_gene)
        tops <- as.data.frame(apply(tops, 2, as.character))
        write.table(tops, gzfile(paste("Tables/DE", "EDGER", combi, contrast_name, "table", "resultsLogFCsorted.tsv.gz", sep = "_")), sep = "\t", quote = F, row.names = FALSE)

        tops <- topTags(qlf, n = nrow(qlf$table), sort.by = "PValue")
        tops <- format_edger_results(tops$table, gtf_gene)
        tops <- as.data.frame(apply(tops, 2, as.character))
        write.table(tops, gzfile(paste("Tables/DE", "EDGER", combi, contrast_name, "table", "resultsPValueSorted.tsv.gz", sep = "_")), sep = "\t", quote = F, row.names = FALSE)

        ## plot lFC vs CPM
        out <- paste("Figures/DE", "EDGER", combi, contrast_name, "figure", "MD.png", sep = "_")
        png(out, width=1900, height=1200, res=300)
        print(plotMD(qlf, main = contrast_name))
        abline(h = c(-1, 1), col = "blue")
        dev.off()

        if (spike != "") { # Same for spike-in normalized
            rm(qlf, tops, res)

            # determine contrast, only for complex cases, not needed for our pairwise comparisons now
            # A <- strsplit(contrast_groups[[1]][1], "\\+")
            # B <- strsplit(contrast_groups[[1]][2], "\\+")
            # minus <- 1/length(A[[1]])*(-1)
            # plus <- 1/length(B[[1]])
            # contrast <- cbind(integer(dim(design)[2]), colnames(design))
            # for(i in A[[1]]){
            #    contrast[which(contrast[,2]==i)]<- minus
            # }
            # for(i in B[[1]]){
            #    contrast[which(contrast[,2]==i)]<- plus
            # }
            # contrast <- as.numeric(contrast[,1])

            ## Testing
            # qlf <- glmQLFTest(fit, contrast=contrast) ## glm quasi-likelihood-F-Test
            #AvsB <- makeContrasts(TreatvsUntreat = paste("condition", A, sep = ""), levels = design)
            # THIS IS SKIPPED AS WE HAVE TO SET BCV MANUALLY WITHOUT REPLICATES, no glmQLFTest possible
            #qlf <- glmQLFTest(fit, contrast = AvsB) ## glm quasi-likelihood-F-Test
            qlf <- fixed_bcv_test(dge_norm, design_norm, A, B, bcv, paste0(contrast_name, " spike-in branch"))
            # add comp object to list for image
            comparison_objs[[paste0(contrast_name, "_norm")]] <- qlf

            # # Add gene names  (check how gene_id col is named )
            res <- format_edger_results(qlf$table, gtf_gene, center = TRUE)

            # plotVolcano
            pdf(
                file = paste("Figures/DE", "EDGER", combi, contrast_name, "figure_Volcano_norm.pdf", sep = "_"), width = 15, height = 10
            )
            print(EnhancedVolcano(res,
                lab = res$Gene,
                x = "log2FoldChange",
                y = "padj",
                title = paste0(contrast_name, "_p005_lfc15", sep = ""),
                pCutoff = 0.05,
                FCcutoff = 1.5,
                pointSize = 3.0,
                labSize = 5.0,
                colAlpha = .3,
                legendLabels = c(
                    "Not sig.", "Log (base 2) FC", "p-value",
                    "p-value & Log (base 2) FC"
                ),
                legendPosition = "right",
                legendLabSize = 10,
                legendIconSize = 5.0,
                drawConnectors = TRUE,
                widthConnectors = 0.75
            ))
            dev.off()

            res <- as.data.frame(apply(res, 2, as.character))

            # create results table
            write.table(as.data.frame(res), gzfile(paste("Tables/DE", "EDGER", combi, contrast_name, "table", "results_norm.tsv.gz", sep = "_")), sep = "\t", quote = F, row.names = FALSE)

            # create sorted results Tables
            tops <- topTags(qlf, n = nrow(qlf$table), sort.by = "logFC")
            tops <- format_edger_results(tops$table, gtf_gene, center = TRUE)
            tops <- as.data.frame(apply(tops, 2, as.character))
            write.table(tops, gzfile(paste("Tables/DE", "EDGER", combi, contrast_name, "table", "resultsLogFCsorted_norm.tsv.gz", sep = "_")), sep = "\t", quote = F, row.names = FALSE)

            tops <- topTags(qlf, n = nrow(qlf$table), sort.by = "PValue")
            tops <- format_edger_results(tops$table, gtf_gene, center = TRUE)
            tops <- as.data.frame(apply(tops, 2, as.character))
            write.table(tops, gzfile(paste("Tables/DE", "EDGER", combi, contrast_name, "table", "resultsPValueSorted_norm.tsv.gz", sep = "_")), sep = "\t", quote = F, row.names = FALSE)

            ## plot lFC vs CPM
            out <- paste("Figures/DE", "EDGER", combi, contrast_name, "figure", "MD_norm.png", sep = "_")
            png(out, width=1900, height=1200, res=300)
            print(plotMD(qlf, main = contrast_name))
            abline(h = c(-1, 1), col = "blue")
            dev.off()
        }

        # cleanup
        rm(qlf, res, tops)
        print(paste("cleanup done for ", contrast_name, sep = ""))
    }, error = function(e) {
        message(paste0("Error while processing contrast ", contrast_name, ": ", conditionMessage(e), ". Skipping this contrast."))
    })
    if (!(contrast_name %in% fixed_bcv_comparisons)) {
        ## skipped: the marker of an earlier run does not stay without its result table
        drop_fixed_bcv_marker_without_table(marker)
    }
}


## the comparisons without a result table: they were skipped
fixed_bcv_skipped <- setdiff(vapply(comparison, function(x) x$name, character(1)), fixed_bcv_comparisons)

save.image(file = paste("DE_EDGER", combi, "SESSION.gz", sep = "_"), version = NULL, ascii = FALSE, compress = "gzip", safe = TRUE)

## the last lines of the log say it once more, with the marker files that were written
no_rep_notice(fixed_bcv_markers, fixed_bcv_skipped)
