suppressPackageStartupMessages({
    require(BiocParallel)
    library(tximport)
    library(GenomicFeatures)
    library(DRIMSeq)
    library(DEXSeq)
    library(rtracklayer)
})

options(echo = TRUE)

### ARGS
args <- commandArgs(trailingOnly = TRUE)
argsLen <- length(args)
anname <- args[1]
gtf <- args[2]
outdir <- args[3]
cmp <- args[4]
combi <- args[5]
cores <- as.integer(args[6])
filter <- if (argsLen > 6 && nzchar(trimws(args[7]))) args[7] else "min_samps_feature_expr = 1, min_feature_expr = .1, min_samps_gene_expr = 1, min_gene_expr = 1"
importmode <- if (argsLen > 7 && nzchar(trimws(args[8]))) trimws(args[8]) else "scaledTPM"
if (!importmode %in% c("no", "scaledTPM")) {
    stop("unsupported DTU import mode '", importmode, "', expected one of: no, scaledTPM")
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

### SCRIPT
# load gtf
gtf.rtl <- rtracklayer::import(gtf)
gtf.df <- as.data.frame(gtf.rtl)

BPPARAM <- MulticoreParam(workers = cores)

# Importing counts
sampleData <- read.table(file = gzfile(anname), header = TRUE, row.names = NULL)
sampleData$sample_id <- paste(sampleData$sample_id, sampleData$condition, sep = "_")
sampleData$condition <- factor(sampleData$condition)
if (file_test("-d", sampleData$path[1])) {
    files <- file.path(sampleData$path, "quant.sf.gz")
} else {
    files <- sampleData$path
}
names(files) <- sampleData$sample_id

groups <- factor(sampleData$condition)
types <- factor(sampleData$type)
batches <- factor(sampleData$batch)

## Combinations of conditions
comparisons <- strsplit(cmp, ",")

## check combi
if (combi == "none") {
    combi <- ""
}

# Transcript-to-gene mapping
txdb.filename <- file.path(paste(gtf, "sqlite", sep = "."))
txdb <- makeTxDbFromGFF(gtf, format = "gtf")
txdf <- select(txdb, keys(txdb, "GENEID"), "TXNAME", "GENEID")
txdf$TXNAME <- sub("\\.[0-9]+$", "", txdf$TXNAME)
tab <- table(txdf$GENEID)
txdf$ntx <- tab[match(txdf$GENEID, names(tab))]

# get counts
txi <- tximport(files, type = "salmon", txOut = TRUE, countsFromAbundance = importmode)
quant_ids <- sub("\\.[0-9]+$", "", sub("\\|.*", "", rownames(txi$counts)))
cts <- txi$counts[quant_ids %in% txdf$TXNAME, , drop = FALSE]
rownames(cts) <- quant_ids[quant_ids %in% txdf$TXNAME]
dup_ids <- unique(rownames(cts)[duplicated(rownames(cts))])
if (length(dup_ids) > 0) {
    stop(
        "ambiguous transcript IDs after version stripping: ", length(dup_ids),
        " duplicated ID(s) in the quantification input, first: ",
        paste(head(dup_ids, 10), collapse = ", "),
        "; rename the transcripts so normalized IDs are unique"
    )
}
cts <- cts[rowSums(cts) > 0, , drop = FALSE]
cts.original <- cts

# check for integrity -> define exception..
all(rownames(cts) %in% txdf$TXNAME)
txdf <- txdf[match(rownames(cts), txdf$TXNAME), ]
all(rownames(cts) == txdf$TXNAME)

counts <- data.frame(gene_id = txdf$GENEID, feature_id = txdf$TXNAME, cts, check.names = FALSE)
counts <- counts[!is.na(counts$gene_id), ]
d <- dmDSdata(counts = counts, samples = sampleData)

# Filter before running procedures:
#   (1) it has a count of at least 10 in at least n.small samples
#   (2) it has a relative abundance proportion of at least 0.1 in at least n.small samples
#   (3) the total count of the corresponding gene is at least 10 in all n samples
n <- nrow(sampleData)
n.small <- n / length(levels(sampleData$condition)) # its not really the smallest group, needs to be improved
eval(parse(text = paste("d <- dmFilter(d,", filter, ")", sep = "")))
message("DTU import mode: ", importmode, "; filter: ", filter)

## shows how many of the remaining genes have N isoforms
# table(table(counts(d)$gene_id))

# create designmatrix
#   original code for simple model
design <- model.matrix(~groups, data = DRIMSeq::samples(d))

## name types and levels for design
# bl <- sapply("batch", paste0, levels(batches)[-1])
# tl <- sapply("type", paste0, levels(types)[-1])

## Create design-table considering different types (paired, unpaired) and batches
# if (length(levels(types)) > 1){
#    if (length(levels(batches)) > 1){
#        design <- model.matrix(~0+groups+types+batches, data=sampleData)
#        colnames(design) <- c(levels(groups),tl,bl)
#    } else{
#        design <- model.matrix(~0+groups+types, data=sampleData)
#        colnames(design) <- c(levels(groups),tl)
#    }
# } else{
#    if (length(levels(batches)) > 1){
#        design <- model.matrix(~0+groups+batches, data=sampleData)
#        colnames(design) <- c(levels(groups),bl)
#    } else{
#        design <- model.matrix(~0+groups, data=sampleData)
#        colnames(design) <- levels(groups)
#    }
# }

comparison_objs <- list()
setwd(outdir)

## Analyze according to comparison groups
for (contrast in comparisons[[1]]) {
    contrast_name <- strsplit(contrast, ":")[[1]][1]
    contrast_groups <- strsplit(strsplit(contrast, ":")[[1]][2], "-vs-")

    print(paste("Comparing ", contrast_name, sep = ""))

    # determine contrast
    A <- strsplit(contrast_groups[[1]][1], "\\+")
    B <- strsplit(contrast_groups[[1]][2], "\\+")
    minus <- 1 / length(A[[1]]) * (-1)
    plus <- 1 / length(B[[1]])
    contrast <- cbind(integer(dim(design)[2]), colnames(design))
    for (i in A[[1]]) {
        contrast[which(contrast[, 2] == i)] <- minus
    }
    for (i in B[[1]]) {
        contrast[which(contrast[, 2] == i)] <- plus
    }
    contrast <- as.numeric(contrast[, 1])

    # DEXSeq on DRIMSeq filtering
    sample.data <- DRIMSeq::samples(d)
    count.data <- round(as.matrix(counts(d)[, -c(1:2)]))
    message("contrast ", contrast_name, ": import mode ", importmode, ", filter ", filter, ", retained features ", nrow(count.data), ", retained genes ", length(unique(counts(d)$gene_id)), ", counts rounded for DEXSeq")
    # The design formula of the DEXSeqDataSet here uses the language “exon” but this should be read as “transcript” for our analysis.
    dxd <- DEXSeqDataSet(
        countData = count.data,
        sampleData = sample.data,
        design = ~ sample + exon + condition:exon,
        featureID = counts(d)$feature_id,
        groupID = counts(d)$gene_id
    )
    dxd <- DEXSeq::estimateSizeFactors(dxd)
    dxd <- DEXSeq::estimateDispersions(dxd, quiet = TRUE)
    dxd <- testForDEU(dxd, reducedModel = ~ sample + exon)

    dxr <- DEXSeqResults(dxd, independentFiltering = FALSE)
    qval <- perGeneQValue(dxr)
    dxr.g <- data.frame(gene = names(qval), qval)

    columns <- c("featureID", "groupID", "pvalue", "padj")
    dxr <- as.data.frame(dxr[, columns])

    dxr$Gene <- lapply(dxr$groupID, function(x) {
        get_gene_name(x, gtf.df)
    })
    dxr <- dxr[, c(1, 2, 5, 3, 4)]
    toprint <- as.data.frame(dxr)
    toprint$transcripts <- vapply(toprint$featureID, paste, collapse = ", ", character(1L))
    toprint$genes <- vapply(toprint$Gene, paste, collapse = ", ", character(1L))
    toprint <- subset(toprint, select = -c(Gene, featureID))
    toprint <- add_gene_coordinates(toprint, toprint$groupID, gtf.df, after = "groupID")

    write.table(toprint, gzfile(paste("Tables/DTU", "DEXSEQ", combi, contrast_name, "table", "results.tsv.gz", sep = "_")), sep = "\t", quote = F, row.names = FALSE)

    # # stageR following DEXSeq
    # strp <- function(x) substr(x,1,15)
    # pConfirmation <- matrix(dxr$pvalue,ncol=1)
    # dimnames(pConfirmation) <- list(strp(dxr$featureID),"transcript")
    # pScreen <- qval
    # names(pScreen) <- strp(names(pScreen))
    # tx2gene <- as.data.frame(dxr[,c("featureID", "groupID")])
    # for (i in 1:2) tx2gene[,i] <- strp(tx2gene[,i])
    #
    # stageRObj <- stageRTx(pScreen=pScreen, pConfirmation=pConfirmation,
    #                       pScreenAdjusted=TRUE, tx2gene=tx2gene)
    # stageRObj <- stageWiseAdjustment(stageRObj, method="dtu", alpha=0.05)
    # suppressWarnings({
    #   dex.padj <- getAdjustedPValues(stageRObj, order=FALSE,
    #                                  onlySignificantGenes=TRUE)
    # })

    # write.table(as.data.frame(dex.padj), gzfile(paste("DTU_DEXSEQ",contrast_name,"stageR-filtered.tsv.gz",sep="_")), sep="\t", quote=F, row.names=FALSE)
}

save.image(file = paste("DTU_DEXSEQ", combi, "SESSION.gz", sep = "_"), version = NULL, ascii = FALSE, compress = "gzip", safe = TRUE)
