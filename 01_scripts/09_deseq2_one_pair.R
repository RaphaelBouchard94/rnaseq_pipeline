# Step 9: differential gene expression (infected vs control) with DESeq2.
#
# Run from the analysis folder:   Rscript 01_scripts/09_deseq2.R
# Or in RStudio: setwd("/path/to/analysis_folder"), then run the script line by line.
#
# Input : 07_salmon/SAMPLE/quant.sf   salmon results, one folder per sample (step 7)
#         03_reference/tx2gene.tsv    transcript -> gene table (step 3a)
#         02_raw_data/samples.tsv     sample sheet, tab-separated, one row per sample, with at
#                                     least the columns "sample" (same names as the FASTQ files)
#                                     and "group" (e.g. infected / control)
# Output: 09_deseq2/results_infected_vs_control.tsv   every gene tested, sorted by adjusted p-value
#         09_deseq2/significant_infected_vs_control.tsv  only genes with padj < FDR
#         09_deseq2/normalized_counts.tsv            read counts corrected for sequencing depth
#         09_deseq2/PCA.pdf, MA_plot.pdf, volcano.pdf
#         09_deseq2/dds.rds                          the DESeq2 object, to reload later with readRDS()
# Log   : 00_archive/09_deseq2_sessionInfo.txt     R and package versions (for the methods section)
#
# Packages, to install once:
#   install.packages("BiocManager")
#   BiocManager::install(c("DESeq2", "tximport", "apeglm"))


# ---- Settings ----------------------------------------------------------------

SAMPLE_SHEET <- "02_raw_data/samples.tsv"
TREATED      <- "infected"   # group to compare ...
CONTROL      <- "control"    # ... against this group (the reference)
FDR          <- 0.05         # a gene is "significant" if its adjusted p-value is below this
OUTPUT_DIR   <- "09_deseq2"

# suppressPackageStartupMessages() only hides the long list of messages printed while loading.
suppressPackageStartupMessages({
    library(DESeq2)
    library(tximport)
    library(ggplot2)
})

dir.create(OUTPUT_DIR, showWarnings = FALSE)
comparison <- paste0(TREATED, "_vs_", CONTROL)    # used in file names, e.g. "infected_vs_control"


# ---- 1. Sample sheet ---------------------------------------------------------

samples <- read.delim(SAMPLE_SHEET)               # read.delim reads a tab-separated file

# Keep only the two groups being compared (the sheet may contain others).
samples <- samples[samples$group %in% c(TREATED, CONTROL), ]

# Optional: analyse a subset only, e.g. one time point (needs a "timepoint" column):
# samples <- samples[samples$timepoint == "day14", ]

rownames(samples) <- samples$sample

# Make "group" a factor whose first level is the control. DESeq2 compares every
# other level to the first one, so fold changes are TREATED relative to CONTROL.
samples$group <- factor(samples$group, levels = c(CONTROL, TREATED))

print(table(samples$group))                       # number of samples per group


# ---- 2. Read the salmon results and sum transcripts into genes ----------------

files <- file.path("07_salmon", samples$sample, "quant.sf")
names(files) <- samples$sample

if (!all(file.exists(files))) {
    stop("No salmon results for: ", paste(names(files)[!file.exists(files)], collapse = ", "))
}

tx2gene <- read.delim("03_reference/tx2gene.tsv", header = FALSE,
                      col.names = c("transcript", "gene"))

# tximport adds up the reads of all transcripts of each gene. It also keeps each
# gene's average transcript length per sample, which DESeq2 uses to correct for
# samples expressing longer or shorter versions of the same gene.
# dropInfReps = TRUE: skip salmon's optional resampling output (not used by DESeq2).
txi <- tximport(files, type = "salmon", tx2gene = tx2gene, dropInfReps = TRUE)


# ---- 3. Build the DESeq2 dataset ---------------------------------------------

# design = ~ group : explain each gene's counts by the group of the sample.
# To also account for something like tank or sequencing batch (a column in the sheet),
# use  design = ~ tank + group  (the variable you want to test goes last).
dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ group)

# Remove genes with almost no reads: keep a gene only if at least N samples have
# 10 reads or more, where N is the size of the smallest group.
smallest_group <- min(table(samples$group))
keep <- rowSums(counts(dds) >= 10) >= smallest_group
dds <- dds[keep, ]
cat("Genes kept for testing:", nrow(dds), "\n")


# ---- 4. Test for differential expression --------------------------------------

# DESeq() does the whole analysis: corrects for sequencing depth, estimates how
# variable each gene is between replicates, and tests each gene.
dds <- DESeq(dds)

# Results for TREATED vs CONTROL. alpha tells DESeq2 which FDR you will use.
res <- results(dds, contrast = c("group", TREATED, CONTROL), alpha = FDR)

# Shrunken fold changes: for genes with few reads the raw fold change is noisy
# (a change from 1 to 4 reads looks like a 4-fold change). apeglm pulls those
# uncertain fold changes toward 0. Use them to rank genes and for plots; the
# p-values are unchanged. coef is the name DESeq2 gives the TREATED vs CONTROL effect,
# e.g. "group_infected_vs_control" (resultsNames(dds) lists the names).
res_shrunk <- lfcShrink(dds, coef = paste0("group_", comparison), res = res, type = "apeglm")


# ---- 5. Save the tables --------------------------------------------------------

results_table <- data.frame(
    gene                  = rownames(res),
    baseMean              = res$baseMean,            # average normalized count, all samples
    log2FoldChange        = res$log2FoldChange,      # 1 = twice as high in TREATED, -1 = half
    log2FoldChange_shrunk = res_shrunk$log2FoldChange,
    pvalue                = res$pvalue,
    padj                  = res$padj                 # p-value corrected for testing many genes
)
results_table <- results_table[order(results_table$padj), ]   # most significant first

write.table(results_table, file.path(OUTPUT_DIR, paste0("results_", comparison, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

significant <- results_table[!is.na(results_table$padj) & results_table$padj < FDR, ]
write.table(significant, file.path(OUTPUT_DIR, paste0("significant_", comparison, ".tsv")),
            sep = "\t", quote = FALSE, row.names = FALSE)

normalized <- counts(dds, normalized = TRUE)
write.table(data.frame(gene = rownames(normalized), normalized),
            file.path(OUTPUT_DIR, "normalized_counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

saveRDS(dds, file.path(OUTPUT_DIR, "dds.rds"))

cat("Significant genes (padj <", FDR, "):", nrow(significant),
    "| higher in", TREATED, ":", sum(significant$log2FoldChange > 0),
    "| lower in", TREATED, ":", sum(significant$log2FoldChange < 0), "\n")


# ---- 6. Plots ------------------------------------------------------------------

# PCA: each dot is a sample. Samples of the same group should cluster; a sample far
# from all the others may be an outlier worth checking. The counts are first
# transformed so that highly expressed genes don't dominate.
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
pca_plot <- plotPCA(vsd, intgroup = "group") +
    geom_text(aes(label = name), vjust = -1, size = 3, show.legend = FALSE) +  # sample names
    scale_y_continuous(expand = expansion(mult = 0.3))                        # room for the names
ggsave(file.path(OUTPUT_DIR, "PCA.pdf"), pca_plot, width = 7, height = 6)

# MA plot: x = average expression, y = shrunken fold change; blue = significant.
pdf(file.path(OUTPUT_DIR, "MA_plot.pdf"), width = 7, height = 6)
plotMA(res_shrunk, alpha = FDR, main = comparison)
invisible(dev.off())    # close the PDF file (invisible() hides a "null device" message)

# Volcano plot: x = fold change, y = significance; red = significant.
pdf(file.path(OUTPUT_DIR, "volcano.pdf"), width = 7, height = 6)
is_significant <- !is.na(results_table$padj) & results_table$padj < FDR
plot(results_table$log2FoldChange_shrunk, -log10(results_table$pvalue),
     col = ifelse(is_significant, "red", "grey"), pch = 20,
     xlab = paste0("log2 fold change (", TREATED, " / ", CONTROL, ")"),
     ylab = "-log10 p-value", main = comparison)
abline(v = 0, lty = 2)
invisible(dev.off())


# ---- 7. Record the R and package versions --------------------------------------

dir.create("00_archive", showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), "00_archive/09_deseq2_sessionInfo.txt")

cat("Done. Results are in", OUTPUT_DIR, "\n")
