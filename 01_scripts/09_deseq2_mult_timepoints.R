# Step 9: differential gene expression with DESeq2: infected vs control at each time point.
#
# Run from the analysis folder:   Rscript 01_scripts/09_deseq2.R
# Or in RStudio: setwd("/path/to/analysis_folder"), then run the script line by line.
#
# Input : 07_salmon/SAMPLE/quant.sf   salmon results, one folder per sample (step 7)
#         03_reference/tx2gene.tsv    transcript -> gene table (step 3a)
#         02_raw_data/samples.tsv     sample sheet, tab-separated, one row per sample, with the
#                                     columns "sample" (same names as the FASTQ files), "group"
#                                     (infected / control) and "timepoint" (e.g. T1d). With a
#                                     single time point, give every sample the same value.
# Output: 09_deseq2/summary.tsv            number of significant genes at each time point
#         09_deseq2/PCA_all_samples.pdf    all samples, coloured by time point
#         09_deseq2/normalized_counts.tsv  read counts corrected for sequencing depth
#         09_deseq2/dds.rds                the DESeq2 object, to reload later with readRDS()
#         09_deseq2/TIMEPOINT/             one folder per time point, e.g. 09_deseq2/T1d/:
#             results_infected_vs_control.tsv       every gene tested, most significant first
#             significant_infected_vs_control.tsv   only genes with padj < FDR
#             PCA.pdf, MA_plot.pdf, volcano.pdf
# Log   : 00_archive/09_deseq2_sessionInfo.txt  R and package versions (for the methods section)
#
# How it works: every sample is put in one "condition" made of its group and time point
# (control_T1d, infected_T1d, control_T4d ...). DESeq2 analyses all samples together, then
# compares infected_T1d with control_T1d, infected_T4d with control_T4d, and so on. Using all
# samples at once gives DESeq2 more fish to learn how variable each gene is, so it finds more
# differences than analysing each time point alone, especially at time points with few fish.
#
# Packages, to install once:
#   install.packages(c("BiocManager", "ashr"))
#   BiocManager::install(c("DESeq2", "tximport"))


# ---- Settings ----------------------------------------------------------------

SAMPLE_SHEET <- "02_raw_data/samples.tsv"
TREATED      <- "infected"   # group to compare ...
CONTROL      <- "control"    # ... against this group (the reference)

# Time points to analyse, in time order (as written in the "timepoint" column).
# Samples from other time points are left out.
TIMEPOINTS   <- c("T0", "T1h", "T1d", "T2d", "T4d", "T24d")

# Samples to leave out, e.g. after the QC showed a problem: EXCLUDE <- c("T2d_E4")
EXCLUDE      <- c()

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

if (!all(c("sample", "group", "timepoint") %in% colnames(samples))) {
    stop("The sample sheet needs the columns sample, group and timepoint")
}

# Keep the two groups being compared, the chosen time points, and drop excluded samples.
samples <- samples[samples$group %in% c(TREATED, CONTROL), ]
samples <- samples[samples$timepoint %in% TIMEPOINTS, ]
samples <- samples[!(samples$sample %in% EXCLUDE), ]
rownames(samples) <- samples$sample

if (nrow(samples) == 0) {
    stop("No samples left: check TREATED, CONTROL and TIMEPOINTS against the sample sheet")
}

# One condition per group and time point, e.g. "infected_T1d".
samples$condition <- factor(paste(samples$group, samples$timepoint, sep = "_"))

# Factors with a set order: control first, time points in time order.
samples$group     <- factor(samples$group, levels = c(CONTROL, TREATED))
samples$timepoint <- factor(samples$timepoint, levels = TIMEPOINTS)

print(table(samples$timepoint, samples$group))    # number of samples per time point and group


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

# design = ~ condition : explain each gene's counts by the condition (group + time point)
# of the sample. To also account for something like tank or sequencing batch (a column in
# the sheet), use  design = ~ tank + condition.
dds <- DESeqDataSetFromTximport(txi, colData = samples, design = ~ condition)

# Remove genes with almost no reads: keep a gene only if at least N samples have
# 10 reads or more, where N is the size of the smallest condition.
smallest_condition <- min(table(samples$condition))
keep <- rowSums(counts(dds) >= 10) >= smallest_condition
dds <- dds[keep, ]
cat("Genes kept for testing:", nrow(dds), "\n")


# ---- 4. Fit the model (all samples at once) ------------------------------------

# DESeq() corrects for sequencing depth, estimates how variable each gene is between
# fish of the same condition, and fits the model. The comparisons come in step 6.
dds <- DESeq(dds)

normalized <- counts(dds, normalized = TRUE)
write.table(data.frame(gene = rownames(normalized), normalized),
            file.path(OUTPUT_DIR, "normalized_counts.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
saveRDS(dds, file.path(OUTPUT_DIR, "dds.rds"))


# ---- 5. PCA of all samples -----------------------------------------------------

# Each dot is a sample. Samples usually group by time point first (fish change as they
# grow, and so does their response). The counts are first transformed so that highly
# expressed genes don't dominate.
vsd <- varianceStabilizingTransformation(dds, blind = TRUE)
pca_all <- plotPCA(vsd, intgroup = "timepoint") +
    labs(color = "time point")                    # plotPCA would label the legend "group"
ggsave(file.path(OUTPUT_DIR, "PCA_all_samples.pdf"), pca_all, width = 7, height = 6)


# ---- 6. Infected vs control at each time point ----------------------------------

# The loop runs the block below once for each time point; tp holds the current one.
summary_table <- data.frame()

for (tp in TIMEPOINTS) {

    treated_condition <- paste(TREATED, tp, sep = "_")   # e.g. "infected_T1d"
    control_condition <- paste(CONTROL, tp, sep = "_")   # e.g. "control_T1d"
    n_treated <- sum(samples$condition == treated_condition)
    n_control <- sum(samples$condition == control_condition)

    # A comparison needs at least 2 fish in each group.
    if (n_treated < 2 || n_control < 2) {
        cat("Skipping", tp, ":", n_treated, TREATED, "and", n_control, CONTROL, "samples\n")
        next                                              # go to the next time point
    }

    tp_dir <- file.path(OUTPUT_DIR, tp)                   # e.g. 09_deseq2/T1d
    dir.create(tp_dir, showWarnings = FALSE)
    this_contrast <- c("condition", treated_condition, control_condition)

    # Test infected vs control at this time point. alpha tells DESeq2 which FDR you will use.
    res <- results(dds, contrast = this_contrast, alpha = FDR)

    # Shrunken fold changes: for genes with few reads the raw fold change is noisy
    # (a change from 1 to 4 reads looks like a 4-fold change). ashr pulls those
    # uncertain fold changes toward 0. Use them to rank genes and for plots; the
    # p-values are unchanged. quiet = TRUE stops it printing its citation every time.
    res_shrunk <- lfcShrink(dds, contrast = this_contrast, res = res, type = "ashr", quiet = TRUE)

    # Tables
    results_table <- data.frame(
        gene                  = rownames(res),
        baseMean              = res$baseMean,            # average normalized count, all samples
        log2FoldChange        = res$log2FoldChange,      # 1 = twice as high in TREATED, -1 = half
        log2FoldChange_shrunk = res_shrunk$log2FoldChange,
        pvalue                = res$pvalue,
        padj                  = res$padj                 # p-value corrected for testing many genes
    )
    results_table <- results_table[order(results_table$padj), ]   # most significant first
    write.table(results_table, file.path(tp_dir, paste0("results_", comparison, ".tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE)

    is_significant <- !is.na(results_table$padj) & results_table$padj < FDR
    significant <- results_table[is_significant, ]
    write.table(significant, file.path(tp_dir, paste0("significant_", comparison, ".tsv")),
                sep = "\t", quote = FALSE, row.names = FALSE)

    # PCA of this time point's samples only: infected and control should separate
    # if infection changes expression a lot.
    pca_tp <- plotPCA(vsd[, samples$timepoint == tp], intgroup = "group") +
        geom_text(aes(label = name), vjust = -1, size = 3, show.legend = FALSE) +  # sample names
        scale_y_continuous(expand = expansion(mult = 0.3)) +                      # room for names
        ggtitle(tp)
    ggsave(file.path(tp_dir, "PCA.pdf"), pca_tp, width = 7, height = 6)

    # MA plot: x = average expression, y = shrunken fold change; blue = significant.
    pdf(file.path(tp_dir, "MA_plot.pdf"), width = 7, height = 6)
    plotMA(res_shrunk, alpha = FDR, main = paste(comparison, tp))
    invisible(dev.off())    # close the PDF file (invisible() hides a "null device" message)

    # Volcano plot: x = fold change, y = significance; red = significant.
    pdf(file.path(tp_dir, "volcano.pdf"), width = 7, height = 6)
    plot(results_table$log2FoldChange_shrunk, -log10(results_table$pvalue),
         col = ifelse(is_significant, "red", "grey"), pch = 20,
         xlab = paste0("log2 fold change (", TREATED, " / ", CONTROL, ")"),
         ylab = "-log10 p-value", main = paste(comparison, tp))
    abline(v = 0, lty = 2)
    invisible(dev.off())

    # One line of the summary table for this time point
    summary_table <- rbind(summary_table, data.frame(
        timepoint   = tp,
        n_treated   = n_treated,
        n_control   = n_control,
        significant = nrow(significant),
        up          = sum(significant$log2FoldChange > 0),   # higher in TREATED
        down        = sum(significant$log2FoldChange < 0)    # lower in TREATED
    ))
}

write.table(summary_table, file.path(OUTPUT_DIR, "summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
print(summary_table)


# ---- 7. Record the R and package versions --------------------------------------

dir.create("00_archive", showWarnings = FALSE)
writeLines(capture.output(sessionInfo()), "00_archive/09_deseq2_sessionInfo.txt")

cat("Done. Results are in", OUTPUT_DIR, "\n")
