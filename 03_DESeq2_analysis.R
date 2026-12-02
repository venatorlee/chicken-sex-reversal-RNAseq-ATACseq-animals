#!/usr/bin/env Rscript
# DESeq2 differential analysis and PCA for RNA-seq gene counts or ATAC-seq peak counts
# Usage: Rscript 03_DESeq2_analysis.R count.txt meta.txt NUMERATOR DENOMINATOR [OUTPUT_PREFIX]
# count.txt: first column = feature ID; remaining columns = raw integer counts
# meta.txt: columns named SampleID and Group

suppressPackageStartupMessages({
  library(DESeq2)
  library(ggplot2)
  library(ggrepel)
})

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 4) stop("Usage: Rscript 03_DESeq2_analysis.R count.txt meta.txt NUMERATOR DENOMINATOR [OUTPUT_PREFIX]")
count_file <- args[1]; meta_file <- args[2]; numerator <- args[3]; denominator <- args[4]
prefix <- if (length(args) >= 5) args[5] else paste0(numerator, "_vs_", denominator)

countdata <- read.delim(count_file, row.names = 1, check.names = FALSE, stringsAsFactors = FALSE)
sampleinfo <- read.delim(meta_file, check.names = FALSE, stringsAsFactors = FALSE)
if (!all(c("SampleID", "Group") %in% colnames(sampleinfo))) stop("meta.txt must contain columns named SampleID and Group.")
if (anyDuplicated(rownames(countdata))) stop("Feature IDs in count.txt must be unique.")
if (anyDuplicated(sampleinfo$SampleID)) stop("SampleID values in meta.txt must be unique.")
if (!all(colnames(countdata) %in% sampleinfo$SampleID)) stop("Every count-matrix sample column must match a SampleID in meta.txt.")
rownames(sampleinfo) <- sampleinfo$SampleID; sampleinfo$SampleID <- NULL
sampleinfo <- sampleinfo[colnames(countdata), , drop = FALSE]
if (!identical(rownames(sampleinfo), colnames(countdata))) stop("Sample order mismatch between count matrix and metadata.")

# Remove HTSeq summary rows, if present; DESeq2 requires raw integer counts
countdata <- countdata[!grepl("^__", rownames(countdata)), , drop = FALSE]
countdata <- as.matrix(countdata); storage.mode(countdata) <- "numeric"
if (anyNA(countdata) || any(!is.finite(countdata)) || any(countdata < 0)) stop("Counts must be finite, non-negative numbers.")
if (any(abs(countdata - round(countdata)) > 1e-6)) stop("DESeq2 requires raw integer counts.")
storage.mode(countdata) <- "integer"
sampleinfo$Group <- factor(sampleinfo$Group)
if (anyNA(sampleinfo$Group)) stop("Group values cannot be missing.")
if (!all(c(numerator, denominator) %in% levels(sampleinfo$Group))) stop("NUMERATOR and DENOMINATOR must match Group levels.")

# Filter features using the maximum normalized count, as in the supplied analysis
dds <- DESeqDataSetFromMatrix(countData = countdata, colData = sampleinfo, design = ~ Group)
dds <- estimateSizeFactors(dds)
normalized_counts_all <- counts(dds, normalized = TRUE)
keep <- apply(normalized_counts_all, 1, max, na.rm = TRUE) >= 5
if (!any(keep)) stop("No features remain after filtering (maximum normalized count >= 5).")
dds <- dds[keep, ]
dds <- DESeq(dds, parallel = FALSE)

normalized_counts <- counts(dds, normalized = TRUE)
write.table(normalized_counts, file = paste0(prefix, "_normalized_counts.txt"), sep = "\t", quote = FALSE, col.names = NA)
vsd <- varianceStabilizingTransformation(dds, blind = FALSE)
vst_matrix <- assay(vsd)
write.table(vst_matrix, file = paste0(prefix, "_vst_transformed_counts.txt"), sep = "\t", quote = FALSE, col.names = NA)

# PCA: select up to 3,000 features with the highest IQR, then scale each feature
rv <- apply(vst_matrix, 1, IQR, na.rm = TRUE)
selected <- order(rv, decreasing = TRUE)[seq_len(min(3000L, length(rv)))]
pca_matrix <- vst_matrix[selected, , drop = FALSE]
feature_sd <- apply(pca_matrix, 1, sd, na.rm = TRUE)
pca_matrix <- pca_matrix[is.finite(feature_sd) & feature_sd > 0, , drop = FALSE]
if (nrow(pca_matrix) < 2) stop("Too few variable features remain for PCA.")
scaled_matrix <- t(scale(t(pca_matrix)))
pca <- prcomp(t(scaled_matrix))
variance_explained <- 100 * pca$sdev^2 / sum(pca$sdev^2)
pca_data <- data.frame(PC1 = pca$x[,1], PC2 = pca$x[,2], Group = sampleinfo$Group, Sample = rownames(pca$x))
palette <- c("#F8766D", "#00BFC4", "#FFCD64", "#7CAE00", "#C77CFF", "#619CFF")
group_levels <- levels(sampleinfo$Group)
group_colors <- setNames(palette[seq_along(group_levels)], group_levels)
p <- ggplot(pca_data, aes(PC1, PC2, color = Group, group = Group)) +
  geom_point(size = 4, alpha = 1, stroke = 1) +
  scale_color_manual(values = group_colors) +
  theme_bw() +
  labs(x = paste0("PC1 (", round(variance_explained[1], 1), "%)"), y = paste0("PC2 (", round(variance_explained[2], 1), "%)")) +
  geom_text_repel(aes(label = Sample), size = 4) +
  theme(legend.position = "right", legend.text = element_text(color = "black", face = "plain", size = 8))
if (requireNamespace("ggalt", quietly = TRUE) && all(table(pca_data$Group) >= 3)) {
  p <- p + ggalt::geom_encircle(aes(fill = Group), alpha = 0.1, s_shape = 0, expand = 0.05, show.legend = FALSE)
}
ggsave(paste0(prefix, "_PCA.pdf"), plot = p, width = 7, height = 5)

# log2FoldChange is NUMERATOR relative to DENOMINATOR
res <- results(dds, contrast = c("Group", numerator, denominator))
res_df <- as.data.frame(res); res_df$FeatureID <- rownames(res_df)
res_df <- res_df[, c("FeatureID", setdiff(colnames(res_df), "FeatureID")), drop = FALSE]
res_df <- res_df[order(res_df$padj, na.last = TRUE), , drop = FALSE]
write.table(res_df, file = paste0(prefix, "_DESeq2_all_results.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
significant <- res_df[!is.na(res_df$padj) & res_df$baseMean > 10 & res_df$padj < 0.05 & abs(res_df$log2FoldChange) > 1, , drop = FALSE]
write.table(significant, file = paste0(prefix, "_significant_features.txt"), sep = "\t", quote = FALSE, row.names = FALSE)
message("DESeq2 analysis completed: ", prefix, "; retained features: ", sum(keep), "; significant features: ", nrow(significant))
