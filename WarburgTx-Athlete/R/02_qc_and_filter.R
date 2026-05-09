# Sample and gene-level QC. Flags outliers, filters lowly-expressed genes,
# and produces PCA and correlation heatmap for the QC report.
#
# Input:  data/processed/counts/se_gene_counts.rds
# Output: data/processed/counts/se_filtered.rds
#         results/figures/main/qc_library_sizes.*
#         results/figures/main/qc_pca_pre_de.*
#         results/figures/main/qc_correlation_heatmap.pdf

library(here)
library(SummarizedExperiment)
library(DESeq2)
library(edgeR)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(tibble)
library(pheatmap)
source(here("R", "08_visualisations.R"))

# ── Load ───────────────────────────────────────────────────────────────────────
se   <- readRDS(here("data", "processed", "counts", "se_gene_counts.rds"))
meta <- as.data.frame(colData(se))

# ── Library size QC ────────────────────────────────────────────────────────────
lib_df <- tibble(
  sample    = colnames(se),
  lib_size  = colSums(assay(se, "counts")),
  condition = meta$condition
)

p_lib <- ggplot(lib_df, aes(x = reorder(sample, lib_size), y = lib_size / 1e6,
                             fill = condition)) +
  geom_col() +
  coord_flip() +
  scale_fill_manual(values = c(control = "#4393C3", athlete = "#D6604D")) +
  labs(x = NULL, y = "Library size (millions reads)",
       title = "Library sizes per sample") +
  theme_minimal(base_size = 13)

save_plot(p_lib, "qc_library_sizes")

# Flag samples with library size > 3 SD below the group mean (log-scale)
log_libs <- log10(lib_df$lib_size)
low_flag <- lib_df$sample[log_libs < (mean(log_libs) - 3 * sd(log_libs))]
if (length(low_flag) > 0) {
  message("WARNING: Low-library samples flagged — review before proceeding:\n",
          paste(low_flag, collapse = "\n"))
} else {
  message("Library size QC: all samples pass.")
}

# ── Gene filtering ─────────────────────────────────────────────────────────────
counts_mat <- assay(se, "counts")

keep <- filterByExpr(counts_mat,
                     group           = meta$condition,
                     min.count       = 10,
                     min.total.count = 15)

message(sprintf("Gene filtering: %d retained out of %d (%.1f%%)",
                sum(keep), length(keep), 100 * mean(keep)))

se_filt <- se[keep, ]

# ── PCA — VST normalised ───────────────────────────────────────────────────────
dds_qc <- DESeqDataSet(se_filt, design = ~condition)
dds_qc <- estimateSizeFactors(dds_qc)
vst_qc <- vst(dds_qc, blind = TRUE)

pca_data <- plotPCA(vst_qc, intgroup = c("condition", "sex"), returnData = TRUE)
pct_var  <- round(100 * attr(pca_data, "percentVar"), 1)

p_pca <- ggplot(pca_data, aes(x = PC1, y = PC2,
                               colour = condition, shape = sex)) +
  geom_point(size = 4) +
  geom_text_repel(aes(label = name), size = 3, show.legend = FALSE) +
  scale_colour_manual(values = c(control = "#4393C3", athlete = "#D6604D")) +
  labs(
    x     = paste0("PC1: ", pct_var[1], "% variance"),
    y     = paste0("PC2: ", pct_var[2], "% variance"),
    title = "PCA — VST normalised counts (QC, blind = TRUE)"
  ) +
  theme_minimal(base_size = 13)

save_plot(p_pca, "qc_pca_pre_de")

# ── Sample correlation heatmap ─────────────────────────────────────────────────
cor_mat <- cor(assay(vst_qc))

ann_col <- data.frame(
  condition = meta$condition,
  sex       = meta$sex,
  row.names = colnames(se_filt)
)

pdf(here("results", "figures", "main", "qc_correlation_heatmap.pdf"),
    width = 8, height = 7)
pheatmap(cor_mat,
         annotation_col  = ann_col,
         annotation_colors = list(
           condition = c(athlete = "#D6604D", control = "#4393C3")
         ),
         color  = colorRampPalette(c("#4393C3", "white", "#D6604D"))(100),
         main   = "Sample Spearman correlation (VST)",
         fontsize = 10)
dev.off()

# ── Save ───────────────────────────────────────────────────────────────────────
out_path <- here("data", "processed", "counts", "se_filtered.rds")
saveRDS(se_filt, out_path)

message("Saved filtered SummarizedExperiment: ", out_path)
message(sprintf("Final dimensions: %d genes x %d samples", nrow(se_filt), ncol(se_filt)))
message("Next step: Rscript R/03_deseq2_de.R")
