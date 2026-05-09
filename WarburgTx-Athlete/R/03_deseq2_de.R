# Differential expression: athletes vs controls.
# Uses DESeq2 with apeglm LFC shrinkage. Design adapts to available covariates.
#
# Input:  data/processed/counts/se_filtered.rds
# Output: data/processed/deseq2_dds.rds
#         data/processed/deseq2_results.rds
#         results/tables/main/deseq2_results.tsv
#         results/tables/main/deseq2_sig_genes.tsv
#         results/figures/main/de_volcano.*
#         results/figures/main/de_ma_plot.*
#         results/figures/main/de_heatmap_top50.pdf

library(here)
library(DESeq2)
library(apeglm)
library(BiocParallel)
library(ggplot2)
library(dplyr)
library(tibble)
library(readr)
source(here("R", "08_visualisations.R"))

dir.create(here("results", "tables", "main"), recursive = TRUE, showWarnings = FALSE)

# ── Load ───────────────────────────────────────────────────────────────────────
se   <- readRDS(here("data", "processed", "counts", "se_filtered.rds"))
meta <- as.data.frame(colData(se))

# ── Adaptive design formula ────────────────────────────────────────────────────
# Include batch and sex as covariates only when they are not confounded.
n_batches <- length(unique(meta$batch))
n_sexes   <- length(unique(meta$sex))

design_formula <- if (n_batches > 1 && n_sexes > 1) {
  ~ batch + sex + condition
} else if (n_batches > 1) {
  ~ batch + condition
} else if (n_sexes > 1) {
  ~ sex + condition
} else {
  ~ condition
}

message("DESeq2 design formula: ", deparse(design_formula))

dds <- DESeqDataSet(se, design = design_formula)
dds$condition <- relevel(dds$condition, ref = "control")

# ── Run DESeq2 ─────────────────────────────────────────────────────────────────
workers <- min(8L, max(1L, parallel::detectCores() - 1L))
register(MulticoreParam(workers = workers))
message("Running DESeq2 on ", workers, " cores...")

dds <- DESeq(dds, test = "Wald", fitType = "parametric", parallel = TRUE)

# ── LFC shrinkage — apeglm (recommended for publication-quality estimates) ─────
coef_name <- "condition_athlete_vs_control"
res_shrunk <- lfcShrink(dds, coef = coef_name, type = "apeglm")

# ── Result table ───────────────────────────────────────────────────────────────
res_df <- as.data.frame(res_shrunk) |>
  rownames_to_column("gene_id") |>
  arrange(padj) |>
  mutate(
    significance = case_when(
      is.na(padj)                                ~ "excluded",
      padj < 0.05 & log2FoldChange >  1          ~ "up",
      padj < 0.05 & log2FoldChange < -1          ~ "down",
      TRUE                                        ~ "ns"
    )
  )

sig_df <- filter(res_df, significance %in% c("up", "down"))

message(sprintf(
  "DEGs (padj < 0.05, |LFC| > 1): %d up-regulated, %d down-regulated in athletes",
  sum(res_df$significance == "up"),
  sum(res_df$significance == "down")
))

if (nrow(sig_df) < 10) {
  message("NOTE: Few DEGs detected. With small sample sizes (n < 5 per group), ",
          "statistical power is limited. Consider reporting at relaxed thresholds ",
          "(padj < 0.1, |LFC| > 0.5) in the supplementary.")
}

# ── Save ───────────────────────────────────────────────────────────────────────
saveRDS(dds,    here("data", "processed", "deseq2_dds.rds"))
saveRDS(res_df, here("data", "processed", "deseq2_results.rds"))
write_tsv(res_df, here("results", "tables", "main", "deseq2_results.tsv"))
write_tsv(sig_df, here("results", "tables", "main", "deseq2_sig_genes.tsv"))

# ── Volcano plot ───────────────────────────────────────────────────────────────
p_volc <- plot_volcano(res_df, fc_thresh = 1, padj_thresh = 0.05, label_top_n = 20)
save_plot(p_volc, "de_volcano")

# ── MA plot ────────────────────────────────────────────────────────────────────
p_ma <- res_df |>
  filter(!is.na(padj)) |>
  ggplot(aes(x = log10(baseMean + 1), y = log2FoldChange, colour = significance)) +
  geom_point(alpha = 0.4, size = 0.8) +
  geom_hline(yintercept = c(-1, 1), linetype = "dashed", colour = "grey40") +
  scale_colour_manual(values = c(up = "#D6604D", down = "#4393C3",
                                  ns = "grey70", excluded = "grey90")) +
  labs(x     = "log10(mean expression + 1)",
       y     = "log2 fold change (athlete / control)",
       title = "MA plot — athlete vs control") +
  theme_minimal(base_size = 13) +
  guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2)))

save_plot(p_ma, "de_ma_plot")

# ── Top 50 DE genes heatmap ────────────────────────────────────────────────────
top50 <- sig_df |>
  slice_min(padj, n = 50, with_ties = FALSE) |>
  pull(gene_id)

if (length(top50) >= 5) {
  pdf(here("results", "figures", "main", "de_heatmap_top50.pdf"), width = 10, height = 12)
  print(plot_de_heatmap(dds, top50))
  dev.off()
}

message("DESeq2 complete. Next step: Rscript R/04_pathway_enrichment.R")
