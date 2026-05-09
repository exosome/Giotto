# Shared visualisation utility functions.
# Source this file at the top of every analysis script:
#   source(here("R", "08_visualisations.R"))

library(ggplot2)
library(ggrepel)
library(pheatmap)
library(RColorBrewer)
library(DESeq2)
library(stringr)
library(here)

# Ensure output directories exist on load
dir.create(here("results", "figures", "main"),          recursive = TRUE, showWarnings = FALSE)
dir.create(here("results", "figures", "supplementary"), recursive = TRUE, showWarnings = FALSE)
dir.create(here("results", "figures", "presentations"), recursive = TRUE, showWarnings = FALSE)
dir.create(here("results", "tables",  "main"),          recursive = TRUE, showWarnings = FALSE)
dir.create(here("results", "tables",  "supplementary"), recursive = TRUE, showWarnings = FALSE)

# ── save_plot ──────────────────────────────────────────────────────────────────
# Saves a ggplot as PDF + SVG + PNG 300 DPI (main or supplementary figures).
# Also saves a wide-format PNG optimised for presentations (16:9, larger font).
save_plot <- function(p, filename, subfolder = "main",
                      width = 10, height = 8,
                      pres_width = 16, pres_height = 9) {
  dir <- here("results", "figures", subfolder)
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)

  ggsave(file.path(dir, paste0(filename, ".pdf")), p, width = width,  height = height)
  ggsave(file.path(dir, paste0(filename, ".svg")), p, width = width,  height = height)
  ggsave(file.path(dir, paste0(filename, ".png")), p, width = width,  height = height, dpi = 300)

  pres_dir <- here("results", "figures", "presentations")
  p_pres   <- p + theme(text = element_text(size = 16))
  ggsave(file.path(pres_dir, paste0(filename, "_pres.png")), p_pres,
         width = pres_width, height = pres_height, dpi = 300)

  invisible(p)
}

# ── plot_volcano ───────────────────────────────────────────────────────────────
# res_df: data frame with columns gene_id (or SYMBOL), log2FoldChange, padj, significance
plot_volcano <- function(res_df, fc_thresh = 1, padj_thresh = 0.05,
                         label_top_n = 20, highlight_genes = NULL) {
  df <- res_df |>
    dplyr::filter(!is.na(padj), !is.na(log2FoldChange)) |>
    dplyr::mutate(neg_log10_padj = -log10(padj))

  label_col <- if ("SYMBOL" %in% names(df)) "SYMBOL" else "gene_id"

  top_label <- df |>
    dplyr::filter(significance %in% c("up", "down")) |>
    dplyr::slice_min(padj, n = label_top_n, with_ties = FALSE)

  ggplot(df, aes(x = log2FoldChange, y = neg_log10_padj, colour = significance)) +
    geom_point(alpha = 0.5, size = 0.9) +
    geom_vline(xintercept = c(-fc_thresh, fc_thresh),
               linetype = "dashed", colour = "grey40") +
    geom_hline(yintercept = -log10(padj_thresh),
               linetype = "dashed", colour = "grey40") +
    geom_text_repel(data = top_label, aes(label = .data[[label_col]]),
                    size = 3, max.overlaps = 20, show.legend = FALSE) +
    scale_colour_manual(values = c(up       = "#D6604D",
                                   down     = "#4393C3",
                                   ns       = "grey70",
                                   excluded = "grey90")) +
    labs(x      = "log2 fold change (athlete / control)",
         y      = "-log10(adjusted p-value)",
         title  = "Differential expression: athletes vs controls",
         colour = NULL) +
    theme_minimal(base_size = 13) +
    guides(colour = guide_legend(override.aes = list(alpha = 1, size = 2)))
}

# ── plot_de_heatmap ────────────────────────────────────────────────────────────
# dds: DESeqDataSet; gene_list: character vector of gene IDs to display
plot_de_heatmap <- function(dds, gene_list,
                             annotation_cols = c("condition", "sex"),
                             scale = "row", cluster_cols = TRUE) {
  vst_mat <- assay(vst(dds, blind = FALSE))
  genes_present <- intersect(gene_list, rownames(vst_mat))
  mat <- vst_mat[genes_present, ]

  ann_df <- as.data.frame(SummarizedExperiment::colData(dds))[, annotation_cols, drop = FALSE]

  pheatmap(mat,
           annotation_col    = ann_df,
           annotation_colors = list(condition = c(athlete = "#D6604D", control = "#4393C3")),
           scale             = scale,
           cluster_cols      = cluster_cols,
           cluster_rows      = TRUE,
           show_rownames     = nrow(mat) <= 60,
           show_colnames     = TRUE,
           color             = colorRampPalette(rev(brewer.pal(11, "RdBu")))(100),
           fontsize          = 10,
           fontsize_row      = 8)
}

# ── plot_gene_vs_gtex ──────────────────────────────────────────────────────────
# GTEx distribution boxplot with individual athlete/control points overlaid.
plot_gene_vs_gtex <- function(gene_id, athlete_tpm, gtex_tpm,
                               athlete_meta,
                               gtex_tissue = "Muscle - Skeletal") {
  gtex_df <- data.frame(tpm = gtex_tpm[gene_id, ], group = gtex_tissue)
  ath_df  <- data.frame(
    tpm       = athlete_tpm[gene_id, ],
    group     = "WarburgTx Athletes",
    condition = athlete_meta$condition[match(colnames(athlete_tpm), athlete_meta$sample_id)]
  )

  ggplot(gtex_df, aes(x = group, y = log2(tpm + 1))) +
    geom_boxplot(fill = "grey85", outlier.shape = NA) +
    geom_jitter(data = ath_df, aes(colour = condition), width = 0.15, size = 3) +
    scale_colour_manual(values = c(athlete = "#D6604D", control = "#4393C3")) +
    labs(x = NULL, y = "log2(TPM + 1)", title = gene_id) +
    theme_minimal(base_size = 12)
}

# ── plot_gsea_bubble ───────────────────────────────────────────────────────────
# gsea_result: fgsea result data.table
plot_gsea_bubble <- function(gsea_result, n_top = 20, title = "GSEA Results") {
  df <- as.data.frame(gsea_result) |>
    dplyr::filter(!is.na(padj)) |>
    dplyr::mutate(
      direction      = dplyr::if_else(NES > 0, "Enriched in athletes", "Depleted in athletes"),
      neg_log10_padj = -log10(padj),
      pathway_label  = str_wrap(gsub("HALLMARK_|REACTOME_|GOBP_", "", pathway), 45)
    ) |>
    dplyr::slice_min(padj, n = n_top, with_ties = FALSE) |>
    dplyr::arrange(NES)

  ggplot(df, aes(x = NES, y = reorder(pathway_label, NES),
                 size = neg_log10_padj, colour = direction)) +
    geom_point() +
    geom_vline(xintercept = 0, linetype = "dashed", colour = "grey40") +
    scale_colour_manual(values = c("Enriched in athletes" = "#D6604D",
                                   "Depleted in athletes"  = "#4393C3")) +
    scale_size_continuous(name = "-log10(adj. p)", range = c(3, 10)) +
    labs(x = "Normalised enrichment score (NES)", y = NULL,
         title = title, colour = NULL) +
    theme_minimal(base_size = 12) +
    theme(legend.position = "right")
}
