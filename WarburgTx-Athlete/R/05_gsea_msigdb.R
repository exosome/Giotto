# Gene set enrichment analysis (GSEA) using fgsea + MSigDB gene sets.
# Ranking metric: DESeq2 Wald statistic (signed, captures both LFC and significance).
# Collections: Hallmark (H), Reactome (C2:CP), ImmuneSigDB (C7).
#
# Input:  data/processed/deseq2_results.rds
# Output: data/processed/gsea_results.rds
#         results/tables/main/gsea_hallmark.tsv
#         results/tables/supplementary/gsea_c2_reactome.tsv
#         results/figures/main/gsea_hallmark_bubble.*
#         results/figures/supplementary/gsea_enrichmentplot_*.pdf

library(here)
library(fgsea)
library(msigdbr)
library(clusterProfiler)
library(org.Hs.eg.db)
library(enrichplot)
library(dplyr)
library(readr)
source(here("R", "08_visualisations.R"))

# ── Load DE results ────────────────────────────────────────────────────────────
res_df <- readRDS(here("data", "processed", "deseq2_results.rds"))
res_df$gene_id_clean <- sub("\\..*", "", res_df$gene_id)

gene_map <- bitr(res_df$gene_id_clean,
                 fromType = "ENSEMBL",
                 toType   = "SYMBOL",
                 OrgDb    = org.Hs.eg.db)

res_df <- left_join(res_df, gene_map, by = c("gene_id_clean" = "ENSEMBL"))

# ── Ranked gene list (Wald statistic) ─────────────────────────────────────────
ranked <- res_df |>
  filter(!is.na(stat), !is.na(SYMBOL)) |>
  group_by(SYMBOL) |>
  slice_max(abs(stat), n = 1) |>   # one row per gene if duplicates
  ungroup() |>
  arrange(desc(stat))

ranked_vec <- setNames(ranked$stat, ranked$SYMBOL)

message(sprintf("Ranked gene list: %d genes (range: %.2f to %.2f)",
                length(ranked_vec), min(ranked_vec), max(ranked_vec)))

# ── MSigDB gene sets ───────────────────────────────────────────────────────────
to_list <- function(db) split(db$gene_symbol, db$gs_name)

h_sets  <- msigdbr(species = "Homo sapiens", category = "H")
c2_sets <- msigdbr(species = "Homo sapiens", category = "C2", subcategory = "CP:REACTOME")
c7_sets <- msigdbr(species = "Homo sapiens", category = "C7", subcategory = "IMMUNESIGDB")

# ── fgsea (multilevel for accurate small-n p-values) ──────────────────────────
set.seed(42)
message("Running fgsea — Hallmark...")
gsea_h  <- fgseaMultilevel(pathways = to_list(h_sets),  stats = ranked_vec,
                            minSize = 15, maxSize = 500)
message("Running fgsea — C2 Reactome...")
gsea_c2 <- fgseaMultilevel(pathways = to_list(c2_sets), stats = ranked_vec,
                            minSize = 15, maxSize = 500)
message("Running fgsea — C7 ImmuneSigDB...")
gsea_c7 <- fgseaMultilevel(pathways = to_list(c7_sets), stats = ranked_vec,
                            minSize = 15, maxSize = 500)

# ── Collapse redundant Hallmark pathways ──────────────────────────────────────
gsea_h_sig <- gsea_h[padj < 0.25]
if (nrow(gsea_h_sig) > 1) {
  collapsed    <- collapsePathways(gsea_h_sig, to_list(h_sets), ranked_vec)
  gsea_h_main  <- gsea_h[pathway %in% collapsed$mainPathways]
} else {
  gsea_h_main  <- gsea_h_sig
}

# ── Save ───────────────────────────────────────────────────────────────────────
saveRDS(list(gsea_h = gsea_h, gsea_c2 = gsea_c2, gsea_c7 = gsea_c7),
        here("data", "processed", "gsea_results.rds"))

write_tsv(as.data.frame(gsea_h[order(padj)]),
          here("results", "tables", "main", "gsea_hallmark.tsv"))
write_tsv(as.data.frame(gsea_c2[order(padj)]),
          here("results", "tables", "supplementary", "gsea_c2_reactome.tsv"))

# ── Hallmark bubble plot ───────────────────────────────────────────────────────
p_gsea <- plot_gsea_bubble(gsea_h, n_top = 25, title = "GSEA — MSigDB Hallmark")
save_plot(p_gsea, "gsea_hallmark_bubble", width = 12, height = 10)

# ── Enrichment plots for top 3 pathways (leading edge visualisation) ──────────
top3 <- gsea_h[order(padj)][seq_len(min(3, nrow(gsea_h)))]$pathway
h_list <- to_list(h_sets)

for (pw in top3) {
  safe_name <- gsub("[^A-Za-z0-9_]", "_", pw)
  pdf(here("results", "figures", "supplementary",
           paste0("gsea_enrichmentplot_", safe_name, ".pdf")),
      width = 10, height = 5)
  p <- plotEnrichment(h_list[[pw]], ranked_vec) + labs(title = pw)
  print(p)
  dev.off()
}

message("GSEA complete. Next step: Rscript R/06_gtex_comparison.R")
