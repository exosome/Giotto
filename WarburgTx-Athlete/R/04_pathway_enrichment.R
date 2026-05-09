# Over-representation analysis: GO (BP/MF/CC), KEGG, Reactome.
# Tests up-regulated and down-regulated gene lists separately against the full
# tested gene universe.
#
# Input:  data/processed/deseq2_results.rds
# Output: data/processed/enrichment_results.rds
#         results/tables/supplementary/enrichment_*.tsv
#         results/figures/main/enrich_go_bp_dotplot.*
#         results/figures/main/enrich_kegg_barplot.*
#         results/figures/main/enrich_reactome_dotplot.*
#         results/figures/supplementary/enrich_go_bp_network.*

library(here)
library(clusterProfiler)
library(ReactomePA)
library(enrichplot)
library(org.Hs.eg.db)
library(AnnotationDbi)
library(dplyr)
library(readr)
source(here("R", "08_visualisations.R"))

dir.create(here("results", "tables", "supplementary"), recursive = TRUE, showWarnings = FALSE)

# ── Load DE results ────────────────────────────────────────────────────────────
res_df <- readRDS(here("data", "processed", "deseq2_results.rds"))

# Strip Ensembl version suffix (e.g. ENSG00000123456.3 → ENSG00000123456)
res_df$gene_id_clean <- sub("\\..*", "", res_df$gene_id)

# ── ID mapping: ENSEMBL → ENTREZID + SYMBOL ────────────────────────────────────
gene_map <- bitr(res_df$gene_id_clean,
                 fromType = "ENSEMBL",
                 toType   = c("ENTREZID", "SYMBOL"),
                 OrgDb    = org.Hs.eg.db)

res_ann <- left_join(res_df, gene_map, by = c("gene_id_clean" = "ENSEMBL"))

universe_entrez <- unique(gene_map$ENTREZID)

# ── Gene lists by direction ────────────────────────────────────────────────────
sig_up   <- res_ann |> filter(significance == "up")   |> pull(ENTREZID) |> na.omit() |> unique()
sig_down <- res_ann |> filter(significance == "down") |> pull(ENTREZID) |> na.omit() |> unique()
sig_all  <- res_ann |> filter(significance %in% c("up","down")) |> pull(ENTREZID) |> na.omit() |> unique()

message(sprintf("ORA: %d up, %d down, %d total significant genes mapped to Entrez IDs",
                length(sig_up), length(sig_down), length(sig_all)))

# ── GO over-representation ─────────────────────────────────────────────────────
run_go <- function(genes, ont) {
  enrichGO(gene          = genes,
           universe      = universe_entrez,
           OrgDb         = org.Hs.eg.db,
           ont           = ont,
           pAdjustMethod = "BH",
           pvalueCutoff  = 0.05,
           qvalueCutoff  = 0.2,
           readable      = TRUE)
}

go_bp_up   <- run_go(sig_up,   "BP")
go_bp_down <- run_go(sig_down, "BP")
go_mf      <- run_go(sig_all,  "MF")
go_cc      <- run_go(sig_all,  "CC")

# ── KEGG ───────────────────────────────────────────────────────────────────────
kegg_up <- enrichKEGG(gene          = sig_up,
                      universe      = universe_entrez,
                      organism      = "hsa",
                      pAdjustMethod = "BH",
                      pvalueCutoff  = 0.05)

# ── Reactome ───────────────────────────────────────────────────────────────────
reactome_up <- enrichPathway(gene          = sig_up,
                              universe      = universe_entrez,
                              organism      = "human",
                              pAdjustMethod = "BH",
                              pvalueCutoff  = 0.05,
                              readable      = TRUE)

# ── Save results ───────────────────────────────────────────────────────────────
enrich_list <- list(
  go_bp_up    = go_bp_up,
  go_bp_down  = go_bp_down,
  go_mf       = go_mf,
  go_cc       = go_cc,
  kegg_up     = kegg_up,
  reactome_up = reactome_up
)
saveRDS(enrich_list, here("data", "processed", "enrichment_results.rds"))

for (nm in names(enrich_list)) {
  obj <- enrich_list[[nm]]
  if (!is.null(obj) && nrow(obj) > 0) {
    write_tsv(as.data.frame(obj),
              here("results", "tables", "supplementary",
                   paste0("enrichment_", nm, ".tsv")))
  }
}

# ── Figures ────────────────────────────────────────────────────────────────────
if (!is.null(go_bp_up) && nrow(go_bp_up) > 0) {
  p_go <- dotplot(go_bp_up, showCategory = 20,
                  title = "GO Biological Process (up-regulated in athletes)")
  save_plot(p_go, "enrich_go_bp_dotplot")

  lfc_vec <- setNames(res_ann$log2FoldChange, res_ann$SYMBOL)
  p_net   <- cnetplot(go_bp_up, showCategory = 10, foldChange = lfc_vec)
  save_plot(p_net, "enrich_go_bp_network", subfolder = "supplementary",
            width = 14, height = 12)
}

if (!is.null(kegg_up) && nrow(kegg_up) > 0) {
  p_kegg <- barplot(kegg_up, showCategory = 15,
                    title = "KEGG Pathways (up-regulated in athletes)")
  save_plot(p_kegg, "enrich_kegg_barplot")
}

if (!is.null(reactome_up) && nrow(reactome_up) > 0) {
  p_react <- dotplot(reactome_up, showCategory = 15,
                     title = "Reactome Pathways (up-regulated in athletes)")
  save_plot(p_react, "enrich_reactome_dotplot")
}

message("Pathway enrichment complete. Next step: Rscript R/05_gsea_msigdb.R")
