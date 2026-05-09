# Download and compare against published exercise/athlete RNA-seq datasets from GEO.
# Applies limma batch correction for visualisation only — no formal cross-dataset DE.
#
# Input:  data/processed/counts/se_filtered.rds
#         data/processed/deseq2_results.rds
#         GEO accessions (auto-downloaded and cached)
# Output: data/processed/geo_comparison.rds
#         results/figures/main/geo_combined_pca.*

library(here)
library(GEOquery)
library(limma)
library(edgeR)
library(clusterProfiler)
library(org.Hs.eg.db)
library(SummarizedExperiment)
library(dplyr)
library(tibble)
library(readr)
library(ggplot2)
library(ggrepel)
source(here("R", "08_visualisations.R"))

geo_cache <- here("data", "processed", "geo")
dir.create(geo_cache, recursive = TRUE, showWarnings = FALSE)

# ── Target GEO datasets ────────────────────────────────────────────────────────
# Verify availability and data format before running.
# Replace with the most relevant accessions for your tissue and comparison.
target_geos <- c(
  "GSE120862",   # Skeletal muscle RNA-seq, endurance athletes vs sedentary
  "GSE58608"     # Exercise-induced gene expression, human skeletal muscle
)

# ── Load athlete data ──────────────────────────────────────────────────────────
se           <- readRDS(here("data", "processed", "counts", "se_filtered.rds"))
athlete_tpm  <- assay(se, "abundance")
rownames(athlete_tpm) <- sub("\\..*", "", rownames(athlete_tpm))
athlete_meta <- as.data.frame(colData(se))

# ── Download and normalise each GEO dataset ────────────────────────────────────
process_geo <- function(accession, cache_dir) {
  out_path <- file.path(cache_dir, paste0(accession, "_processed.rds"))
  if (file.exists(out_path)) {
    message("Loading cached GEO data: ", accession)
    return(readRDS(out_path))
  }

  message("Downloading GEO dataset: ", accession)
  gse   <- getGEO(accession, GSEMatrix = TRUE, getGPL = FALSE, destdir = cache_dir)
  eset  <- gse[[1]]
  expr  <- exprs(eset)
  pheno <- pData(eset)

  # Map row identifiers to Ensembl IDs
  feat_ids <- rownames(expr)
  if (any(grepl("^ENSG", feat_ids))) {
    ens_ids <- sub("\\..*", "", feat_ids)
  } else {
    mapped  <- bitr(feat_ids, fromType = "SYMBOL", toType = "ENSEMBL",
                    OrgDb = org.Hs.eg.db)
    ens_ids <- mapped$ENSEMBL[match(feat_ids, mapped$SYMBOL)]
  }

  rownames(expr) <- ens_ids
  expr <- expr[!is.na(rownames(expr)), ]
  expr <- expr[!duplicated(rownames(expr)), ]

  # Normalise to log-scale if not already
  if (min(expr, na.rm = TRUE) >= 0 && max(expr, na.rm = TRUE) > 100) {
    expr <- log2(expr + 1)
  }

  result <- list(expr = expr, pheno = pheno, accession = accession)
  saveRDS(result, out_path)
  result
}

geo_data <- lapply(target_geos, process_geo, cache_dir = geo_cache)
names(geo_data) <- target_geos

# ── Common genes ───────────────────────────────────────────────────────────────
all_gene_sets <- c(list(athlete = rownames(athlete_tpm)),
                   lapply(geo_data, function(x) rownames(x$expr)))
common_genes  <- Reduce(intersect, all_gene_sets)
message(sprintf("Common genes across all datasets: %d", length(common_genes)))

# ── Build combined log-expression matrix ───────────────────────────────────────
athlete_log   <- log2(athlete_tpm[common_genes, ] + 1)
geo_log_list  <- lapply(geo_data, function(x) x$expr[common_genes, ])

combined_log  <- do.call(cbind, c(list(athlete_log), geo_log_list))
batch_labels  <- c(
  rep("WarburgTx",      ncol(athlete_log)),
  rep(target_geos[1],   ncol(geo_log_list[[1]])),
  rep(target_geos[2],   ncol(geo_log_list[[2]]))
)

# ── Batch correction for visualisation (limma) ─────────────────────────────────
combined_corrected <- removeBatchEffect(combined_log, batch = batch_labels)

# ── Combined PCA ───────────────────────────────────────────────────────────────
pca_res  <- prcomp(t(combined_corrected), scale. = FALSE)
pct_var  <- round(100 * summary(pca_res)$importance[2, 1:2], 1)

pca_df   <- as.data.frame(pca_res$x[, 1:2]) |>
  rownames_to_column("sample") |>
  mutate(dataset = batch_labels)

p_pca_geo <- ggplot(pca_df, aes(x = PC1, y = PC2, colour = dataset)) +
  geom_point(size = 3, alpha = 0.8) +
  labs(x       = paste0("PC1 (", pct_var[1], "%)"),
       y       = paste0("PC2 (", pct_var[2], "%)"),
       title   = "Combined PCA: WarburgTx Athletes + GEO datasets",
       caption = "Batch-corrected via limma::removeBatchEffect — for visualisation only") +
  theme_minimal(base_size = 13)

save_plot(p_pca_geo, "geo_combined_pca", width = 10, height = 8)

# ── Save ───────────────────────────────────────────────────────────────────────
saveRDS(list(combined_corrected = combined_corrected,
             batch_labels       = batch_labels,
             common_genes       = common_genes),
        here("data", "processed", "geo_comparison.rds"))

message("GEO comparison complete.")
message("Next steps: render report/01_qc_report.Rmd and report/02_biology_report.Rmd")
