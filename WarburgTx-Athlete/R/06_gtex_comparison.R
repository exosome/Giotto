# Compare athlete expression to GTEx v10 reference tissues.
# Downloads GTEx TPM GCT file on first run (~3 GB); cached to data/processed/gtex/.
# Tissues: Muscle-Skeletal, Whole Blood, Heart-Left Ventricle.
#
# Input:  data/processed/counts/se_filtered.rds
#         data/processed/deseq2_results.rds
#         GTEx v10 GCT + sample attributes (auto-downloaded)
# Output: data/processed/gtex_comparison.rds
#         results/figures/main/gtex_muscle_top_de_genes.*

library(here)
library(dplyr)
library(readr)
library(tibble)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(SummarizedExperiment)
source(here("R", "08_visualisations.R"))

# ── GTEx file paths and download URLs ─────────────────────────────────────────
gtex_dir <- here("data", "processed", "gtex")
dir.create(gtex_dir, recursive = TRUE, showWarnings = FALSE)

gtex_tpm_gz  <- file.path(gtex_dir, "GTEx_Analysis_v10_RSEMv1.3.3_gene_tpm.gct.gz")
gtex_attr_f  <- file.path(gtex_dir, "GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt")

gtex_tpm_url  <- "https://storage.googleapis.com/gtex_analysis_v10/rna_seq_data/GTEx_Analysis_v10_RSEMv1.3.3_gene_tpm.gct.gz"
gtex_attr_url <- "https://storage.googleapis.com/gtex_analysis_v10/annotations/GTEx_Analysis_v10_Annotations_SampleAttributesDS.txt"

if (!file.exists(gtex_tpm_gz)) {
  message("Downloading GTEx v10 TPM matrix (~3 GB) — this will take several minutes...")
  download.file(gtex_tpm_url,  gtex_tpm_gz, method = "wget", extra = "--continue -q")
}
if (!file.exists(gtex_attr_f)) {
  message("Downloading GTEx v10 sample attributes...")
  download.file(gtex_attr_url, gtex_attr_f, method = "curl", quiet = TRUE)
}

# ── Read GTEx GCT ──────────────────────────────────────────────────────────────
read_gct <- function(path) {
  message("Reading GTEx GCT (large file, may take a few minutes)...")
  df  <- read_tsv(path, skip = 2, show_col_types = FALSE, progress = FALSE)
  mat <- as.matrix(df[, -(1:2)])
  rownames(mat) <- sub("\\..*", "", df$Name)   # strip Ensembl version suffix
  mat
}

gtex_mat  <- read_gct(gtex_tpm_gz)
gtex_meta <- read_tsv(gtex_attr_f, show_col_types = FALSE)

# ── Filter to tissues of interest ─────────────────────────────────────────────
target_tissues <- c("Muscle - Skeletal", "Whole Blood", "Heart - Left Ventricle")

tissue_samples <- gtex_meta |>
  filter(SMTSD %in% target_tissues) |>
  select(SAMPID, SMTSD) |>
  filter(SAMPID %in% colnames(gtex_mat))

# ── Load athlete TPMs ──────────────────────────────────────────────────────────
se <- readRDS(here("data", "processed", "counts", "se_filtered.rds"))
athlete_tpm <- assay(se, "abundance")
rownames(athlete_tpm) <- sub("\\..*", "", rownames(athlete_tpm))
athlete_meta <- as.data.frame(colData(se))

# ── Common gene universe ───────────────────────────────────────────────────────
common_genes <- intersect(rownames(athlete_tpm), rownames(gtex_mat))
message(sprintf("Common genes between athletes and GTEx: %d", length(common_genes)))

# ── Per-tissue summary statistics ─────────────────────────────────────────────
compute_tissue_stats <- function(tissue_name) {
  sids <- tissue_samples$SAMPID[tissue_samples$SMTSD == tissue_name]
  sids <- intersect(sids, colnames(gtex_mat))
  sub_mat <- gtex_mat[common_genes, sids]
  list(median = apply(sub_mat, 1, median),
       n      = length(sids))
}

tissue_stats <- lapply(setNames(target_tissues, target_tissues), compute_tissue_stats)
message("GTEx tissue sizes: ", paste(
  mapply(function(n, t) paste0(t, " n=", n),
         sapply(tissue_stats, `[[`, "n"), target_tissues),
  collapse = "; "))

# ── Top DE genes vs GTEx Muscle-Skeletal boxplot ───────────────────────────────
res_df <- readRDS(here("data", "processed", "deseq2_results.rds"))
res_df$gene_id_clean <- sub("\\..*", "", res_df$gene_id)

top_de_genes <- res_df |>
  filter(significance %in% c("up", "down")) |>
  slice_min(padj, n = 30, with_ties = FALSE) |>
  pull(gene_id_clean)
top_de_genes <- intersect(top_de_genes, common_genes)[1:min(12, length(top_de_genes))]

muscle_sids <- tissue_samples$SAMPID[tissue_samples$SMTSD == "Muscle - Skeletal"]
muscle_mat  <- gtex_mat[top_de_genes, intersect(muscle_sids, colnames(gtex_mat))]

gtex_long <- muscle_mat |>
  as.data.frame() |>
  rownames_to_column("gene_id") |>
  pivot_longer(-gene_id, names_to = "gtex_sample", values_to = "tpm")

athlete_long <- athlete_tpm[top_de_genes, , drop = FALSE] |>
  as.data.frame() |>
  rownames_to_column("gene_id") |>
  pivot_longer(-gene_id, names_to = "sample_id", values_to = "tpm") |>
  left_join(athlete_meta[, c("sample_id", "condition")], by = "sample_id")

p_gtex <- ggplot(gtex_long, aes(x = gene_id, y = log2(tpm + 1))) +
  geom_boxplot(fill = "grey85", outlier.shape = NA, width = 0.6) +
  geom_jitter(data = athlete_long, aes(colour = condition),
              width = 0.15, size = 2.5) +
  scale_colour_manual(values = c(control = "#4393C3", athlete = "#D6604D")) +
  coord_flip() +
  labs(x     = NULL,
       y     = "log2(TPM + 1)",
       title = "Athletes vs GTEx Muscle-Skeletal — top DE genes",
       caption = paste0("GTEx v10 Muscle-Skeletal n=", tissue_stats[["Muscle - Skeletal"]]$n)) +
  theme_minimal(base_size = 12)

save_plot(p_gtex, "gtex_muscle_top_de_genes", width = 12, height = 8)

# ── Save ───────────────────────────────────────────────────────────────────────
saveRDS(list(tissue_stats  = tissue_stats,
             athlete_tpm   = athlete_tpm[common_genes, ],
             common_genes  = common_genes),
        here("data", "processed", "gtex_comparison.rds"))

message("GTEx comparison complete. Next step: Rscript R/07_geo_comparison.R")
