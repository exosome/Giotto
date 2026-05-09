# Import Salmon quantification output and build a gene-level SummarizedExperiment.
# Handles FASTQ-derived (nf-core) and BAM-derived (bam_to_salmon.sh) Salmon outputs.
#
# Input:  data/processed/counts/salmon/*/quant.sf
#         data/sample_metadata.csv
# Output: data/processed/counts/se_gene_counts.rds

library(here)
library(tximeta)
library(SummarizedExperiment)
library(dplyr)
library(readr)

# ── Paths ──────────────────────────────────────────────────────────────────────
meta_path  <- here("data", "sample_metadata.csv")
salmon_dir <- here("data", "processed", "counts", "salmon")
out_dir    <- here("data", "processed", "counts")
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# ── Sample metadata ────────────────────────────────────────────────────────────
meta <- read_csv(meta_path, show_col_types = FALSE)

meta <- meta |>
  mutate(
    files = file.path(salmon_dir, sample_id, "quant.sf"),
    names = sample_id
  )

missing <- meta$files[!file.exists(meta$files)]
if (length(missing) > 0) {
  stop(
    "Missing Salmon output files:\n", paste(missing, collapse = "\n"),
    "\n\nRun pipeline/run_pipeline.sh or pipeline/bam_to_salmon.sh first."
  )
}

# ── Import with tximeta ────────────────────────────────────────────────────────
# tximeta resolves transcript-to-gene mapping automatically from the Salmon index
# linkedTxome cache. On first run it downloads GENCODE annotation automatically.
se_tx <- tximeta(
  coldata     = meta,
  type        = "salmon",
  dropInfReps = TRUE   # discard inferential replicates to save memory
)

# Collapse transcript-level estimates to gene-level
se <- summarizeToGene(se_tx)

# ── Attach full sample metadata ────────────────────────────────────────────────
stopifnot(all(colnames(se) == meta$sample_id))
colData(se) <- DataFrame(meta)
rownames(colData(se)) <- meta$sample_id

# Set condition as factor with "control" as the reference level
colData(se)$condition <- factor(colData(se)$condition,
                                levels = c("control", "athlete"))

# ── Save ───────────────────────────────────────────────────────────────────────
out_path <- file.path(out_dir, "se_gene_counts.rds")
saveRDS(se, out_path)

message("Saved: ", out_path)
message("Dimensions: ", nrow(se), " genes x ", ncol(se), " samples")
message("Assays: ", paste(assayNames(se), collapse = ", "))
message("Next step: Rscript R/02_qc_and_filter.R")
