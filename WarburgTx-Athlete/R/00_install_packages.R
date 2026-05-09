# Install all required packages for the WarburgTx-Athlete RNA-seq pipeline.
# Run this script once in a fresh R environment, then run renv::snapshot() to lock.
# Targets: Bioconductor 3.19 / R 4.4.x

# ── CRAN packages ─────────────────────────────────────────────────────────────
cran_packages <- c(
  "tidyverse",    # 2.0.0
  "ggplot2",      # 3.5.1
  "ggrepel",      # 0.9.5
  "pheatmap",     # 1.0.12
  "RColorBrewer", # 1.1-3
  "patchwork",    # 1.2.0
  "scales",       # 1.3.0
  "openxlsx",     # 4.2.7 — Excel export for tables
  "here",         # 1.0.1
  "renv",         # 1.0.7
  "httr",         # 1.4.7 — for GTEx download
  "readr",        # 2.1.5
  "dplyr",        # 1.1.4
  "tibble",       # 3.2.1
  "stringr",      # 1.5.1
  "rmarkdown",    # 2.27
  "knitr",        # 1.47
  "kableExtra",   # 1.4.0
  "DT"            # 0.33 — interactive tables in HTML reports
)

install.packages(cran_packages, repos = "https://cloud.r-project.org")

# ── Bioconductor packages ──────────────────────────────────────────────────────
if (!requireNamespace("BiocManager", quietly = TRUE))
  install.packages("BiocManager")

BiocManager::install(version = "3.19")

bioc_packages <- c(
  "DESeq2",               # 1.44.x — differential expression
  "apeglm",               # 1.26.x — LFC shrinkage
  "tximeta",              # 1.22.x — Salmon import with automatic provenance
  "tximport",             # 1.32.x — fallback importer
  "SummarizedExperiment", # 1.34.x
  "BiocParallel",         # 1.38.x — parallel processing
  "edgeR",                # 4.2.x  — gene filtering and normalisation
  "limma",                # 3.60.x — batch correction for visualisation
  "clusterProfiler",      # 4.12.x — GO and KEGG over-representation analysis
  "enrichplot",           # 1.24.x — enrichment visualisation
  "DOSE",                 # 3.30.x — disease ontology
  "ReactomePA",           # 1.48.x — Reactome pathway enrichment
  "fgsea",                # 1.30.x — fast gene set enrichment analysis
  "msigdbr",              # 7.5.1  — MSigDB gene sets in R
  "org.Hs.eg.db",         # 3.19.x — human gene annotation
  "AnnotationDbi",        # 1.66.x — ID mapping utilities
  "GEOquery",             # 2.72.x — GEO dataset download
  "vsn"                   # 3.72.x — variance stabilising normalisation
)

BiocManager::install(bioc_packages)

# ── Lock environment with renv ─────────────────────────────────────────────────
# After installing, lock the environment so others can reproduce exactly:
# renv::snapshot()
message("\nAll packages installed. Run renv::snapshot() to lock the environment.")
