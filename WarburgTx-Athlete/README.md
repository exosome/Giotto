# WarburgTx-Athlete RNA-seq Pipeline

End-to-end bulk RNA-seq analysis comparing elite athletes to controls.

## Overview

| Layer | Tool | Input | Output |
|---|---|---|---|
| 1 — Upstream | nf-core/rnaseq 3.14.0 | FASTQs or BAMs | Salmon `quant.sf` per sample |
| 2 — Downstream | R / Bioconductor | `quant.sf` files | DE results, enrichment, HTML reports |

**Comparisons:** Athletes vs controls (DESeq2)  
**Public benchmarks:** GTEx v10 muscle/blood, GEO exercise datasets, MSigDB Hallmark gene sets

## Repository Structure

```
WarburgTx-Athlete/
├── pipeline/          # nf-core config, samplesheets, run scripts
├── R/                 # Modular R analysis scripts (run in order: 00 → 08)
├── report/            # RMarkdown report templates
├── data/
│   ├── raw/fastq/     # Symlinks to FASTQs (not tracked in git)
│   ├── raw/bam/       # Symlinks to BAMs (not tracked in git)
│   └── processed/     # Pipeline outputs (not tracked in git)
└── results/           # Figures, tables, HTML reports (regenerated)
```

## Prerequisites

| Tool | Version | Notes |
|---|---|---|
| Nextflow | ≥ 24.04 | `curl -s https://get.nextflow.io \| bash` |
| Docker Desktop | ≥ 4.x | Required for nf-core on macOS (Singularity not supported on macOS) |
| R | ≥ 4.4.0 | Bioconductor 3.19 |
| renv | ≥ 1.0.7 | Package lockfile reproducibility |

## Setup

### 1. Clone the repository
```bash
git clone git@github.com:exosome/WarburgTx-Athlete.git
cd WarburgTx-Athlete
```

### 2. Restore R environment
```bash
Rscript -e "renv::restore()"
```

### 3. Place your data
See `data/raw/fastq/README.md` and `data/raw/bam/README.md` for instructions on symlinking your files.

### 4. Edit sample metadata
Fill in `data/sample_metadata.csv` with your actual sample IDs, conditions, sex, age, tissue, and batch.

### 5. Populate samplesheets
Edit `pipeline/samplesheet_fastq.csv` or `pipeline/samplesheet_bam.csv` to match your file paths.

### 6. Run Layer 1 — nf-core/rnaseq
```bash
# On macOS with Docker Desktop (give Docker ≥24 GB RAM, ≥6 CPUs):
cd pipeline
bash run_pipeline.sh fastq   # or: bash run_pipeline.sh bam

# BAM-only path (skip re-alignment, use existing BAMs):
bash bam_to_salmon.sh
```

> **Runtime estimate (MacBook Pro i9, 10 samples ~50M reads):** ~10–16 hours.  
> **Cloud option:** Seqera Platform + AWS Batch — ~2–4 hours, ~$10–30.

### 7. Run R analysis — Layer 2
```bash
Rscript R/01_load_counts.R
Rscript R/02_qc_and_filter.R
Rscript R/03_deseq2_de.R
Rscript R/04_pathway_enrichment.R
Rscript R/05_gsea_msigdb.R
Rscript R/06_gtex_comparison.R   # downloads ~3 GB GTEx file on first run
Rscript R/07_geo_comparison.R
```

### 8. Render reports
```bash
# QC report — render after Layer 1 completes
Rscript -e "rmarkdown::render('report/01_qc_report.Rmd', output_dir='results/report/')"

# Biology report — render after all R scripts complete
Rscript -e "rmarkdown::render('report/02_biology_report.Rmd', output_dir='results/report/')"
```

## Output Structure

```
results/
├── figures/
│   ├── main/           # PDF + SVG + PNG 300 DPI — for journal submission
│   ├── supplementary/  # PDF + SVG + PNG 300 DPI — for supplementary materials
│   └── presentations/  # Wide PNG 300 DPI, larger fonts — for talks and posters
├── tables/
│   ├── main/           # Key tables (TSV + Excel)
│   └── supplementary/  # Full result tables (TSV)
└── report/
    ├── 01_qc_report.html       # Technical QC — share with bioinformaticians
    └── 02_biology_report.html  # Biology results — share with PI and collaborators
```

## Computational Notes

- **MacBook Pro 2019 i9:** Use Docker Desktop profile (`-profile docker`). Assign Docker ≥24 GB RAM and ≥6 CPUs in Docker Desktop settings.
- **HPC cluster:** Use `-profile hpc` (Singularity + SLURM).
- **Cloud (recommended for speed):** Use Seqera Platform (seqera.io) with AWS Batch. A 10-sample run takes ~2–4 hours and costs ~$10–30.

## Contact

WarburgTx Bioinformatics
