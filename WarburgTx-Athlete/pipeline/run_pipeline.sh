#!/usr/bin/env bash
#
# Run nf-core/rnaseq 3.14.0
# Usage: bash run_pipeline.sh [fastq|bam] [extra nextflow args]
#
# Examples:
#   bash run_pipeline.sh fastq                     # macOS Docker (default)
#   bash run_pipeline.sh fastq -profile hpc        # HPC SLURM + Singularity
#   bash run_pipeline.sh fastq -profile cloud      # AWS Batch
#
# macOS requirements:
#   - Docker Desktop running with ≥24 GB RAM and ≥6 CPUs assigned
#   - Nextflow installed: curl -s https://get.nextflow.io | bash

set -euo pipefail

MODE=${1:-fastq}
EXTRA_ARGS="${@:2}"
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

case "$MODE" in
  fastq) SHEET="$SCRIPT_DIR/samplesheet_fastq.csv" ;;
  bam)   SHEET="$SCRIPT_DIR/samplesheet_bam.csv"   ;;
  *)     echo "Usage: $0 [fastq|bam] [extra nextflow args]"; exit 1 ;;
esac

echo "==========================================="
echo " WarburgTx-Athlete — nf-core/rnaseq 3.14.0"
echo " Mode:        $MODE"
echo " Samplesheet: $SHEET"
echo "==========================================="

nextflow run nf-core/rnaseq \
  -r 3.14.0 \
  -profile docker \
  -c "$SCRIPT_DIR/nextflow.config" \
  --input "$SHEET" \
  --outdir "$SCRIPT_DIR/../data/processed/counts" \
  -resume \
  $EXTRA_ARGS

echo ""
echo "Pipeline complete."
echo "Salmon outputs: data/processed/counts/salmon/"
echo "Next step:      Rscript R/01_load_counts.R"
