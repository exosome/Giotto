#!/usr/bin/env bash
#
# Run Salmon in alignment-based mode on pre-existing BAM files.
# Use this instead of nf-core/rnaseq when you have aligned BAMs and want to
# skip STAR re-alignment.
#
# Requirements:
#   - salmon installed (conda install -c bioconda salmon, or brew install salmon)
#   - GENCODE v44 transcriptome FASTA — set TRANSCRIPT_FA below
#   - tx2gene mapping file — set TX2GENE below
#   - BAMs indexed (.bam.bai alongside each .bam)
#
# Usage: bash bam_to_salmon.sh

set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BAM_DIR="$SCRIPT_DIR/../data/raw/bam"
OUT_DIR="$SCRIPT_DIR/../data/processed/counts/salmon"

# ── Edit these paths to match your reference files ─────────────────────────────
TRANSCRIPT_FA="/path/to/gencode.v44.transcripts.fa.gz"
TX2GENE="/path/to/gencode.v44.tx2gene.tsv"
STRANDEDNESS="A"   # A = auto-detect; ISF = stranded forward; ISR = stranded reverse
THREADS=8
# ───────────────────────────────────────────────────────────────────────────────

mkdir -p "$OUT_DIR"

echo "BAM → Salmon quantification"
echo "BAM directory: $BAM_DIR"
echo "Output:        $OUT_DIR"
echo ""

for bam in "$BAM_DIR"/*.bam; do
  [[ -f "$bam" ]] || { echo "No BAM files found in $BAM_DIR"; exit 1; }

  sample=$(basename "$bam" .bam)
  out="$OUT_DIR/$sample"

  if [[ -f "$out/quant.sf" ]]; then
    echo "Skipping $sample (quant.sf already exists)"
    continue
  fi

  echo "Quantifying: $sample"
  salmon quant \
    --alignments     "$bam" \
    --targets        "$TRANSCRIPT_FA" \
    --geneMap        "$TX2GENE" \
    --libType        "$STRANDEDNESS" \
    --threads        $THREADS \
    --validateMappings \
    --output         "$out"

  echo "  Done → $out/quant.sf"
done

echo ""
echo "All samples quantified."
echo "Next step: Rscript R/01_load_counts.R"
