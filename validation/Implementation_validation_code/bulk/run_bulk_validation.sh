#!/usr/bin/env bash
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$SCRIPT_DIR/../../.." && pwd)"
BENCH_DIR="${COTRA_WORK:-$ROOT/benchmark}"
set -euo pipefail

#

RAW_COUNTS="$ROOT/data/bulkRNA/raw_gene_counts.tsv"
: "${COTRA_DESEQ2:?Set COTRA_DESEQ2 to a fresh export path}"
: "${COTRA_EDGER:?Set COTRA_EDGER to a fresh export path}"

OUTDIR="$BENCH_DIR/validation_bulk_implementation"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export MKL_DYNAMIC=FALSE
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

Rscript --vanilla "$SCRIPT_DIR/validate_bulk_concordance.R" \
  --input "$RAW_COUNTS" \
  --cotra-deseq2 "$COTRA_DESEQ2" \
  --cotra-edger "$COTRA_EDGER" \
  --reference WT \
  --comparison rd10 \
  --reference-regex '^WT' \
  --comparison-regex '^rd10' \
  --padj 0.05 \
  --lfc 1 \
  --repeats 5 \
  --outdir "$OUTDIR"
