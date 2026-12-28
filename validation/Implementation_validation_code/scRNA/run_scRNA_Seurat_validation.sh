#!/usr/bin/env bash
SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
ROOT="$(cd "$SCRIPT_DIR/../../.." && pwd)"
BENCH_DIR="${COTRA_WORK:-$ROOT/benchmark}"
set -euo pipefail


WT_H5="$ROOT/data/scRNA/GSM7474906_Wild_Type_non_treated_feature_bc_matrix.h5"
RD10_H5="$ROOT/data/scRNA/GSM7474907_Rd10_Female_vehicle_feature_bc_matrix.h5"

: "${COTRA_CLUSTERS:?Set COTRA_CLUSTERS to a fresh export path}"
: "${COTRA_MARKERS:?Set COTRA_MARKERS to a fresh export path}"
: "${COTRA_SESSION:?Set COTRA_SESSION to a fresh export path}"

OUTDIR="$BENCH_DIR/validation_scRNA_Seurat"

export OMP_NUM_THREADS=1
export OPENBLAS_NUM_THREADS=1
export MKL_NUM_THREADS=1
export MKL_DYNAMIC=FALSE
export VECLIB_MAXIMUM_THREADS=1
export NUMEXPR_NUM_THREADS=1

Rscript --vanilla "$SCRIPT_DIR/validate_scRNA_Seurat_concordance.R" \
  --wt-h5 "$WT_H5" \
  --rd10-h5 "$RD10_H5" \
  --cotra-clusters "$COTRA_CLUSTERS" \
  --cotra-markers "$COTRA_MARKERS" \
  --cotra-session "$COTRA_SESSION" \
  --outdir "$OUTDIR"
