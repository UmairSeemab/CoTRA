# Clean Docker validation of CoTRA 1.2.0

The clean Linux build used R 4.5.2. The image ID in build.txt identifies the tested local image. No registry or Apptainer validation is claimed. Both GUI tests used this image.

## Bulk RNA-seq

The retinal count matrix contained four WT and eight rd10 samples. The contrast was rd10 versus WT with no covariates. We used adjusted P ≤ 0.05 and absolute log2 fold change ≥ 1. One fresh GUI export per method was compared with five standalone runs per method using validation/Implementation_validation_code/bulk/validate_bulk_concordance.R. All runs agreed on the significant genes and their directions. No compared values exceeded the relative tolerance of 1e-8 after post-processing. See bulk_runs.csv for the individual comparisons.

## Single-cell RNA-seq

We ran the PCA workflow described in the parent directory using seed 1234 and one requested thread for the GUI and standalone analysis. The unfiltered WT and vehicle rd10 H5 inputs contained 15,106 cells. The 16-cluster partition and all 38,184 marker gene–cluster pairs matched. See report_10O_G.txt for numerical differences. The validator uses the five input mounts described in the parent README. The session and GUI exports remain local.

## Interpretation

DESeq2_environment_comparison.csv records the separate sensitivity analysis. With default thread settings, 50 values across 15 genes exceeded tolerance between the earlier bulk image and the clean image. No significance calls changed. Requesting one thread in both images left 32 differences across eight genes. The specific cause remains unresolved. The 110 performance measurements in the parent directory were collected in earlier local candidate images.
