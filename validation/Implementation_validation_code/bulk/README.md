# Bulk validation inputs

Load data/bulkRNA/raw_gene_counts.tsv with the tab separator and normalization set to None. Assign the four WT samples first, then the eight rd10 samples, keeping file order. Select mouse, WT reference, rd10 comparison and no covariates. Use adjusted P ≤ 0.05 and absolute log2 fold change ≥ 1. Clear the gene search before downloading all results for each method.

- BulkDE_AllResults_rd10_vs_WT_DESeq2.csv
- BulkDE_AllResults_rd10_vs_WT_edgeR.csv

Use the [Docker commands](../README.md) to reproduce the clean-image test. The validator writes Table_S8_Bulk_Implementation_Concordance.csv and run_level_concordance.csv. The S8 in the generated bulk filename is a legacy naming inconsistency. The original bulk supplement was S7.

For the separate single-threaded wrapper, set COTRA_DESEQ2 and COTRA_EDGER to the absolute export paths, set COTRA_WORK to a new output directory and run bash run_bulk_validation.sh from this directory.
