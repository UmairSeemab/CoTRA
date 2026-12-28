# Single-cell validation inputs

Use the two H5 files under data/scRNA, WT first and vehicle rd10 second. Follow the [GUI settings](../../v1.2.0-candidate/README.md#gui-comparison-settings) with seed 1234, PCA input, no QC filtering and no batch adjustment. For the [clean Docker comparison](../README.md), copy the following fresh files into exports at the repository root.

| GUI output | Filename for the validator |
|---|---|
| Cell assignments CSV | assignments.csv |
| All cluster markers CSV | markers.csv |
| Clustering session RDS | clustering.rds |

For the separate general-purpose wrapper, set COTRA_CLUSTERS, COTRA_MARKERS and COTRA_SESSION to their absolute file paths. Set COTRA_WORK to a new output directory and run bash run_scRNA_Seurat_validation.sh from this directory.
