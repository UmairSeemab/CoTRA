# CoTRA implementation validation

[Clean Docker results](v1.2.0-candidate/clean-docker/README.md) summarize CoTRA 1.2.0 GUI comparisons with direct DESeq2, edgeR and Seurat workflows. See the [reproduction guide](Implementation_validation_code/README.md) for run settings.

| Dataset | Result |
|---|---|
| Retinal bulk, DESeq2 | 19,982 tested and 2,518 significant |
| Retinal bulk, edgeR | 18,922 tested and 2,326 significant |
| Unfiltered retinal single-cell data | 15,106 cells, 16 clusters and 38,184 marker gene–cluster pairs |

The original S7 and S8 files in [Implementation_validation_outputs](Implementation_validation_outputs/README.md) retain the historical results, including 2,322 significant edgeR genes and 38,491 marker pairs. The [benchmark comparison](v1.2.0-candidate/comparison.csv) covers earlier local 1.2.0 candidate images. Its retinal performance series uses up to 10,430 retained cells.
