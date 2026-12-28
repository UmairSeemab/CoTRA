# CoTRA 1.2.0 candidate results

[Comparison with original Tables S3 to S6](comparison.csv) reports backend time in seconds and peak process RSS in GiB (Linux wait4). Each row summarizes five measured runs with seed 1234. Warm-ups and browser rendering are excluded. Quartiles are the second and fourth ordered times. The comparison covers counts only. Matching counts do not establish matching individual genes, markers or cell assignments. Run files omit container hostnames.

## Clean build

[Fresh GUI comparisons and environment sensitivity](clean-docker/README.md) cover both workflows.

## Earlier local benchmark environments

Both used R 4.5.2 on Linux x86_64. The identifiers below are local image IDs. They cannot serve as registry pull digests.

- Earlier image 7d55bb5f15bd56e64c7ea5248fd34ae3e49448735f7d8c2b6de4c0f187b8a8db. 10K, 10M_A and 10M_B used DESeq2 1.50.2 and edgeR 4.8.2.
- Updated image 4f1f9c57928a6685c90a42fef261e1db38d93dc82c59972f6e00f0c5e5a13f6a. 10N_E, 10N_F and 10N-G used the revised single-cell code with Seurat 5.4.0, SeuratObject 5.3.0, Matrix 1.7-4 and Presto 1.1.0. Harmony 2.0.5 was installed. The GUI validation used PCA directly. This image reused installed libraries. The subsequent clean build is documented separately.
- 10N_C is a separate 2,500-cell comparison with isolated libraries and three measured repetitions per arm. Median marker time was 59.911 s without Presto and 4.653 s with Presto. Both returned the same 24,161 pairs and 14,112 significant pairs. This comparison is excluded from the 110 runs.

## Interpretation

- 10M_A and 10M_B cover retinal and synthetic bulk analyses. 10K compares GUI exports with five scripted runs per method, after documented processing. The tolerance was 1e-8. See [bulk concordance](10K/bulk_concordance.csv).
- 10N_F uses 12 simulated groups for marker testing. The inferred Louvain cluster count is descriptive. These runs assess computational scaling.
- 10N_E uses 18,533 genes and up to 10,430 retained retinal cells. The largest subset gave 17 clusters and 32,748 marker rows. Cluster counts matched S6 at every size. Marker row counts changed.
- [10N-G](10N-G/summary_10N_G.csv) used 32,285 genes and all 15,106 cells from two H5 files, with no QC filtering. Both implementations returned 16 clusters and 38,184 marker pairs. The original S8 reported 38,491 pairs. Treat the archived S7 and S8 as historical outputs.
- Cross-version comparisons cannot isolate the effect of changes in seeds, code or dependencies. Do not assign seed 1234 retrospectively to earlier tests.

## GUI comparison settings

Use both files from data/scRNA, WT followed by rd10, original sample IDs and RNA only. Apply LogNormalize, select 2,000 highly variable genes and compute 50 PCs without regression. Use PCA dimensions 1 to 7, Louvain resolution 0.5, k = 20 and seed 1234. Save the clustering session and cell assignments. Run positive Wilcoxon markers with minimum 10 cells, logFC threshold 0.25, minimum fraction 0.10, adjusted P cutoff 0.05, maximum 500 cells per identity, seed 1234 and no latent variables. Export all markers.

The archived 10N-G/validate.R uses fixed container paths. Mount data/scRNA at /h5, the three GUI exports at /assignments.csv, /markers.csv and /clustering.rds, and a fresh writable output directory at /out. Run the script with Rscript --vanilla inside the updated image. The raw GUI exports are excluded. inputs.csv lists the original checksums.
