# Reproducing the CoTRA 1.2.0 comparisons

Run these Bash commands from the repository root on Linux. Set IMAGE to an available local image ID. The example uses the local image from [build.txt](../v1.2.0-candidate/clean-docker/build.txt). For a different build, record its ID and installed versions. Supply fresh exports from that same image. The checks assess implementation agreement for the selected data and settings.

## Bulk

Follow the [bulk instructions](bulk/README.md) and save both full CSVs in a new directory named exports. Keep the original filenames. Use the image's default thread settings for both the GUI and direct runs. The separate run_bulk_validation.sh wrapper requests one thread, which can affect numerical results.

```bash
IMAGE=$(sed -n '2p' validation/v1.2.0-candidate/clean-docker/build.txt)
OUT=$(mktemp -d)
echo "$OUT"
docker run --rm --pull=never --network none --user "$(id -u):$(id -g)" -e HOME=/tmp \
  -v "$PWD/data/bulkRNA:/data:ro" -v "$PWD/exports:/exports:ro" \
  -v "$PWD/validation/Implementation_validation_code/bulk:/scripts:ro" \
  -v "$OUT:/out" --entrypoint Rscript "$IMAGE" --vanilla /scripts/validate_bulk_concordance.R \
  --input /data/raw_gene_counts.tsv --repeats 5 --outdir /out \
  --cotra-deseq2 /exports/BulkDE_AllResults_rd10_vs_WT_DESeq2.csv \
  --cotra-edger /exports/BulkDE_AllResults_rd10_vs_WT_edgeR.csv
```

Check run_level_concordance.csv for five comparisons per method, complete gene overlap, equivalent significant sets, direction concordance of 1, zero discordant calls and zero values outside tolerance. For finite values the allowed difference is 1e-8 times the maximum of both absolute values and 1e-100. Small differences within tolerance occurred.

## Single-cell

Follow the [single-cell instructions](scRNA/README.md). Request one thread for the GUI and standalone analysis with the five environment flags below. Place the three files in exports using the names shown below. This comparison uses the archived clean-image validator, including its input and package checks.

```bash
IMAGE=$(sed -n '2p' validation/v1.2.0-candidate/clean-docker/build.txt)
OUT=$(mktemp -d)
echo "$OUT"
docker run --rm --pull=never --network none --user "$(id -u):$(id -g)" -e HOME=/tmp \
  -e OPENBLAS_NUM_THREADS=1 -e MKL_NUM_THREADS=1 -e OMP_NUM_THREADS=1 \
  -e VECLIB_MAXIMUM_THREADS=1 -e NUMEXPR_NUM_THREADS=1 \
  -v "$PWD/data/scRNA:/h5:ro" -v "$PWD/exports/assignments.csv:/assignments.csv:ro" \
  -v "$PWD/exports/markers.csv:/markers.csv:ro" -v "$PWD/exports/clustering.rds:/clustering.rds:ro" \
  -v "$PWD/validation/v1.2.0-candidate/clean-docker/validate.R:/validate.R:ro" \
  -v "$OUT:/out" --entrypoint Rscript "$IMAGE" --vanilla /validate.R
grep '^PASS 10O_G' "$OUT/report_10O_G.txt"
```

Inspect the PASS or REVIEW line in the report. The archived results cover the PCA workflow, including marker testing. They do not establish numerical equivalence of UMAP coordinates or validate Harmony correction.
