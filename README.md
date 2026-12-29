# CoTRA

CoTRA (Comprehensive Toolbox for RNA Sequencing Data Analysis) is an R/Shiny application for bulk RNA-seq and single-cell RNA-seq analysis.

## Video tutorials

<a href="https://www.youtube.com/@CoTRA-tutorial" target="_blank" rel="noopener noreferrer">Watch CoTRA tutorials on YouTube</a> to learn how to install CoTRA, navigate the interface, and analyze bulk and single-cell RNA-seq data.

To open the channel in a new tab from GitHub, use Ctrl+click on Windows or Linux, or Command+click on macOS.

## Try the retinal examples

Choose either tutorial. You can run them independently. Save the linked files without changing their names. If a TSV opens as text, right-click its link and choose Save link as.

| Tutorial | Download | What you will produce |
| --- | --- | --- |
| [Bulk RNA-seq](#bulk-retinal-tutorial) | [Raw counts (TSV)](https://raw.githubusercontent.com/UmairSeemab/CoTRA/v1.2.0/data/bulkRNA/raw_gene_counts.tsv) | Two differential expression tables and volcano plots |
| [Single-cell RNA-seq](#single-cell-retinal-tutorial) | [WT (H5)](https://raw.githubusercontent.com/UmairSeemab/CoTRA/v1.2.0/data/scRNA/GSM7474906_Wild_Type_non_treated_feature_bc_matrix.h5) and [rd10 (H5)](https://raw.githubusercontent.com/UmairSeemab/CoTRA/v1.2.0/data/scRNA/GSM7474907_Rd10_Female_vehicle_feature_bc_matrix.h5) | A UMAP, cell assignments, a saved session and cluster markers |

### Start CoTRA

If CoTRA is already running, open Home and check the output folder. Otherwise, start Docker Desktop on Windows or macOS, or the Docker service on Linux. With Docker installed and running, enter these commands in PowerShell or a macOS/Linux terminal.

```text
docker pull ghcr.io/umairseemab/cotra:v1.2.0
docker run --rm --name cotra-example -p 127.0.0.1:3838:3838 -v cotra-example-results:/results ghcr.io/umairseemab/cotra:v1.2.0
```

Leave the terminal open. When the log says Listening, open [CoTRA on this computer](http://127.0.0.1:3838). Use Browse in the app to select files you downloaded. Browser downloads go to your usual download folder. Server-side session files stay in the Docker volume `cotra-example-results`. To copy them to your computer, run `docker cp cotra-example:/results/. ./CoTRA_example_results` in a second terminal before stopping the app with `docker stop cotra-example`.

For a native R setup or a shared computer, see the installation sections below.

These checkpoints come from the CoTRA v1.2.0 validation build with DESeq2 1.50.2, edgeR 4.8.2 and Seurat 5.4.0. Different package versions, filtering choices or seeds can change the results.

### Bulk retinal tutorial

1. In Bulk RNA-seq, open Upload Data and select raw_gene_counts.tsv. Choose Tab as the delimiter and None for input normalization. Check that the preview contains gene identifiers in the first column and 12 sample columns. The file contains 55,291 genes.

2. Open Create Groups. Assign the first four samples (WT_F1 through WT_M4) to WT and the remaining eight (rd10_F4 through rd10_M5) to rd10. Keep the file order. In QC / Visualization, check that the sample labels agree with the groups.

3. Open DE Analysis. Choose mouse, WT as the reference and rd10 as the comparison. Leave covariate adjustment off. Set the adjusted P value cutoff to 0.05 and the absolute log₂ fold change cutoff to 1. A positive log₂ fold change indicates higher expression in rd10.

4. Run DESeq2. Inspect the volcano plot and results table. Expect 19,982 genes tested and 2,518 significant genes. Clear the gene search and download all results as CSV before changing methods.

5. Select edgeR and rerun DE Analysis with the same groups and thresholds. Expect 18,922 genes tested and 2,326 significant genes. Save the second CSV separately. Each method applies its own gene filter.

### Single-cell retinal tutorial

1. Open Single cell RNA → Data import and select 10x Genomics HDF5 (.h5). Choose both files together, WT first. Retain the original sample IDs. Assign WT to GSM7474906 and rd10 to GSM7474907. Leave ADT/HTO import unchecked and click Import H5 sample(s).

2. Confirm that the RNA assay contains 32,285 features and 15,106 cells (7,217 WT and 7,889 rd10). Inspect counts, detected genes and mitochondrial percentages. To reproduce this validation run, retain all cells. The biological case study used a separate 10,430-cell subset.

3. Choose LogNormalize and click Apply normalization. Confirm that the import status shows normalized data. In Gene Selection, select 2,000 highly variable genes using vst.

4. In Variable Genes + PCA, use the selected genes and compute 50 PCs with all regression boxes unchecked. Inspect the elbow plot. The example recommends seven PCs. In t-SNE + UMAP, run UMAP using PCA dimensions 1–7 and seed 1234. Leave batch correction off.

5. In Clustering, use PCA dimensions 1–7, Louvain, resolution 0.5, k = 20 and seed 1234. Run clustering and check for 16 clusters. Inspect the UMAP and cluster sizes. Save the clustering session (.rds) and download the cell assignments CSV. Keep the original cluster labels.

6. In Markers, use RNA and the unchanged cluster labels. Select Wilcoxon (wilcox), positive markers only, a logFC threshold of 0.25, minimum fraction 0.10, adjusted P cutoff 0.05, minimum 10 cells per cluster, maximum 500 cells per identity and seed 1234. Leave latent variables off.

7. Click Run all markers. Expect 38,184 gene–cluster pairs across 16 clusters. This counts all returned rows, including genes that appear in more than one cluster. Download all markers as CSV.

### Check your results

If the gene counts differ, verify the delimiter, group order, reference and output filters. If the cluster or marker counts differ, check the cell count, selected PCs, seed and maximum cells per identity. The two H5 files contain one sample per condition. Use them to explore cluster markers. A comparison of disease effects requires independent biological replicates.

See the [validation records](https://github.com/UmairSeemab/CoTRA/tree/v1.2.0/validation/v1.2.0-candidate/clean-docker) for the reference run.

## Version 1.2.0

See the [container tests and version comparison](validation/v1.2.0-candidate/README.md). The validation used local images. The registry tag `latest` and GitHub default branch can change. Check the installed version with `packageVersion("CoTRA")`. For reproducibility record the source commit, image digest when available, package versions, settings and seed. The current single-cell defaults use 1234. Record any overrides.

To build this checkout locally, run `docker build -t cotra-local:1.2.0-check .` from the directory containing Dockerfile. Substitute that local tag for the registry image in the run commands below. A fresh build can resolve different dependency versions.

CoTRA can be installed in two ways:

1. **Container installation (recommended)** using Docker on Windows, macOS, and Ubuntu/Linux, or Apptainer on HPC systems.
2. **Native R installation** directly in R/RStudio.

The container route is recommended when you want a predefined environment and want to avoid installing the full R, CRAN, Bioconductor, GitHub, and system-library dependency stack manually.

For native installation, CoTRA requires:

```text
R >= 4.4.0
```

---

## 1. Docker container installation

The CoTRA container includes R, CoTRA, its declared R-package dependencies, HDF5 support, Linux system libraries required by the dependency stack, and Pandoc.

The container image is:

```text
ghcr.io/umairseemab/cotra:latest
```

CoTRA is available in the browser at:

```text
http://localhost:3838
```

The container uses:

```text
/data
/results
```

for persistent input data and results.

> The container provides the CoTRA analysis environment. Upstream command-line tools such as FastQC, STAR, HTSeq, and MultiQC are not part of the current CoTRA application container.

---

### Windows with Docker

#### Requirements

Install and start Docker Desktop.

No separate R, RStudio, CRAN, or Bioconductor installation is required.

#### Recommended launcher

Clone or download the CoTRA repository and run:

```text
launchers/CoTRA-Windows.bat
```

or from PowerShell:

```powershell
.\launchers\CoTRA-Windows.ps1
```

The launcher pulls the CoTRA image, creates persistent data and result folders, starts CoTRA, and opens it in your browser.

To stop CoTRA:

```powershell
docker stop cotra
```

---

### macOS with Docker

#### Requirements

Install and start Docker Desktop.

The container supports Intel/AMD64 and Apple Silicon/ARM64 systems.

After cloning or downloading the CoTRA repository:

```bash
chmod +x launchers/CoTRA-macOS.command
./launchers/CoTRA-macOS.command
```

To stop CoTRA:

```bash
docker stop cotra
```

---

### Ubuntu/Linux with Docker

#### Requirements

Install Docker Engine and make sure your user can run Docker.

After cloning the CoTRA repository:

```bash
chmod +x launchers/CoTRA-Ubuntu.sh
./launchers/CoTRA-Ubuntu.sh
```

To stop CoTRA:

```bash
docker stop cotra
```

---

### Run directly with Docker

You can also run CoTRA without the launcher.

Pull the image:

```bash
docker pull ghcr.io/umairseemab/cotra:latest
```

Create persistent folders:

```bash
mkdir -p CoTRA_data CoTRA_results
```

Run CoTRA on macOS or Linux:

```bash
docker run --rm --name cotra \
  -p 3838:3838 \
  -v "$(pwd)/CoTRA_data:/data" \
  -v "$(pwd)/CoTRA_results:/results" \
  ghcr.io/umairseemab/cotra:latest
```

Then open:

```text
http://localhost:3838
```

For Windows, the supplied Windows launcher is recommended because it handles Windows volume paths automatically.

---

### Container data and results

Files placed in:

```text
CoTRA_data/
```

are available inside the container under:

```text
/data
```

CoTRA's default output folder inside the container is:

```text
/results/CoTRA_Results
```

which appears on the host computer as:

```text
CoTRA_results/CoTRA_Results/
```

---

## 2. Native R installation

Use native installation when you want to run CoTRA directly from R or RStudio.

The common installation sequence is:

```r
if (!requireNamespace("remotes", quietly = TRUE)) {
  install.packages("remotes")
}

remotes::install_github(
  "UmairSeemab/CoTRA",
  dependencies = FALSE,
  upgrade = "never",
  force = TRUE
)

library(CoTRA)

CoTRA::install_cotra_dependencies(
  ask = FALSE,
  update = FALSE
)

CoTRA::check_cotra_dependencies()

CoTRA::runCoTRA()
```

`CoTRA::install_cotra_dependencies()` installs the CRAN, Bioconductor, and GitHub dependencies required by CoTRA.

---

### Native installation on Windows

#### Requirements

Install:

- R >= 4.4.0
- RStudio, optional but recommended

#### Using the supplied installer

Clone or download the CoTRA repository.

From the repository folder, run:

```text
install_CoTRA_Windows.bat
```

After installation, open R or RStudio:

```r
library(CoTRA)
CoTRA::runCoTRA()
```

You can also use the common native R installation commands shown above.

---

### Native installation on macOS

CoTRA supports Intel Macs and Apple Silicon Macs.

For Apple Silicon, install the ARM64 version of R.

#### Install macOS build tools

Open Terminal:

```bash
xcode-select --install
```

Install Homebrew if it is not already installed:

```text
https://brew.sh
```

Install required system libraries:

```bash
brew install hdf5 pkgconf openssl@3
```

#### Run the CoTRA installer

Clone or download the CoTRA repository:

```bash
chmod +x install_CoTRA_MacOS.command
./install_CoTRA_MacOS.command
```

The installer checks the required Apple build tools and Homebrew libraries before installing CoTRA.

After installation:

```r
library(CoTRA)
CoTRA::runCoTRA()
```

---

### Native installation on Ubuntu/Linux

#### Requirements

Install R >= 4.4.0.

Install the Linux libraries required by the CoTRA dependency stack:

```bash
sudo apt-get update

sudo apt-get install -y \
  git curl ca-certificates build-essential cmake pkg-config pandoc \
  libcurl4-openssl-dev libssl-dev libxml2-dev libxslt1-dev libgit2-dev \
  libfontconfig1-dev libfreetype6-dev libpng-dev libjpeg-dev libtiff-dev \
  libcairo2-dev libharfbuzz-dev libfribidi-dev libxt-dev \
  libglpk-dev libgmp3-dev libmpfr-dev libgsl-dev libhdf5-dev \
  libudunits2-dev libgdal-dev libgeos-dev libproj-dev \
  libmagick++-dev libpoppler-cpp-dev libv8-dev libicu-dev \
  libbz2-dev liblzma-dev libpcre2-dev zlib1g-dev
```

Clone CoTRA:

```bash
git clone https://github.com/UmairSeemab/CoTRA.git
cd CoTRA
```

Run the installer:

```bash
chmod +x install_CoTRA_Linux.sh
./install_CoTRA_Linux.sh
```

After installation:

```r
library(CoTRA)
CoTRA::runCoTRA()
```

---

## 3. HPC installation with Apptainer

On HPC systems where Docker is unavailable to normal users, use the same CoTRA image through Apptainer.

Pull the image:

```bash
apptainer pull CoTRA.sif docker://ghcr.io/umairseemab/cotra:latest
```

Create input and output folders:

```bash
mkdir -p CoTRA_data CoTRA_results
```

Run CoTRA:

```bash
apptainer run \
  --bind "$PWD/CoTRA_data:/data" \
  --bind "$PWD/CoTRA_results:/results" \
  CoTRA.sif
```

CoTRA listens on port:

```text
3838
```

On a remote HPC system, use the site's supported SSH tunnelling or interactive web-application method to access port 3838 from your local browser.

---

### CSC Roihu

CSC Roihu supports Apptainer containers. The CoTRA Docker/OCI image can therefore be used as an Apptainer SIF image.

The CPU side of Roihu is the normal choice for the current CoTRA workflows.

Move to your CSC project directory, for example:

```bash
cd /scratch/project_XXXXXXX
```

CSC recommends using the node-local temporary directory for the Apptainer cache:

```bash
export APPTAINER_CACHEDIR="$TMPDIR"
export APPTAINER_TMPDIR="$TMPDIR"
```

Pull CoTRA:

```bash
apptainer pull CoTRA.sif docker://ghcr.io/umairseemab/cotra:latest
```

Create persistent folders:

```bash
mkdir -p CoTRA_data CoTRA_results
```

Run:

```bash
apptainer run \
  --bind "$PWD/CoTRA_data:/data" \
  --bind "$PWD/CoTRA_results:/results" \
  CoTRA.sif
```

#### Example SLURM job

Adjust the CSC account, time, memory, CPUs, and partition for your project.

```bash
#!/bin/bash
#SBATCH --account=project_XXXXXXX
#SBATCH --time=04:00:00
#SBATCH --mem=32G
#SBATCH --cpus-per-task=8

export APPTAINER_CACHEDIR="$TMPDIR"
export APPTAINER_TMPDIR="$TMPDIR"

apptainer run \
  --bind "$PWD/CoTRA_data:/data" \
  --bind "$PWD/CoTRA_results:/results" \
  CoTRA.sif
```

Replace:

```text
project_XXXXXXX
```

with your CSC project number.

Current CSC Roihu systems provide Apptainer directly, so a separate `module load apptainer` step is not normally required.

Use CSC's current SSH tunnelling or interactive web-application instructions to access CoTRA from a compute node.

---

# Output folder

For native installations, choose an output folder from the CoTRA Home page.

If no output folder is selected, CoTRA uses:

```text
~/CoTRA_Results
```

For Docker and Apptainer installations, use the mounted `/results` location so generated files remain available after the container stops.

## Single-cell count tables and optional Harmony correction

Upload raw gene-by-cell counts as CSV or tab-delimited TSV/TXT. Use one gene ID column and unique cell headers. Prepared Smart-seq2 and Drop-seq count tables follow this route. The text importer accepts up to 100 MiB and 20 million matrix entries, including zeros. Supply cell metadata with matching cell IDs in the first column.

Combining 10x HDF5 samples retains sample labels. Combining counts alone does not adjust for batch. PCA is the default. The tested 1.2.0 Docker image includes Harmony 2.0.5 and Presto 1.1.0. For native installations missing Harmony, install it in the R environment running CoTRA, then restart the app.

~~~r
install.packages('harmony', repos = 'https://cloud.r-project.org')
~~~

After PCA, open t-SNE + UMAP and select Harmony. Choose a categorical technical batch field with at least two observed levels and no missing labels. Avoid correction when batch and the biological comparison are confounded. Start at PC 1. Run the desired embeddings, then rerun clustering with the same dimensions. Check the completed input reduction and batch field before exporting. After changing reductions, rerun downstream analyses and review cluster labels.

Harmony changes the coordinates used by UMAP, t-SNE and the neighbour graph. RNA counts and normalized expression remain available. To return to PCA, select PCA (no correction), rerun embeddings and rerun clustering. The GUI does not implement Seurat CCA or RPCA integration.
