# MSc dissertation scRNA-seq workflow

This repository contains the R workflow used for the single-cell RNA-sequencing
analysis in the MSc Bioinformatics dissertation, *Searching for revival stem cells in a murine
colitis-associated colorectal cancer model using single-cell RNA sequencing*.

It contains the analysis code, one central configuration file, a reproducible R
package environment, workflow instructions, and some example figures.
Raw reads, count matrices, sample metadata, saved analysis objects, and the full
set of generated outputs are not included and are not stored in this
repository's Git history.

## Analysis at a glance

```mermaid
flowchart TD
    A[/"FASTQ libraries + Evercode WT<br/>sample-loading table"/] --> B["Trailmaker / split-pipe v1.7.3"]
    B --> C[/"Count matrices"/]
    C --> D["01 - Quality control (removal of barcodes unlikely to be viable cells)"]
    D --> E["02 - Filter for epithelial cells"]
    E --> F["03 - Sample-wise normalisation and PCA, HVG selection"]
    F --> G["04 - Batch and QC diagnostics"]
    F --> H["05 - Compares clustering resolutions and generates marker diagnostics"]
    H --> K["08 - Definitive clustering choice"]
    K --> L["09 - Exploratory Seurat subclustering"]
    K --> M["10 - SCISSORS subclustering"]
```

The diagnostic and plotting branches inspect an existing analysis object; they
do not alter the main sequence of saved Seurat objects.

## Upstream count-matrix generation

This R workflow starts from unfiltered digital-gene-expression count matrices;
it does not process the original sequencing reads. The paired FASTQ files from
eight sequencing sublibraries and the corresponding Parse Biosciences Evercode
Whole Transcriptome sample-loading table were supplied to the online Trailmaker
Pipeline. The reads were processed with **split-pipe v1.7.3**, using **Evercode
WT chemistry v3** and the **GRCm39.113 Mus musculus reference genome**.

This upstream stage performed barcode processing, alignment, duplicate removal,
and transcript quantification. It produced the three files read by the first R
script: `all_genes.csv`, `cell_metadata.csv`, and `count_matrix.mtx`. The FASTQ
files and sample-loading workbook remain in restricted project storage and are
not part of this repository. The biological-replicate metadata CSV used by the
R workflow is also a restricted input.

## What each script does

| Script | Purpose |
| --- | --- |
| [`01_quality_control.R`](scripts/01_quality_control.R) | Imports the unfiltered Parse matrices and sample metadata; applies sample-wise barcode-rank, mitochondrial-percentage, gene-versus-transcript, and DoubletFinder filters; removes genes with zero retained counts; and saves QC summaries and a filtered Seurat object. |
| [`02_filter_epcam.R`](scripts/02_filter_epcam.R) | Retains cells with at least one raw RNA count for *Epcam* as a pragmatic epithelial-enrichment rule, and records retention by sample. |
| [`03_normalize_reduce_dimensions.R`](scripts/03_normalize_reduce_dimensions.R) | Splits RNA layers by sample, performs `LogNormalize`, creates a consensus set of highly variable genes, then pools the cells for scaling and PCA. No integration or batch correction is applied. |
| [`04_diagnose_batch.R`](scripts/04_diagnose_batch.R) | Visualises sample, sequencing-library, condition, biological-replicate, and QC structure in PCA/UMAP space. This is diagnostic only and does not correct the data. |
| [`05_optimize_resolution.R`](scripts/05_optimize_resolution.R) | Builds the neighbour graph and UMAP, compares Leiden resolutions, and writes clustree, stability, cluster-size, composition, QC, marker-panel, and differential-marker diagnostics. |
| [`06_plot_marker_umaps.R`](scripts/06_plot_marker_umaps.R) | Plots configured individual genes on the existing broad-analysis UMAP without recalculating the embedding. |
| [`07_plot_genes_by_sample.R`](scripts/07_plot_genes_by_sample.R) | Produces a descriptive expression dot plot for configured genes across the 12 sample labels in the complete Epcam-positive object. |
| [`08_set_final_resolution.R`](scripts/08_set_final_resolution.R) | Assigns the selected broad Leiden resolution (0.3 in the dissertation analysis) and saves the definitive broad-clustered object. |
| [`09_subcluster_seurat.R`](scripts/09_subcluster_seurat.R) | Extracts broad cluster 7 and explores several child Leiden resolutions after layer-aware reprocessing in Seurat. This branch was not used to define a final biological classification. |
| [`10_subcluster_scissors.R`](scripts/10_subcluster_scissors.R) | Reprocesses broad cluster 7 and evaluates a grid of neighbour counts and Louvain resolutions with SCISSORS silhouette scores, then saves an accepted solution and marker analyses if the score threshold is met. |
| [`11_plot_scissors.R`](scripts/11_plot_scissors.R) | Produces marker dot plots grouped by accepted SCISSORS subcluster and biological replicate, with warnings for small groups. |

Each script header also lists its inputs, outputs, prerequisites, and important
interpretive limitations.

## Key analytical choices

- Quality control is mostly sample-wise. It uses the `barcodeRanks()` inflection,
  retains cells below a permissive 60% mitochondrial threshold, filters unusual
  gene-versus-transcript relationships, and
  runs DoubletFinder separately for each sample.
- Epithelial enrichment is defined as raw *Epcam* count greater than zero. This
  is a simple operational rule, not proof of a pure epithelial population.
- Normalisation and highly variable gene selection are performed per sample
  layer; the consensus features are then used for pooled scaling and PCA.
- No integration or batch correction is applied, so technical and biological
  sample structure may both remain visible and/or confounded.
- Principal components 1-30 are used for broad clustering. Leiden resolutions
  0.2-1.0 are compared, and resolution 0.3 is selected for the definitive
  11-cluster solution.
- Cluster 7 is treated as a cautious candidate revival-stem-cell-like
  state, not as a functionally validated lineage.
- The Seurat and SCISSORS subclustering analyses are exploratory. The accepted
  SCISSORS solution reveals possible internal expression programmes, but biological conclusions are limited by parameter sensitivity and a lack of further experimentation.

Short operational explanations are placed beside the relevant settings in
`config.yaml`; the dissertation contains the fuller scientific rationale.

## Representative outputs

These are the only generated analysis outputs included in the repository. They
are illustrative figures already used in the final dissertation draft, rather
than the complete results directory.

![Representative quality-control diagnostics and filtering purposes](docs/figures/quality_control_diagnostics.png)

*Representative quality-control diagnostics (dissertation Fig. 3): the panels
show the sample-specific barcode-rank threshold, mitochondrial-transcript
distribution and threshold, gene-versus-transcript prediction interval, and
DoubletFinder scores.*

![Unintegrated Epcam-positive UMAP coloured by sample and final broad cluster](docs/figures/broad_umap_and_clusters.png)

*Unintegrated Epcam-positive landscape (dissertation Fig. 8): the UMAP is
coloured by the 12 sample labels (left) and by the final Leiden clusters at
resolution 0.3 using principal components 1-30 (right). Cluster 7 was selected
for cautious downstream investigation as the candidate revival-stem-cell-like
cluster.*

![Background-adjusted epithelial lineage and state marker scores on the unintegrated UMAP](docs/figures/background_adjusted_marker_scores.png)

*Background-adjusted epithelial lineage and state scores (dissertation Fig.
S4), calculated with Seurat's `AddModuleScore()`.*

## Repository structure

```text
.
├── README.md
├── config.yaml
├── renv.lock
├── _targets.R
├── .gitignore
├── docs/
│   └── figures/
│       ├── quality_control_diagnostics.png
│       ├── broad_umap_and_clusters.png
│       └── background_adjusted_marker_scores.png
└── scripts/
    ├── 01_quality_control.R
    ├── 02_filter_epcam.R
    ├── 03_normalize_reduce_dimensions.R
    ├── 04_diagnose_batch.R
    ├── 05_optimize_resolution.R
    ├── 06_plot_marker_umaps.R
    ├── 07_plot_genes_by_sample.R
    ├── 08_set_final_resolution.R
    ├── 09_subcluster_seurat.R
    ├── 10_subcluster_scissors.R
    └── 11_plot_scissors.R
```

- `config.yaml` is the only analysis-parameter file. It contains the paths,
  thresholds, random seed, clustering choices, plot settings, and gene panels.
- `renv.lock` is the only package-environment specification. It records the R,
  Bioconductor, CRAN, and GitHub package versions used by the analysis.
- `_targets.R` records the order and dependencies of the analysis steps.
- `scripts/` contains the numbered analysis scripts.
- `docs/figures/` contains only the three public examples shown above.

## External input/output directory

The default paths in `config.yaml` point to a separate directory beside this
repository:

```text
C:/GitHub/
├── scRNAseq-IBDCRCmurinemodel-analysis/     # this Git repository
└── scRNAseq-IBDCRCmurinemodel-analysis-IO/  # restricted inputs and local outputs
    ├── raw/                                 # user supplies metadata and matrices
    ├── processed/                           # workflow-generated intermediate objects
    └── results/                             # downstream analysis outputs
```

The I/O directory is not part of this repository and is not created when the
repository is cloned or downloaded. Before running the workflow:

1. Create `scRNAseq-IBDCRCmurinemodel-analysis-IO` beside the repository.
2. Create the `raw` directory structure shown below.
3. Copy the four restricted input files into the indicated locations.

There is no need to create `processed` or `results`; the scripts create
their required subdirectories and populate them during the run. If another
secure location is preferred, change only `paths.io_root` in
`config.yaml`.

Because the I/O directory sits outside the Git repository, cloning or
downloading the public repository cannot include its contents.

The required restricted inputs are:

```text
scRNAseq-IBDCRCmurinemodel-analysis-IO/raw/
├── bioreplicates_conditions_metadata.csv
└── scRNAseq_unfiltered_matrices/
    └── all_sample/
        └── DGE_unfiltered/
            ├── all_genes.csv
            ├── cell_metadata.csv
            └── count_matrix.mtx
```

The biological-replicate metadata CSV must contain the columns `sample`,
`condition`, and `biological_replicate`. Its sample identifiers must match the
sample field in the Trailmaker cell metadata.

The underlying data are retained in the University of Edinburgh Myant-lab
DataStore and are restricted to authorised users affiliated with the Kevin
Myant Research Group. Access enquiries should be directed to the research
group; this repository does not grant access to the data.

## Restore the R environment

For the closest reproduction, use R 4.1.2, which is the R version used in
the original analysis. `renv` restores R packages but does not install R itself.
From the repository root, run:

```r
if (!requireNamespace("renv", quietly = TRUE)) {
  install.packages("renv")
}

renv::activate()
renv::restore()
```

`renv::activate()` creates the local bootstrap files and project-specific
package library; these local files are ignored by Git. Package-version
information remains in the committed `renv.lock` file. Some R packages also
require operating-system tools or libraries, which `renv` does not install.

Package versions and workflow dependencies are recorded in renv.lock. 
The restored environment should be tested on the system used to run the analysis.

After restarting R in this directory, `renv` should load the project library
automatically. If it does not, load it explicitly with:

```r
renv::load()
```

## Review the configuration

Before running the analysis, read the short comments in `config.yaml` and check
especially:

- `paths.io_root` and the input subpaths;
- quality-control thresholds;
- the final broad-clustering resolution;
- the parent cluster selected for subclustering; and
- marker and plotting gene panels.

No adjustable analysis values need to be edited inside an R script. The
committed values describe the dissertation analysis; changing them defines a
modified analysis and should be documented when results are reported.

## Run the workflow

From the repository root, first inspect the planned targets:

```r
renv::load()
targets::tar_manifest()
```

Then run the complete workflow:

```r
targets::tar_make()
```

The workflow stops with a clear missing-input error if the restricted inputs
are unavailable at the configured location. All newly generated processed
objects and full results are written to the separate I/O directory. The
local `_targets/` directory contains workflow bookkeeping only and is ignored
by Git.

The public repository therefore documents the computational procedure and
shows three representative outcomes without publishing restricted data or the
complete generated results. Re-running it still requires authorised access to
the restricted inputs.
