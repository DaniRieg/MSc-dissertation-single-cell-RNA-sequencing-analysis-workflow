# DEFINITIVE BROAD-CLUSTER ASSIGNMENT
#
# Purpose:
#   Reproduce one definitive broad clustering from the existing joined,
#   normalized/scaled/PCA object and save the resulting Seurat object.
#
# Input:
#   The joined 03b_normalized_scaled_PCA.rds object produced by
#   03_normalize_reduce_dimensions.R.
#
# Output:
#   Seurat_clustering/objects/04_final_broad_clustered.rds.
#
# Prerequisite:
#   The resolution diagnostics from 05_optimize_resolution.R must have been
#   inspected before final_broad_resolution is selected.
#
# Configuration:
#   final_broad_resolution records the selected broad-clustering resolution.
#
# Important:
#   - Uses the existing unintegrated PCA representation.
#   - Uses the same broad-clustering settings as 05_optimize_resolution.R:
#       PCs 1:30, Leiden algorithm 4, and random seed 42.
#   - The definitive clustering resolution is controlled by the parameter
#       final_clustering.resolution in config.yaml.
#   - Cluster assignments are stored in final_broad_cluster.
#   - No biological annotation is performed.
#   - No integration or batch correction is performed.
#   - This script writes exactly one output file:
#       04_final_broad_clustered.rds

suppressPackageStartupMessages({
  library(Seurat)
})

# CONFIGURATION

config <- yaml::read_yaml("config.yaml")
path_settings <- config$paths
project_paths <- lapply(
  path_settings[setdiff(names(path_settings), "io_root")],
  function(relative_path) file.path(path_settings$io_root, relative_path)
)
settings <- config$broad_clustering

# INPUT AND OUTPUT DIRECTORIES

input_rds <- file.path(
  project_paths$midprocessing,
  "normalization_dimenreduction",
  "objects",
  "03b_normalized_scaled_PCA.rds"
)

base_out_dir <- project_paths$clustering
object_dir <- file.path(base_out_dir, "objects")

output_rds <- file.path(
  object_dir,
  "04_final_broad_clustered.rds"
)

# Change this in config.yaml to the definitive broad-clustering resolution.
final_broad_resolution <- config$final_clustering$resolution

# Fixed to reproduce the preceding resolution-optimisation analysis.
broad_dims_use <- as.integer(unlist(settings$dims, use.names = FALSE))
cluster_algorithm <- settings$algorithm
cluster_algorithm_name <- settings$algorithm_name
random_seed <- config$project$random_seed

# Explicit metadata column used for the definitive computational assignments.
final_broad_cluster_col <- config$metadata_columns$final_broad_cluster

set.seed(random_seed)

# HELPER FUNCTIONS

resolution_label <- function(x) {
  format(x, nsmall = 1, trim = TRUE, scientific = FALSE)
}

sort_numeric_factor <- function(x) {
  x <- as.character(x)
  x_num <- suppressWarnings(as.integer(x))

  if (all(!is.na(x_num))) {
    factor(x, levels = as.character(sort(unique(x_num))))
  } else {
    factor(x, levels = sort(unique(x)))
  }
}

# PRE-RUN CHECKS

if (!file.exists(input_rds)) {
  stop("Input object does not exist: ", input_rds)
}

if (!dir.exists(base_out_dir)) {
  stop(
    "The parent output directory is expected to exist already but was not found: ",
    base_out_dir
  )
}

if (!dir.exists(object_dir)) {
  stop(
    "The object output directory is expected to exist already but was not found: ",
    object_dir
  )
}

# LOAD THE EXISTING NORMALISED / SCALED / PCA OBJECT

message("Reading normalized/scaled/PCA object: ", input_rds)
obs <- readRDS(input_rds)
DefaultAssay(obs) <- "RNA"

if (!"pca" %in% Reductions(obs)) {
  stop("The input object does not contain the required PCA reduction.")
}

n_parent_pcs <- ncol(Embeddings(obs[["pca"]]))
if (max(broad_dims_use) > n_parent_pcs) {
  stop(
    "The broad workflow requests PCs through ",
    max(broad_dims_use),
    ", but the input object contains only ",
    n_parent_pcs,
    " PCs."
  )
}

if (cluster_algorithm == 4 && !requireNamespace("leidenbase", quietly = TRUE)) {
  warning(
    "Leiden clustering may require the leidenbase package in this Seurat setup."
  )
}

message(
  "Loaded ",
  format(ncol(obs), big.mark = ","),
  " cells and ",
  format(nrow(obs), big.mark = ","),
  " features."
)

# DEFINITIVE BROAD CLUSTERING

message(
  "Building the broad SNN graph from the existing PCA using PCs ",
  paste(broad_dims_use, collapse = ","),
  "."
)

# These graph names and defaults match the resolution-optimisation script.
obs <- FindNeighbors(
  obs,
  reduction = "pca",
  dims = broad_dims_use,
  graph.name = c("resolution_sweep_nn", "resolution_sweep_snn"),
  verbose = FALSE
)

message(
  "Running definitive broad clustering at resolution ",
  resolution_label(final_broad_resolution),
  " with ",
  cluster_algorithm_name,
  "."
)

obs <- FindClusters(
  obs,
  graph.name = "resolution_sweep_snn",
  resolution = final_broad_resolution,
  algorithm = cluster_algorithm,
  random.seed = random_seed,
  cluster.name = final_broad_cluster_col,
  verbose = FALSE
)

obs[[final_broad_cluster_col]] <- sort_numeric_factor(
  obs@meta.data[[final_broad_cluster_col]]
)

# Keep the generic Seurat cluster field and active identities synchronized with
# the explicit definitive column.
obs$seurat_clusters <- obs[[final_broad_cluster_col, drop = TRUE]]
Idents(obs) <- final_broad_cluster_col

# Reproduce the broad UMAP used during resolution optimisation and store it in
# the object. No separate plot is written by this script.
broad_umap_reduction <- "umap.unintegrated"
if (broad_umap_reduction %in% Reductions(obs)) {
  obs[[broad_umap_reduction]] <- NULL
}

message("Running broad UMAP from the existing unintegrated PCA.")
obs <- RunUMAP(
  obs,
  reduction = "pca",
  dims = broad_dims_use,
  reduction.name = broad_umap_reduction,
  reduction.key = "UMAPunint_",
  seed.use = random_seed,
  verbose = FALSE
)

# Record the computational choices inside the Seurat object for provenance.
obs@misc$final_broad_clustering <- list(
  input_rds = input_rds,
  output_rds = output_rds,
  final_broad_resolution = final_broad_resolution,
  final_broad_cluster_column = final_broad_cluster_col,
  reduction_used = "pca",
  dims_used = broad_dims_use,
  nearest_neighbour_graph = "resolution_sweep_nn",
  shared_nearest_neighbour_graph = "resolution_sweep_snn",
  clustering_algorithm = cluster_algorithm,
  clustering_algorithm_name = cluster_algorithm_name,
  umap_reduction = broad_umap_reduction,
  random_seed = random_seed,
  biological_annotation_performed = FALSE
)

# SAVE THE OUTPUT

message("Saving definitive broad-clustered object: ", output_rds)
saveRDS(obs, output_rds)

message("Done.")
message("Only output: ", output_rds)
