# SEURAT SUBCLUSTERING OF THE CANDIDATE revSC CLUSTER
#
# Purpose:
#   Extract the selected broad cluster, build a fresh child Seurat object from
#   its raw RNA counts and compare Leiden subclusterings across the requested
#   resolution range.
#
# Input:
#   Seurat_clustering/objects/04_final_broad_clustered.rds, produced by
#   08_set_final_resolution.R.
#
# Output:
#   The child object, diagnostic plots, condition-composition tables, marker
#   tables and logs beneath Seurat_subclustering.
#
# Prerequisite:
#   08_set_final_resolution.R must have completed successfully.
#
# Configuration:
#   The parent cluster, child PCA settings, resolution range and optional
#   analyses are in config.yaml.
#
# Important:
#   - No biological annotation is performed.
#   - No integration or batch correction is performed.
#   - The child object does not inherit the parent PCA, UMAP, graphs, or scaled
#     data; these are recalculated within the selected candidate-revSC cells.
#   - subcluster_n_pcs_for_downstream is provisional. Inspect the new child elbow
#     plot, update that setting, and rerun before choosing a final subclustering.
#   - All outputs are written beneath Seurat_subclustering, which this script
#     creates together with its objects, tables, plots, and logs subdirectories.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(Matrix)
  library(clustree)
})

# CONFIGURATION

config <- yaml::read_yaml("config.yaml")
path_settings <- config$paths
project_paths <- lapply(
  path_settings[setdiff(names(path_settings), "io_root")],
  function(relative_path) file.path(path_settings$io_root, relative_path)
)
settings <- config$seurat_subclustering

# INPUT AND OUTPUT DIRECTORIES

# Input created by 08_set_final_resolution.R
input_rds <- file.path(
  project_paths$clustering,
  "objects",
  "04_final_broad_clustered.rds"
)

# This top-level directory does not need to exist before the script is run.
base_out_dir <- project_paths$subclustering

# Main output directories.
object_dir <- file.path(base_out_dir, "objects")
table_dir <- file.path(base_out_dir, "tables")
plot_dir <- file.path(base_out_dir, "plots")
log_dir <- file.path(base_out_dir, "logs")

# Final child-object output.
child_object_file <- file.path(
  object_dir,
  "05_candidate_revSC_subclustered.rds"
)

# Table subdirectories.
child_table_dir <- file.path(table_dir, "candidate_revSC")
findmarker_table_dir <- file.path(child_table_dir, "FindAllMarkers")

# Plot subdirectories.
child_pca_plot_dir <- file.path(plot_dir, "candidate_revSC_PCA")
child_diagnostic_umap_dir <- file.path(
  plot_dir,
  "candidate_revSC_diagnostic_UMAPs"
)
subcluster_umap_dir <- file.path(
  plot_dir,
  "candidate_revSC_cluster_UMAPs"
)
clustree_plot_dir <- file.path(plot_dir, "candidate_revSC_clustree")
condition_composition_plot_dir <- file.path(
  plot_dir,
  "candidate_revSC_condition_composition"
)

all_output_dirs <- c(
  base_out_dir,
  object_dir,
  table_dir,
  plot_dir,
  log_dir,
  child_table_dir,
  findmarker_table_dir,
  child_pca_plot_dir,
  child_diagnostic_umap_dir,
  subcluster_umap_dir,
  clustree_plot_dir,
  condition_composition_plot_dir
)

for (d in all_output_dirs) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# Broad cluster to extract as the candidate revSC population.
# Keep the value quoted even when the cluster label is numeric.
candidate_revSC_cluster <- settings$candidate_cluster

# Explicit broad-cluster metadata column created by the preceding script.
final_broad_cluster_col <- config$metadata_columns$final_broad_cluster

# Metadata fields.
sample_var <- config$metadata_columns$sample
condition_var <- config$metadata_columns$condition
biological_replicate_var <- config$metadata_columns$biological_replicate
layer_split_var <- sample_var

# Preferred condition order and consistent condition colours.
condition_levels <- unlist(config$conditions$order, use.names = FALSE)
condition_colours <- unlist(config$conditions$colours)

# Child-object preprocessing settings.
normalization_scale_factor <- settings$normalization_scale_factor
child_hvg_strategy <- settings$hvg_strategy
child_n_variable_features <- settings$n_variable_features
child_n_pcs_to_compute <- settings$n_pcs_to_compute

# PROVISIONAL: inspect the child elbow plot, then update config.yaml and rerun.
subcluster_n_pcs_for_downstream <- settings$n_pcs_for_downstream

# Candidate-revSC resolution sweep.
subcluster_resolutions <- as.numeric(unlist(settings$resolutions, use.names = FALSE))
marker_resolutions_to_run <- as.numeric(unlist(settings$marker_resolutions, use.names = FALSE))

# Clustering settings retained from the broad workflow.
cluster_algorithm <- settings$algorithm
cluster_algorithm_name <- settings$algorithm_name
random_seed <- config$project$random_seed

# UMAP diagnostics requested for the child object.
qc_features_to_plot <- unlist(settings$qc_features_to_plot, use.names = FALSE)

# Optional FindAllMarkers analysis.
# Leave FALSE for the initial PCA and resolution-assessment run.
run_find_markers <- settings$run_find_markers
marker_only_pos <- settings$marker_only_positive
marker_min_pct <- settings$marker_min_pct
marker_logfc_threshold <- settings$marker_logfc_threshold

set.seed(random_seed)

# HELPER FUNCTIONS

save_plot <- function(plot_object, filename, width = 8, height = 6) {
  ggsave(
    filename = filename,
    plot = plot_object,
    width = width,
    height = height,
    dpi = 300,
    bg = "white",
    limitsize = FALSE
  )
}

safe_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9_]+", "_", x)
  x <- gsub("_+", "_", x)
  x <- gsub("^_|_$", "", x)
  x
}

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

get_gene_symbols <- function(object, feature_ids = rownames(object)) {
  annotations <- object@misc$gene_annotations

  if (
    is.null(annotations) ||
    !"gene_symbol" %in% colnames(annotations)
  ) {
    symbols <- feature_ids
    names(symbols) <- feature_ids
    return(symbols)
  }

  idx <- match(feature_ids, rownames(annotations))
  symbols <- as.character(annotations[idx, "gene_symbol"])
  replace_with_id <- is.na(symbols) | symbols == ""
  symbols[replace_with_id] <- feature_ids[replace_with_id]
  names(symbols) <- feature_ids
  symbols
}

make_condition_factor <- function(values, preferred_levels) {
  values <- as.character(values)
  observed <- unique(values[!is.na(values) & values != ""])
  levels_use <- c(
    preferred_levels[preferred_levels %in% observed],
    setdiff(observed, preferred_levels)
  )
  factor(values, levels = levels_use)
}

complete_condition_palette <- function(condition_factor, palette) {
  levels_use <- levels(condition_factor)
  missing_levels <- setdiff(levels_use, names(palette))

  if (length(missing_levels) > 0) {
    extra_colours <- grDevices::hcl.colors(
      n = length(missing_levels),
      palette = "Dark 3"
    )
    names(extra_colours) <- missing_levels
    palette <- c(palette, extra_colours)
  }

  palette[levels_use]
}

make_cluster_size_table <- function(object, cluster_col, resolution_value) {
  cluster_factor <- sort_numeric_factor(object@meta.data[[cluster_col]])
  out <- as.data.frame(
    table(cluster = cluster_factor),
    stringsAsFactors = FALSE
  )
  colnames(out)[2] <- "n_cells"
  out$resolution <- resolution_value
  out$proportion_of_cells <- out$n_cells / ncol(object)
  out[, c("resolution", "cluster", "n_cells", "proportion_of_cells")]
}

make_condition_composition_table <- function(
    object,
    cluster_col,
    condition_col,
    resolution_value
) {
  cluster_values <- sort_numeric_factor(object@meta.data[[cluster_col]])
  condition_values <- object@meta.data[[condition_col]]

  out <- as.data.frame(
    table(
      cluster = cluster_values,
      condition = condition_values
    ),
    stringsAsFactors = FALSE
  )

  out <- out[out$Freq > 0, , drop = FALSE]
  colnames(out)[3] <- "cell_count"
  colnames(out)[2] <- condition_col

  out$proportion_within_cluster <- out$cell_count /
    ave(out$cell_count, out$cluster, FUN = sum)
  out$resolution <- resolution_value

  out[, c(
    "resolution",
    "cluster",
    condition_col,
    "cell_count",
    "proportion_within_cluster"
  )]
}

make_condition_composition_plot <- function(
    composition_table,
    condition_col,
    resolution_value,
    condition_palette,
    output_file
) {
  plot_df <- composition_table[
    abs(composition_table$resolution - resolution_value) < 1e-8,
    ,
    drop = FALSE
  ]

  if (nrow(plot_df) == 0) {
    warning(
      "No condition-composition data available for resolution ",
      resolution_value,
      "."
    )
    return(invisible(NULL))
  }

  plot_df$cluster <- sort_numeric_factor(plot_df$cluster)

  p <- ggplot(
    plot_df,
    aes(
      x = cluster,
      y = proportion_within_cluster,
      fill = .data[[condition_col]]
    )
  ) +
    geom_col(width = 0.9) +
    scale_y_continuous(
      labels = function(x) paste0(round(100 * x), "%"),
      expand = c(0, 0)
    ) +
    scale_fill_manual(
      values = condition_palette,
      drop = FALSE
    ) +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid.major.x = element_blank()
    ) +
    labs(
      x = paste0("Subcluster at resolution ", resolution_label(resolution_value)),
      y = "Condition contribution within subcluster",
      fill = condition_col,
      title = paste0(
        "Condition composition of candidate-revSC subclusters, resolution ",
        resolution_label(resolution_value)
      )
    )

  save_plot(
    p,
    output_file,
    width = max(9, 0.55 * length(unique(plot_df$cluster)) + 6),
    height = 7
  )

  invisible(NULL)
}

write_umap_embedding_table <- function(
    object,
    reduction_name,
    metadata_cols,
    cluster_cols,
    output_file
) {
  embeddings <- as.data.frame(Embeddings(object[[reduction_name]]))
  embeddings <- embeddings[colnames(object), , drop = FALSE]
  embeddings$cell <- rownames(embeddings)
  embeddings <- embeddings[
    ,
    c("cell", setdiff(colnames(embeddings), "cell")),
    drop = FALSE
  ]

  metadata_cols <- intersect(metadata_cols, colnames(object@meta.data))
  cluster_cols <- intersect(cluster_cols, colnames(object@meta.data))
  cols_to_add <- unique(c(metadata_cols, cluster_cols))

  if (length(cols_to_add) > 0) {
    embeddings <- cbind(
      embeddings,
      object@meta.data[embeddings$cell, cols_to_add, drop = FALSE]
    )
  }

  write.csv(embeddings, output_file, row.names = FALSE)
  invisible(NULL)
}

# LOAD THE DEFINITIVE BROAD-CLUSTERED PARENT OBJECT

if (!file.exists(input_rds)) {
  stop(
    "The definitive broad-clustered input object was not found: ",
    input_rds,
    "\nRun 08_set_final_resolution.R first."
  )
}

message("Reading definitive broad-clustered parent object: ", input_rds)
obs <- readRDS(input_rds)
DefaultAssay(obs) <- "RNA"

required_metadata <- c(
  sample_var,
  condition_var,
  final_broad_cluster_col
)
missing_metadata <- setdiff(required_metadata, colnames(obs@meta.data))

if (length(missing_metadata) > 0) {
  stop(
    "The parent object is missing required metadata column(s): ",
    paste(missing_metadata, collapse = ", ")
  )
}

obs[[sample_var]] <- droplevels(
  factor(as.character(obs[[sample_var, drop = TRUE]]))
)
obs$orig.ident <- obs[[sample_var, drop = TRUE]]
obs[[condition_var]] <- make_condition_factor(
  obs[[condition_var, drop = TRUE]],
  condition_levels
)
obs[[final_broad_cluster_col]] <- sort_numeric_factor(
  obs[[final_broad_cluster_col, drop = TRUE]]
)

if (cluster_algorithm == 4 && !requireNamespace("leidenbase", quietly = TRUE)) {
  warning(
    "Leiden clustering may require the leidenbase package in this Seurat setup."
  )
}

# Read broad-clustering provenance from the parent object when available. These
# values are recorded in the child outputs but are not used to recluster the
# parent object in this script.
parent_clustering_info <- obs@misc$final_broad_clustering

final_broad_resolution <- if (
  !is.null(parent_clustering_info$final_broad_resolution)
) {
  parent_clustering_info$final_broad_resolution
} else {
  NA_real_
}

broad_dims_use <- if (!is.null(parent_clustering_info$dims_used)) {
  parent_clustering_info$dims_used
} else {
  integer(0)
}

broad_object_file <- input_rds

message(
  "Loaded ",
  format(ncol(obs), big.mark = ","),
  " cells and ",
  format(nrow(obs), big.mark = ","),
  " features."
)

# SELECT THE CANDIDATE revSC BROAD CLUSTER

candidate_revSC_cluster <- as.character(candidate_revSC_cluster)
parent_cluster_values <- as.character(obs@meta.data[[final_broad_cluster_col]])

available_broad_clusters <- sort(unique(parent_cluster_values))
if (!candidate_revSC_cluster %in% available_broad_clusters) {
  stop(
    "candidate_revSC_cluster = '",
    candidate_revSC_cluster,
    "' was not found. Available broad clusters are: ",
    paste(available_broad_clusters, collapse = ", ")
  )
}

target_cells <- colnames(obs)[parent_cluster_values == candidate_revSC_cluster]

if (length(target_cells) < 3) {
  stop(
    "The selected candidate-revSC cluster contains fewer than three cells and ",
    "cannot be subclustered."
  )
}

message(
  "Selected broad cluster ",
  candidate_revSC_cluster,
  " as candidate revSC: ",
  format(length(target_cells), big.mark = ","),
  " cells."
)

# Build a fresh child object from raw counts. This avoids inheriting the broad
# PCA, UMAP, neighbour graph, scaled data, or active clustering identity.
parent_counts <- GetAssayData(obs, assay = "RNA", layer = "counts")
target_counts <- parent_counts[, target_cells, drop = FALSE]

keep_features <- Matrix::rowSums(target_counts > 0) > 0
target_counts <- target_counts[keep_features, , drop = FALSE]

parent_metadata <- obs@meta.data[target_cells, , drop = FALSE]

candidate_revSC <- CreateSeuratObject(
  counts = target_counts,
  project = "candidate_revSC",
  min.cells = 0,
  min.features = 0
)

# Add inherited metadata without replacing the newly calculated nCount_RNA and
# nFeature_RNA values in the fresh child object.
metadata_to_add <- parent_metadata[
  colnames(candidate_revSC),
  setdiff(
    colnames(parent_metadata),
    c("orig.ident", "nCount_RNA", "nFeature_RNA", "seurat_clusters")
  ),
  drop = FALSE
]
candidate_revSC <- AddMetaData(candidate_revSC, metadata = metadata_to_add)

DefaultAssay(candidate_revSC) <- "RNA"
candidate_revSC[[sample_var]] <- droplevels(
  factor(as.character(candidate_revSC[[sample_var, drop = TRUE]]))
)
candidate_revSC$orig.ident <- candidate_revSC[[sample_var, drop = TRUE]]
candidate_revSC[[condition_var]] <- make_condition_factor(
  candidate_revSC[[condition_var, drop = TRUE]],
  condition_levels
)
candidate_revSC[[final_broad_cluster_col]] <- factor(
  as.character(candidate_revSC[[final_broad_cluster_col, drop = TRUE]])
)
candidate_revSC$candidate_revSC_parent_cluster <- factor(
  rep(candidate_revSC_cluster, ncol(candidate_revSC)),
  levels = candidate_revSC_cluster
)

# Preserve gene annotations for feature-ID to gene-symbol conversion.
if (!is.null(obs@misc$gene_annotations)) {
  candidate_revSC@misc$gene_annotations <- obs@misc$gene_annotations[
    rownames(candidate_revSC),
    ,
    drop = FALSE
  ]
}

rm(parent_counts, target_counts)
gc()

# Candidate-revSC membership and sample/condition support tables.
child_membership_cols <- intersect(
  c(
    sample_var,
    condition_var,
    biological_replicate_var,
    qc_features_to_plot,
    final_broad_cluster_col,
    "candidate_revSC_parent_cluster"
  ),
  colnames(candidate_revSC@meta.data)
)

child_membership <- data.frame(
  cell = colnames(candidate_revSC),
  candidate_revSC@meta.data[
    colnames(candidate_revSC),
    child_membership_cols,
    drop = FALSE
  ],
  check.names = FALSE
)
write.csv(
  child_membership,
  file.path(child_table_dir, "candidate_revSC_cell_membership.csv"),
  row.names = FALSE
)

child_sample_condition_counts <- as.data.frame(
  table(
    sample = candidate_revSC[[sample_var, drop = TRUE]],
    condition = candidate_revSC[[condition_var, drop = TRUE]]
  ),
  stringsAsFactors = FALSE
)
colnames(child_sample_condition_counts)[3] <- "cell_count"
child_sample_condition_counts <- child_sample_condition_counts[
  child_sample_condition_counts$cell_count > 0,
  ,
  drop = FALSE
]
write.csv(
  child_sample_condition_counts,
  file.path(child_table_dir, "candidate_revSC_cell_counts_by_sample_condition.csv"),
  row.names = FALSE
)

# CHILD-SPECIFIC NORMALIZATION AND HVG SELECTION

child_hvg_strategy <- match.arg(
  child_hvg_strategy,
  choices = c("layer_aware", "pooled")
)

sample_cell_counts <- as.data.frame(
  table(sample = candidate_revSC[[sample_var, drop = TRUE]]),
  stringsAsFactors = FALSE
)
colnames(sample_cell_counts)[2] <- "n_candidate_revSC_cells"
write.csv(
  sample_cell_counts,
  file.path(child_table_dir, "candidate_revSC_cell_counts_by_sample.csv"),
  row.names = FALSE
)

if (child_hvg_strategy == "layer_aware") {
  message(
    "Splitting the candidate-revSC RNA assay by ",
    layer_split_var,
    " for layer-aware normalization and HVG selection."
  )

  candidate_revSC[["RNA"]] <- split(
    candidate_revSC[["RNA"]],
    f = candidate_revSC[[layer_split_var, drop = TRUE]]
  )

  candidate_revSC <- NormalizeData(
    candidate_revSC,
    assay = "RNA",
    normalization.method = "LogNormalize",
    scale.factor = normalization_scale_factor,
    verbose = FALSE
  )

  candidate_revSC <- tryCatch(
    FindVariableFeatures(
      candidate_revSC,
      assay = "RNA",
      selection.method = "vst",
      nfeatures = child_n_variable_features,
      verbose = FALSE
    ),
    error = function(e) {
      stop(
        "Layer-aware HVG selection failed. Inspect ",
        "candidate_revSC_cell_counts_by_sample.csv. If some samples contain too ",
        "few target cells, set seurat_subclustering.hvg_strategy to 'pooled' in config.yaml and rerun. ",
        "Original error: ",
        conditionMessage(e)
      )
    }
  )

  hvg_by_layer <- VariableFeatures(
    candidate_revSC,
    assay = "RNA",
    method = "vst",
    layer = NA,
    simplify = FALSE,
    nfeatures = child_n_variable_features
  )

  consensus_hvg_ids <- VariableFeatures(
    candidate_revSC,
    assay = "RNA",
    method = "vst",
    layer = NA,
    simplify = TRUE,
    nfeatures = child_n_variable_features
  )

  hvg_by_layer_table <- do.call(
    rbind,
    lapply(names(hvg_by_layer), function(layer_name) {
      features <- hvg_by_layer[[layer_name]]
      data.frame(
        sample = sub("^counts\\.", "", layer_name),
        layer = layer_name,
        rank_within_layer = seq_along(features),
        feature_id = features,
        gene_symbol = unname(
          get_gene_symbols(candidate_revSC, features)[features]
        ),
        stringsAsFactors = FALSE
      )
    })
  )

  if (!is.null(hvg_by_layer_table) && nrow(hvg_by_layer_table) > 0) {
    write.csv(
      hvg_by_layer_table,
      file.path(
        child_table_dir,
        "candidate_revSC_variable_features_by_sample_layer.csv"
      ),
      row.names = FALSE
    )
  }

  # The target-specific consensus HVGs have now been selected. Rejoin counts and
  # normalized data before global scaling, PCA, and marker testing.
  candidate_revSC <- JoinLayers(candidate_revSC, assay = "RNA")
} else {
  message("Using pooled normalization and pooled HVG selection in the child object.")

  candidate_revSC <- NormalizeData(
    candidate_revSC,
    assay = "RNA",
    normalization.method = "LogNormalize",
    scale.factor = normalization_scale_factor,
    verbose = FALSE
  )

  candidate_revSC <- FindVariableFeatures(
    candidate_revSC,
    assay = "RNA",
    selection.method = "vst",
    nfeatures = child_n_variable_features,
    verbose = FALSE
  )

  consensus_hvg_ids <- VariableFeatures(candidate_revSC)
  hvg_by_layer <- list(pooled = consensus_hvg_ids)
}

consensus_hvg_ids <- unique(consensus_hvg_ids)
consensus_hvg_ids <- consensus_hvg_ids[
  consensus_hvg_ids %in% rownames(candidate_revSC)
]

if (length(consensus_hvg_ids) < 2) {
  stop("Fewer than two target-specific variable features were retained.")
}

VariableFeatures(candidate_revSC) <- consensus_hvg_ids

child_gene_symbols <- get_gene_symbols(candidate_revSC, consensus_hvg_ids)
child_hvg_table <- data.frame(
  rank = seq_along(consensus_hvg_ids),
  feature_id = consensus_hvg_ids,
  gene_symbol = unname(child_gene_symbols[consensus_hvg_ids]),
  stringsAsFactors = FALSE
)
write.csv(
  child_hvg_table,
  file.path(child_table_dir, "candidate_revSC_variable_features.csv"),
  row.names = FALSE
)

# CHILD-SPECIFIC SCALING AND PCA

message(
  "Scaling ",
  length(consensus_hvg_ids),
  " candidate-revSC variable features across all target cells."
)

candidate_revSC <- ScaleData(
  candidate_revSC,
  assay = "RNA",
  features = consensus_hvg_ids,
  verbose = FALSE
)

child_n_pcs_actual <- min(
  child_n_pcs_to_compute,
  ncol(candidate_revSC) - 1L,
  length(consensus_hvg_ids) - 1L
)

if (child_n_pcs_actual < 2) {
  stop("Too few cells or variable features are available to compute a useful PCA.")
}

message(
  "Running candidate-revSC PCA with ",
  child_n_pcs_actual,
  " PCs."
)

candidate_revSC <- RunPCA(
  candidate_revSC,
  assay = "RNA",
  features = consensus_hvg_ids,
  npcs = child_n_pcs_actual,
  seed.use = random_seed,
  verbose = FALSE
)

p_child_elbow <- ElbowPlot(
  candidate_revSC,
  ndims = child_n_pcs_actual
) +
  ggtitle("Candidate-revSC PCA elbow plot")

save_plot(
  p_child_elbow,
  file.path(child_pca_plot_dir, "candidate_revSC_PCA_elbow_plot.png"),
  width = 8,
  height = 6
)

if (subcluster_n_pcs_for_downstream > child_n_pcs_actual) {
  warning(
    "subcluster_n_pcs_for_downstream was reduced from ",
    subcluster_n_pcs_for_downstream,
    " to the ",
    child_n_pcs_actual,
    " PCs actually available."
  )
}

subcluster_dims_use <- seq_len(
  min(subcluster_n_pcs_for_downstream, child_n_pcs_actual)
)

if (length(subcluster_dims_use) < 2) {
  stop("At least two PCs are required for the subclustering workflow.")
}

# CHILD NEIGHBOUR GRAPH, RESOLUTION SWEEP, AND UMAP

message(
  "Building candidate-revSC SNN graph with PCs ",
  paste(subcluster_dims_use, collapse = ","),
  "."
)

candidate_revSC <- FindNeighbors(
  candidate_revSC,
  reduction = "pca",
  dims = subcluster_dims_use,
  graph.name = c("candidate_revSC_nn", "candidate_revSC_snn"),
  verbose = FALSE
)

subcluster_resolution_cols <- paste0(
  "subcluster_res.",
  vapply(subcluster_resolutions, resolution_label, character(1))
)

for (i in seq_along(subcluster_resolutions)) {
  res <- subcluster_resolutions[i]
  cluster_col <- subcluster_resolution_cols[i]

  message(
    "Clustering candidate-revSC cells at resolution ",
    resolution_label(res),
    " with ",
    cluster_algorithm_name,
    "."
  )

  candidate_revSC <- FindClusters(
    candidate_revSC,
    graph.name = "candidate_revSC_snn",
    resolution = res,
    algorithm = cluster_algorithm,
    random.seed = random_seed,
    cluster.name = cluster_col,
    verbose = FALSE
  )

  candidate_revSC[[cluster_col]] <- sort_numeric_factor(
    candidate_revSC@meta.data[[cluster_col]]
  )
}

child_umap_reduction <- "umap.candidate_revSC"
if (child_umap_reduction %in% Reductions(candidate_revSC)) {
  candidate_revSC[[child_umap_reduction]] <- NULL
}

message("Running candidate-revSC UMAP from the new target-specific PCA.")
candidate_revSC <- RunUMAP(
  candidate_revSC,
  reduction = "pca",
  dims = subcluster_dims_use,
  reduction.name = child_umap_reduction,
  reduction.key = "UMAPrevSC_",
  seed.use = random_seed,
  verbose = FALSE
)

# CHILD UMAP DIAGNOSTICS

child_condition_palette <- complete_condition_palette(
  candidate_revSC[[condition_var, drop = TRUE]],
  condition_colours
)

p_child_condition <- DimPlot(
  candidate_revSC,
  reduction = child_umap_reduction,
  group.by = condition_var,
  cols = unname(child_condition_palette)
) +
  ggtitle("Candidate-revSC UMAP coloured by condition")

save_plot(
  p_child_condition,
  file.path(
    child_diagnostic_umap_dir,
    "UMAP_candidate_revSC_by_condition.png"
  ),
  width = 10,
  height = 8
)

p_child_sample <- DimPlot(
  candidate_revSC,
  reduction = child_umap_reduction,
  group.by = sample_var
) +
  ggtitle("Candidate-revSC UMAP coloured by sample")

save_plot(
  p_child_sample,
  file.path(
    child_diagnostic_umap_dir,
    "UMAP_candidate_revSC_by_sample.png"
  ),
  width = 11,
  height = 8
)

present_qc_features <- intersect(
  qc_features_to_plot,
  colnames(candidate_revSC@meta.data)
)

if (length(present_qc_features) > 0) {
  p_child_qc <- FeaturePlot(
    candidate_revSC,
    reduction = child_umap_reduction,
    features = present_qc_features,
    ncol = 2,
    order = TRUE
  )

  save_plot(
    p_child_qc,
    file.path(
      child_diagnostic_umap_dir,
      "UMAP_candidate_revSC_QC_metadata.png"
    ),
    width = 12,
    height = 5 * ceiling(length(present_qc_features) / 2)
  )
}

# UMAP coloured by each tested subclustering resolution.
for (i in seq_along(subcluster_resolutions)) {
  res <- subcluster_resolutions[i]
  cluster_col <- subcluster_resolution_cols[i]

  p_clusters <- DimPlot(
    candidate_revSC,
    reduction = child_umap_reduction,
    group.by = cluster_col,
    label = TRUE,
    repel = TRUE
  ) +
    ggtitle(
      paste0(
        "Candidate-revSC subclusters, resolution ",
        resolution_label(res),
        ", PCs 1:",
        length(subcluster_dims_use),
        ", ",
        cluster_algorithm_name
      )
    )

  save_plot(
    p_clusters,
    file.path(
      subcluster_umap_dir,
      paste0(
        "UMAP_candidate_revSC_clusters_res_",
        safe_filename(resolution_label(res)),
        ".png"
      )
    ),
    width = 10,
    height = 8
  )
}

# CLUSTREE OUTPUTS


message("Saving candidate-revSC clustree plots.")

p_clustree <- clustree::clustree(
  candidate_revSC@meta.data,
  prefix = "subcluster_res."
) +
  ggtitle(
    paste0(
      "Candidate-revSC resolution sweep, PCs 1:",
      length(subcluster_dims_use)
    )
  )

save_plot(
  p_clustree,
  file.path(
    clustree_plot_dir,
    "clustree_candidate_revSC_res_0.2_to_0.8.png"
  ),
  width = 12,
  height = 8
)

tryCatch(
  {
    p_clustree_sc3 <- clustree::clustree(
      candidate_revSC@meta.data,
      prefix = "subcluster_res.",
      node_colour = "sc3_stability"
    ) +
      ggtitle(
        paste0(
          "Candidate-revSC resolution sweep coloured by SC3 stability, PCs 1:",
          length(subcluster_dims_use)
        )
      )

    save_plot(
      p_clustree_sc3,
      file.path(
        clustree_plot_dir,
        "clustree_candidate_revSC_res_0.2_to_0.8_SC3_stability.png"
      ),
      width = 12,
      height = 8
    )
  },
  error = function(e) {
    warning(
      "Could not save the SC3-stability clustree: ",
      conditionMessage(e),
      call. = FALSE
    )
  }
)

# CLUSTER-SIZE AND CONDITION-COMPOSITION OUTPUTS

subcluster_size_tables <- do.call(
  rbind,
  lapply(seq_along(subcluster_resolutions), function(i) {
    make_cluster_size_table(
      candidate_revSC,
      subcluster_resolution_cols[i],
      subcluster_resolutions[i]
    )
  })
)

write.csv(
  subcluster_size_tables,
  file.path(child_table_dir, "candidate_revSC_cluster_sizes_by_resolution.csv"),
  row.names = FALSE
)

subcluster_resolution_summary <- do.call(
  rbind,
  lapply(split(subcluster_size_tables, subcluster_size_tables$resolution), function(tab) {
    data.frame(
      resolution = unique(tab$resolution),
      n_clusters = nrow(tab),
      min_cluster_cells = min(tab$n_cells),
      median_cluster_cells = median(tab$n_cells),
      max_cluster_cells = max(tab$n_cells),
      n_clusters_lt_20_cells = sum(tab$n_cells < 20),
      stringsAsFactors = FALSE
    )
  })
)

write.csv(
  subcluster_resolution_summary,
  file.path(child_table_dir, "candidate_revSC_resolution_summary.csv"),
  row.names = FALSE
)

condition_composition <- do.call(
  rbind,
  lapply(seq_along(subcluster_resolutions), function(i) {
    make_condition_composition_table(
      candidate_revSC,
      subcluster_resolution_cols[i],
      condition_var,
      subcluster_resolutions[i]
    )
  })
)

write.csv(
  condition_composition,
  file.path(
    child_table_dir,
    "candidate_revSC_cluster_composition_by_condition.csv"
  ),
  row.names = FALSE
)

for (res in subcluster_resolutions) {
  make_condition_composition_plot(
    composition_table = condition_composition,
    condition_col = condition_var,
    resolution_value = res,
    condition_palette = child_condition_palette,
    output_file = file.path(
      condition_composition_plot_dir,
      paste0(
        "candidate_revSC_condition_composition_res_",
        safe_filename(resolution_label(res)),
        ".png"
      )
    )
  )
}

# UMAP table with metadata and all tested resolution assignments.
write_umap_embedding_table(
  object = candidate_revSC,
  reduction_name = child_umap_reduction,
  metadata_cols = c(
    sample_var,
    condition_var,
    biological_replicate_var,
    present_qc_features,
    final_broad_cluster_col,
    "candidate_revSC_parent_cluster"
  ),
  cluster_cols = subcluster_resolution_cols,
  output_file = file.path(
    child_table_dir,
    "candidate_revSC_UMAP_embeddings_with_subcluster_assignments.csv"
  )
)

# OPTIONAL FindAllMarkers FOR RESOLUTIONS 0.3-0.6

if (isTRUE(run_find_markers)) {
  message("Running FindAllMarkers for all candidate-revSC resolutions.")

  all_child_gene_symbols <- get_gene_symbols(candidate_revSC)

  for (res in marker_resolutions_to_run) {
    cluster_col <- paste0("subcluster_res.", resolution_label(res))

    message(
      "Running FindAllMarkers for candidate-revSC resolution ",
      resolution_label(res),
      "."
    )

    Idents(candidate_revSC) <- cluster_col

    n_clusters_at_resolution <- length(unique(as.character(Idents(candidate_revSC))))

    if (n_clusters_at_resolution < 2) {
      warning(
        "Skipping marker testing at resolution ",
        resolution_label(res),
        " because only one subcluster was found. An empty CSV will be written."
      )
      markers <- data.frame()
    } else {
      markers <- tryCatch(
        FindAllMarkers(
          candidate_revSC,
          assay = "RNA",
          only.pos = marker_only_pos,
          min.pct = marker_min_pct,
          logfc.threshold = marker_logfc_threshold
        ),
        error = function(e) {
          warning(
            "FindAllMarkers failed at resolution ",
            resolution_label(res),
            ": ",
            conditionMessage(e),
            ". An empty CSV will be written.",
            call. = FALSE
          )
          data.frame()
        }
      )
    }

    if ("gene" %in% colnames(markers)) {
      markers$feature_id <- as.character(markers$gene)
      markers$gene_symbol <- unname(
        all_child_gene_symbols[markers$feature_id]
      )
    }
    markers$resolution <- rep(res, nrow(markers))
    markers$cluster_column <- rep(cluster_col, nrow(markers))

    preferred_front_cols <- intersect(
      c(
        "resolution",
        "cluster_column",
        "cluster",
        "gene",
        "feature_id",
        "gene_symbol"
      ),
      colnames(markers)
    )
    markers <- markers[
      ,
      c(preferred_front_cols, setdiff(colnames(markers), preferred_front_cols)),
      drop = FALSE
    ]

    write.csv(
      markers,
      file.path(
        findmarker_table_dir,
        paste0(
          "FindAllMarkers_res_",
          resolution_label(res),
          ".csv"
        )
      ),
      row.names = FALSE
    )
  }
} else {
  message(
    "Skipping FindAllMarkers because seurat_subclustering.run_find_markers is false in config.yaml."
  )
}

# RECORD PARAMETERS AND SAVE THE CHILD OBJECT

# FindClusters overwrites the generic seurat_clusters column at each iteration.
# Remove it so the last tested resolution (0.6) is not mistaken for a declared
# final subclustering. All explicit subcluster_res.* columns remain available.
if ("seurat_clusters" %in% colnames(candidate_revSC@meta.data)) {
  candidate_revSC[["seurat_clusters"]] <- NULL
}
Idents(candidate_revSC) <- final_broad_cluster_col

candidate_revSC@misc$subclustering <- list(
  parent_object_file = input_rds,
  parent_broad_resolution = final_broad_resolution,
  parent_broad_dims_used = broad_dims_use,
  parent_cluster_column = final_broad_cluster_col,
  parent_cluster_selected = candidate_revSC_cluster,
  biological_annotation_performed = FALSE,
  normalization_method = "LogNormalize",
  normalization_scale_factor = normalization_scale_factor,
  hvg_strategy = child_hvg_strategy,
  variable_feature_method = "vst",
  requested_variable_features = child_n_variable_features,
  variable_features_retained = length(consensus_hvg_ids),
  n_pcs_requested_to_compute = child_n_pcs_to_compute,
  n_pcs_computed = child_n_pcs_actual,
  n_pcs_for_downstream_requested = subcluster_n_pcs_for_downstream,
  dims_used_for_neighbours_umap_clustering = subcluster_dims_use,
  neighbour_graph = "candidate_revSC_snn",
  clustering_algorithm = cluster_algorithm,
  clustering_algorithm_name = cluster_algorithm_name,
  resolutions_tested = subcluster_resolutions,
  resolution_columns = subcluster_resolution_cols,
  final_subclustering_resolution_selected = FALSE,
  random_seed = random_seed,
  FindAllMarkers_run = run_find_markers,
  FindAllMarkers_only_pos = marker_only_pos,
  FindAllMarkers_min_pct = marker_min_pct,
  FindAllMarkers_logfc_threshold = marker_logfc_threshold
)

analysis_parameters <- data.frame(
  parameter = c(
    "parent_object_file",
    "base_output_directory",
    "child_object_file",
    "parent_broad_resolution",
    "parent_cluster_column",
    "candidate_revSC_cluster",
    "parent_broad_dims_used",
    "cluster_algorithm",
    "cluster_algorithm_name",
    "child_hvg_strategy",
    "child_requested_variable_features",
    "child_variable_features_retained",
    "child_PCs_requested_to_compute",
    "child_PCs_computed",
    "subcluster_PCs_requested_for_downstream",
    "subcluster_dims_used",
    "subcluster_resolutions",
    "run_find_markers",
    "marker_only_pos",
    "marker_min_pct",
    "marker_logfc_threshold",
    "random_seed",
    "Seurat_version",
    "clustree_version"
  ),
  value = c(
    input_rds,
    base_out_dir,
    child_object_file,
    ifelse(
      is.na(final_broad_resolution),
      "not recorded in parent object",
      resolution_label(final_broad_resolution)
    ),
    final_broad_cluster_col,
    candidate_revSC_cluster,
    if (
      length(broad_dims_use) == 0
    ) {
      "not recorded in parent object"
    } else {
      paste(broad_dims_use, collapse = ",")
    },
    as.character(cluster_algorithm),
    cluster_algorithm_name,
    child_hvg_strategy,
    as.character(child_n_variable_features),
    as.character(length(consensus_hvg_ids)),
    as.character(child_n_pcs_to_compute),
    as.character(child_n_pcs_actual),
    as.character(subcluster_n_pcs_for_downstream),
    paste(subcluster_dims_use, collapse = ","),
    paste(
      vapply(subcluster_resolutions, resolution_label, character(1)),
      collapse = ","
    ),
    as.character(run_find_markers),
    as.character(marker_only_pos),
    as.character(marker_min_pct),
    as.character(marker_logfc_threshold),
    as.character(random_seed),
    as.character(utils::packageVersion("Seurat")),
    as.character(utils::packageVersion("clustree"))
  ),
  stringsAsFactors = FALSE
)

write.csv(
  analysis_parameters,
  file.path(table_dir, "subclustering_analysis_parameters.csv"),
  row.names = FALSE
)

write.csv(
  data.frame(PC = subcluster_dims_use),
  file.path(
    child_table_dir,
    "candidate_revSC_PCs_used_for_subclustering.csv"
  ),
  row.names = FALSE
)

message("Saving candidate-revSC child object: ", child_object_file)
saveRDS(candidate_revSC, child_object_file)

capture.output(sessionInfo(), file = file.path(log_dir, "sessionInfo.txt"))

message("Done.")
message("Input broad parent object: ", input_rds)
message("Candidate-revSC child object: ", child_object_file)
message("Plots: ", plot_dir)
message("Tables: ", table_dir)
message(
  "Review the child PCA elbow plot and then update ",
  "subcluster_n_pcs_for_downstream before choosing a final subclustering."
)
