# SAMPLE-AWARE NORMALISATION AND DIMENSIONAL REDUCTION
#
# Purpose:
#   Normalise the Epcam-positive cells, select variable features across sample
#   layers, scale the joined RNA assay and calculate the unintegrated PCA used
#   in the downstream analysis.
#
# Input:
#   Seurat_Epcam_subset/objects/02c_Epcam_positive_counts_post_QC.rds, produced
#   by 02_filter_epcam.R.
#
# Output:
#   Split-layer and joined PCA objects, diagnostic plots, parameter tables and
#   logs beneath Seurat_Epcam_midprocessing/normalization_dimenreduction.
#
# Prerequisite:
#   02_filter_epcam.R must have completed successfully.
#
# Configuration:
#   Normalisation, feature-selection and PCA settings are in config.yaml.
#
# Important:
#   - This script starts from the post-QC, post-Epcam-filter object.
#   - It performs normalisation, HVG selection, scaling and PCA.
#   - No integration or batch correction is performed.

library(Seurat)
library(ggplot2)

# CONFIGURATION

config <- yaml::read_yaml("config.yaml")
path_settings <- config$paths
project_paths <- lapply(
  path_settings[setdiff(names(path_settings), "io_root")],
  function(relative_path) file.path(path_settings$io_root, relative_path)
)
settings <- config$normalization

input_rds <- file.path(
  project_paths$epcam_subset,
  "objects",
  "02c_Epcam_positive_counts_post_QC.rds"
)

base_out_dir <- project_paths$midprocessing
out_dir <- file.path(base_out_dir, "normalization_dimenreduction")

sample_var <- config$metadata_columns$sample
layer_split_var <- sample_var
library_var <- config$metadata_columns$sequencing_library

normalization_scale_factor <- settings$normalization_scale_factor
n_variable_features <- settings$n_variable_features
n_pcs_to_compute <- settings$n_pcs_to_compute
n_pcs_for_downstream <- settings$n_pcs_for_downstream

top_loadings_per_pc <- settings$top_loadings_per_pc
pcs_for_loading_table <- settings$pcs_for_loading_table
pca_heatmap_cells <- settings$pca_heatmap_cells
pca_heatmap_dims <- settings$pca_heatmap_dims

random_seed <- config$project$random_seed
set.seed(random_seed)

plot_dir <- file.path(out_dir, "plots")
table_dir <- file.path(out_dir, "tables")
object_dir <- file.path(out_dir, "objects")
log_dir <- file.path(out_dir, "logs")

for (d in c(out_dir, plot_dir, table_dir, object_dir, log_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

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
  gsub("[^A-Za-z0-9_]+", "_", x)
}

get_gene_symbols <- function(object, feature_ids) {
  annotations <- object@misc$gene_annotations
  symbols <- as.character(annotations[match(feature_ids, rownames(annotations)), "gene_symbol"])
  symbols[is.na(symbols) | symbols == ""] <- feature_ids[is.na(symbols) | symbols == ""]
  symbols
}

# LOAD OBJECT

message("Reading post-QC count object: ", input_rds)
obs <- readRDS(input_rds)
DefaultAssay(obs) <- "RNA"

obs[[sample_var]] <- factor(as.character(obs[[sample_var, drop = TRUE]]))
obs$orig.ident <- obs[[sample_var, drop = TRUE]]
Idents(obs) <- sample_var

# RECORD SAMPLE ORDER BEFORE SPLITTING

sample_levels <- levels(
  obs[[sample_var, drop = TRUE]]
)

sample_cell_counts <- table(
  factor(
    as.character(obs[[sample_var, drop = TRUE]]),
    levels = sample_levels
  )
)

# SPLIT RNA ASSAY INTO ONE SET OF LAYERS PER SAMPLE

message(
  "Splitting the RNA assay by ",
  layer_split_var,
  " into ",
  length(sample_levels),
  " sample layers."
)

obs[["RNA"]] <- split(
  obs[["RNA"]],
  f = obs[[layer_split_var, drop = TRUE]]
)

message("RNA layers after splitting:")
print(Layers(obs[["RNA"]]))

if (library_var %in% colnames(obs[[]])) {
  library_values <- as.character(obs[[library_var, drop = TRUE]])
  library_levels <- unique(library_values[!is.na(library_values) & library_values != ""])
  library_numbers <- suppressWarnings(as.numeric(sub("^s", "", library_levels)))
  library_levels <- library_levels[order(library_numbers, library_levels)]
  obs[[library_var]] <- factor(library_values, levels = library_levels)
}

message(
  "Loaded ", format(ncol(obs), big.mark = ","), " cells and ",
  format(nrow(obs), big.mark = ","), " features."
)


# NORMALIZATION WITHIN EACH SAMPLE LAYER

message("Log-normalizing each sample-specific RNA count layer.")

obs <- NormalizeData(
  obs,
  assay = "RNA",
  normalization.method = "LogNormalize",
  scale.factor = normalization_scale_factor,
  verbose = FALSE
)

message("RNA layers after normalization:")
print(Layers(obs[["RNA"]]))

# SAMPLE/LAYER MANIFEST

count_layers <- Layers(
  obs[["RNA"]],
  search = "^counts\\."
)

data_layers <- Layers(
  obs[["RNA"]],
  search = "^data\\."
)

count_layer_samples <- sub(
  "^counts\\.",
  "",
  count_layers
)

data_layer_lookup <- setNames(
  data_layers,
  sub("^data\\.", "", data_layers)
)

first_cell_for_sample <- match(
  count_layer_samples,
  as.character(obs[[sample_var, drop = TRUE]])
)

layer_manifest <- data.frame(
  sample = count_layer_samples,
  condition = as.character(
    obs[["condition", drop = TRUE]][first_cell_for_sample]
  ),
  biological_replicate = as.character(
    obs[["biological_replicate", drop = TRUE]][first_cell_for_sample]
  ),
  n_cells = as.integer(
    sample_cell_counts[count_layer_samples]
  ),
  count_layer = count_layers,
  data_layer = unname(
    data_layer_lookup[count_layer_samples]
  ),
  stringsAsFactors = FALSE
)

# Preserve the sample-factor order in the output table.
layer_manifest <- layer_manifest[
  match(sample_levels, layer_manifest$sample),
  ,
  drop = FALSE
]

rownames(layer_manifest) <- NULL

write.csv(
  layer_manifest,
  file.path(
    table_dir,
    "sample_layer_manifest.csv"
  ),
  row.names = FALSE
)

# VARIABLE FEATURES WITHIN EACH SAMPLE LAYER

message(
  "Selecting ",
  n_variable_features,
  " variable features within each sample layer ",
  "and constructing a consensus feature set."
)

obs <- FindVariableFeatures(
  obs,
  assay = "RNA",
  selection.method = "vst",
  nfeatures = n_variable_features,
  verbose = FALSE
)

# VARIABLE FEATURES FROM EACH INDIVIDUAL SAMPLE LAYER

hvg_by_layer <- VariableFeatures(
  obs,
  assay = "RNA",
  method = "vst",
  layer = NA,
  simplify = FALSE,
  nfeatures = n_variable_features
)

# FINAL CONSENSUS VARIABLE-FEATURE SET

consensus_hvg_ids <- VariableFeatures(
  obs,
  assay = "RNA",
  method = "vst",
  layer = NA,
  simplify = TRUE,
  nfeatures = n_variable_features
)

message(
  "Layer-specific HVG lists retrieved: ",
  length(hvg_by_layer)
)

message(
  "Consensus variable features retained: ",
  length(consensus_hvg_ids)
)

# SAMPLE-SPECIFIC MEAN-VARIANCE INFORMATION

hvf_plot_rows <- lapply(
  names(hvg_by_layer),
  function(layer_name) {

    hvf_info <- HVFInfo(
      obs[["RNA"]],
      method = "vst",
      layer = layer_name,
      status = TRUE,
      strip = TRUE
    )

    hvf_info$feature_id <- rownames(hvf_info)
    hvf_info$layer <- layer_name
    hvf_info$sample <- sub(
      "^counts\\.",
      "",
      layer_name
    )

    hvf_info$selected_in_layer <-
      as.logical(hvf_info$variable)

    hvf_info$selected_in_consensus <-
      hvf_info$feature_id %in% consensus_hvg_ids

    hvf_info$selection_status <- ifelse(
      hvf_info$selected_in_layer &
        hvf_info$selected_in_consensus,
      "Layer HVG and consensus HVG",
      ifelse(
        hvf_info$selected_in_layer,
        "Layer HVG only",
        ifelse(
          hvf_info$selected_in_consensus,
          "Consensus HVG, not selected in this layer",
          "Not selected"
        )
      )
    )

    hvf_info
  }
)

hvf_plot_data <- do.call(
  rbind,
  hvf_plot_rows
)

# Remove zero/non-finite values before using a logarithmic x-axis.
hvf_plot_data <- hvf_plot_data[
  is.finite(hvf_plot_data$mean) &
    hvf_plot_data$mean > 0 &
    is.finite(hvf_plot_data$variance.standardized),
  ,
  drop = FALSE
]

hvf_plot_data$sample <- factor(
  hvf_plot_data$sample,
  levels = sample_levels
)

hvf_plot_data$selection_status <- factor(
  hvf_plot_data$selection_status,
  levels = c(
    "Not selected",
    "Consensus HVG, not selected in this layer",
    "Layer HVG only",
    "Layer HVG and consensus HVG"
  )
)

# Put non-selected points underneath selected points.
hvf_plot_data <- hvf_plot_data[
  order(hvf_plot_data$selection_status),
  ,
  drop = FALSE
]

p_variable_layers <- ggplot(
  hvf_plot_data,
  aes(
    x = mean,
    y = variance.standardized,
    colour = selection_status
  )
) +
  geom_point(
    size = 0.25,
    alpha = 0.65
  ) +
  scale_x_log10() +
  facet_wrap(
    ~ sample,
    ncol = 3
  ) +
  theme_bw() +
  theme(
    legend.position = "bottom",
    strip.text = element_text(size = 8)
  ) +
  labs(
    x = "Average expression",
    y = "Standardized variance",
    colour = "HVG status",
    title = paste0(
      "Variable-feature selection within ",
      length(sample_levels),
      " sample layers"
    )
  )

save_plot(
  p_variable_layers,
  file.path(
    plot_dir,
    "variable_features_by_sample_layer.png"
  ),
  width = 15,
  height = 13
)

# CONSENSUS HVG TABLE

hvg_table <- data.frame(
  rank = seq_along(consensus_hvg_ids),
  feature_id = consensus_hvg_ids,
  gene_symbol = get_gene_symbols(
    obs,
    consensus_hvg_ids
  ),
  stringsAsFactors = FALSE
)

write.csv(
  hvg_table,
  file.path(
    table_dir,
    "variable_features.csv"
  ),
  row.names = FALSE
)

# LONG TABLE OF SAMPLE-SPECIFIC HVG LISTS

hvg_by_layer_table <- do.call(
  rbind,
  lapply(names(hvg_by_layer), function(layer_name) {

    feature_ids <- hvg_by_layer[[layer_name]]

    data.frame(
      sample = sub(
        "^counts\\.",
        "",
        layer_name
      ),
      layer = layer_name,
      rank_within_layer = seq_along(feature_ids),
      feature_id = feature_ids,
      gene_symbol = get_gene_symbols(
        obs,
        feature_ids
      ),
      stringsAsFactors = FALSE
    )
  })
)

hvg_by_layer_table$sample <- factor(
  hvg_by_layer_table$sample,
  levels = sample_levels
)

hvg_by_layer_table <- hvg_by_layer_table[
  order(
    hvg_by_layer_table$sample,
    hvg_by_layer_table$rank_within_layer
  ),
  ,
  drop = FALSE
]

write.csv(
  hvg_by_layer_table,
  file.path(
    table_dir,
    "variable_features_by_sample_layer.csv"
  ),
  row.names = FALSE
)

# RECURRENCE OF EACH FEATURE ACROSS SAMPLE-SPECIFIC HVG LISTS

rank_groups <- split(
  hvg_by_layer_table$rank_within_layer,
  hvg_by_layer_table$feature_id
)

hvg_recurrence <- data.frame(
  feature_id = names(rank_groups),

  n_sample_layers_selected = vapply(
    rank_groups,
    length,
    integer(1)
  ),

  median_rank_when_selected = vapply(
    rank_groups,
    median,
    numeric(1)
  ),

  best_rank_across_layers = vapply(
    rank_groups,
    min,
    numeric(1)
  ),

  stringsAsFactors = FALSE
)

hvg_recurrence$gene_symbol <- get_gene_symbols(
  obs,
  hvg_recurrence$feature_id
)

hvg_recurrence$selected_in_consensus <-
  hvg_recurrence$feature_id %in%
  consensus_hvg_ids

hvg_recurrence$consensus_rank <- match(
  hvg_recurrence$feature_id,
  consensus_hvg_ids
)

hvg_recurrence <- hvg_recurrence[
  order(
    !hvg_recurrence$selected_in_consensus,
    hvg_recurrence$consensus_rank,
    -hvg_recurrence$n_sample_layers_selected,
    hvg_recurrence$median_rank_when_selected
  ),
  ,
  drop = FALSE
]

write.csv(
  hvg_recurrence,
  file.path(
    table_dir,
    "variable_feature_recurrence_across_samples.csv"
  ),
  row.names = FALSE
)

# RECURRENCE DISTRIBUTION FOR THE FINAL CONSENSUS FEATURES

consensus_recurrence <- hvg_recurrence[
  hvg_recurrence$selected_in_consensus,
  ,
  drop = FALSE
]

p_consensus_recurrence <- ggplot(
  consensus_recurrence,
  aes(x = n_sample_layers_selected)
) +
  geom_bar() +
  scale_x_continuous(
    breaks = seq_len(
      length(sample_levels)
    )
  ) +
  theme_bw() +
  labs(
    x = "Number of sample layers in which the gene was an HVG",
    y = "Number of consensus variable features",
    title = paste0(
      "Recurrence of the ",
      length(consensus_hvg_ids),
      " consensus variable features"
    )
  )

save_plot(
  p_consensus_recurrence,
  file.path(
    plot_dir,
    "consensus_HVG_recurrence_across_samples.png"
  ),
  width = 9,
  height = 6
)

# PCA

message(
  "Scaling ",
  length(consensus_hvg_ids),
  " consensus variable features across all cells."
)

obs <- ScaleData(
  obs,
  assay = "RNA",
  features = consensus_hvg_ids,
  by.layer = FALSE,
  verbose = FALSE
)

n_pcs_actual <- min(
  n_pcs_to_compute,
  ncol(obs) - 1L,
  length(consensus_hvg_ids) - 1L
)

message(
  "Running one common unintegrated PCA using ",
  length(consensus_hvg_ids),
  " consensus variable features."
)

obs <- RunPCA(
  obs,
  assay = "RNA",
  features = consensus_hvg_ids,
  npcs = n_pcs_actual,
  seed.use = random_seed,
  verbose = FALSE
)

n_pcs_stored <- ncol(Embeddings(obs[["pca"]]))
dims_use <- seq_len(min(n_pcs_for_downstream, n_pcs_stored))

capture.output(
  print(obs[["pca"]], dims = seq_len(min(10, n_pcs_stored)), nfeatures = 10),
  file = file.path(log_dir, "PCA_top_features_console_output.txt")
)

p_elbow <- ElbowPlot(obs, ndims = n_pcs_stored)
save_plot(p_elbow, file.path(plot_dir, "PCA_elbow_plot.png"), width = 8, height = 6)

loading_dims <- seq_len(min(4, n_pcs_stored))
p_loadings <- VizDimLoadings(
  obs,
  dims = loading_dims,
  reduction = "pca",
  nfeatures = 20
)
save_plot(
  p_loadings,
  file.path(plot_dir, "PCA_loading_plots_PC1_to_PC4.png"),
  width = 4 * length(loading_dims),
  height = 8
)

heatmap_dims <- seq_len(min(pca_heatmap_dims, n_pcs_stored))
heatmap_ncells <- min(pca_heatmap_cells, ncol(obs))
p_heatmap <- DimHeatmap(
  obs,
  dims = heatmap_dims,
  cells = heatmap_ncells,
  balanced = TRUE,
  fast = FALSE
)
save_plot(
  p_heatmap,
  file.path(plot_dir, "PCA_dim_heatmap.png"),
  width = 14,
  height = max(8, ceiling(length(heatmap_dims) / 3) * 4)
)

pca_loadings <- Loadings(obs[["pca"]])
loading_pcs <- seq_len(min(pcs_for_loading_table, ncol(pca_loadings)))
loading_rows <- lapply(loading_pcs, function(pc_index) {
  pc_values <- pca_loadings[, pc_index]
  ordered_features <- order(abs(pc_values), decreasing = TRUE)
  ordered_features <- head(ordered_features, min(top_loadings_per_pc, length(ordered_features)))
  feature_ids <- rownames(pca_loadings)[ordered_features]
  data.frame(
    PC = colnames(pca_loadings)[pc_index],
    rank_by_absolute_loading = seq_along(ordered_features),
    feature_id = feature_ids,
    gene_symbol = get_gene_symbols(obs, feature_ids),
    loading = as.numeric(pc_values[ordered_features]),
    absolute_loading = abs(as.numeric(pc_values[ordered_features])),
    stringsAsFactors = FALSE
  )
})
pca_loading_table <- do.call(rbind, loading_rows)
write.csv(pca_loading_table, file.path(table_dir, "PCA_top_absolute_loadings.csv"), row.names = FALSE)

# SAVE PARAMETERS, SESSION INFORMATION, AND PCA OBJECT

split_pca_object_file <- file.path(
  object_dir,
  "03a_normalized_scaled_PCA_split_layers.rds"
)

joined_pca_object_file <- file.path(
  object_dir,
  "03b_normalized_scaled_PCA.rds"
)

obs@misc$normalization_dimenreduction <- list(
  input_rds = input_rds,

  layer_split_variable = layer_split_var,
  sample_layer_levels = sample_levels,
  number_of_sample_layers = length(sample_levels),

  normalization_method = "LogNormalize",
  normalization_scale_factor = normalization_scale_factor,
  normalization_per_sample_layer = TRUE,

  variable_feature_method = "vst",
  variable_feature_strategy = paste0(
    "VST within each sample layer; ",
    "consensus across sample layers"
  ),
  n_variable_features_per_layer = n_variable_features,
  consensus_variable_features_found =
    length(consensus_hvg_ids),

  scaling_by_layer = FALSE,
  scaling_features = "consensus variable features",

  n_pcs_to_compute = n_pcs_to_compute,
  n_pcs_stored = n_pcs_stored,
  n_pcs_for_downstream_requested =
    n_pcs_for_downstream,
  n_pcs_for_downstream =
    length(dims_use),
  dims_use = dims_use,

  split_layer_object_file =
    split_pca_object_file,
  joined_layer_object_file =
    joined_pca_object_file,

  random_seed = random_seed
)

analysis_parameters <- data.frame(
  parameter = c(
    "input_rds",
    "output_directory",

    "sample_variable",
    "library_variable",

    "layer_split_variable",
    "number_of_sample_layers",
    "sample_layer_levels",

    "normalization_method",
    "normalization_scale_factor",
    "normalization_per_sample_layer",

    "variable_feature_method",
    "variable_feature_strategy",
    "requested_variable_features_per_layer",
    "consensus_variable_features_found",

    "PCs_requested_to_compute",
    "PCs_computed",
    "PCs_selected_for_downstream",
    "PCs_selected_for_downstream_dims",

    "split_layer_object_file",
    "joined_layer_object_file",

    "random_seed",
    "Seurat_version"
  ),

  value = c(
    input_rds,
    out_dir,

    sample_var,
    library_var,

    layer_split_var,
    as.character(length(sample_levels)),
    paste(sample_levels, collapse = ";"),

    "LogNormalize",
    as.character(normalization_scale_factor),
    "TRUE",

    "vst",
    paste0(
      "VST within each sample layer; ",
      "consensus across sample layers"
    ),
    as.character(n_variable_features),
    as.character(length(consensus_hvg_ids)),

    as.character(n_pcs_to_compute),
    as.character(n_pcs_stored),
    as.character(length(dims_use)),
    paste(dims_use, collapse = ","),

    split_pca_object_file,
    joined_pca_object_file,

    as.character(random_seed),
    as.character(
      utils::packageVersion("Seurat")
    )
  ),

  stringsAsFactors = FALSE
)

write.csv(
  analysis_parameters,
  file.path(
    table_dir,
    "normalization_dimenreduction_parameters.csv"
  ),
  row.names = FALSE
)

write.csv(
  data.frame(PC = dims_use),
  file.path(table_dir, "PCs_selected_for_downstream.csv"),
  row.names = FALSE
)

capture.output(sessionInfo(), file = file.path(log_dir, "sessionInfo.txt"))

# SAVE SPLIT-LAYER PARENT FOR INTEGRATION

message(
  "Saving PCA object with sample-specific RNA layers: ",
  split_pca_object_file
)

saveRDS(
  obs,
  split_pca_object_file
)

# SAVE JOINED COPY FOR THE UNINTEGRATED DOWNSTREAM WORKFLOW

message(
  "Joining RNA layers in a copy for downstream ",
  "unintegrated clustering and expression analysis."
)

obs_joined <- JoinLayers(
  obs,
  assay = "RNA"
)

message(
  "Saving joined layer-aware PCA object: ",
  joined_pca_object_file
)

saveRDS(
  obs_joined,
  joined_pca_object_file
)

message("Done.")
message("No batch correction or integration was performed.")
message("Split-layer PCA object: ", split_pca_object_file)
message("Joined unintegrated PCA object: ", joined_pca_object_file)
message("Plots: ", plot_dir)
message("Tables: ", table_dir)
