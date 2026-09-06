# BATCH AND QC DIAGNOSTICS
#
# Purpose:
#   Examine sample, sequencing-library, condition and QC structure on the
#   existing unintegrated PCA representation and a diagnostic UMAP.
#
# Input:
#   The joined 03b_normalized_scaled_PCA.rds object produced by
#   03_normalize_reduce_dimensions.R.
#
# Output:
#   Diagnostic plots, embedding tables and logs beneath
#   Seurat_Epcam_midprocessing/visualize_batchdiagnose.
#
# Prerequisite:
#   03_normalize_reduce_dimensions.R must have completed successfully.
#
# Configuration:
#   Metadata fields, QC features and the fallback number of PCs are in
#   config.yaml.
#
# Important:
#   - This script is for visual diagnostics only.
#   - It runs UMAP from the existing unintegrated PCA representation for
#     sample/library/condition/QC visualisation.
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
settings <- config$batch_diagnostics

base_out_dir <- project_paths$midprocessing

input_rds <- file.path(
  base_out_dir,
  "normalization_dimenreduction",
  "objects",
  "03b_normalized_scaled_PCA.rds"
)

out_dir <- file.path(base_out_dir, "visualize_batchdiagnose")

sample_var <- config$metadata_columns$sample
library_var <- config$metadata_columns$sequencing_library

# Used only as a fallback if the PCA object does not contain stored downstream PC settings.
n_pcs_for_downstream <- settings$fallback_n_pcs

metadata_vars_to_plot <- unlist(settings$metadata_to_plot, use.names = FALSE)
qc_features_to_plot <- unlist(settings$qc_features_to_plot, use.names = FALSE)

random_seed <- config$project$random_seed
set.seed(random_seed)

plot_dir <- file.path(out_dir, "plots")
table_dir <- file.path(out_dir, "tables")
log_dir <- file.path(out_dir, "logs")

for (d in c(out_dir, plot_dir, table_dir, log_dir)) {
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

make_dimplot <- function(object, reduction_name, group_var, title_text, filename, width = 10, height = 8) {
  p <- DimPlot(
    object,
    reduction = reduction_name,
    group.by = group_var
  ) + ggtitle(title_text)
  save_plot(p, filename, width = width, height = height)
}

get_dims_use <- function(object, fallback_n_pcs) {
  if (!"pca" %in% Reductions(object)) {
    stop("The input object does not contain a PCA reduction.")
  }
  n_pcs_stored <- ncol(Embeddings(object[["pca"]]))
  stored_dims <- object@misc$normalization_dimenreduction$dims_use
  if (!is.null(stored_dims)) {
    stored_dims <- as.integer(stored_dims)
    stored_dims <- stored_dims[stored_dims >= 1L & stored_dims <= n_pcs_stored]
    if (length(stored_dims) > 0) {
      return(stored_dims)
    }
  }
  seq_len(min(fallback_n_pcs, n_pcs_stored))
}

# LOAD OBJECT

message("Reading normalized/scaled/PCA object: ", input_rds)
obs <- readRDS(input_rds)
DefaultAssay(obs) <- "RNA"

if (!"pca" %in% Reductions(obs)) {
  stop("Could not find PCA reduction in input object.")
}

dims_use <- get_dims_use(obs, n_pcs_for_downstream)

obs[[sample_var]] <- factor(as.character(obs[[sample_var, drop = TRUE]]))
obs$orig.ident <- obs[[sample_var, drop = TRUE]]
Idents(obs) <- sample_var

if (library_var %in% colnames(obs[[]])) {
  library_values <- as.character(obs[[library_var, drop = TRUE]])
  library_levels <- unique(library_values[!is.na(library_values) & library_values != ""])
  library_numbers <- suppressWarnings(as.numeric(sub("^s", "", library_levels)))
  library_levels <- library_levels[order(library_numbers, library_levels)]
  obs[[library_var]] <- factor(library_values, levels = library_levels)
}

# Omit requested metadata and QC fields that are absent from the Seurat object.
metadata_vars_to_plot <- intersect(metadata_vars_to_plot, colnames(obs[[]]))
qc_features_to_plot <- intersect(qc_features_to_plot, colnames(obs[[]]))

message(
  "Loaded ", format(ncol(obs), big.mark = ","), " cells and ",
  format(nrow(obs), big.mark = ","), " features."
)
message("Using PCs for UMAP: ", paste(dims_use, collapse = ","))

# PCA VISUAL DIAGNOSTICS

for (metadata_var in metadata_vars_to_plot) {
  filename <- if (metadata_var == "sample") {
    "PCA_PC1_PC2_by_sample.png"
  } else {
    paste0("PCA_PC1_PC2_by_", safe_filename(metadata_var), ".png")
  }
  make_dimplot(
    obs,
    "pca",
    metadata_var,
    paste0("Unintegrated PCA coloured by ", metadata_var),
    file.path(plot_dir, filename),
    width = 9,
    height = 7
  )
}

if (ncol(Embeddings(obs[["pca"]])) >= 4) {
  p_pca_sample_34 <- DimPlot(
    obs,
    reduction = "pca",
    group.by = sample_var,
    dims = c(3, 4)
  ) + ggtitle("Unintegrated PCA: PC3 versus PC4 by sample")
  save_plot(
    p_pca_sample_34,
    file.path(plot_dir, "PCA_PC3_PC4_by_sample.png"),
    width = 9,
    height = 7
  )
}

if (length(qc_features_to_plot) > 0) {
  p_pca_qc <- FeaturePlot(
    obs,
    features = qc_features_to_plot,
    reduction = "pca",
    ncol = 2,
    order = TRUE
  )
  save_plot(
    p_pca_qc,
    file.path(plot_dir, "PCA_QC_metadata.png"),
    width = 12,
    height = 5 * ceiling(length(qc_features_to_plot) / 2)
  )
}

# UMAP FOR VISUAL BATCH/QC DIAGNOSTICS

message("Running UMAP from the unintegrated PCA representation.")
obs <- RunUMAP(
  obs,
  reduction = "pca",
  dims = dims_use,
  reduction.name = "umap.unintegrated",
  reduction.key = "UMAPunint_",
  seed.use = random_seed,
  verbose = FALSE
)

for (metadata_var in metadata_vars_to_plot) {
  filename <- if (metadata_var == "sample") {
    "UMAP_unintegrated_by_sample.png"
  } else {
    paste0("UMAP_unintegrated_by_", safe_filename(metadata_var), ".png")
  }
  make_dimplot(
    obs,
    "umap.unintegrated",
    metadata_var,
    paste0("Unintegrated UMAP coloured by ", metadata_var),
    file.path(plot_dir, filename),
    width = 10,
    height = 8
  )
}

if (length(qc_features_to_plot) > 0) {
  p_umap_qc <- FeaturePlot(
    obs,
    features = qc_features_to_plot,
    reduction = "umap.unintegrated",
    ncol = 2,
    order = TRUE
  )
  save_plot(
    p_umap_qc,
    file.path(plot_dir, "UMAP_unintegrated_QC_metadata.png"),
    width = 12,
    height = 5 * ceiling(length(qc_features_to_plot) / 2)
  )
}

# SIMPLE METADATA COUNTS FOR DIAGNOSTIC CONTEXT

if (length(metadata_vars_to_plot) > 0) {
  metadata_summary <- do.call(rbind, lapply(metadata_vars_to_plot, function(metadata_var) {
    tab <- as.data.frame(
      table(as.character(obs[[metadata_var, drop = TRUE]])),
      stringsAsFactors = FALSE
    )
    colnames(tab) <- c("level", "cell_count")
    tab$metadata_variable <- metadata_var
    tab[, c("metadata_variable", "level", "cell_count")]
  }))
  write.csv(
    metadata_summary,
    file.path(table_dir, "metadata_cell_counts.csv"),
    row.names = FALSE
  )
}

if (sample_var %in% colnames(obs[[]]) && library_var %in% colnames(obs[[]])) {
  sample_library_counts <- as.data.frame(
    table(
      sample = as.character(obs[[sample_var, drop = TRUE]]),
      sequencing_library = as.character(obs[[library_var, drop = TRUE]])
    ),
    stringsAsFactors = FALSE
  )
  colnames(sample_library_counts)[3] <- "cell_count"
  sample_library_counts <- sample_library_counts[sample_library_counts$cell_count > 0, , drop = FALSE]
  write.csv(
    sample_library_counts,
    file.path(table_dir, "cell_counts_by_sample_and_sequencing_library.csv"),
    row.names = FALSE
  )
}

umap_embeddings <- as.data.frame(Embeddings(obs[["umap.unintegrated"]]))
umap_embeddings$cell <- rownames(umap_embeddings)
umap_embeddings <- umap_embeddings[, c("cell", setdiff(colnames(umap_embeddings), "cell"))]
write.csv(
  umap_embeddings,
  file.path(table_dir, "UMAP_unintegrated_embeddings.csv"),
  row.names = FALSE
)

# SAVE PARAMETERS AND SESSION INFORMATION

analysis_parameters <- data.frame(
  parameter = c(
    "input_rds",
    "output_directory",
    "metadata_variables_plotted",
    "QC_features_plotted",
    "PCs_used_for_UMAP",
    "random_seed",
    "Seurat_version"
  ),
  value = c(
    input_rds,
    out_dir,
    paste(metadata_vars_to_plot, collapse = ","),
    paste(qc_features_to_plot, collapse = ","),
    paste(dims_use, collapse = ","),
    as.character(random_seed),
    as.character(utils::packageVersion("Seurat"))
  ),
  stringsAsFactors = FALSE
)
write.csv(analysis_parameters, file.path(table_dir, "visualize_batchdiagnose_parameters.csv"), row.names = FALSE)

capture.output(sessionInfo(), file = file.path(log_dir, "sessionInfo.txt"))

message("Done.")
message("No clustering, batch correction, or integration was performed.")
message("Plots: ", plot_dir)
message("Tables: ", table_dir)
