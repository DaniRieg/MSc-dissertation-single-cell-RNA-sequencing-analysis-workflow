# BROAD-CLUSTER RESOLUTION OPTIMISATION
#
# Purpose:
#   Resolution-optimisation script for the Epcam-positive epithelial object.
#   It uses the existing unintegrated PCA representation, fixes PCs at 1:30 and
#   sweeps Leiden clustering resolution from 0.2 to 1.0.
#
# Input:
#   The joined 03b_normalized_scaled_PCA.rds object produced by
#   03_normalize_reduce_dimensions.R.
#
# Output:
#   - clustree plot across resolutions;
#   - UMAPs by cluster at each resolution;
#   - cluster-size, composition and QC tables;
#   - sample and sequencing-library composition plots;
#   - marker-score summaries and literature-marker heatmaps;
#   - FindAllMarkers tables and selected-resolution heatmaps;
#   - one UMAP table containing metadata and every resolution label.
#
# Prerequisite:
#   03_normalize_reduce_dimensions.R must have completed successfully.
#
# Configuration:
#   The resolution range, marker panels, plotting choices and marker-analysis
#   settings are in config.yaml.
#
# This script does not normalise, select HVGs or rerun PCA.
# It does temporarily scale selected top marker genes for DoHeatmap plotting only;
# this temporary scaling is not used for PCA, neighbours, UMAP, or clustering.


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
settings <- config$broad_clustering

input_rds <- file.path(
  project_paths$midprocessing,
  "normalization_dimenreduction",
  "objects",
  "03b_normalized_scaled_PCA.rds"
)

out_dir <- project_paths$clustering

sample_var <- config$metadata_columns$sample
library_var <- config$metadata_columns$sequencing_library

# Fixed for this optimisation pass in config.yaml.
dims_use <- as.integer(unlist(settings$dims, use.names = FALSE))
resolutions <- as.numeric(unlist(settings$resolutions, use.names = FALSE))

cluster_algorithm <- settings$algorithm
cluster_algorithm_name <- settings$algorithm_name
random_seed <- config$project$random_seed

qc_features <- unlist(settings$qc_features, use.names = FALSE)

# Set run_find_markers to false in config.yaml if marker finding is too slow.
run_find_markers <- settings$run_find_markers
marker_min_pct <- settings$marker_min_pct
marker_logfc_threshold <- settings$marker_logfc_threshold
min_markers_per_panel <- settings$min_markers_per_panel
marker_resolutions_to_run <- as.numeric(unlist(settings$marker_resolutions, use.names = FALSE))

# FindAllMarkers heatmap settings.
# These heatmaps use the top FindAllMarkers genes per cluster, temporarily scale
# only those selected genes for plotting, then downsample cells per cluster.
make_findmarker_heatmaps <- settings$make_findmarker_heatmaps
findmarker_heatmap_top_n <- settings$findmarker_heatmap_top_n
findmarker_heatmap_downsample_per_cluster <- settings$findmarker_heatmap_downsample_per_cluster

# OUTPUT DIRECTORIES
plot_dir <- file.path(out_dir, "plots")
table_dir <- file.path(out_dir, "tables")
marker_dir <- file.path(out_dir, "markers")
log_dir <- file.path(out_dir, "logs")
object_dir <- file.path(out_dir, "objects")

clustree_dir <- file.path(plot_dir, "clustree")
cluster_umap_dir <- file.path(plot_dir, "cluster_umaps")
composition_plot_dir <- file.path(plot_dir, "composition_barplots")
composition_sample_plot_dir <- file.path(composition_plot_dir, "sample")
composition_library_plot_dir <- file.path(composition_plot_dir, "sequencing_library")
litmarker_heatmap_dir <- file.path(plot_dir, "litmarker_heatmaps")
findmarker_heatmap_dir <- file.path(plot_dir, "findmarker_heatmaps")
marker_score_umap_dir <- file.path(plot_dir, "marker_score_umaps")

for (d in c(
  out_dir, plot_dir, table_dir, marker_dir, log_dir, object_dir,
  clustree_dir, cluster_umap_dir,
  composition_plot_dir, composition_sample_plot_dir, composition_library_plot_dir,
  litmarker_heatmap_dir, findmarker_heatmap_dir, marker_score_umap_dir
)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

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
  format(x, nsmall = 1, trim = TRUE)
}

sort_numeric_factor <- function(x) {
  x <- as.character(x)
  x_num <- suppressWarnings(as.integer(x))
  if (all(!is.na(x_num))) {
    factor(x, levels = as.character(sort(unique(x_num))))
  } else {
    factor(x)
  }
}

zscore <- function(x) {
  if (all(is.na(x)) || is.na(stats::sd(x, na.rm = TRUE)) || stats::sd(x, na.rm = TRUE) == 0) {
    rep(0, length(x))
  } else {
    as.numeric(scale(x))
  }
}

get_assay_matrix <- function(object, assay = "RNA", layer = "data") {
  out <- tryCatch(
    GetAssayData(object, assay = assay, layer = layer),
    error = function(e) GetAssayData(object, assay = assay, slot = layer)
  )
  out
}

get_gene_symbols <- function(object) {
  feature_ids <- rownames(object)
  symbols <- feature_ids
  annotations <- object@misc$gene_annotations
  if (!is.null(annotations) && "gene_symbol" %in% colnames(annotations)) {
    idx <- match(feature_ids, rownames(annotations))
    tmp <- as.character(annotations[idx, "gene_symbol"])
    tmp[is.na(tmp) | tmp == ""] <- feature_ids[is.na(tmp) | tmp == ""]
    symbols <- tmp
  }
  names(symbols) <- feature_ids
  symbols
}

resolve_markers <- function(object, genes) {
  genes <- unique(trimws(as.character(genes)))
  genes <- genes[!is.na(genes) & genes != ""]

  feature_ids <- rownames(object)
  gene_symbols <- get_gene_symbols(object)

  feature_lookup <- setNames(feature_ids, tolower(feature_ids))
  symbol_lookup <- tapply(feature_ids, tolower(gene_symbols), function(x) x[1])
  lookup <- c(feature_lookup, symbol_lookup)
  lookup <- lookup[!duplicated(names(lookup))]

  matched_feature <- unname(lookup[tolower(genes)])
  matched <- !is.na(matched_feature) & matched_feature %in% feature_ids

  data.frame(
    requested_gene = genes,
    matched = matched,
    feature_id = ifelse(matched, matched_feature, NA_character_),
    matched_gene_symbol = ifelse(matched, gene_symbols[matched_feature], NA_character_),
    stringsAsFactors = FALSE
  )
}

make_cluster_size_table <- function(object, cluster_col, resolution_value) {
  cl <- sort_numeric_factor(object@meta.data[[cluster_col]])
  tab <- as.data.frame(table(cluster = cl), stringsAsFactors = FALSE)
  colnames(tab)[2] <- "n_cells"
  tab$resolution <- resolution_value
  tab$proportion_of_cells <- tab$n_cells / ncol(object)
  tab[, c("resolution", "cluster", "n_cells", "proportion_of_cells")]
}

make_composition_table <- function(object, cluster_col, group_var, resolution_value) {
  if (!group_var %in% colnames(object@meta.data)) return(data.frame())

  df <- data.frame(
    cluster = as.character(object@meta.data[[cluster_col]]),
    group = as.character(object@meta.data[[group_var]]),
    stringsAsFactors = FALSE
  )
  df <- df[!is.na(df$cluster) & !is.na(df$group) & df$group != "", , drop = FALSE]
  if (nrow(df) == 0) return(data.frame())

  out <- as.data.frame(table(cluster = df$cluster, group = df$group), stringsAsFactors = FALSE)
  out <- out[out$Freq > 0, , drop = FALSE]
  colnames(out)[3] <- "cell_count"

  out$proportion_within_cluster <- out$cell_count / ave(out$cell_count, out$cluster, FUN = sum)
  out[[paste0("proportion_within_", group_var)]] <- out$cell_count / ave(out$cell_count, out$group, FUN = sum)
  out$resolution <- resolution_value
  colnames(out)[colnames(out) == "group"] <- group_var

  out[, c(
    "resolution", "cluster", group_var,
    "cell_count", "proportion_within_cluster", paste0("proportion_within_", group_var)
  )]
}

make_cluster_frequency_plot <- function(composition_table, group_var, resolution_value, output_file) {
  if (is.null(composition_table) || nrow(composition_table) == 0) return(invisible(NULL))

  plot_df <- composition_table[composition_table$resolution == resolution_value, , drop = FALSE]
  if (nrow(plot_df) == 0) return(invisible(NULL))

  plot_df$cluster <- sort_numeric_factor(plot_df$cluster)

  p <- ggplot(
    plot_df,
    aes(x = cluster, y = proportion_within_cluster, fill = .data[[group_var]])
  ) +
    geom_col(width = 0.9) +
    scale_y_continuous(
      labels = function(x) paste0(round(100 * x), "%"),
      expand = c(0, 0)
    ) +
    theme_bw() +
    theme(
      axis.text.x = element_text(angle = 45, hjust = 1),
      panel.grid.major.x = element_blank()
    ) +
    labs(
      x = paste0("Cluster at resolution ", resolution_value),
      y = "Group contribution within cluster",
      fill = group_var,
      title = paste0(group_var, " composition of clusters, resolution ", resolution_value)
    )

  save_plot(
    p,
    output_file,
    width = max(10, 0.45 * length(unique(plot_df$cluster)) + 7),
    height = 7
  )

  invisible(NULL)
}

make_qc_summary <- function(object, cluster_col, resolution_value, qc_features) {
  present_qc <- intersect(qc_features, colnames(object@meta.data))
  if (length(present_qc) == 0) return(data.frame())

  clusters <- levels(sort_numeric_factor(object@meta.data[[cluster_col]]))
  rows <- lapply(clusters, function(cl) {
    cells_cl <- as.character(object@meta.data[[cluster_col]]) == cl
    row <- data.frame(
      resolution = resolution_value,
      cluster = cl,
      n_cells = sum(cells_cl),
      stringsAsFactors = FALSE
    )
    for (feature in present_qc) {
      values <- object@meta.data[[feature]][cells_cl]
      row[[paste0(feature, "_median")]] <- median(values, na.rm = TRUE)
      row[[paste0(feature, "_mean")]] <- mean(values, na.rm = TRUE)
    }
    row
  })
  do.call(rbind, rows)
}

make_findmarker_top_marker_heatmap <- function(
    object,
    cluster_col,
    resolution_value,
    top_markers,
    heatmap_dir,
    marker_output_dir,
    top_n = 10,
    downsample_per_cluster = 500
) {
  if (is.null(top_markers) || nrow(top_markers) == 0) return(invisible(NULL))

  heatmap_features <- unique(as.character(top_markers$gene))
  heatmap_features <- heatmap_features[heatmap_features %in% rownames(object)]
  if (length(heatmap_features) == 0) return(invisible(NULL))

  heatmap_feature_table <- top_markers[
    as.character(top_markers$gene) %in% heatmap_features,
    ,
    drop = FALSE
  ]
  write.csv(
    heatmap_feature_table,
    file.path(
      marker_output_dir,
      paste0("findmarker_heatmap_features_", safe_filename(cluster_col), ".csv")
    ),
    row.names = FALSE
  )

  message(
    "Making FindAllMarkers heatmap for ", cluster_col,
    ": temporarily scaling ", length(heatmap_features),
    " selected top marker genes and downsampling to <= ",
    downsample_per_cluster, " cells per cluster."
  )

  heat_obj <- object
  DefaultAssay(heat_obj) <- "RNA"
  heat_obj <- ScaleData(
    heat_obj,
    assay = "RNA",
    features = heatmap_features,
    verbose = FALSE
  )
  heat_obj[[cluster_col]] <- sort_numeric_factor(heat_obj@meta.data[[cluster_col]])
  Idents(heat_obj) <- cluster_col
  heat_obj <- subset(heat_obj, downsample = downsample_per_cluster)
  heat_obj[[cluster_col]] <- sort_numeric_factor(heat_obj@meta.data[[cluster_col]])
  Idents(heat_obj) <- cluster_col

  n_clusters <- length(levels(Idents(heat_obj)))
  p_heatmap <- DoHeatmap(
    heat_obj,
    assay = "RNA",
    features = heatmap_features,
    group.by = cluster_col,
    raster = TRUE
  ) +
    ggtitle(paste0(
      "Top ", top_n,
      " FindAllMarkers genes per cluster, resolution ", resolution_value
    ))

  save_plot(
    p_heatmap,
    file.path(
      heatmap_dir,
      paste0(
        "findmarker_heatmap_top",
        top_n,
        "_markers_",
        safe_filename(cluster_col),
        ".png"
      )
    ),
    width = max(10, n_clusters * 0.5 + 6),
    height = max(8, length(heatmap_features) * 0.08 + 5)
  )

  invisible(NULL)
}

write_umap_embedding_table <- function(object, reduction_name, metadata_vars, resolution_cols, output_file) {
  if (!reduction_name %in% Reductions(object)) return(invisible(NULL))

  umap_embeddings <- as.data.frame(Embeddings(object[[reduction_name]]))
  umap_embeddings <- umap_embeddings[colnames(object), , drop = FALSE]
  umap_embeddings$cell <- rownames(umap_embeddings)
  umap_embeddings <- umap_embeddings[, c("cell", setdiff(colnames(umap_embeddings), "cell")), drop = FALSE]

  metadata_cols <- intersect(metadata_vars, colnames(object@meta.data))
  cluster_cols <- intersect(resolution_cols, colnames(object@meta.data))

  if (length(metadata_cols) > 0) {
    umap_embeddings <- cbind(
      umap_embeddings,
      object@meta.data[umap_embeddings$cell, metadata_cols, drop = FALSE]
    )
  }

  if (length(cluster_cols) > 0) {
    umap_embeddings <- cbind(
      umap_embeddings,
      object@meta.data[umap_embeddings$cell, cluster_cols, drop = FALSE]
    )
  }

  write.csv(umap_embeddings, output_file, row.names = FALSE)
  invisible(NULL)
}

# Curated epithelial and regenerative marker panels used for quick coherence checks.
core_marker_panels <- lapply(settings$marker_panels, unlist, use.names = FALSE)

# LOAD OBJECT

message("Reading object: ", input_rds)
obs <- readRDS(input_rds)
DefaultAssay(obs) <- "RNA"

if (sample_var %in% colnames(obs@meta.data)) {
  obs[[sample_var]] <- factor(as.character(obs[[sample_var, drop = TRUE]]))
  obs$orig.ident <- obs[[sample_var, drop = TRUE]]
}

if (library_var %in% colnames(obs@meta.data)) {
  library_values <- as.character(obs[[library_var, drop = TRUE]])
  library_levels <- unique(library_values[!is.na(library_values) & library_values != ""])
  library_numbers <- suppressWarnings(as.numeric(sub("^s", "", library_levels)))
  library_levels <- library_levels[order(library_numbers, library_levels)]
  obs[[library_var]] <- factor(library_values, levels = library_levels)
}

metadata_vars <- intersect(c(sample_var, library_var), colnames(obs@meta.data))
qc_features <- intersect(qc_features, colnames(obs@meta.data))

message("Cells: ", format(ncol(obs), big.mark = ","))
message("Features: ", format(nrow(obs), big.mark = ","))
message("Using PCs: ", paste(dims_use, collapse = ","))
message("Sweeping resolutions: ", paste(resolutions, collapse = ", "))

if (cluster_algorithm == 4 && !requireNamespace("leidenbase", quietly = TRUE)) {
  warning("Leiden clustering in Seurat may require the leidenbase package.")
}

# NEIGHBOUR GRAPH, RESOLUTION SWEEP, UMAP

message("Building SNN graph from existing PCA.")
obs <- FindNeighbors(
  obs,
  reduction = "pca",
  dims = dims_use,
  graph.name = c("resolution_sweep_nn", "resolution_sweep_snn"),
  verbose = FALSE
)

resolution_cols <- paste0("res.", vapply(resolutions, resolution_label, character(1)))

for (i in seq_along(resolutions)) {
  res <- resolutions[i]
  cluster_col <- resolution_cols[i]
  message("Clustering ", cluster_col, " with ", cluster_algorithm_name, ".")
  obs <- FindClusters(
    obs,
    graph.name = "resolution_sweep_snn",
    resolution = res,
    algorithm = cluster_algorithm,
    random.seed = random_seed,
    cluster.name = cluster_col,
    verbose = FALSE
  )
  obs[[cluster_col]] <- sort_numeric_factor(obs@meta.data[[cluster_col]])
}

umap_reduction <- "umap.unintegrated"
if (!umap_reduction %in% Reductions(obs)) {
  message("Running UMAP from existing PCA.")
  obs <- RunUMAP(
    obs,
    reduction = "pca",
    dims = dims_use,
    reduction.name = umap_reduction,
    reduction.key = "UMAPunint_",
    seed.use = random_seed,
    verbose = FALSE
  )
}

write_umap_embedding_table(
  object = obs,
  reduction_name = umap_reduction,
  metadata_vars = metadata_vars,
  resolution_cols = resolution_cols,
  output_file = file.path(table_dir, "UMAP_unintegrated_embeddings_with_resolution_clusters.csv")
)

# CLUSTREE
message("Saving clustree plot.")
p_tree <- clustree::clustree(obs@meta.data, prefix = "res.") +
  ggtitle("Resolution sweep, PCs 1:30, unintegrated PCA")
save_plot(
  p_tree,
  file.path(clustree_dir, "clustree_resolution_0.2_to_1.0.png"),
  width = 13,
  height = 9
)

# CLUSTER UMAPS
for (i in seq_along(resolutions)) {
  res <- resolutions[i]
  cluster_col <- resolution_cols[i]
  p <- DimPlot(
    obs,
    reduction = umap_reduction,
    group.by = cluster_col,
    label = TRUE,
    repel = TRUE
  ) + ggtitle(paste0("Clusters at resolution ", res, ", PCs 1:30, ", cluster_algorithm_name))
  save_plot(
    p,
    file.path(cluster_umap_dir, paste0("UMAP_clusters_", safe_filename(cluster_col), ".png")),
    width = 10,
    height = 8
  )
}

# TABLES: CLUSTER SIZE, COMPOSITION, QC

size_tables <- do.call(rbind, lapply(seq_along(resolutions), function(i) {
  make_cluster_size_table(obs, resolution_cols[i], resolutions[i])
}))
write.csv(size_tables, file.path(table_dir, "cluster_sizes_by_resolution.csv"), row.names = FALSE)

resolution_summary <- do.call(rbind, lapply(split(size_tables, size_tables$resolution), function(tab) {
  data.frame(
    resolution = unique(tab$resolution),
    n_clusters = nrow(tab),
    min_cluster_cells = min(tab$n_cells),
    median_cluster_cells = median(tab$n_cells),
    max_cluster_cells = max(tab$n_cells),
    n_clusters_lt_50_cells = sum(tab$n_cells < 50),
    n_clusters_lt_0_5_percent = sum(tab$proportion_of_cells < 0.005),
    stringsAsFactors = FALSE
  )
}))
write.csv(resolution_summary, file.path(table_dir, "resolution_summary.csv"), row.names = FALSE)

if (sample_var %in% metadata_vars) {
  composition_sample <- do.call(rbind, lapply(seq_along(resolutions), function(i) {
    make_composition_table(obs, resolution_cols[i], sample_var, resolutions[i])
  }))
  if (!is.null(composition_sample) && nrow(composition_sample) > 0) {
    write.csv(composition_sample, file.path(table_dir, "cluster_composition_by_sample.csv"), row.names = FALSE)
    for (res in resolutions) {
      make_cluster_frequency_plot(
        composition_sample,
        group_var = sample_var,
        resolution_value = res,
        output_file = file.path(
          composition_sample_plot_dir,
          paste0("cluster_composition_by_sample_res_", safe_filename(resolution_label(res)), ".png")
        )
      )
    }
  }
}

if (library_var %in% metadata_vars) {
  composition_library <- do.call(rbind, lapply(seq_along(resolutions), function(i) {
    make_composition_table(obs, resolution_cols[i], library_var, resolutions[i])
  }))
  if (!is.null(composition_library) && nrow(composition_library) > 0) {
    write.csv(composition_library, file.path(table_dir, "cluster_composition_by_sequencing_library.csv"), row.names = FALSE)
    for (res in resolutions) {
      make_cluster_frequency_plot(
        composition_library,
        group_var = library_var,
        resolution_value = res,
        output_file = file.path(
          composition_library_plot_dir,
          paste0("cluster_composition_by_sequencing_library_res_", safe_filename(resolution_label(res)), ".png")
        )
      )
    }
  }
}

if (length(qc_features) > 0) {
  qc_tables <- do.call(rbind, lapply(seq_along(resolutions), function(i) {
    make_qc_summary(obs, resolution_cols[i], resolutions[i], qc_features)
  }))
  if (!is.null(qc_tables) && nrow(qc_tables) > 0) {
    write.csv(qc_tables, file.path(table_dir, "cluster_QC_by_resolution.csv"), row.names = FALSE)
  }
}

# MARKER PANEL SCORES
# Only manually defined marker panels are used.
marker_panels <- core_marker_panels

panel_match_rows <- list()
score_columns <- character(0)
data_mat <- get_assay_matrix(obs, assay = "RNA", layer = "data")

gene_symbols <- get_gene_symbols(obs)

for (panel_name in names(marker_panels)) {
  matched <- resolve_markers(obs, marker_panels[[panel_name]])
  matched$marker_panel <- panel_name
  panel_match_rows[[panel_name]] <- matched

  features <- unique(matched$feature_id[matched$matched])
  features <- features[features %in% rownames(data_mat)]

  if (length(features) >= min_markers_per_panel) {
    score_col <- paste0("score_", safe_filename(panel_name))
    obs[[score_col]] <- Matrix::colMeans(data_mat[features, , drop = FALSE])[colnames(obs)]
    score_columns <- c(score_columns, score_col)
  }
}

marker_match_table <- do.call(rbind, panel_match_rows)
if (!is.null(marker_match_table) && nrow(marker_match_table) > 0) {
  marker_match_table <- marker_match_table[, c("marker_panel", setdiff(colnames(marker_match_table), "marker_panel"))]
  write.csv(marker_match_table, file.path(table_dir, "marker_panel_feature_matches.csv"), row.names = FALSE)
}

if (length(score_columns) > 0) {
  score_summary_rows <- list()
  for (i in seq_along(resolutions)) {
    res <- resolutions[i]
    cluster_col <- resolution_cols[i]
    clusters <- levels(sort_numeric_factor(obs@meta.data[[cluster_col]]))
    for (cl in clusters) {
      cells_cl <- as.character(obs@meta.data[[cluster_col]]) == cl
      for (score_col in score_columns) {
        score_summary_rows[[length(score_summary_rows) + 1]] <- data.frame(
          resolution = res,
          cluster = cl,
          marker_panel = sub("^score_", "", score_col),
          n_cells = sum(cells_cl),
          mean_score = mean(obs@meta.data[[score_col]][cells_cl], na.rm = TRUE),
          median_score = median(obs@meta.data[[score_col]][cells_cl], na.rm = TRUE),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  score_summary <- do.call(rbind, score_summary_rows)
  write.csv(score_summary, file.path(table_dir, "marker_scores_by_resolution_cluster.csv"), row.names = FALSE)

  core_score_panels <- safe_filename(names(core_marker_panels))

  for (i in seq_along(resolutions)) {
    res <- resolutions[i]
    heat <- score_summary[score_summary$resolution == res & score_summary$marker_panel %in% core_score_panels, , drop = FALSE]
    if (nrow(heat) == 0) next
    heat$cluster <- sort_numeric_factor(heat$cluster)
    heat$marker_panel <- factor(heat$marker_panel, levels = rev(core_score_panels[core_score_panels %in% heat$marker_panel]))
    heat$z_score <- ave(heat$mean_score, heat$marker_panel, FUN = zscore)

    p_heat <- ggplot(heat, aes(x = cluster, y = marker_panel, fill = z_score)) +
      geom_tile() +
      theme_bw() +
      theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
      labs(
        x = "Cluster",
        y = "Marker panel",
        fill = "Row z-score",
        title = paste0("Literature marker coherence, resolution ", res)
      )
    save_plot(
      p_heat,
      file.path(litmarker_heatmap_dir, paste0("litmarker_heatmap_res_", resolution_label(res), ".png")),
      width = max(8, length(unique(heat$cluster)) * 0.45 + 4),
      height = 6
    )
  }

  # Quick UMAP overlays for the most important biology-check panels.
  overlay_panels <- safe_filename(unlist(settings$overlay_panels, use.names = FALSE))
  overlay_scores <- paste0("score_", overlay_panels)
  overlay_scores <- intersect(overlay_scores, score_columns)

  if (length(overlay_scores) > 0) {
    p_scores <- FeaturePlot(
      obs,
      reduction = umap_reduction,
      features = overlay_scores,
      ncol = 3,
      order = TRUE
    )
    save_plot(
      p_scores,
      file.path(marker_score_umap_dir, "UMAP_core_marker_scores.png"),
      width = 15,
      height = 5 * ceiling(length(overlay_scores) / 3)
    )
  }
}

# ADDMODULESCORE MARKER PANEL UMAP AND RESOLUTION/CLUSTER SUMMARY
# This is separate from the existing unadjusted mean-expression marker scores.
# The same marker panels, feature matching, minimum-marker requirement, panel
# order, RNA assay, resolution assignments, and existing UMAP embedding are used.

addmodule_overlay_panels <- unlist(settings$overlay_panels, use.names = FALSE)

# Resolve the requested gene symbols to the feature IDs used as row names in
# the Seurat object.
addmodule_feature_lists <- lapply(
  core_marker_panels[addmodule_overlay_panels],
  function(panel_genes) {
    matched <- resolve_markers(obs, panel_genes)

    features <- unique(
      matched$feature_id[matched$matched]
    )

    features[
      !is.na(features) &
        features %in% rownames(obs)
    ]
  }
)

# Apply the same minimum of three matched genes used for the existing
# marker-panel score calculation.
addmodule_feature_lists <- addmodule_feature_lists[
  lengths(addmodule_feature_lists) >= min_markers_per_panel
]

if (length(addmodule_feature_lists) > 0) {

  addmodule_panel_names <- names(addmodule_feature_lists)

  # AddModuleScore appends sequential numbers to the supplied name.
  # Temporary names are used and then replaced with informative names.
  temporary_prefix <- "AddModuleScore_tmp_"

  temporary_score_columns <- paste0(
    temporary_prefix,
    seq_along(addmodule_feature_lists)
  )

  addmodule_score_columns <- paste0(
    "AddModuleScore_",
    safe_filename(addmodule_panel_names)
  )

  # Remove previous copies so this section can safely be rerun in the same
  # R session.
  old_temporary_columns <- grep(
    "^AddModuleScore_tmp_[0-9]+$",
    colnames(obs@meta.data),
    value = TRUE
  )

  possible_final_columns <- paste0(
    "AddModuleScore_",
    safe_filename(names(core_marker_panels))
  )

  previous_addmodule_columns <- unique(c(
    old_temporary_columns,
    intersect(
      possible_final_columns,
      colnames(obs@meta.data)
    )
  ))

  if (length(previous_addmodule_columns) > 0) {
    obs@meta.data[previous_addmodule_columns] <- NULL
  }

  message(
    "Running AddModuleScore for marker panels: ",
    paste(addmodule_panel_names, collapse = ", ")
  )

  obs <- AddModuleScore(
    object = obs,
    features = unname(addmodule_feature_lists),
    pool = rownames(obs),
    nbin = 24,
    ctrl = 100,
    assay = "RNA",
    name = temporary_prefix,
    seed = random_seed,
    search = FALSE,
    slot = "data"
  )

  missing_temporary_columns <- setdiff(
    temporary_score_columns,
    colnames(obs@meta.data)
  )

  if (length(missing_temporary_columns) > 0) {
    stop(
      "AddModuleScore did not create the expected metadata columns: ",
      paste(missing_temporary_columns, collapse = ", ")
    )
  }

  # Rename the numbered AddModuleScore output columns to panel-specific names.
  rename_indices <- match(
    temporary_score_columns,
    colnames(obs@meta.data)
  )

  colnames(obs@meta.data)[rename_indices] <-
    addmodule_score_columns


  # MEAN AND MEDIAN ADDMODULESCORES BY RESOLUTION AND CLUSTER


  addmodule_summary_rows <- list()

  for (i in seq_along(resolutions)) {
    res <- resolutions[i]
    cluster_col <- resolution_cols[i]

    cluster_values <- as.character(
      obs@meta.data[[cluster_col]]
    )

    clusters <- levels(
      sort_numeric_factor(cluster_values)
    )

    for (cl in clusters) {
      cells_cl <- !is.na(cluster_values) &
        cluster_values == cl

      for (score_index in seq_along(addmodule_score_columns)) {
        score_col <- addmodule_score_columns[score_index]

        score_values <- obs@meta.data[[score_col]]

        addmodule_summary_rows[[
          length(addmodule_summary_rows) + 1
        ]] <- data.frame(
          resolution = res,
          cluster = cl,
          marker_panel = addmodule_panel_names[score_index],
          n_cells = sum(cells_cl),
          mean_score = mean(
            score_values[cells_cl],
            na.rm = TRUE
          ),
          median_score = median(
            score_values[cells_cl],
            na.rm = TRUE
          ),
          stringsAsFactors = FALSE
        )
      }
    }
  }

  addmodule_score_summary <- do.call(
    rbind,
    addmodule_summary_rows
  )

  addmodule_summary_file <- file.path(
    table_dir,
    "addmodule_scores_by_resolution_cluster.csv"
  )

  write.csv(
    addmodule_score_summary,
    addmodule_summary_file,
    row.names = FALSE
  )

  message(
    "Saved AddModuleScore resolution/cluster summary: ",
    addmodule_summary_file
  )


  # ADDMODULESCORE UMAP


  p_addmodule_scores <- FeaturePlot(
    obs,
    reduction = umap_reduction,
    features = addmodule_score_columns,
    ncol = 3,
    order = TRUE
  )

  addmodule_umap_file <- file.path(
    marker_score_umap_dir,
    "UMAP_core_marker_AddModuleScore.png"
  )

  save_plot(
    p_addmodule_scores,
    addmodule_umap_file,
    width = 15,
    height = 5 * ceiling(
      length(addmodule_score_columns) / 3
    )
  )

  message(
    "Saved AddModuleScore marker-panel UMAP: ",
    addmodule_umap_file
  )

} else {
  warning(
    "No marker panels contained at least ",
    min_markers_per_panel,
    " matched features; AddModuleScore was not run."
  )
}

# EXTRA CLUSTREE DIAGNOSTICS
# These are optional visual diagnostics only. They do not change clustering,
# marker scoring, or FindAllMarkers output. If one extra clustree fails, the
# script warns and continues.
message("Saving extra clustree diagnostics.")

save_extra_clustree <- function(plot_function, filename, width = 13, height = 9) {
  tryCatch(
    {
      plot_object <- plot_function()
      save_plot(plot_object, filename, width = width, height = height)
    },
    error = function(e) {
      warning(
        "Could not save extra clustree plot ", basename(filename), ": ",
        conditionMessage(e),
        call. = FALSE
      )
    }
  )
}

# SC3 stability-coloured clustree. This highlights clusters that are less stable
# across neighbouring resolutions.
save_extra_clustree(
  function() {
    clustree::clustree(
      obs@meta.data,
      prefix = "res.",
      node_colour = "sc3_stability"
    ) +
      ggtitle("Resolution sweep coloured by SC3 stability")
  },
  file.path(clustree_dir, "clustree_resolution_0.2_to_1.0_SC3_stability.png")
)

# QC-coloured clustrees. These make it easier to spot branches associated with
# depth, detected features, or mitochondrial percentage.
for (qc in qc_features) {
  if (!qc %in% colnames(obs@meta.data)) next
  save_extra_clustree(
    function() {
      clustree::clustree(
        obs@meta.data,
        prefix = "res.",
        node_colour = qc,
        node_colour_aggr = "median"
      ) +
        ggtitle(paste0("Resolution sweep coloured by median ", qc))
    },
    file.path(clustree_dir, paste0("clustree_QC_", safe_filename(qc), "_median.png"))
  )
}

# Marker-score-coloured clustrees. These use the marker scores calculated above
# from the manually defined marker panels.
marker_tree_scores <- intersect(
  paste0("score_", safe_filename(names(core_marker_panels))),
  colnames(obs@meta.data)
)

for (score_col in marker_tree_scores) {
  score_name <- sub("^score_", "", score_col)
  save_extra_clustree(
    function() {
      clustree::clustree(
        obs@meta.data,
        prefix = "res.",
        node_colour = score_col,
        node_colour_aggr = "mean"
      ) +
        ggtitle(paste0("Resolution sweep coloured by mean ", score_name, " score"))
    },
    file.path(clustree_dir, paste0("clustree_marker_score_", safe_filename(score_name), "_mean.png"))
  )
}

# OPTIONAL MARKER FINDING
if (isTRUE(run_find_markers)) {
  for (res in marker_resolutions_to_run) {
    idx <- which(abs(resolutions - res) < 1e-8)
    if (length(idx) != 1) {
      warning("Skipping marker resolution ", res, ": not found in resolutions.")
      next
    }

    cluster_col <- resolution_cols[idx]
    message("Running FindAllMarkers for ", cluster_col, ".")

    Idents(obs) <- cluster_col
    markers <- FindAllMarkers(
      obs,
      assay = "RNA",
      only.pos = TRUE,
      min.pct = marker_min_pct,
      logfc.threshold = marker_logfc_threshold
    )

    if (nrow(markers) == 0) next

    markers$feature_id <- markers$gene
    markers$gene_symbol <- gene_symbols[markers$gene]
    markers$resolution <- res

    write.csv(
      markers,
      file.path(marker_dir, paste0("FindAllMarkers_", safe_filename(cluster_col), ".csv")),
      row.names = FALSE
    )

    fc_col <- intersect(c("avg_log2FC", "avg_logFC"), colnames(markers))[1]
    if (!is.na(fc_col)) {
      top_markers <- do.call(rbind, lapply(split(markers, markers$cluster), function(tab) {
        tab <- tab[order(tab[[fc_col]], decreasing = TRUE), , drop = FALSE]
        head(tab, findmarker_heatmap_top_n)
      }))
      write.csv(
        top_markers,
        file.path(
          marker_dir,
          paste0("top", findmarker_heatmap_top_n, "_markers_", safe_filename(cluster_col), ".csv")
        ),
        row.names = FALSE
      )

      if (
        isTRUE(make_findmarker_heatmaps) &&
        any(abs(res - marker_resolutions_to_run) < 1e-8)
      ) {
        make_findmarker_top_marker_heatmap(
          object = obs,
          cluster_col = cluster_col,
          resolution_value = res,
          top_markers = top_markers,
          heatmap_dir = findmarker_heatmap_dir,
          marker_output_dir = marker_dir,
          top_n = findmarker_heatmap_top_n,
          downsample_per_cluster = findmarker_heatmap_downsample_per_cluster
        )
      }
    }
  }
}

# SAVE

capture.output(sessionInfo(), file = file.path(log_dir, "sessionInfo.txt"))

message("Done.")
message("Clustree plot: ", file.path(clustree_dir, "clustree_resolution_0.2_to_1.0.png"))
message("Cluster UMAPs: ", cluster_umap_dir)
message("Composition bar plots: ", composition_plot_dir)
message("Literature-marker heatmaps: ", litmarker_heatmap_dir)
message("FindAllMarkers heatmaps: ", findmarker_heatmap_dir)
message("Tables: ", table_dir)
message("Marker tables: ", marker_dir)
