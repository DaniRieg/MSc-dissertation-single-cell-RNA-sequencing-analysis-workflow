# SCISSORS RECLUSTERING OF THE CANDIDATE revSC CLUSTER
#
# Purpose:
#   Run SCISSORS reclustering from the definitive broad-clustered 04 Seurat
#   object, using SCISSORS::ReclusterCells() as supplied by the package.
#
# Input:
#   Seurat_clustering/objects/04_final_broad_clustered.rds, produced by
#   08_set_final_resolution.R.
#
# Output:
#   SCISSORS child objects, diagnostic plots, parameter grids, marker tables and
#   logs beneath the dynamically named SCISSORS analysis directory.
#
# Prerequisite:
#   08_set_final_resolution.R must have completed successfully.
#
# Configuration:
#   The parent broad cluster, parameter grid, marker analyses and output choices
#   are in config.yaml.
#
# The SCISSORS pathway used here is deliberately:
#   - manually selected broad cluster(s);
#   - pooled LogNormalize preprocessing;
#   - pooled VST HVG selection;
#   - pooled scaling and PCA;
#   - no integration and no SCT;
#   - Louvain clustering, as hard-coded by SCISSORS;
#   - optimisation across k and resolution using cosine-distance silhouettes.
#
# The original 04 object is never overwritten.

# CONFIGURATION

config <- yaml::read_yaml("config.yaml")
path_settings <- config$paths
project_paths <- lapply(
  path_settings[setdiff(names(path_settings), "io_root")],
  function(relative_path) file.path(path_settings$io_root, relative_path)
)
settings <- config$scissors

input_rds <- file.path(
  project_paths$clustering,
  "objects",
  "04_final_broad_clustered.rds"
)

# One or more numeric broad-cluster labels.
# Broad cluster selected in the dissertation:
candidate_broad_clusters <- as.integer(unlist(settings$candidate_broad_clusters, use.names = FALSE))

# Used only when more than one cluster is listed above.
# TRUE: merge the selected clusters and recluster all their cells together.
# FALSE: run one separate SCISSORS analysis per selected broad cluster.
merge_selected_clusters <- settings$merge_selected_clusters

# Broad-cluster column created by script 04.
final_broad_cluster_col <- config$metadata_columns$final_broad_cluster

# Metadata used in tables and plots when present.
sample_var <- config$metadata_columns$sample
condition_var <- config$metadata_columns$condition
biological_replicate_var <- config$metadata_columns$biological_replicate
qc_features <- unlist(settings$qc_features, use.names = FALSE)

condition_levels <- unlist(config$conditions$order, use.names = FALSE)
condition_colours <- unlist(config$conditions$colours)

# SCISSORS settings.
scissors_n_hvg <- settings$n_hvg
scissors_n_pcs <- settings$n_pcs
scissors_k_values <- as.integer(unlist(settings$k_values, use.names = FALSE))
scissors_resolution_values <- as.numeric(unlist(settings$resolution_values, use.names = FALSE))
scissors_cutoff_score <- settings$cutoff_score
scissors_nn_metric <- settings$nearest_neighbour_metric

scissors_use_parallel <- settings$use_parallel
scissors_n_cores <- settings$n_cores
random_seed <- config$project$random_seed

# Fixed ReclusterCells() pathway described above.
scissors_use_sct <- settings$use_sct
scissors_is_integrated <- settings$is_integrated
scissors_regress_mt <- settings$regress_mitochondrial
scissors_regress_cc <- settings$regress_cell_cycle
scissors_redo_embedding <- settings$redo_embedding

# ReclusterCells() does not return its full parameter-score surface. This switch
# runs a supplementary package-equivalent diagnostic grid so that the complete
# k-by-resolution table and heatmap can be saved.
save_full_parameter_grid <- settings$save_full_parameter_grid

# This can create a moderately large but useful long table.
save_grid_cell_assignments <- settings$save_grid_cell_assignments

# Optional marker analyses on an accepted SCISSORS result.
run_find_all_markers <- settings$run_find_all_markers
run_scissors_specific_markers <- settings$run_specific_markers

marker_min_pct <- settings$marker_min_pct
marker_logfc_threshold <- settings$marker_logfc_threshold

specific_marker_percentile_cutoff <- settings$specific_marker_percentile_cutoff
specific_marker_fdr_cutoff <- settings$specific_marker_fdr_cutoff
specific_marker_min_pct <- settings$specific_marker_min_pct
specific_marker_logfc_threshold <- settings$specific_marker_logfc_threshold

# Save a copy of the 04 parent with accepted SCISSORS labels in a new metadata
# column. The definitive broad labels remain unchanged.
save_parent_with_scissors_metadata <- settings$save_parent_with_metadata


# PACKAGE CHECKS

required_packages <- c(
  "Seurat",
  "SCISSORS",
  "ggplot2",
  "dplyr",
  "Matrix",
  "cluster",
  "future"
)

missing_packages <- required_packages[
  !vapply(required_packages, requireNamespace, logical(1), quietly = TRUE)
]

if (length(missing_packages) > 0) {
  install_note <- if ("SCISSORS" %in% missing_packages) {
    paste0(
      "\nInstall SCISSORS with:\n",
      "  install.packages(\"remotes\")\n",
      "  remotes::install_github(\"jr-leary7/SCISSORS\")\n"
    )
  } else {
    ""
  }

  stop(
    "Missing required package(s): ",
    paste(missing_packages, collapse = ", "),
    install_note
  )
}

suppressPackageStartupMessages({
  library(Seurat)
  library(SCISSORS)
  library(ggplot2)
  library(dplyr)
  library(Matrix)
})

set.seed(random_seed)

# Compatibility patch for SCISSORS 1.2.0 with SeuratObject v5.
# Only the first "slot = slot.use" occurrence is replaced; this is the
# GetAssayData() call. The later FindAllMarkers() slot argument is retained.

FindSpecificMarkers_v5 <- SCISSORS::FindSpecificMarkers

patched_code <- paste(
  deparse(
    body(FindSpecificMarkers_v5),
    width.cutoff = 500L
  ),
  collapse = "\n"
)

if (!grepl("slot = slot.use", patched_code, fixed = TRUE)) {
  stop(
    "Could not find the expected SCISSORS 1.2.0 ",
    "GetAssayData slot argument."
  )
}

patched_code <- sub(
  "slot = slot.use",
  "layer = slot.use",
  patched_code,
  fixed = TRUE
)

body(FindSpecificMarkers_v5) <- parse(
  text = patched_code
)[[1L]]

environment(FindSpecificMarkers_v5) <- asNamespace("SCISSORS")


# DYNAMIC OUTPUT DIRECTORY

candidate_broad_clusters <- sort(unique(as.integer(candidate_broad_clusters)))

if (
  length(candidate_broad_clusters) == 0 ||
  anyNA(candidate_broad_clusters) ||
  any(candidate_broad_clusters < 0)
) {
  stop("candidate_broad_clusters must contain non-negative integers.")
}

merge_for_scissors <-
  length(candidate_broad_clusters) > 1 &&
  isTRUE(merge_selected_clusters)

cluster_text <- paste(candidate_broad_clusters, collapse = "_")

analysis_folder <- if (length(candidate_broad_clusters) == 1) {
  paste0("subclustering_cluster", cluster_text)
} else if (merge_for_scissors) {
  paste0("subclustering_clusters", cluster_text, "_merged")
} else {
  paste0("subclustering_clusters", cluster_text, "_separate")
}

scissors_root_dir <- project_paths$scissors
out_dir <- file.path(scissors_root_dir, analysis_folder)

object_dir <- file.path(out_dir, "objects")
table_dir <- file.path(out_dir, "tables")
plot_dir <- file.path(out_dir, "plots")
log_dir <- file.path(out_dir, "logs")

selection_plot_dir <- file.path(plot_dir, "parent_selection")
parameter_plot_dir <- file.path(plot_dir, "parameter_optimisation")

for (d in c(
  scissors_root_dir,
  out_dir,
  object_dir,
  table_dir,
  plot_dir,
  log_dir,
  selection_plot_dir,
  parameter_plot_dir
)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# HELPERS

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
  gsub("^_|_$", "", x)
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

get_gene_symbols <- function(object, feature_ids) {
  annotations <- object@misc$gene_annotations

  if (is.null(annotations) || !"gene_symbol" %in% colnames(annotations)) {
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

make_condition_factor <- function(x) {
  x <- as.character(x)
  observed <- unique(x[!is.na(x) & x != ""])
  levels_use <- c(
    condition_levels[condition_levels %in% observed],
    setdiff(observed, condition_levels)
  )
  factor(x, levels = levels_use)
}

condition_palette_for <- function(condition_factor) {
  levels_use <- levels(condition_factor)
  missing_levels <- setdiff(levels_use, names(condition_colours))
  palette <- condition_colours

  if (length(missing_levels) > 0) {
    extras <- grDevices::hcl.colors(length(missing_levels), "Dark 3")
    names(extras) <- missing_levels
    palette <- c(palette, extras)
  }

  palette[levels_use]
}

adjusted_rand_index <- function(x, y) {
  x <- as.character(x)
  y <- as.character(y)

  if (length(x) != length(y) || length(x) < 2) {
    return(NA_real_)
  }

  tab <- table(x, y)
  choose2 <- function(n) n * (n - 1) / 2

  index <- sum(choose2(tab))
  row_term <- sum(choose2(rowSums(tab)))
  col_term <- sum(choose2(colSums(tab)))
  total <- choose2(sum(tab))

  if (total == 0) {
    return(NA_real_)
  }

  expected <- row_term * col_term / total
  maximum <- 0.5 * (row_term + col_term)
  denominator <- maximum - expected

  if (denominator == 0) {
    return(NA_real_)
  }

  (index - expected) / denominator
}

ensure_standard_umap <- function(object) {
  if ("umap" %in% Reductions(object)) {
    return(object)
  }

  source_reduction <- if ("umap.unintegrated" %in% Reductions(object)) {
    "umap.unintegrated"
  } else {
    hits <- grep("umap", Reductions(object), ignore.case = TRUE, value = TRUE)
    if (length(hits) > 0) hits[1] else NA_character_
  }

  if (!is.na(source_reduction)) {
    embeddings <- Embeddings(object[[source_reduction]])
    colnames(embeddings) <- paste0("UMAP_", seq_len(ncol(embeddings)))

    object[["umap"]] <- CreateDimReducObject(
      embeddings = embeddings,
      key = "UMAP_",
      assay = DefaultAssay(object)
    )

    return(object)
  }

  if (!"pca" %in% Reductions(object)) {
    stop("No UMAP-like reduction or PCA was found in the 04 object.")
  }

  stored_dims <- object@misc$final_broad_clustering$dims_used

  if (is.null(stored_dims)) {
    stored_dims <- seq_len(
      min(scissors_n_pcs, ncol(Embeddings(object[["pca"]])))
    )
  }

  RunUMAP(
    object,
    reduction = "pca",
    dims = stored_dims,
    reduction.name = "umap",
    reduction.key = "UMAP_",
    seed.use = random_seed,
    verbose = FALSE
  )
}

prepare_exact_pooled_target <- function(parent_object, cells_use) {
  target <- subset(parent_object, cells = cells_use)
  DefaultAssay(target) <- "RNA"

  # This mirrors the non-integrated, non-SCT branch in ReclusterCells().
  target <- NormalizeData(
    target,
    normalization.method = "LogNormalize",
    verbose = FALSE
  )

  target <- FindVariableFeatures(
    target,
    selection.method = "vst",
    nfeatures = scissors_n_hvg,
    verbose = FALSE
  )

  target <- ScaleData(target, verbose = FALSE)

  SCISSORS::ReduceDimensions(
    target,
    n.PC = scissors_n_pcs,
    which.algos = "umap",
    random.seed = random_seed
  )
}

make_composition_table <- function(object, group_var) {
  if (!group_var %in% colnames(object@meta.data)) {
    return(data.frame())
  }

  out <- as.data.frame(
    table(
      SCISSORS_subcluster = as.character(object$SCISSORS_subcluster),
      group = as.character(object[[group_var, drop = TRUE]])
    ),
    stringsAsFactors = FALSE
  )

  out <- out[out$Freq > 0, , drop = FALSE]
  colnames(out) <- c("SCISSORS_subcluster", group_var, "cell_count")

  out$proportion_within_subcluster <- out$cell_count /
    ave(out$cell_count, out$SCISSORS_subcluster, FUN = sum)

  out
}

save_composition_plot <- function(
    composition_table,
    group_var,
    output_file
) {
  if (nrow(composition_table) == 0) {
    return(invisible(NULL))
  }

  composition_table$SCISSORS_subcluster <- sort_numeric_factor(
    composition_table$SCISSORS_subcluster
  )

  palette_use <- NULL

  if (group_var == condition_var) {
    composition_table[[group_var]] <- make_condition_factor(
      composition_table[[group_var]]
    )
    palette_use <- condition_palette_for(composition_table[[group_var]])
  }

  p <- ggplot(
    composition_table,
    aes(
      x = SCISSORS_subcluster,
      y = proportion_within_subcluster,
      fill = .data[[group_var]]
    )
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
      x = "SCISSORS subcluster",
      y = "Group contribution within subcluster",
      fill = group_var,
      title = paste0(group_var, " composition of SCISSORS subclusters")
    )

  if (!is.null(palette_use)) {
    p <- p + scale_fill_manual(values = palette_use, drop = FALSE)
  }

  save_plot(
    p,
    output_file,
    width = max(
      9,
      0.6 * length(unique(composition_table$SCISSORS_subcluster)) + 6
    ),
    height = 7
  )

  invisible(NULL)
}

make_qc_summary <- function(object) {
  present_qc <- intersect(qc_features, colnames(object@meta.data))

  if (length(present_qc) == 0) {
    return(data.frame())
  }

  clusters <- levels(sort_numeric_factor(object$SCISSORS_subcluster))

  rows <- lapply(clusters, function(cl) {
    keep <- as.character(object$SCISSORS_subcluster) == cl

    row <- data.frame(
      SCISSORS_subcluster = cl,
      n_cells = sum(keep),
      stringsAsFactors = FALSE
    )

    for (feature in present_qc) {
      values <- object@meta.data[[feature]][keep]
      row[[paste0(feature, "_median")]] <- median(values, na.rm = TRUE)
      row[[paste0(feature, "_mean")]] <- mean(values, na.rm = TRUE)
    }

    row
  })

  do.call(rbind, rows)
}

evaluate_parameter_grid <- function(base_object, result_name) {
  grid <- expand.grid(
    K = scissors_k_values,
    R = scissors_resolution_values,
    KEEP.OUT.ATTRS = FALSE,
    stringsAsFactors = FALSE
  )

  pca_matrix <- as.matrix(
    Embeddings(base_object[["pca"]])[
      ,
      seq_len(scissors_n_pcs),
      drop = FALSE
    ]
  )

  # SCISSORS recalculates this inside every combination. Reusing the same
  # cosine-distance matrix gives the same silhouette statistic more efficiently.
  cosine_dist <- SCISSORS::CosineDist(input.mat = pca_matrix)

  grid_rows <- vector("list", nrow(grid))
  assignment_rows <- if (isTRUE(save_grid_cell_assignments)) {
    vector("list", nrow(grid))
  } else {
    NULL
  }

  for (i in seq_len(nrow(grid))) {
    k <- grid$K[i]
    resolution <- grid$R[i]

    message(
      "Saving parameter diagnostic for ",
      result_name,
      ": k = ",
      k,
      ", resolution = ",
      format(resolution, nsmall = 1)
    )

    trial <- FindNeighbors(
      base_object,
      reduction = "pca",
      dims = seq_len(scissors_n_pcs),
      k.param = k,
      annoy.metric = scissors_nn_metric,
      nn.method = "annoy",
      verbose = FALSE
    )

    trial <- FindClusters(
      trial,
      resolution = resolution,
      algorithm = 1,
      random.seed = random_seed,
      verbose = FALSE
    )

    clusters <- droplevels(trial$seurat_clusters)
    cluster_sizes <- table(clusters)
    n_clusters <- length(cluster_sizes)

    if (n_clusters > 1) {
      # Match ComputeSilhouetteScores(): factor codes converted to zero-based
      # integer cluster IDs, then average cluster-specific silhouette means.
      silhouette_result <- cluster::silhouette(
        as.integer(clusters) - 1L,
        cosine_dist
      )

      cell_scores <- as.numeric(silhouette_result[, 3])
      cluster_means <- tapply(
        cell_scores,
        as.character(clusters),
        mean
      )
      mean_score <- mean(cluster_means)
    } else {
      mean_score <- 0
    }

    grid_rows[[i]] <- data.frame(
      result = result_name,
      grid_index = i,
      k = k,
      resolution = resolution,
      n_clusters = n_clusters,
      mean_of_cluster_mean_silhouettes = mean_score,
      min_cluster_cells = min(cluster_sizes),
      median_cluster_cells = median(as.numeric(cluster_sizes)),
      max_cluster_cells = max(cluster_sizes),
      exceeds_cutoff = mean_score > scissors_cutoff_score,
      stringsAsFactors = FALSE
    )

    if (isTRUE(save_grid_cell_assignments)) {
      assignment_rows[[i]] <- data.frame(
        result = result_name,
        cell = colnames(trial),
        k = k,
        resolution = resolution,
        cluster = as.character(clusters),
        stringsAsFactors = FALSE
      )
    }
  }

  score_table <- do.call(rbind, grid_rows)
  max_score <- max(score_table$mean_of_cluster_mean_silhouettes)

  tied_rows <- which(
    score_table$mean_of_cluster_mean_silhouettes == max_score
  )

  # ReclusterCells() chooses the middle entry when several combinations tie.
  selected_index <- tied_rows[ceiling(length(tied_rows) / 2)]
  selected_row <- score_table[selected_index, , drop = FALSE]

  selected_trial <- FindNeighbors(
    base_object,
    reduction = "pca",
    dims = seq_len(scissors_n_pcs),
    k.param = selected_row$k,
    annoy.metric = scissors_nn_metric,
    nn.method = "annoy",
    verbose = FALSE
  )

  selected_trial <- FindClusters(
    selected_trial,
    resolution = selected_row$resolution,
    algorithm = 1,
    random.seed = random_seed,
    verbose = FALSE
  )

  assignment_table <- if (isTRUE(save_grid_cell_assignments)) {
    do.call(rbind, assignment_rows)
  } else {
    data.frame()
  }

  list(
    scores = score_table,
    selected = selected_row,
    selected_trial = selected_trial,
    assignments = assignment_table,
    accepted = max_score > scissors_cutoff_score
  )
}


# LOAD AND VALIDATE THE 04 OBJECT

if (!file.exists(input_rds)) {
  stop("Input 04 object does not exist: ", input_rds)
}

if (scissors_n_hvg < 2 || scissors_n_pcs < 2) {
  stop("scissors_n_hvg and scissors_n_pcs must both be at least 2.")
}

if (any(scissors_k_values < 2) || any(scissors_resolution_values <= 0)) {
  stop("All k values must be >= 2 and all resolutions must be > 0.")
}

message("Reading definitive broad-clustered object: ", input_rds)
obs <- readRDS(input_rds)
DefaultAssay(obs) <- "RNA"

if (!final_broad_cluster_col %in% colnames(obs@meta.data)) {
  stop(
    "Missing broad-cluster metadata column: ",
    final_broad_cluster_col
  )
}

if (!"pca" %in% Reductions(obs)) {
  stop("The 04 object does not contain PCA.")
}

count_layers <- Layers(obs[["RNA"]], search = "^counts")

if (length(count_layers) != 1) {
  stop(
    "The requested pooled SCISSORS analysis requires one joined RNA count ",
    "layer. Found: ",
    paste(count_layers, collapse = ", ")
  )
}

# SCISSORS internally subsets on the standard seurat_clusters field.
obs$seurat_clusters <- sort_numeric_factor(
  obs[[final_broad_cluster_col, drop = TRUE]]
)
Idents(obs) <- "seurat_clusters"

available_clusters <- sort(
  unique(as.integer(as.character(obs$seurat_clusters)))
)

missing_clusters <- setdiff(
  candidate_broad_clusters,
  available_clusters
)

if (length(missing_clusters) > 0) {
  stop(
    "Requested broad cluster(s) not present: ",
    paste(missing_clusters, collapse = ", "),
    ". Available clusters: ",
    paste(available_clusters, collapse = ", ")
  )
}

selected_cells <- colnames(obs)[
  as.integer(as.character(obs$seurat_clusters)) %in%
    candidate_broad_clusters
]

if (length(selected_cells) <= max(scissors_k_values)) {
  stop(
    "Only ",
    length(selected_cells),
    " cells were selected, but the largest k is ",
    max(scissors_k_values),
    ". Reduce scissors_k_values."
  )
}

if (length(selected_cells) <= scissors_n_pcs + 1) {
  stop("Too few selected cells for ", scissors_n_pcs, " PCs.")
}

message(
  "Selected ",
  format(length(selected_cells), big.mark = ","),
  " cells from broad cluster(s): ",
  paste(candidate_broad_clusters, collapse = ", ")
)

if (isTRUE(scissors_redo_embedding)) {
  # ReclusterCells() checks for a reduction named exactly "umap".
  # Script 04 stores "umap.unintegrated", so create a standard-name alias in
  # this working copy. SCISSORS will replace it with a target-specific UMAP.
  obs <- ensure_standard_umap(obs)
}


# SAVE INPUT-SELECTION CONTEXT

selection_metadata <- intersect(
  c(
    final_broad_cluster_col,
    sample_var,
    condition_var,
    biological_replicate_var,
    qc_features
  ),
  colnames(obs@meta.data)
)

selection_table <- data.frame(
  cell = selected_cells,
  obs@meta.data[selected_cells, selection_metadata, drop = FALSE],
  check.names = FALSE
)

write.csv(
  selection_table,
  file.path(table_dir, "selected_broad_cluster_cells.csv"),
  row.names = FALSE
)

selection_counts <- as.data.frame(
  table(
    broad_cluster = as.character(
      obs[[final_broad_cluster_col, drop = TRUE]][
        match(selected_cells, colnames(obs))
      ]
    ),
    condition = if (condition_var %in% colnames(obs@meta.data)) {
      as.character(
        obs[[condition_var, drop = TRUE]][
          match(selected_cells, colnames(obs))
        ]
      )
    } else {
      rep("not_available", length(selected_cells))
    },
    sample = if (sample_var %in% colnames(obs@meta.data)) {
      as.character(
        obs[[sample_var, drop = TRUE]][
          match(selected_cells, colnames(obs))
        ]
      )
    } else {
      rep("not_available", length(selected_cells))
    }
  ),
  stringsAsFactors = FALSE
)

selection_counts <- selection_counts[
  selection_counts$Freq > 0,
  ,
  drop = FALSE
]
colnames(selection_counts)[4] <- "cell_count"

write.csv(
  selection_counts,
  file.path(
    table_dir,
    "selected_cell_counts_by_cluster_condition_sample.csv"
  ),
  row.names = FALSE
)

parent_umap <- if ("umap.unintegrated" %in% Reductions(obs)) {
  "umap.unintegrated"
} else if ("umap" %in% Reductions(obs)) {
  "umap"
} else {
  NA_character_
}

if (!is.na(parent_umap)) {
  obs$SCISSORS_selection <- factor(
    ifelse(colnames(obs) %in% selected_cells, "Selected", "Other"),
    levels = c("Other", "Selected")
  )

  p_selection <- DimPlot(
    obs,
    reduction = parent_umap,
    group.by = "SCISSORS_selection",
    cols = c(Other = "grey85", Selected = "#D55E00"),
    order = c("Other", "Selected")
  ) +
    ggtitle(
      paste0(
        "Cells selected for SCISSORS: broad cluster(s) ",
        paste(candidate_broad_clusters, collapse = ", ")
      )
    )

  save_plot(
    p_selection,
    file.path(selection_plot_dir, "parent_UMAP_selected_cells.png"),
    width = 10,
    height = 8
  )
}


# RUN THE PACKAGE'S ReclusterCells() FUNCTION

message("Running SCISSORS::ReclusterCells().")
message("k values: ", paste(scissors_k_values, collapse = ", "))
message(
  "Resolutions: ",
  paste(format(scissors_resolution_values, nsmall = 1), collapse = ", ")
)

scissors_warnings <- character(0)
scissors_error <- NULL
scissors_result <- NULL

run_scissors <- function() {
  withCallingHandlers(
    SCISSORS::ReclusterCells(
      seurat.object = obs,
      which.clust = candidate_broad_clusters,
      auto = FALSE,
      merge.clusters = merge_for_scissors,
      use.parallel = scissors_use_parallel,
      n.cores = scissors_n_cores,
      use.sct = scissors_use_sct,
      n.HVG = scissors_n_hvg,
      n.PC = scissors_n_pcs,
      redo.embedding = scissors_redo_embedding,
      resolution.vals = scissors_resolution_values,
      k.vals = scissors_k_values,
      is.integrated = scissors_is_integrated,
      integration.ident = NULL,
      cutoff.score = scissors_cutoff_score,
      nn.metric = scissors_nn_metric,
      regress.mt = scissors_regress_mt,
      regress.cc = scissors_regress_cc,
      random.seed = random_seed
    ),
    warning = function(w) {
      scissors_warnings <<- c(
        scissors_warnings,
        conditionMessage(w)
      )
    }
  )
}

scissors_console <- capture.output(
  scissors_result <- tryCatch(
    run_scissors(),
    error = function(e) {
      scissors_error <<- conditionMessage(e)
      NULL
    }
  ),
  type = "output"
)

try(future::plan("sequential"), silent = TRUE)

writeLines(
  scissors_console,
  file.path(log_dir, "SCISSORS_ReclusterCells_console_output.txt")
)

writeLines(
  unique(scissors_warnings),
  file.path(log_dir, "SCISSORS_warnings.txt")
)

if (!is.null(scissors_error)) {
  writeLines(
    scissors_error,
    file.path(log_dir, "SCISSORS_error.txt")
  )

  stop(
    "SCISSORS failed. See ",
    file.path(log_dir, "SCISSORS_error.txt")
  )
}

saveRDS(
  scissors_result,
  file.path(object_dir, "SCISSORS_raw_ReclusterCells_result.rds")
)

# NORMALISE THE PACKAGE OUTPUT TO A NAMED LIST


if (inherits(scissors_result, "Seurat")) {
  result_list <- list(scissors_result)

  names(result_list) <- if (length(candidate_broad_clusters) == 1) {
    paste0("cluster", candidate_broad_clusters)
  } else {
    paste0("clusters", cluster_text, "_merged")
  }
} else if (is.list(scissors_result)) {
  result_list <- scissors_result

  if (is.null(names(result_list)) || any(names(result_list) == "")) {
    names(result_list) <- paste0("cluster", candidate_broad_clusters)
  } else {
    names(result_list) <- paste0("cluster", names(result_list))
  }
} else {
  stop("Unexpected object returned by ReclusterCells().")
}

expected_cell_sets <- if (
  length(candidate_broad_clusters) == 1 ||
  merge_for_scissors
) {
  setNames(list(selected_cells), names(result_list)[1])
} else {
  expected <- lapply(candidate_broad_clusters, function(cl) {
    colnames(obs)[
      as.integer(as.character(obs$seurat_clusters)) == cl
    ]
  })
  names(expected) <- paste0("cluster", candidate_broad_clusters)
  expected
}

if (length(result_list) != length(expected_cell_sets)) {
  stop("The number of returned SCISSORS objects was unexpected.")
}

for (result_name in names(result_list)) {
  if (!setequal(
    colnames(result_list[[result_name]]),
    expected_cell_sets[[result_name]]
  )) {
    stop(
      "SCISSORS returned the wrong cell set for ",
      result_name,
      ". This may reflect the package's merged-cluster fallback behaviour ",
      "when no result exceeds the cutoff. The raw result has been saved."
    )
  }
}


# SAVE PER-RESULT OUTPUTS

parent_with_scissors <- obs
parent_scissors_col <- paste0(
  "SCISSORS_",
  safe_filename(analysis_folder)
)
parent_with_scissors[[parent_scissors_col]] <- NA_character_

result_summary_rows <- list()

for (result_name in names(result_list)) {
  result_tag <- safe_filename(result_name)
  result_object <- result_list[[result_name]]
  DefaultAssay(result_object) <- "RNA"

  result_table_dir <- file.path(table_dir, result_tag)
  result_plot_dir <- file.path(plot_dir, result_tag)
  result_umap_dir <- file.path(result_plot_dir, "UMAP")
  result_qc_dir <- file.path(result_plot_dir, "QC")
  result_silhouette_dir <- file.path(result_plot_dir, "silhouette")
  result_composition_dir <- file.path(result_plot_dir, "composition")
  result_marker_dir <- file.path(result_table_dir, "markers")

  for (d in c(
    result_table_dir,
    result_plot_dir,
    result_umap_dir,
    result_qc_dir,
    result_silhouette_dir,
    result_composition_dir,
    result_marker_dir
  )) {
    dir.create(d, recursive = TRUE, showWarnings = FALSE)
  }

  expected_cells <- expected_cell_sets[[result_name]]
  package_n_clusters <- length(
    unique(as.character(result_object$seurat_clusters))
  )
  package_accepted <- package_n_clusters > 1

  # When SCISSORS rejects every solution, it returns an original parent subset,
  # not the internally reprocessed target. Recreate the exact pooled target only
  # so the diagnostic PCA/UMAP and parameter table can still be saved.
  if (package_accepted) {
    diagnostic_base <- result_object
  } else {
    message(
      "No accepted solution for ",
      result_name,
      "; rebuilding pooled target preprocessing for diagnostics."
    )

    diagnostic_base <- prepare_exact_pooled_target(
      obs,
      expected_cells
    )

    saveRDS(
      diagnostic_base,
      file.path(
        object_dir,
        paste0(
          "SCISSORS_",
          result_tag,
          "_pooled_diagnostic_no_accepted_solution.rds"
        )
      )
    )
  }

  grid_result <- NULL
  selected_row <- data.frame(
    k = NA_real_,
    resolution = NA_real_,
    mean_of_cluster_mean_silhouettes = NA_real_
  )
  grid_accepted <- NA
  ari_to_grid <- NA_real_

  if (isTRUE(save_full_parameter_grid)) {
    grid_result <- evaluate_parameter_grid(
      diagnostic_base,
      result_name
    )
    selected_row <- grid_result$selected
    grid_accepted <- grid_result$accepted

    write.csv(
      grid_result$scores,
      file.path(
        result_table_dir,
        "SCISSORS_parameter_grid_scores.csv"
      ),
      row.names = FALSE
    )

    selected_parameters <- selected_row
    selected_parameters$cutoff_score <- scissors_cutoff_score
    selected_parameters$accepted_by_cutoff <- grid_accepted
    selected_parameters$package_returned_multiple_clusters <-
      package_accepted

    write.csv(
      selected_parameters,
      file.path(
        result_table_dir,
        "SCISSORS_selected_parameters.csv"
      ),
      row.names = FALSE
    )

    if (nrow(grid_result$assignments) > 0) {
      write.csv(
        grid_result$assignments,
        file.path(
          result_table_dir,
          "SCISSORS_parameter_grid_cell_assignments.csv"
        ),
        row.names = FALSE
      )
    }

    p_grid <- ggplot(
      grid_result$scores,
      aes(
        x = factor(resolution),
        y = factor(k),
        fill = mean_of_cluster_mean_silhouettes
      )
    ) +
      geom_tile() +
      geom_text(
        aes(
          label = sprintf(
            "%.3f",
            mean_of_cluster_mean_silhouettes
          )
        ),
        size = 3
      ) +
      geom_point(
        data = selected_row,
        aes(
          x = factor(resolution),
          y = factor(k)
        ),
        inherit.aes = FALSE,
        shape = 4,
        size = 5,
        stroke = 1.5
      ) +
      theme_bw() +
      labs(
        x = "Resolution",
        y = "k nearest neighbours",
        fill = "Mean cluster\nsilhouette",
        title = paste0(
          "SCISSORS parameter optimisation: ",
          result_name
        ),
        subtitle = paste0(
          "Cross = package-equivalent optimum; cutoff = ",
          scissors_cutoff_score
        )
      )

    save_plot(
      p_grid,
      file.path(
        parameter_plot_dir,
        paste0(
          "SCISSORS_parameter_score_heatmap_",
          result_tag,
          ".png"
        )
      ),
      width = 10,
      height = 7
    )

    if (package_accepted) {
      common_cells <- colnames(result_object)

      ari_to_grid <- adjusted_rand_index(
        result_object$seurat_clusters[
          match(common_cells, colnames(result_object))
        ],
        grid_result$selected_trial$seurat_clusters[
          match(
            common_cells,
            colnames(grid_result$selected_trial)
          )
        ]
      )
    }

    verification <- data.frame(
      package_accepted_solution = package_accepted,
      package_n_clusters = package_n_clusters,
      grid_best_k = selected_row$k,
      grid_best_resolution = selected_row$resolution,
      grid_best_score =
        selected_row$mean_of_cluster_mean_silhouettes,
      grid_accepted_solution = grid_accepted,
      package_vs_grid_adjusted_rand_index = ari_to_grid
    )

    write.csv(
      verification,
      file.path(
        result_table_dir,
        "SCISSORS_package_grid_verification.csv"
      ),
      row.names = FALSE
    )

    if (
      package_accepted != grid_accepted ||
      (!is.na(ari_to_grid) && ari_to_grid < 0.999)
    ) {
      warning(
        "The saved parameter grid did not exactly reproduce the package ",
        "result for ",
        result_name,
        ". Inspect SCISSORS_package_grid_verification.csv."
      )
    }
  }

  # Accepted labels always come from the official ReclusterCells() output.
  if (package_accepted) {
    analysis_object <- result_object
    analysis_object$SCISSORS_subcluster <- sort_numeric_factor(
      analysis_object$seurat_clusters
    )
    Idents(analysis_object) <- "SCISSORS_subcluster"
  } else {
    analysis_object <- diagnostic_base
    analysis_object$SCISSORS_subcluster <- factor(
      "no_accepted_solution"
    )
    Idents(analysis_object) <- "SCISSORS_subcluster"
  }

  analysis_object$SCISSORS_parent_broad_cluster <- as.character(
    obs[[final_broad_cluster_col, drop = TRUE]][
      match(colnames(analysis_object), colnames(obs))
    ]
  )

  if (!"umap" %in% Reductions(analysis_object)) {
    analysis_object <- RunUMAP(
      analysis_object,
      reduction = "pca",
      dims = seq_len(scissors_n_pcs),
      reduction.name = "umap",
      reduction.key = "UMAP_",
      metric = "cosine",
      seed.use = random_seed,
      verbose = FALSE
    )
  }

  # Variable features.
  variable_features <- VariableFeatures(analysis_object)

  variable_feature_table <- data.frame(
    rank = seq_along(variable_features),
    feature_id = variable_features,
    gene_symbol = unname(
      get_gene_symbols(
        analysis_object,
        variable_features
      )
    )
  )

  write.csv(
    variable_feature_table,
    file.path(
      result_table_dir,
      "SCISSORS_variable_features.csv"
    ),
    row.names = FALSE
  )

  # PCA elbow.
  p_elbow <- ElbowPlot(
    analysis_object,
    ndims = min(
      scissors_n_pcs,
      ncol(Embeddings(analysis_object[["pca"]]))
    )
  ) +
    ggtitle(paste0("SCISSORS pooled PCA: ", result_name))

  save_plot(
    p_elbow,
    file.path(
      result_plot_dir,
      "SCISSORS_PCA_elbow.png"
    ),
    width = 8,
    height = 6
  )

  # UMAP by subcluster.
  p_clusters <- DimPlot(
    analysis_object,
    reduction = "umap",
    group.by = "SCISSORS_subcluster",
    label = package_accepted,
    repel = TRUE
  ) +
    ggtitle(
      if (package_accepted) {
        paste0(
          "Accepted SCISSORS subclusters: ",
          result_name
        )
      } else {
        paste0(
          "No SCISSORS solution exceeded the cutoff: ",
          result_name
        )
      }
    )

  save_plot(
    p_clusters,
    file.path(
      result_umap_dir,
      "SCISSORS_UMAP_subclusters.png"
    ),
    width = 10,
    height = 8
  )

  # UMAPs by condition, sample, and biological replicate.
  metadata_umap_vars <- intersect(
    c(
      condition_var,
      sample_var,
      biological_replicate_var
    ),
    colnames(analysis_object@meta.data)
  )

  for (metadata_var in metadata_umap_vars) {
    if (metadata_var == condition_var) {
      analysis_object[[condition_var]] <- make_condition_factor(
        analysis_object[[condition_var, drop = TRUE]]
      )
    }

    p_metadata <- DimPlot(
      analysis_object,
      reduction = "umap",
      group.by = metadata_var
    ) +
      ggtitle(
        paste0(
          "SCISSORS UMAP by ",
          metadata_var,
          ": ",
          result_name
        )
      )

    if (metadata_var == condition_var) {
      p_metadata <- p_metadata + scale_colour_manual(
        values = condition_palette_for(
          analysis_object[[condition_var, drop = TRUE]]
        ),
        drop = FALSE
      )
    }

    save_plot(
      p_metadata,
      file.path(
        result_umap_dir,
        paste0(
          "SCISSORS_UMAP_by_",
          safe_filename(metadata_var),
          ".png"
        )
      ),
      width = 10,
      height = 8
    )
  }

  # QC UMAPs and violins.
  present_qc <- intersect(
    qc_features,
    colnames(analysis_object@meta.data)
  )

  if (length(present_qc) > 0) {
    p_qc <- FeaturePlot(
      analysis_object,
      reduction = "umap",
      features = present_qc,
      ncol = 2,
      order = TRUE
    )

    save_plot(
      p_qc,
      file.path(
        result_qc_dir,
        "SCISSORS_UMAP_QC_metadata.png"
      ),
      width = 12,
      height = 5 * ceiling(length(present_qc) / 2)
    )

    for (feature in present_qc) {
      p_violin <- VlnPlot(
        analysis_object,
        features = feature,
        group.by = "SCISSORS_subcluster",
        pt.size = 0
      ) +
        ggtitle(
          paste0(
            feature,
            " by SCISSORS subcluster"
          )
        )

      save_plot(
        p_violin,
        file.path(
          result_qc_dir,
          paste0(
            "SCISSORS_violin_",
            safe_filename(feature),
            ".png"
          )
        ),
        width = max(
          8,
          0.7 *
            length(unique(analysis_object$SCISSORS_subcluster)) +
            5
        ),
        height = 6
      )
    }
  }

  # Final silhouette outputs only exist for an accepted multi-cluster result.
  silhouette_cell_table <- data.frame()

  if (package_accepted) {
    silhouette_cell_table <- SCISSORS::ComputeSilhouetteScores(
      seurat.obj = analysis_object,
      dist.metric = "cosine",
      avg = FALSE
    )

    silhouette_cell_table$cell <- rownames(
      Embeddings(analysis_object[["pca"]])
    )

    silhouette_cell_table$SCISSORS_subcluster <- as.character(
      analysis_object$SCISSORS_subcluster[
        match(
          silhouette_cell_table$cell,
          colnames(analysis_object)
        )
      ]
    )

    silhouette_cell_table <- silhouette_cell_table[
      ,
      c(
        "cell",
        "SCISSORS_subcluster",
        "Cluster",
        "Score"
      ),
      drop = FALSE
    ]

    cluster_silhouette_table <- aggregate(
      Score ~ SCISSORS_subcluster,
      data = silhouette_cell_table,
      FUN = mean
    )
    colnames(cluster_silhouette_table)[2] <-
      "mean_silhouette"

    cluster_sizes_for_silhouette <- table(
      analysis_object$SCISSORS_subcluster
    )
    cluster_silhouette_table$n_cells <- as.integer(
      cluster_sizes_for_silhouette[
        cluster_silhouette_table$SCISSORS_subcluster
      ]
    )

    analysis_object$SCISSORS_silhouette <-
      silhouette_cell_table$Score[
        match(
          colnames(analysis_object),
          silhouette_cell_table$cell
        )
      ]

    write.csv(
      silhouette_cell_table,
      file.path(
        result_table_dir,
        "SCISSORS_cell_silhouette_scores.csv"
      ),
      row.names = FALSE
    )

    write.csv(
      cluster_silhouette_table,
      file.path(
        result_table_dir,
        "SCISSORS_cluster_silhouette_scores.csv"
      ),
      row.names = FALSE
    )

    p_silhouette <- ggplot(
      silhouette_cell_table,
      aes(
        x = sort_numeric_factor(SCISSORS_subcluster),
        y = Score,
        fill = sort_numeric_factor(SCISSORS_subcluster)
      )
    ) +
      geom_violin(scale = "width", trim = FALSE) +
      geom_boxplot(
        width = 0.12,
        outlier.shape = NA,
        alpha = 0.5
      ) +
      geom_hline(
        yintercept = 0,
        linetype = "dashed"
      ) +
      theme_bw() +
      theme(legend.position = "none") +
      labs(
        x = "SCISSORS subcluster",
        y = "Cell silhouette score",
        title = paste0(
          "SCISSORS silhouette distributions: ",
          result_name
        )
      )

    save_plot(
      p_silhouette,
      file.path(
        result_silhouette_dir,
        "SCISSORS_silhouette_violin.png"
      ),
      width = max(8, 0.7 * package_n_clusters + 5),
      height = 6
    )

    p_silhouette_umap <- FeaturePlot(
      analysis_object,
      reduction = "umap",
      features = "SCISSORS_silhouette",
      order = TRUE
    ) +
      ggtitle("Cell-level SCISSORS silhouette score")

    save_plot(
      p_silhouette_umap,
      file.path(
        result_silhouette_dir,
        "SCISSORS_silhouette_UMAP.png"
      ),
      width = 10,
      height = 8
    )
  }

  # Cluster sizes and QC table.
  cluster_size_table <- as.data.frame(
    table(
      SCISSORS_subcluster = as.character(
        analysis_object$SCISSORS_subcluster
      )
    ),
    stringsAsFactors = FALSE
  )
  colnames(cluster_size_table)[2] <- "n_cells"
  cluster_size_table$proportion_of_selected_cells <-
    cluster_size_table$n_cells / ncol(analysis_object)

  write.csv(
    cluster_size_table,
    file.path(
      result_table_dir,
      "SCISSORS_cluster_sizes.csv"
    ),
    row.names = FALSE
  )

  qc_summary <- make_qc_summary(analysis_object)

  if (nrow(qc_summary) > 0) {
    write.csv(
      qc_summary,
      file.path(
        result_table_dir,
        "SCISSORS_cluster_QC_summary.csv"
      ),
      row.names = FALSE
    )
  }

  # Composition tables and plots.
  composition_vars <- intersect(
    c(
      condition_var,
      sample_var,
      biological_replicate_var
    ),
    colnames(analysis_object@meta.data)
  )

  for (group_var in composition_vars) {
    composition_table <- make_composition_table(
      analysis_object,
      group_var
    )

    write.csv(
      composition_table,
      file.path(
        result_table_dir,
        paste0(
          "SCISSORS_cluster_composition_by_",
          safe_filename(group_var),
          ".csv"
        )
      ),
      row.names = FALSE
    )

    save_composition_plot(
      composition_table,
      group_var,
      file.path(
        result_composition_dir,
        paste0(
          "SCISSORS_cluster_composition_by_",
          safe_filename(group_var),
          ".png"
        )
      )
    )
  }

  # UMAP embedding and metadata table.
  embedding_table <- as.data.frame(
    Embeddings(analysis_object[["umap"]])
  )
  embedding_table <- embedding_table[
    colnames(analysis_object),
    ,
    drop = FALSE
  ]
  embedding_table$cell <- rownames(embedding_table)

  embedding_metadata <- intersect(
    c(
      "SCISSORS_subcluster",
      "SCISSORS_parent_broad_cluster",
      condition_var,
      sample_var,
      biological_replicate_var,
      present_qc,
      "SCISSORS_silhouette"
    ),
    colnames(analysis_object@meta.data)
  )

  embedding_table <- cbind(
    embedding_table,
    analysis_object@meta.data[
      embedding_table$cell,
      embedding_metadata,
      drop = FALSE
    ]
  )

  embedding_table <- embedding_table[
    ,
    c("cell", setdiff(colnames(embedding_table), "cell")),
    drop = FALSE
  ]

  write.csv(
    embedding_table,
    file.path(
      result_table_dir,
      "SCISSORS_UMAP_embeddings_and_metadata.csv"
    ),
    row.names = FALSE
  )

  # Optional marker analyses.
  if (package_accepted && isTRUE(run_find_all_markers)) {
    Idents(analysis_object) <- "SCISSORS_subcluster"

    markers <- FindAllMarkers(
      analysis_object,
      assay = "RNA",
      only.pos = TRUE,
      min.pct = marker_min_pct,
      logfc.threshold = marker_logfc_threshold,
      verbose = FALSE
    )

    if (nrow(markers) > 0) {
      markers$feature_id <- markers$gene
      markers$gene_symbol <- unname(
        get_gene_symbols(
          analysis_object,
          markers$feature_id
        )
      )

      write.csv(
        markers,
        file.path(
          result_marker_dir,
          "FindAllMarkers_SCISSORS.csv"
        ),
        row.names = FALSE
      )
    }
  }

  if (
    package_accepted &&
    isTRUE(run_scissors_specific_markers)
  ) {
    specific_marker_error <- NULL

    specific_markers <- tryCatch(
      FindSpecificMarkers_v5(
        seurat.object = analysis_object,
        assay.use = "RNA",
        slot.use = "data",
        ident.use = "SCISSORS_subcluster",
        de.method = "wilcox",
        perc.cutoff =
          specific_marker_percentile_cutoff,
        log2fc.cutoff =
          specific_marker_logfc_threshold,
        fdr.cutoff =
          specific_marker_fdr_cutoff,
        min.pct =
          specific_marker_min_pct
      ),
      error = function(e) {
        specific_marker_error <<- conditionMessage(e)
        data.frame()
      }
    )

    if (!is.null(specific_marker_error)) {
      writeLines(
        specific_marker_error,
        file.path(
          log_dir,
          paste0(
            "FindSpecificMarkers_error_",
            result_tag,
            ".txt"
          )
        )
      )
    }

    if (nrow(specific_markers) > 0) {
      specific_markers$feature_id <-
        specific_markers$gene
      specific_markers$gene_symbol <- unname(
        get_gene_symbols(
          analysis_object,
          specific_markers$feature_id
        )
      )

      write.csv(
        specific_markers,
        file.path(
          result_marker_dir,
          "SCISSORS_specific_markers.csv"
        ),
        row.names = FALSE
      )
    }
  }

  # Save augmented child object.
  analysis_object@misc$SCISSORS_analysis <- list(
    input_rds = input_rds,
    output_directory = out_dir,
    selected_broad_clusters =
      candidate_broad_clusters,
    merge_selected_clusters =
      merge_for_scissors,
    package_accepted_solution =
      package_accepted,
    package_n_clusters =
      package_n_clusters,
    n_HVG =
      scissors_n_hvg,
    n_PC =
      scissors_n_pcs,
    k_values =
      scissors_k_values,
    resolution_values =
      scissors_resolution_values,
    cutoff_score =
      scissors_cutoff_score,
    nn_metric =
      scissors_nn_metric,
    use_sct =
      scissors_use_sct,
    is_integrated =
      scissors_is_integrated,
    regress_mt =
      scissors_regress_mt,
    regress_cc =
      scissors_regress_cc,
    clustering_algorithm =
      1,
    clustering_algorithm_name =
      "Louvain",
    random_seed =
      random_seed,
    saved_grid_best_k =
      selected_row$k,
    saved_grid_best_resolution =
      selected_row$resolution,
    saved_grid_best_score =
      selected_row$mean_of_cluster_mean_silhouettes
  )

  child_object_file <- file.path(
    object_dir,
    paste0(
      "SCISSORS_",
      result_tag,
      "_subclustered.rds"
    )
  )

  saveRDS(
    analysis_object,
    child_object_file
  )

  # Attach accepted labels to a separate column in a parent copy.
  if (package_accepted) {
    parent_with_scissors@meta.data[
      colnames(analysis_object),
      parent_scissors_col
    ] <- paste0(
      result_tag,
      "_SCISSORS_",
      as.character(
        analysis_object$SCISSORS_subcluster
      )
    )
  }

  result_summary_rows[[result_name]] <- data.frame(
    result = result_name,
    selected_broad_clusters = if (merge_for_scissors) {
      paste(candidate_broad_clusters, collapse = ";")
    } else {
      sub("^cluster", "", result_name)
    },
    n_selected_cells = ncol(analysis_object),
    package_accepted_solution = package_accepted,
    package_n_clusters = package_n_clusters,
    saved_grid_best_k = selected_row$k,
    saved_grid_best_resolution =
      selected_row$resolution,
    saved_grid_best_score =
      selected_row$mean_of_cluster_mean_silhouettes,
    saved_grid_accepted_solution =
      grid_accepted,
    package_vs_grid_ARI =
      ari_to_grid,
    saved_child_object =
      child_object_file,
    stringsAsFactors = FALSE
  )
}


# COMBINED SUMMARY, PARENT COPY, PARAMETERS, AND LOGS

result_summary <- do.call(
  rbind,
  result_summary_rows
)

write.csv(
  result_summary,
  file.path(table_dir, "SCISSORS_result_summary.csv"),
  row.names = FALSE
)

if (isTRUE(save_parent_with_scissors_metadata)) {
  # Restore the definitive broad identities in the parent copy.
  parent_with_scissors$seurat_clusters <- sort_numeric_factor(
    parent_with_scissors[[final_broad_cluster_col, drop = TRUE]]
  )
  Idents(parent_with_scissors) <-
    final_broad_cluster_col

  parent_with_scissors@misc$SCISSORS_analysis <- list(
    input_rds = input_rds,
    output_directory = out_dir,
    selected_broad_clusters =
      candidate_broad_clusters,
    merge_selected_clusters =
      merge_for_scissors,
    SCISSORS_metadata_column =
      parent_scissors_col,
    definitive_broad_clusters_preserved =
      TRUE
  )

  saveRDS(
    parent_with_scissors,
    file.path(
      object_dir,
      "04_final_broad_clustered_with_SCISSORS_metadata.rds"
    )
  )
}

analysis_parameters <- data.frame(
  parameter = c(
    "input_rds",
    "output_directory",
    "candidate_broad_clusters",
    "merge_selected_clusters_requested",
    "merge_selected_clusters_effective",
    "final_broad_cluster_column",
    "parent_SCISSORS_metadata_column",
    "preprocessing",
    "SCISSORS_use_sct",
    "SCISSORS_is_integrated",
    "SCISSORS_n_HVG",
    "SCISSORS_n_PC",
    "SCISSORS_k_values",
    "SCISSORS_resolution_values",
    "SCISSORS_cutoff_score",
    "SCISSORS_nn_metric",
    "SCISSORS_algorithm",
    "SCISSORS_algorithm_name",
    "SCISSORS_regress_mt",
    "SCISSORS_regress_cc",
    "SCISSORS_use_parallel",
    "SCISSORS_n_cores",
    "save_full_parameter_grid",
    "save_grid_cell_assignments",
    "run_find_all_markers",
    "run_scissors_specific_markers",
    "random_seed",
    "SCISSORS_version",
    "Seurat_version"
  ),
  value = c(
    input_rds,
    out_dir,
    paste(candidate_broad_clusters, collapse = ","),
    as.character(merge_selected_clusters),
    as.character(merge_for_scissors),
    final_broad_cluster_col,
    parent_scissors_col,
    paste0(
      "Pooled LogNormalize; pooled VST HVGs; ",
      "pooled ScaleData; PCA"
    ),
    as.character(scissors_use_sct),
    as.character(scissors_is_integrated),
    as.character(scissors_n_hvg),
    as.character(scissors_n_pcs),
    paste(scissors_k_values, collapse = ","),
    paste(
      format(
        scissors_resolution_values,
        nsmall = 1
      ),
      collapse = ","
    ),
    as.character(scissors_cutoff_score),
    scissors_nn_metric,
    "1",
    "Louvain",
    as.character(scissors_regress_mt),
    as.character(scissors_regress_cc),
    as.character(scissors_use_parallel),
    as.character(scissors_n_cores),
    as.character(save_full_parameter_grid),
    as.character(save_grid_cell_assignments),
    as.character(run_find_all_markers),
    as.character(run_scissors_specific_markers),
    as.character(random_seed),
    as.character(
      utils::packageVersion("SCISSORS")
    ),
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
    "SCISSORS_analysis_parameters.csv"
  ),
  row.names = FALSE
)

capture.output(
  sessionInfo(),
  file = file.path(log_dir, "sessionInfo.txt")
)

writeLines(
  c(
    paste0("Input object: ", input_rds),
    paste0("Output directory: ", out_dir),
    paste0(
      "Selected broad cluster(s): ",
      paste(candidate_broad_clusters, collapse = ", ")
    ),
    paste0(
      "Merged before reclustering: ",
      merge_for_scissors
    ),
    paste0(
      "Selected cells: ",
      length(selected_cells)
    ),
    "",
    capture.output(
      print(
        result_summary,
        row.names = FALSE
      )
    )
  ),
  file.path(log_dir, "SCISSORS_run_summary.txt")
)

message("Done.")
message("SCISSORS analysis directory: ", out_dir)
message("Objects: ", object_dir)
message("Tables: ", table_dir)
message("Plots: ", plot_dir)
message("Logs: ", log_dir)
