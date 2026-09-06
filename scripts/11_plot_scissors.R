# REPLICATE-RESOLVED SCISSORS DOT PLOTS
#
# Purpose:
#   Create replicate-resolved Seurat DotPlots from a completed SCISSORS child
#   object. Cells are grouped by SCISSORS subcluster and biological replicate.
#
# Input:
#   The accepted SCISSORS child object produced by 10_subcluster_scissors.R for the selected
#   parent broad cluster(s).
#
# Output:
#   One DotPlot per editable gene panel, the underlying expression tables,
#   parameters and session information.
#
# Prerequisite:
#   10_subcluster_scissors.R must have completed successfully and accepted a multi-cluster
#   solution.
#
# Configuration:
#   Parent and child cluster selection, gene panels and plot appearance are in
#   config.yaml.
#
# This script does not rerun normalisation, HVG selection, PCA, UMAP,
# clustering, silhouette optimisation or marker testing.
#
# Dot size:
#   percentage of cells in the group expressing the gene.
#
# Dot colour:
#   gene-wise scaled average expression by default. The underlying table also
#   contains the unscaled average expression reported by Seurat.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
  library(dplyr)
})

# CONFIGURATION

config <- yaml::read_yaml("config.yaml")
path_settings <- config$paths
project_paths <- lapply(
  path_settings[setdiff(names(path_settings), "io_root")],
  function(relative_path) file.path(path_settings$io_root, relative_path)
)
settings <- config$scissors_dotplots

# This controls the parent broad cluster(s) analysed by SCISSORS and therefore
# the "7" in:
#   SCISSORS/subclustering_cluster7
#
# Parent broad cluster analysed in the dissertation:
scissors_parent_clusters <- as.integer(unlist(config$scissors$candidate_broad_clusters, use.names = FALSE))

# A vector with multiple values assumes that those broad clusters were merged
# in the SCISSORS analysis, for example:
# scissors_parent_clusters <- c(1L, 7L)
#
# This would look for:
#   SCISSORS/subclustering_clusters1_7_merged/
#
# For separately analysed broad clusters, run this plotting script once per
# broad cluster using a single value above.

# Internal SCISSORS labels to include in the plots.
# NULL includes every accepted SCISSORS subcluster.
# Example: c("2") plots only SCISSORS subcluster 2 across biological replicates.
scissors_subclusters_to_plot <- settings$subclusters_to_plot

scissors_cluster_var <- "SCISSORS_subcluster"
biological_replicate_var <- config$metadata_columns$biological_replicate
condition_var <- config$metadata_columns$condition
sample_var <- config$metadata_columns$sample
assay_use <- settings$assay

condition_levels <- unlist(config$conditions$order, use.names = FALSE)

# All non-empty groups are retained by default.
min_cells_per_group_to_plot <- settings$min_cells_per_group

# Groups below this value remain in the plot but receive a dagger in the label.
low_cell_warning_threshold <- settings$low_cell_warning_threshold

include_condition_in_group_label <- settings$include_condition_in_group_label

# TRUE gives the usual Seurat DotPlot colour scale: each gene is scaled across
# the displayed groups. FALSE shows unscaled average expression by colour.
scale_average_expression <- settings$scale_average_expression

dot_scale <- settings$dot_scale

# Edit or add panels in config.yaml. Gene symbols are resolved to the Ensembl
# feature IDs used as row names in the RNA assay.
gene_panels <- lapply(settings$gene_panels, unlist, use.names = FALSE)


# DYNAMIC INPUT AND OUTPUT PATHS

scissors_parent_clusters <- sort(
  unique(as.integer(scissors_parent_clusters))
)

if (
  length(scissors_parent_clusters) == 0L ||
  anyNA(scissors_parent_clusters) ||
  any(scissors_parent_clusters < 0L)
) {
  stop("scissors_parent_clusters must contain non-negative integers.")
}

cluster_text <- paste(scissors_parent_clusters, collapse = "_")

if (length(scissors_parent_clusters) == 1L) {
  analysis_folder <- paste0(
    "subclustering_cluster",
    cluster_text
  )
  result_tag <- paste0(
    "cluster",
    cluster_text
  )
} else {
  analysis_folder <- paste0(
    "subclustering_clusters",
    cluster_text,
    "_merged"
  )
  result_tag <- paste0(
    "clusters",
    cluster_text,
    "_merged"
  )
}

scissors_analysis_dir <- file.path(
  project_paths$scissors,
  analysis_folder
)

input_rds <- file.path(
  scissors_analysis_dir,
  "objects",
  paste0(
    "SCISSORS_",
    result_tag,
    "_subclustered.rds"
  )
)

plot_out_dir <- file.path(
  scissors_analysis_dir,
  "plots",
  "cluster_by_biological_replicate_DotPlots"
)


log_out_dir <- file.path(
  scissors_analysis_dir,
  "logs",
  "cluster_by_biological_replicate_DotPlots"
)

if (!dir.exists(scissors_analysis_dir)) {
  stop(
    "SCISSORS analysis directory does not exist: ",
    scissors_analysis_dir
  )
}

for (d in c(plot_out_dir, log_out_dir)) {
  dir.create(
    d,
    recursive = TRUE,
    showWarnings = FALSE
  )
}


# HELPERS

save_plot <- function(
    plot_object,
    filename,
    width = 10,
    height = 8
) {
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

get_gene_symbols <- function(object) {
  feature_ids <- rownames(object)
  gene_symbols <- feature_ids

  annotations <- object@misc$gene_annotations

  if (
    !is.null(annotations) &&
    "gene_symbol" %in% colnames(annotations)
  ) {
    idx <- match(feature_ids, rownames(annotations))
    symbols_from_annotations <- as.character(
      annotations[idx, "gene_symbol"]
    )

    valid <- !is.na(symbols_from_annotations) &
      symbols_from_annotations != ""

    gene_symbols[valid] <-
      symbols_from_annotations[valid]
  }

  names(gene_symbols) <- feature_ids
  gene_symbols
}

resolve_gene_panel <- function(
    object,
    requested_genes,
    panel_name
) {
  requested_genes <- unique(
    trimws(as.character(requested_genes))
  )
  requested_genes <- requested_genes[
    !is.na(requested_genes) &
      requested_genes != ""
  ]

  feature_ids <- rownames(object)
  gene_symbols <- get_gene_symbols(object)

  feature_lookup <- split(
    feature_ids,
    tolower(feature_ids)
  )

  symbol_lookup <- split(
    feature_ids,
    tolower(gene_symbols)
  )

  rows <- lapply(
    requested_genes,
    function(requested_gene) {
      key <- tolower(requested_gene)

      matches <- unique(
        c(
          feature_lookup[[key]],
          symbol_lookup[[key]]
        )
      )

      matches <- matches[
        !is.na(matches) &
          matches %in% feature_ids
      ]

      selected_feature <- if (length(matches) > 0L) {
        matches[1L]
      } else {
        NA_character_
      }

      data.frame(
        panel = panel_name,
        requested_gene = requested_gene,
        matched = !is.na(selected_feature),
        selected_feature_id = selected_feature,
        matched_gene_symbol = if (!is.na(selected_feature)) {
          unname(gene_symbols[selected_feature])
        } else {
          NA_character_
        },
        n_matching_features = length(matches),
        all_matching_feature_ids = if (length(matches) > 0L) {
          paste(matches, collapse = ";")
        } else {
          NA_character_
        },
        stringsAsFactors = FALSE
      )
    }
  )

  do.call(rbind, rows)
}

make_condition_factor <- function(x) {
  x <- as.character(x)

  observed <- unique(
    x[
      !is.na(x) &
        x != ""
    ]
  )

  levels_use <- c(
    condition_levels[
      condition_levels %in% observed
    ],
    setdiff(observed, condition_levels)
  )

  factor(x, levels = levels_use)
}

numeric_order_key <- function(x) {
  x <- as.character(x)

  numeric_value <- suppressWarnings(
    as.numeric(x)
  )

  data.frame(
    numeric_missing = is.na(numeric_value),
    numeric_value = numeric_value,
    text_value = x,
    stringsAsFactors = FALSE
  )
}

make_group_label <- function(
    scissors_subcluster,
    biological_replicate,
    condition,
    n_cells,
    low_cell_count
) {
  label <- paste0(
    "SC",
    scissors_subcluster,
    " | mouse ",
    biological_replicate
  )

  if (
    isTRUE(include_condition_in_group_label) &&
    !is.na(condition) &&
    condition != "" &&
    condition != "not_available"
  ) {
    label <- paste0(
      label,
      " | ",
      condition
    )
  }

  label <- paste0(
    label,
    " (n=",
    n_cells,
    ")"
  )

  if (isTRUE(low_cell_count)) {
    label <- paste0(label, " \u2020")
  }

  label
}

make_dotplot <- function(
    object,
    panel_match_table,
    panel_name,
    group_counts,
    group_var
) {
  matched <- panel_match_table[
    panel_match_table$matched &
      !is.na(panel_match_table$selected_feature_id),
    ,
    drop = FALSE
  ]

  if (nrow(matched) == 0L) {
    warning(
      "No requested genes were found for panel: ",
      panel_name
    )
    return(invisible(NULL))
  }

  # Retain the first requested label when two requested entries resolve to the
  # same assay feature.
  matched <- matched[
    !duplicated(matched$selected_feature_id),
    ,
    drop = FALSE
  ]

  feature_ids <- matched$selected_feature_id

  feature_label_map <- setNames(
    matched$matched_gene_symbol,
    matched$selected_feature_id
  )

  group_label_map <- setNames(
    group_counts$plot_label,
    group_counts$group_id
  )

  n_groups <- nrow(group_counts)

  # Seurat warns that gene-wise scaling can be misleading with very few groups.
  scale_use <- isTRUE(scale_average_expression) &&
    n_groups >= 3L

  colour_description <- if (scale_use) {
    "gene-wise scaled average expression"
  } else {
    "unscaled average normalized expression"
  }

  subtitle_text <- paste0(
    "Dot size = % expressing; colour = ",
    colour_description,
    ". \u2020 denotes n < ",
    low_cell_warning_threshold,
    "."
  )

  p <- DotPlot(
    object = object,
    features = feature_ids,
    assay = assay_use,
    group.by = group_var,
    scale = scale_use,
    dot.scale = dot_scale,
    dot.min = 0,
    cols = c("grey90", "#2166AC")
  ) +
    scale_x_discrete(
      labels = feature_label_map
    ) +
    scale_y_discrete(
      labels = group_label_map,
      drop = FALSE
    ) +
    RotatedAxis() +
    labs(
      x = NULL,
      y = "SCISSORS subcluster | biological replicate",
      title = paste0(
        gsub("_", " ", panel_name),
        " by SCISSORS subcluster and biological replicate"
      ),
      subtitle = subtitle_text,
      colour = if (scale_use) {
        "Scaled average\nexpression"
      } else {
        "Average\nexpression"
      },
      size = "% expressing"
    ) +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        vjust = 1
      ),
      axis.text.y = element_text(size = 8),
      plot.title = element_text(face = "bold"),
      plot.subtitle = element_text(size = 9),
      plot.margin = margin(
        t = 10,
        r = 15,
        b = 10,
        l = 10
      )
    )

  plot_width <- max(
    11,
    0.65 * length(feature_ids) + 6
  )

  plot_height <- max(
    7,
    0.34 * n_groups + 3.5
  )

  plot_file <- file.path(
    plot_out_dir,
    paste0(
      "DotPlot_",
      safe_filename(panel_name),
      "_by_SCISSORS_cluster_biological_replicate.png"
    )
  )

  save_plot(
    p,
    plot_file,
    width = plot_width,
    height = plot_height
  )

  # Save exactly the numerical values used by Seurat for this DotPlot.
  dot_data <- p$data

  dot_data$feature_id <- as.character(
    dot_data$features.plot
  )

  dot_data$gene_symbol <- unname(
    feature_label_map[
      dot_data$feature_id
    ]
  )

  dot_data$group_id <- as.character(
    dot_data$id
  )

  dot_data$group_label <- unname(
    group_label_map[
      dot_data$group_id
    ]
  )

  dot_data <- left_join(
    dot_data,
    group_counts[
      ,
      c(
        "group_id",
        "scissors_subcluster",
        "biological_replicate",
        "condition",
        "n_cells",
        "n_samples",
        "samples",
        "low_cell_count"
      ),
      drop = FALSE
    ],
    by = "group_id"
  )

  preferred_columns <- c(
    "panel",
    "gene_symbol",
    "feature_id",
    "group_label",
    "group_id",
    "scissors_subcluster",
    "biological_replicate",
    "condition",
    "n_cells",
    "n_samples",
    "samples",
    "low_cell_count",
    "pct.exp",
    "avg.exp",
    "avg.exp.scaled"
  )

  dot_data$panel <- panel_name

  preferred_columns <- intersect(
    preferred_columns,
    colnames(dot_data)
  )

  dot_data <- dot_data[
    ,
    c(
      preferred_columns,
      setdiff(
        colnames(dot_data),
        preferred_columns
      )
    ),
    drop = FALSE
  ]


  invisible(
    list(
      plot = p,
      data = dot_data,
      plot_file = plot_file
    )
  )
}


# LOAD AND VALIDATE THE SCISSORS CHILD OBJECT

if (!file.exists(input_rds)) {
  stop(
    "Could not find the expected SCISSORS child object: ",
    input_rds
  )
}

message("Reading SCISSORS child object: ", input_rds)

obs <- readRDS(input_rds)
DefaultAssay(obs) <- assay_use

required_metadata <- c(
  scissors_cluster_var,
  biological_replicate_var
)

missing_metadata <- setdiff(
  required_metadata,
  colnames(obs@meta.data)
)

if (length(missing_metadata) > 0L) {
  stop(
    "The SCISSORS object is missing required metadata: ",
    paste(missing_metadata, collapse = ", ")
  )
}

if (!assay_use %in% Assays(obs)) {
  stop(
    "Assay not found in the SCISSORS object: ",
    assay_use
  )
}

data_layers <- Layers(
  obs[[assay_use]],
  search = "^data"
)

if (length(data_layers) == 0L) {
  stop(
    "No normalized RNA data layer was found. ",
    "This script expects the completed SCISSORS child object."
  )
}

if (length(data_layers) > 1L) {
  stop(
    "More than one normalized data layer was found: ",
    paste(data_layers, collapse = ", "),
    ". The completed pooled SCISSORS child object should contain joined data."
  )
}

available_subclusters <- unique(
  as.character(
    obs[[scissors_cluster_var, drop = TRUE]]
  )
)

available_subclusters <- available_subclusters[
  !is.na(available_subclusters) &
    available_subclusters != ""
]

if (
  length(available_subclusters) == 1L &&
  available_subclusters == "no_accepted_solution"
) {
  stop(
    "This object contains no accepted SCISSORS solution."
  )
}

available_key <- numeric_order_key(
  available_subclusters
)

available_subclusters <- available_subclusters[
  order(
    available_key$numeric_missing,
    available_key$numeric_value,
    available_key$text_value
  )
]

if (is.null(scissors_subclusters_to_plot)) {
  selected_subclusters <- available_subclusters
} else {
  selected_subclusters <- unique(
    as.character(scissors_subclusters_to_plot)
  )

  missing_subclusters <- setdiff(
    selected_subclusters,
    available_subclusters
  )

  if (length(missing_subclusters) > 0L) {
    stop(
      "Requested SCISSORS subcluster(s) not found: ",
      paste(missing_subclusters, collapse = ", "),
      ". Available labels: ",
      paste(available_subclusters, collapse = ", ")
    )
  }
}

selected_cells <- colnames(obs)[
  as.character(
    obs[[scissors_cluster_var, drop = TRUE]]
  ) %in% selected_subclusters
]

obs_plot <- subset(
  obs,
  cells = selected_cells
)

message(
  "Selected ",
  format(ncol(obs_plot), big.mark = ","),
  " cells from SCISSORS subcluster(s): ",
  paste(selected_subclusters, collapse = ", ")
)


# CONSTRUCT SCISSORS-SUBCLUSTER x BIOLOGICAL-REPLICATE GROUPS

metadata <- obs_plot@meta.data
metadata$cell <- rownames(metadata)

metadata$scissors_subcluster <- as.character(
  metadata[[scissors_cluster_var]]
)

metadata$biological_replicate <- as.character(
  metadata[[biological_replicate_var]]
)

metadata$condition <- if (
  condition_var %in% colnames(metadata)
) {
  as.character(metadata[[condition_var]])
} else {
  "not_available"
}

metadata$sample <- if (
  sample_var %in% colnames(metadata)
) {
  as.character(metadata[[sample_var]])
} else {
  NA_character_
}

missing_replicate <- is.na(
  metadata$biological_replicate
) |
  metadata$biological_replicate == ""

if (any(missing_replicate)) {
  warning(
    sum(missing_replicate),
    " selected cells have no biological-replicate label and will be omitted."
  )

  metadata <- metadata[
    !missing_replicate,
    ,
    drop = FALSE
  ]
}

if (nrow(metadata) == 0L) {
  stop(
    "No selected cells have a biological-replicate label."
  )
}

group_counts <- metadata %>%
  group_by(
    scissors_subcluster,
    biological_replicate,
    condition
  ) %>%
  summarise(
    n_cells = n(),
    n_samples = n_distinct(
      sample[
        !is.na(sample) &
          sample != ""
      ]
    ),
    samples = paste(
      sort(
        unique(
          sample[
            !is.na(sample) &
              sample != ""
          ]
        )
      ),
      collapse = ";"
    ),
    .groups = "drop"
  ) %>%
  as.data.frame()

group_counts$group_id <- paste(
  group_counts$scissors_subcluster,
  group_counts$biological_replicate,
  group_counts$condition,
  sep = "__"
)

group_counts$low_cell_count <-
  group_counts$n_cells <
  low_cell_warning_threshold

group_counts$included_in_plot <-
  group_counts$n_cells >=
  min_cells_per_group_to_plot

cluster_key <- numeric_order_key(
  group_counts$scissors_subcluster
)

replicate_key <- numeric_order_key(
  group_counts$biological_replicate
)

condition_factor <- make_condition_factor(
  group_counts$condition
)

group_order <- order(
  cluster_key$numeric_missing,
  cluster_key$numeric_value,
  cluster_key$text_value,
  condition_factor,
  replicate_key$numeric_missing,
  replicate_key$numeric_value,
  replicate_key$text_value
)

group_counts <- group_counts[
  group_order,
  ,
  drop = FALSE
]

group_counts$plot_label <- mapply(
  make_group_label,
  scissors_subcluster =
    group_counts$scissors_subcluster,
  biological_replicate =
    group_counts$biological_replicate,
  condition =
    group_counts$condition,
  n_cells =
    group_counts$n_cells,
  low_cell_count =
    group_counts$low_cell_count,
  USE.NAMES = FALSE
)

metadata$group_id <- paste(
  metadata$scissors_subcluster,
  metadata$biological_replicate,
  metadata$condition,
  sep = "__"
)

plotted_group_counts <- group_counts[
  group_counts$included_in_plot,
  ,
  drop = FALSE
]

if (nrow(plotted_group_counts) == 0L) {
  stop(
    "No group contains at least ",
    min_cells_per_group_to_plot,
    " cells."
  )
}

cells_to_plot <- metadata$cell[
  metadata$group_id %in%
    plotted_group_counts$group_id
]

obs_plot <- subset(
  obs_plot,
  cells = cells_to_plot
)

metadata <- metadata[
  colnames(obs_plot),
  ,
  drop = FALSE
]

# Reverse the factor levels so the numerically first SCISSORS cluster appears
# at the top of the DotPlot rather than at the bottom.
obs_plot$SCISSORS_cluster_biological_replicate <- factor(
  metadata$group_id,
  levels = rev(plotted_group_counts$group_id)
)

group_var <- "SCISSORS_cluster_biological_replicate"

message(
  "Plotting ",
  nrow(plotted_group_counts),
  " subcluster-replicate groups."
)

if (any(plotted_group_counts$low_cell_count)) {
  message(
    sum(plotted_group_counts$low_cell_count),
    " plotted group(s) have fewer than ",
    low_cell_warning_threshold,
    " cells and are marked with a dagger."
  )
}


# RESOLVE REQUESTED GENES

gene_match_tables <- lapply(
  names(gene_panels),
  function(panel_name) {
    resolve_gene_panel(
      object = obs_plot,
      requested_genes = gene_panels[[panel_name]],
      panel_name = panel_name
    )
  }
)

gene_match_table <- do.call(
  rbind,
  gene_match_tables
)


unmatched <- gene_match_table[
  !gene_match_table$matched,
  ,
  drop = FALSE
]

if (nrow(unmatched) > 0L) {
  warning(
    "The following requested genes were not found and will be omitted: ",
    paste(
      paste0(
        unmatched$panel,
        ":",
        unmatched$requested_gene
      ),
      collapse = ", "
    )
  )
}


# GENERATE DOTPLOTS

plot_results <- list()

for (panel_name in names(gene_panels)) {
  message("Generating DotPlot for panel: ", panel_name)

  panel_match_table <- gene_match_table[
    gene_match_table$panel == panel_name,
    ,
    drop = FALSE
  ]

  plot_results[[panel_name]] <- make_dotplot(
    object = obs_plot,
    panel_match_table = panel_match_table,
    panel_name = panel_name,
    group_counts = plotted_group_counts,
    group_var = group_var
  )
}


# PARAMETERS AND SESSION INFORMATION

capture.output(
  sessionInfo(),
  file = file.path(
    log_out_dir,
    "sessionInfo.txt"
  )
)

message("Done.")
message("Input SCISSORS object: ", input_rds)
message("DotPlots: ", plot_out_dir)
message("Logs: ", log_out_dir)
