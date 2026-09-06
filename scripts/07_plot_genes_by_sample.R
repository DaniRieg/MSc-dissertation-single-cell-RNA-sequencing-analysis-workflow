# GENE-EXPRESSION DOT PLOT BY SAMPLE
#
# Purpose:
#   Create one combined Seurat DotPlot containing the selected genes and all
#   samples.
#
# Input:
#   The joined 03b_normalized_scaled_PCA.rds object produced by
#   03_normalize_reduce_dimensions.R.
#
# Output:
#   One PNG beneath Seurat_Epcam_midprocessing/gene_dotplots_by_sample.
#
# Prerequisite:
#   03_normalize_reduce_dimensions.R must have completed successfully.
#
# Configuration:
#   The genes, plot filename, title, overwrite behaviour and appearance are in
#   config.yaml.
#
# This script does not rerun normalisation, HVG selection, scaling, PCA,
# neighbours, clustering or UMAP. It uses the normalised RNA data already
# stored in the input object.

suppressPackageStartupMessages({
  library(Seurat)
  library(ggplot2)
})

# CONFIGURATION

config <- yaml::read_yaml("config.yaml")
path_settings <- config$paths
project_paths <- lapply(
  path_settings[setdiff(names(path_settings), "io_root")],
  function(relative_path) file.path(path_settings$io_root, relative_path)
)
settings <- config$sample_dotplot

base_out_dir <- project_paths$midprocessing

input_rds <- file.path(
  base_out_dir,
  "normalization_dimenreduction",
  "objects",
  "03b_normalized_scaled_PCA.rds"
)

output_dir <- file.path(base_out_dir, "gene_dotplots_by_sample")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Change the filename in config.yaml for each distinct plot.
plot_filename <- settings$filename
plot_title <- settings$title

# false makes the script stop if plot_filename already exists.
overwrite_existing <- settings$overwrite_existing

genes_to_plot <- unlist(settings$genes, use.names = FALSE)

sample_var <- config$metadata_columns$sample
condition_var <- config$metadata_columns$condition

# These are the exact values used in the condition metadata.
# This is also the required TOP-to-BOTTOM condition order.
condition_order <- unlist(config$conditions$order, use.names = FALSE)

# Standard Seurat DotPlot behaviour:
# TRUE  = colour shows each gene's scaled average expression across samples.
# FALSE = colour shows unscaled log1p average expression.
scale_average_expression <- settings$scale_average_expression

# Dot appearance
dot_scale <- settings$dot_scale
plot_colours <- unlist(settings$colours, use.names = FALSE)

# HELPERS

get_gene_symbols <- function(object) {
  feature_ids <- rownames(object)
  symbols <- feature_ids
  annotations <- object@misc$gene_annotations

  if (is.null(annotations) || !"gene_symbol" %in% colnames(annotations)) {
    stop(
      "obs@misc$gene_annotations$gene_symbol is missing; ",
      "gene symbols cannot be matched safely."
    )
  }

  annotation_index <- match(feature_ids, rownames(annotations))
  annotated_symbols <- as.character(
    annotations[annotation_index, "gene_symbol"]
  )

  use_annotation <- !is.na(annotated_symbols) & annotated_symbols != ""
  symbols[use_annotation] <- annotated_symbols[use_annotation]
  names(symbols) <- feature_ids
  symbols
}

resolve_gene <- function(gene, feature_ids, gene_symbols) {
  hits <- which(
    tolower(feature_ids) == tolower(gene) |
      tolower(gene_symbols) == tolower(gene)
  )

  if (length(hits) == 0L) {
    return(NA_character_)
  }

  if (length(hits) > 1L) {
    warning(
      "Multiple features matched ", gene,
      "; using the first match: ", feature_ids[hits[1]],
      call. = FALSE
    )
  }

  feature_ids[hits[1]]
}

# LOAD OBJECT
message("Reading object: ", input_rds)
obs <- readRDS(input_rds)
DefaultAssay(obs) <- "RNA"

missing_metadata <- setdiff(
  c(sample_var, condition_var),
  colnames(obs@meta.data)
)

if (length(missing_metadata) > 0L) {
  stop(
    "Missing metadata column(s): ",
    paste(missing_metadata, collapse = ", "),
    "\nAvailable metadata columns: ",
    paste(colnames(obs@meta.data), collapse = ", ")
  )
}

# MATCH GENE SYMBOLS TO FEATURE IDS

feature_ids <- rownames(obs)
gene_symbols <- get_gene_symbols(obs)

matched_features <- vapply(
  genes_to_plot,
  resolve_gene,
  FUN.VALUE = character(1),
  feature_ids = feature_ids,
  gene_symbols = gene_symbols,
  USE.NAMES = TRUE
)

missing_genes <- names(matched_features)[is.na(matched_features)]

if (length(missing_genes) > 0L) {
  stop(
    "Requested gene(s) not found; no partial plot was made: ",
    paste(missing_genes, collapse = ", ")
  )
}

if (anyDuplicated(unname(matched_features))) {
  stop("Two requested gene symbols resolved to the same feature ID.")
}

# IMPORTANT: DotPlot treats a named feature vector as feature groups.
# Therefore, pass an explicitly UNNAMED vector of feature IDs.
feature_ids_for_plot <- unname(matched_features[genes_to_plot])

# Named lookup used only to relabel the x-axis after DotPlot is created.
gene_axis_labels <- setNames(genes_to_plot, feature_ids_for_plot)

message("Gene-to-feature matches:")
print(
  data.frame(
    gene_symbol = genes_to_plot,
    feature_id = feature_ids_for_plot,
    stringsAsFactors = FALSE
  ),
  row.names = FALSE
)

# BUILD THE SAMPLE ORDER

sample_raw <- obs[[sample_var, drop = TRUE]]
sample_values <- trimws(as.character(sample_raw))
condition_values <- trimws(as.character(obs[[condition_var, drop = TRUE]]))

if (
  anyNA(sample_values) || any(sample_values == "") ||
  anyNA(condition_values) || any(condition_values == "")
) {
  stop("Missing or blank sample/condition labels were found in the metadata.")
}

sample_condition_map <- unique(data.frame(
  sample = sample_values,
  condition = condition_values,
  stringsAsFactors = FALSE
))

# Each sample must belong to exactly one condition.
condition_counts_per_sample <- table(sample_condition_map$sample)
if (any(condition_counts_per_sample != 1L)) {
  bad_samples <- names(condition_counts_per_sample)[
    condition_counts_per_sample != 1L
  ]
  stop(
    "Sample(s) mapped to more than one condition: ",
    paste(bad_samples, collapse = ", ")
  )
}

unknown_conditions <- setdiff(
  unique(sample_condition_map$condition),
  condition_order
)

if (length(unknown_conditions) > 0L) {
  stop(
    "Condition value(s) absent from condition_order: ",
    paste(unknown_conditions, collapse = ", "),
    "\nObserved condition values: ",
    paste(sort(unique(sample_condition_map$condition)), collapse = ", ")
  )
}

# Preserve the object's existing sample order WITHIN each condition block.
existing_sample_order <- if (is.factor(sample_raw)) {
  levels(droplevels(sample_raw))
} else {
  unique(sample_values)
}

sample_condition_map$condition_rank <- match(
  sample_condition_map$condition,
  condition_order
)
sample_condition_map$sample_rank <- match(
  sample_condition_map$sample,
  existing_sample_order
)

sample_condition_map <- sample_condition_map[
  order(
    sample_condition_map$condition_rank,
    sample_condition_map$sample_rank
  ),
  ,
  drop = FALSE
]

# Explicit required order, read from TOP to BOTTOM.
sample_top_to_bottom <- sample_condition_map$sample

message(
  "Sample order, top to bottom:\n  ",
  paste(sample_top_to_bottom, collapse = "\n  ")
)

# ggplot draws the first y-axis factor level at the bottom.
# Reverse the top-to-bottom order when creating the factor.
obs$sample_dotplot <- factor(
  sample_values,
  levels = rev(sample_top_to_bottom)
)

if (anyNA(obs$sample_dotplot)) {
  bad_values <- unique(sample_values[is.na(obs$sample_dotplot)])
  stop(
    "Creating sample_dotplot introduced NA values for: ",
    paste(bad_values, collapse = ", ")
  )
}

# DotPlot first selects cells through the active identities, even when group.by
# is supplied. Giving it complete, non-missing identities avoids the earlier
# zero-row FetchData/data.features error.
Idents(obs) <- "sample_dotplot"

cells_for_dotplot <- unlist(
  CellsByIdentities(
    object = obs,
    cells = colnames(obs[["RNA"]]),
    idents = NULL
  ),
  use.names = FALSE
)

if (
  length(cells_for_dotplot) == 0L ||
  anyNA(cells_for_dotplot) ||
  !setequal(cells_for_dotplot, colnames(obs))
) {
  stop(
    "DotPlot cell selection is incomplete. Check active identities and ",
    "sample_dotplot metadata before plotting."
  )
}

# SEURAT DOTPLOT

p <- DotPlot(
  object = obs,
  features = feature_ids_for_plot,
  assay = "RNA",
  group.by = "sample_dotplot",
  cols = plot_colours,
  dot.scale = dot_scale,
  cluster.idents = FALSE,
  scale = scale_average_expression
) +
  # Display gene symbols rather than Ensembl feature IDs.
  scale_x_discrete(
    limits = feature_ids_for_plot,
    labels = unname(gene_axis_labels[feature_ids_for_plot]),
    drop = FALSE
  ) +
  # Enforce the requested top-to-bottom sample order.
  scale_y_discrete(
    limits = rev(sample_top_to_bottom),
    drop = FALSE
  ) +
  theme_bw() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5, face = "bold"),
    panel.grid.minor = element_blank()
  ) +
  labs(
    title = plot_title,
    x = "Gene",
    y = "Sample"
  )

# SAVE ONE PLOT

output_file <- file.path(output_dir, plot_filename)

if (file.exists(output_file) && !overwrite_existing) {
  stop(
    "Output already exists:\n", output_file,
    "\nChange sample_dotplot.filename or set sample_dotplot.overwrite_existing to true in config.yaml."
  )
}

ggsave(
  filename = output_file,
  plot = p,
  width = max(8, 0.9 * length(genes_to_plot) + 4),
  height = max(6, 0.42 * length(sample_top_to_bottom) + 2),
  dpi = 300,
  bg = "white",
  limitsize = FALSE
)

message("Done. Dot plot saved to: ", output_file)
