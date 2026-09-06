# INDIVIDUAL GENE-EXPRESSION UMAPS
#
# Purpose:
#   Plot the selected genes on the unintegrated UMAP used for the resolution
#   comparison.
#
# Input:
#   - The joined 03b_normalized_scaled_PCA.rds object produced by
#     03_normalize_reduce_dimensions.R.
#   - The UMAP embedding table produced by 05_optimize_resolution.R.
#
# Output:
#   One PNG per available gene beneath
#   Seurat_Epcam_midprocessing/gene_expression_umaps.
#
# Prerequisite:
#   03_normalize_reduce_dimensions.R and 05_optimize_resolution.R must have
#   completed successfully.
#
# Configuration:
#   The genes to plot are in config.yaml.
#
# No normalisation, HVG selection, PCA, neighbours, clustering or UMAP is run.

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

input_rds <- file.path(
  project_paths$midprocessing,
  "normalization_dimenreduction",
  "objects",
  "03b_normalized_scaled_PCA.rds"
)

umap_csv <- file.path(
  project_paths$clustering,
  "tables",
  "UMAP_unintegrated_embeddings_with_resolution_clusters.csv"
)

out_dir <- file.path(
  project_paths$midprocessing,
  "gene_expression_umaps"
)

genes_to_plot <- unlist(config$marker_umaps$genes, use.names = FALSE)

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# LOAD NORMALISED OBJECT

obs <- readRDS(input_rds)
DefaultAssay(obs) <- "RNA"

# REATTACH THE EXISTING UMAP COORDINATES

umap_table <- read.csv(
  umap_csv,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

umap_columns <- c("UMAPunint_1", "UMAPunint_2")

missing_columns <- setdiff(
  c("cell", umap_columns),
  colnames(umap_table)
)

if (length(missing_columns) > 0) {
  stop(
    "Missing column(s) in UMAP table: ",
    paste(missing_columns, collapse = ", ")
  )
}

cell_match <- match(colnames(obs), umap_table$cell)

if (anyNA(cell_match)) {
  stop(
    sum(is.na(cell_match)),
    " cells in the Seurat object are absent from the UMAP table."
  )
}

umap_embeddings <- as.matrix(
  umap_table[cell_match, umap_columns, drop = FALSE]
)

storage.mode(umap_embeddings) <- "double"
rownames(umap_embeddings) <- colnames(obs)
colnames(umap_embeddings) <- umap_columns

obs[["umap.unintegrated"]] <- CreateDimReducObject(
  embeddings = umap_embeddings,
  key = "UMAPunint_",
  assay = "RNA"
)

# MATCH REQUESTED GENE SYMBOLS TO FEATURE IDS

feature_ids <- rownames(obs)
gene_symbols <- feature_ids

annotations <- obs@misc$gene_annotations

if (
  !is.null(annotations) &&
  "gene_symbol" %in% colnames(annotations)
) {
  annotation_match <- match(feature_ids, rownames(annotations))
  annotated_symbols <- as.character(
    annotations[annotation_match, "gene_symbol"]
  )

  use_annotation <- !is.na(annotated_symbols) &
    annotated_symbols != ""

  gene_symbols[use_annotation] <- annotated_symbols[use_annotation]
}

resolve_gene <- function(gene) {
  matches <- which(
    tolower(feature_ids) == tolower(gene) |
      tolower(gene_symbols) == tolower(gene)
  )

  if (length(matches) == 0) {
    return(NA_character_)
  }

  if (length(matches) > 1) {
    warning(
      "Multiple features matched ", gene,
      "; using ", feature_ids[matches[1]],
      call. = FALSE
    )
  }

  feature_ids[matches[1]]
}

safe_filename <- function(x) {
  x <- gsub("[^A-Za-z0-9]+", "_", x)
  x <- gsub("_+", "_", x)
  gsub("^_|_$", "", x)
}

# MAKE ONE UMAP PER GENE

for (gene in genes_to_plot) {

  feature_id <- resolve_gene(gene)

  if (is.na(feature_id)) {
    warning("Gene not found and skipped: ", gene, call. = FALSE)
    next
  }

  message("Plotting ", gene, " using feature ", feature_id)

  #the max_cutoff setting prevents a very small number of highly expressing cells
  #from washing out the rest of the plot
  p <- FeaturePlot(
    obs,
    features = feature_id,
    reduction = "umap.unintegrated",
    order = TRUE,
    pt.size = 0.1,
    min.cutoff = 0,
    max.cutoff = "q99",
    cols = c("grey92", "#D00070"),
    combine = FALSE
  )[[1]] +
    ggtitle(paste0(gene, " expression")) +
    labs(colour = "Log-normalized\nexpression") +
    theme(
      plot.title = element_text(
        hjust = 0.5,
        face = "bold"
      )
    )

  ggsave(
    filename = file.path(
      out_dir,
      paste0(
        "UMAP_",
        safe_filename(gene),
        "_expression.png"
      )
    ),
    plot = p,
    width = 8,
    height = 6,
    dpi = 300,
    bg = "white"
  )
}

message("Done. Plots saved in: ", out_dir)
