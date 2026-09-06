# EPCAM-POSITIVE EPITHELIAL ENRICHMENT
#
# Purpose:
#   Select cells with at least one raw RNA count for Epcam/EPCAM and save the
#   post-QC epithelial count object used in the downstream analysis.
#
# Input:
#   Seurat_QC/objects/02b_filtered_counts_post_zero_gene_filtering.rds, produced
#   by 01_quality_control.R.
#
# Output:
#   The Epcam-positive Seurat object, plots and summary tables beneath
#   Seurat_Epcam_subset in the configured results directory.
#
# Prerequisite:
#   01_quality_control.R must have completed successfully.
#
# Configuration:
#   The case-insensitive Epcam symbol and sample metadata field are in
#   config.yaml.
#
# Definition used here:
#   Epcam-positive = raw RNA counts for Epcam/EPCAM > 0.
#   This is deliberately a simple heuristic.

library(Seurat)
library(Matrix)
library(ggplot2)

# CONFIGURATION

config <- yaml::read_yaml("config.yaml")
path_settings <- config$paths
project_paths <- lapply(
  path_settings[setdiff(names(path_settings), "io_root")],
  function(relative_path) file.path(path_settings$io_root, relative_path)
)

input_rds <- file.path(
  project_paths$qc,
  "objects",
  "02b_filtered_counts_post_zero_gene_filtering.rds"
)

out_dir <- project_paths$epcam_subset

epcam_symbol <- config$epcam_filter$gene_symbol
sample_var <- config$metadata_columns$sample

plot_dir <- file.path(out_dir, "plots")
table_dir <- file.path(out_dir, "tables")
object_dir <- file.path(out_dir, "objects")
log_dir <- file.path(out_dir, "logs")

for (d in c(out_dir, plot_dir, table_dir, object_dir, log_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# LOAD POST-QC COUNT OBJECT

message("Reading post-QC count object: ", input_rds)
obs <- readRDS(input_rds)
DefaultAssay(obs) <- "RNA"

message(
  "Loaded ", format(ncol(obs), big.mark = ","), " cells and ",
  format(nrow(obs), big.mark = ","), " features."
)

# FIND EPCAM FEATURE(S)

gene_annotations <- obs@misc$gene_annotations

if (is.null(gene_annotations)) {
  stop("obs@misc$gene_annotations is missing. Cannot safely match Epcam gene symbol.")
}

if (!"gene_symbol" %in% colnames(gene_annotations)) {
  stop("gene_annotations does not contain a gene_symbol column.")
}

gene_symbols <- as.character(gene_annotations[rownames(obs), "gene_symbol"])
gene_symbols[is.na(gene_symbols) | gene_symbols == ""] <- rownames(obs)[is.na(gene_symbols) | gene_symbols == ""]

epcam_features <- rownames(obs)[
  tolower(gene_symbols) == epcam_symbol |
    tolower(rownames(obs)) == epcam_symbol
]

if (length(epcam_features) == 0) {
  stop(
    "Could not find an Epcam/EPCAM feature. Check gene symbols in obs@misc$gene_annotations."
  )
}

message("Matched Epcam feature(s): ", paste(epcam_features, collapse = ", "))

# CALCULATE RAW EPCAM COUNTS PER CELL

counts <- GetAssayData(obs, assay = "RNA", layer = "counts")

epcam_counts <- Matrix::colSums(counts[epcam_features, , drop = FALSE])

obs$Epcam_raw_counts <- as.numeric(epcam_counts[colnames(obs)])
obs$Epcam_positive <- obs$Epcam_raw_counts > 0

# DIAGNOSTIC TABLES

total_summary <- data.frame(
  metric = c(
    "input_cells_post_QC",
    "Epcam_positive_cells",
    "Epcam_negative_or_zero_cells",
    "percent_Epcam_positive",
    "input_features",
    "matched_Epcam_features"
  ),
  value = c(
    ncol(obs),
    sum(obs$Epcam_positive),
    sum(!obs$Epcam_positive),
    round(100 * mean(obs$Epcam_positive), 2),
    nrow(obs),
    paste(epcam_features, collapse = ";")
  ),
  stringsAsFactors = FALSE
)

write.csv(
  total_summary,
  file.path(table_dir, "Epcam_filter_total_summary.csv"),
  row.names = FALSE
)

capture.output(
  print(total_summary),
  file = file.path(log_dir, "Epcam_filter_summary.txt")
)

if (sample_var %in% colnames(obs[[]])) {
  sample_summary <- as.data.frame(
    table(
      sample = as.character(obs[[sample_var, drop = TRUE]]),
      Epcam_positive = obs$Epcam_positive
    ),
    stringsAsFactors = FALSE
  )

  colnames(sample_summary)[3] <- "cell_count"

  sample_wide <- reshape(
    sample_summary,
    idvar = "sample",
    timevar = "Epcam_positive",
    direction = "wide"
  )

  colnames(sample_wide) <- sub("cell_count.FALSE", "Epcam_negative_or_zero_cells", colnames(sample_wide))
  colnames(sample_wide) <- sub("cell_count.TRUE", "Epcam_positive_cells", colnames(sample_wide))

  if (!"Epcam_negative_or_zero_cells" %in% colnames(sample_wide)) {
    sample_wide$Epcam_negative_or_zero_cells <- 0L
  }

  if (!"Epcam_positive_cells" %in% colnames(sample_wide)) {
    sample_wide$Epcam_positive_cells <- 0L
  }

  sample_wide$total_cells <- sample_wide$Epcam_positive_cells + sample_wide$Epcam_negative_or_zero_cells
  sample_wide$percent_Epcam_positive <- round(
    100 * sample_wide$Epcam_positive_cells / sample_wide$total_cells,
    2
  )

  sample_wide <- sample_wide[
    ,
    c(
      "sample",
      "total_cells",
      "Epcam_positive_cells",
      "Epcam_negative_or_zero_cells",
      "percent_Epcam_positive"
    )
  ]

  write.csv(
    sample_wide,
    file.path(table_dir, "Epcam_filter_summary_by_sample.csv"),
    row.names = FALSE
  )

  p <- ggplot(sample_wide, aes(x = sample, y = percent_Epcam_positive)) +
    geom_col() +
    theme_bw() +
    theme(axis.text.x = element_text(angle = 45, hjust = 1)) +
    labs(
      x = "Sample",
      y = "% Epcam-positive cells",
      title = "Epcam-positive cells after QC"
    )

  ggsave(
    file.path(plot_dir, "percent_Epcam_positive_by_sample.png"),
    p,
    width = 8,
    height = 5,
    dpi = 300,
    bg = "white"
  )
}

# SUBSET TO EPCAM-POSITIVE CELLS

epcam_positive_cells <- colnames(obs)[obs$Epcam_positive]

if (length(epcam_positive_cells) == 0) {
  stop("No Epcam-positive cells found using raw counts > 0.")
}

obs_epcam <- subset(obs, cells = epcam_positive_cells)

# REMOVE GENES DETECTED IN ZERO RETAINED EPCAM-POSITIVE CELLS

counts_epcam <- GetAssayData(obs_epcam, assay = "RNA", layer = "counts")
gene_n_cells_detected <- Matrix::rowSums(counts_epcam > 0)
keep_genes <- names(gene_n_cells_detected)[gene_n_cells_detected > 0]

obs_epcam <- subset(obs_epcam, features = keep_genes)

if (!is.null(obs_epcam@misc$gene_annotations)) {
  obs_epcam@misc$gene_annotations <- obs_epcam@misc$gene_annotations[rownames(obs_epcam), , drop = FALSE]
}

# SAVE FINAL EPCAM-POSITIVE COUNT OBJECT

output_rds <- file.path(object_dir, "02c_Epcam_positive_counts_post_QC.rds")

message("Saving Epcam-positive count object: ", output_rds)
saveRDS(obs_epcam, output_rds)

capture.output(sessionInfo(), file = file.path(log_dir, "sessionInfo.txt"))

message("Done.")
message("Input cells: ", ncol(obs))
message("Epcam-positive cells retained: ", ncol(obs_epcam))
message("Output object: ", output_rds)
message("Tables: ", table_dir)
message("Plots: ", plot_dir)
