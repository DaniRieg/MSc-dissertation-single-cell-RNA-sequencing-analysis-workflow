# QUALITY CONTROL AND FILTERING
#
# Purpose:
#   Read the combined unfiltered Parse Biosciences DGE matrix, attach the sample
#   and experimental metadata, and apply the quality-control workflow used in
#   the dissertation.
#
# Input:
#   - The combined Trailmaker DGE_unfiltered directory.
#   - The restricted sample metadata CSV configured in config.yaml.
#
# Output:
#   Filtered Seurat count objects, diagnostic plots and QC tables beneath
#   Seurat_QC in the configured results directory.
#
# Prerequisite:
#   The Trailmaker raw-read processing must already be complete.
#
# Configuration:
#   QC thresholds and DoubletFinder settings are in config.yaml.
#
# The filters are applied in this order:
#   1. sample-specific transcript-count cutoff from barcodeRanks();
#   2. mitochondrial-percentage cutoff;
#   3. sample-wise gene-count versus transcript-count spline filter;
#   4. sample-wise DoubletFinder singlet call;
#   5. zero-count gene removal.

library(Seurat)
library(dplyr)
library(ggplot2)
library(Matrix)
library(DropletUtils)
library(S4Vectors)
library(DoubletFinder)

# CONFIGURATION

config <- yaml::read_yaml("config.yaml")
path_settings <- config$paths
project_paths <- lapply(
  path_settings[setdiff(names(path_settings), "io_root")],
  function(relative_path) file.path(path_settings$io_root, relative_path)
)
settings <- config$quality_control

combined_sample_dir <- project_paths$raw_dge
design_file <- project_paths$sample_metadata
out_dir <- project_paths$qc
project_name <- config$project$name

max_percent_mito <- settings$max_percent_mito
gene_tx_prediction_interval <- settings$gene_tx_prediction_interval
gene_tx_spline_df <- settings$gene_tx_spline_df
plot_cells_per_sample <- settings$plot_cells_per_sample
normalization_scale_factor <- settings$normalization_scale_factor

expected_doublet_rate <- settings$expected_doublet_rate
doubletfinder_pN <- settings$doubletfinder_pN
doubletfinder_pcs <- as.integer(unlist(settings$doubletfinder_pcs, use.names = FALSE))
doubletfinder_min_cells <- settings$doubletfinder_min_cells
doubletfinder_cluster_resolution <- settings$doubletfinder_cluster_resolution
doubletfinder_nfeatures <- settings$doubletfinder_nfeatures
remove_doublets <- settings$remove_doublets

set.seed(config$project$random_seed)

plot_dir <- file.path(out_dir, "plots")
table_dir <- file.path(out_dir, "tables")
object_dir <- file.path(out_dir, "objects")
barcode_plot_dir <- file.path(plot_dir, "barcode_ranks")
gene_tx_plot_dir <- file.path(plot_dir, "gene_transcript_filter")

for (d in c(out_dir, plot_dir, table_dir, object_dir, barcode_plot_dir, gene_tx_plot_dir)) {
  dir.create(d, recursive = TRUE, showWarnings = FALSE)
}

# HELPER FUNCTIONS

first_non_na <- function(x) {
  x <- x[!is.na(x)]
  if (length(x) == 0) return(NA)
  x[1]
}

find_first_column <- function(df, candidates) {
  hits <- candidates[candidates %in% colnames(df)]
  if (length(hits) == 0) return(NA_character_)
  hits[1]
}

safe_filename <- function(x) {
  gsub("[^A-Za-z0-9_]+", "_", x)
}

sample_counts <- function(stage_name, sample_values, sample_levels) {
  counts <- as.integer(table(factor(as.character(sample_values), levels = sample_levels)))
  out <- data.frame(
    stage = stage_name,
    total_barcodes_cells = sum(counts),
    check.names = FALSE
  )
  for (i in seq_along(sample_levels)) out[[sample_levels[i]]] <- counts[i]
  out
}

add_parse_barcode_metadata <- function(cell_meta) {
  parsed <- strcapture(
    pattern = "^(\\d+)_(\\d+)_(\\d+)__s(\\d+)$",
    x = as.character(cell_meta$bc_wells),
    proto = data.frame(
      round1_well = integer(),
      round2_well = integer(),
      round3_well = integer(),
      sequencing_library_number = integer()
    )
  )

  cell_meta$round1_well <- parsed$round1_well
  cell_meta$round2_well <- parsed$round2_well
  cell_meta$round3_well <- parsed$round3_well
  cell_meta$sequencing_library_number <- parsed$sequencing_library_number
  cell_meta$sequencing_library <- ifelse(
    is.na(parsed$sequencing_library_number),
    NA_character_,
    paste0("s", parsed$sequencing_library_number)
  )

  for (well_col in c("round1_well", "round2_well", "round3_well")) {
    prefix <- sub("_well$", "", well_col)
    cell_meta[[paste0(prefix, "_well_row")]] <- sub("[0-9]+$", "", as.character(cell_meta[[well_col]]))
    cell_meta[[paste0(prefix, "_well_column")]] <- as.integer(sub("^[A-Za-z]+", "", as.character(cell_meta[[well_col]])))
  }

  cell_meta
}

make_barcode_rank_plot <- function(br, sample_name, knee, inflection, output_file) {
  plot_df <- as.data.frame(br)

  closest_row <- function(threshold) {
    if (is.na(threshold)) return(NULL)
    plot_df[which.min(abs(plot_df$total - threshold)), , drop = FALSE]
  }

  knee_point <- closest_row(knee)
  inflection_point <- closest_row(inflection)

  markers <- rbind(
    if (!is.null(knee_point)) data.frame(label = "knee", knee_point),
    if (!is.null(inflection_point)) data.frame(label = "inflection", inflection_point)
  )

  p <- ggplot(plot_df, aes(x = rank, y = total)) +
    geom_point(size = 0.25, alpha = 0.5) +
    scale_x_log10() +
    scale_y_log10() +
    theme_bw() +
    labs(
      title = paste0("Barcode rank plot: ", sample_name),
      x = "barcode rank",
      y = "transcript / UMI count"
    )

  if (nrow(markers) > 0) {
    p <- p +
      geom_vline(data = markers, aes(xintercept = rank, linetype = label)) +
      geom_hline(data = markers, aes(yintercept = total, linetype = label)) +
      geom_point(data = markers, aes(x = rank, y = total, shape = label), size = 3) +
      labs(linetype = "threshold", shape = "threshold")
  }

  ggsave(output_file, p, width = 6, height = 5, dpi = 300, bg = "white")
}

run_doubletfinder_one_sample <- function(seu, sample_name) {
  message("Running DoubletFinder for sample: ", sample_name)

  cells_s <- colnames(seu)[as.character(seu$sample) == sample_name]

  if (length(cells_s) == 0) {
    return(data.frame())
  }

  if (length(cells_s) < doubletfinder_min_cells) {
    return(data.frame(
      cell = cells_s,
      sample = sample_name,
      DoubletFinder_score = NA_real_,
      DoubletFinder_class = "not_run",
      DoubletFinder_pK = NA_real_,
      DoubletFinder_expected_rate = expected_doublet_rate,
      DoubletFinder_nExp_poi = NA_integer_,
      DoubletFinder_homotypic_prop = NA_real_,
      DoubletFinder_nExp_adj = NA_integer_
    ))
  }

  seu_s <- subset(seu, cells = cells_s)
  DefaultAssay(seu_s) <- "RNA"

  seu_s <- NormalizeData(seu_s, scale.factor = normalization_scale_factor, verbose = FALSE)
  seu_s <- FindVariableFeatures(seu_s, nfeatures = doubletfinder_nfeatures, verbose = FALSE)
  seu_s <- ScaleData(seu_s, features = VariableFeatures(seu_s), verbose = FALSE)

  npcs_use <- min(max(doubletfinder_pcs), ncol(seu_s) - 1, length(VariableFeatures(seu_s)))
  pcs_use <- doubletfinder_pcs[doubletfinder_pcs <= npcs_use]

  seu_s <- RunPCA(seu_s, features = VariableFeatures(seu_s), npcs = npcs_use, verbose = FALSE)
  seu_s <- FindNeighbors(seu_s, dims = pcs_use, verbose = FALSE)
  seu_s <- FindClusters(seu_s, resolution = doubletfinder_cluster_resolution, verbose = FALSE)

  sweep_res <- paramSweep(seu_s, PCs = pcs_use, sct = FALSE)
  sweep_stats <- summarizeSweep(sweep_res, GT = FALSE)
  bcmvn <- find.pK(sweep_stats)
  best_pK <- as.numeric(as.character(bcmvn$pK[which.max(bcmvn$BCmetric)]))

  nExp_poi <- round(expected_doublet_rate * ncol(seu_s))
  homotypic_prop <- modelHomotypic(as.character(Idents(seu_s)))
  nExp_adj <- round(nExp_poi * (1 - homotypic_prop))

  if (nExp_adj < 1) {
    return(data.frame(
      cell = colnames(seu_s),
      sample = sample_name,
      DoubletFinder_score = NA_real_,
      DoubletFinder_class = "Singlet",
      DoubletFinder_pK = best_pK,
      DoubletFinder_expected_rate = expected_doublet_rate,
      DoubletFinder_nExp_poi = nExp_poi,
      DoubletFinder_homotypic_prop = homotypic_prop,
      DoubletFinder_nExp_adj = nExp_adj
    ))
  }

  seu_s <- doubletFinder(
    seu_s,
    PCs = pcs_use,
    pN = doubletfinder_pN,
    pK = best_pK,
    nExp = nExp_adj,
    reuse.pANN = NULL,
    sct = FALSE
  )

  pann_col <- tail(grep("^pANN", colnames(seu_s@meta.data), value = TRUE), 1)
  class_col <- tail(grep("^DF.classifications", colnames(seu_s@meta.data), value = TRUE), 1)

  data.frame(
    cell = colnames(seu_s),
    sample = sample_name,
    DoubletFinder_score = seu_s@meta.data[[pann_col]],
    DoubletFinder_class = seu_s@meta.data[[class_col]],
    DoubletFinder_pK = best_pK,
    DoubletFinder_expected_rate = expected_doublet_rate,
    DoubletFinder_nExp_poi = nExp_poi,
    DoubletFinder_homotypic_prop = homotypic_prop,
    DoubletFinder_nExp_adj = nExp_adj
  )
}

# READ PARSE DATA

message("Reading Parse DGE matrix from: ", combined_sample_dir)
cell_counts <- ReadParseBio(combined_sample_dir)
readparse_feature_names <- rownames(cell_counts)

gene_annotations_raw <- read.csv(
  file.path(combined_sample_dir, "all_genes.csv"),
  stringsAsFactors = FALSE,
  check.names = FALSE
)

feature_id_col <- find_first_column(
  gene_annotations_raw,
  c("id", "gene_id", "GeneID", "geneID", "ensembl_id", "ensembl", "feature_id", "FeatureID")
)
gene_symbol_col <- find_first_column(
  gene_annotations_raw,
  c("name", "gene_name", "GeneName", "symbol", "gene_symbol", "gene_short_name", "external_gene_name")
)

feature_ids <- as.character(gene_annotations_raw[[feature_id_col]])
gene_symbols <- if (is.na(gene_symbol_col)) {
  feature_ids
} else {
  as.character(gene_annotations_raw[[gene_symbol_col]])
}
gene_symbols[is.na(gene_symbols) | gene_symbols == ""] <- feature_ids[is.na(gene_symbols) | gene_symbols == ""]
rownames(cell_counts) <- feature_ids

cell_meta <- read.csv(
  file.path(combined_sample_dir, "cell_metadata.csv"),
  #row.names = 1,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

rownames(cell_meta) <- cell_meta$bc_wells

cell_meta <- add_parse_barcode_metadata(cell_meta)
cell_meta <- cell_meta[colnames(cell_counts), , drop = FALSE]

design <- read.csv(
  design_file,
  stringsAsFactors = FALSE,
  check.names = FALSE
)

required_columns <- c(
  "sample",
  "condition",
  "biological_replicate"
)

if (!all(required_columns %in% colnames(design))) {
  stop("The sample design table is missing required columns.")
}

design <- design[, required_columns, drop = FALSE]
design[] <- lapply(
  design,
  function(x) trimws(as.character(x))
)

if (anyDuplicated(design$sample)) {
  stop("Duplicated sample names in sample design table.")
}

design_match <- match(
  as.character(cell_meta$sample),
  design$sample
)

if (anyNA(design_match)) {
  stop(
    "No design-table match for sample(s): ",
    paste(
      unique(cell_meta$sample[is.na(design_match)]),
      collapse = ", "
    )
  )
}

cell_meta$condition <- factor(
  design$condition[design_match],
  levels = c("WT", "DAY10", "DAY40", "DAY40_Tam")
)

cell_meta$biological_replicate <- factor(
  design$biological_replicate[design_match],
  levels = unique(design$biological_replicate)
)

raw_gene_annotations <- gene_annotations_raw
colnames(raw_gene_annotations) <- paste0("raw_", make.names(colnames(raw_gene_annotations), unique = TRUE))
gene_annotations <- cbind(
  data.frame(
    feature_id = feature_ids,
    gene_symbol = gene_symbols,
    readparse_feature_name = readparse_feature_names,
    stringsAsFactors = FALSE
  ),
  raw_gene_annotations
)
rownames(gene_annotations) <- feature_ids

obs <- CreateSeuratObject(
  counts = cell_counts,
  meta.data = cell_meta,
  project = project_name,
  min.cells = 0,
  min.features = 0,
  names.field = 0
)
obs@misc$gene_annotations <- gene_annotations[rownames(obs), , drop = FALSE]

rm(cell_counts, cell_meta)
gc()

obs$sample <- factor(obs$sample)
obs$orig.ident <- obs$sample
Idents(obs) <- "sample"

sample_levels <- levels(obs$sample)
cell_count_stage_table <- sample_counts("Starting unfiltered barcodes", obs$sample, sample_levels)

# QC METRICS AND BEFORE-FILTERING PLOTS

gene_symbols_for_matching <- obs@misc$gene_annotations[rownames(obs), "gene_symbol"]
gene_symbols_for_matching[is.na(gene_symbols_for_matching) | gene_symbols_for_matching == ""] <-
  rownames(obs)[is.na(gene_symbols_for_matching) | gene_symbols_for_matching == ""]

mito_features <- rownames(obs)[grepl("^(mt-|MT-)", gene_symbols_for_matching)]
obs$percent.mito <- if (length(mito_features) > 0) {
  PercentageFeatureSet(obs, features = mito_features)
} else {
  0
}

obs$log10_nFeature_RNA <- log10(obs$nFeature_RNA + 1)
obs$log10_nCount_RNA <- log10(obs$nCount_RNA + 1)

plot_cells <- unlist(lapply(sample_levels, function(s) {
  cells_s <- colnames(obs)[as.character(obs$sample) == s]
  sample(cells_s, min(length(cells_s), plot_cells_per_sample))
}))
obs_plot <- subset(obs, cells = plot_cells)

p <- VlnPlot(obs_plot, features = "log10_nFeature_RNA", group.by = "sample", pt.size = 0.1, layer = "counts") + NoLegend()
ggsave(file.path(plot_dir, "QC_violin_log10_nFeature_RNA_before_filtering.png"), p, width = 8, height = 5, dpi = 300)

p <- VlnPlot(obs_plot, features = "log10_nCount_RNA", group.by = "sample", pt.size = 0.1, layer = "counts") + NoLegend()
ggsave(file.path(plot_dir, "QC_violin_log10_nCount_RNA_before_filtering.png"), p, width = 8, height = 5, dpi = 300)

p <- VlnPlot(obs_plot, features = "percent.mito", group.by = "sample", pt.size = 0.1, layer = "counts") + NoLegend()
ggsave(file.path(plot_dir, "QC_violin_percent_mito_before_filtering.png"), p, width = 8, height = 5, dpi = 300)

p <- FeatureScatter(obs_plot, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", group.by = "sample")
ggsave(file.path(plot_dir, "QC_scatter_counts_vs_features_before_filtering.png"), p, width = 7, height = 5, dpi = 300)

p <- FeatureScatter(obs_plot, feature1 = "nFeature_RNA", feature2 = "percent.mito", group.by = "sample")
ggsave(file.path(plot_dir, "QC_scatter_features_vs_mito_before_filtering.png"), p, width = 7, height = 5, dpi = 300)

# FILTER 1: BARCODE-RANK TRANSCRIPT COUNT CUTOFF

counts <- GetAssayData(obs, assay = "RNA", layer = "counts")
barcode_stats <- data.frame()

for (s in sample_levels) {
  cells_s <- colnames(obs)[as.character(obs$sample) == s]
  br <- barcodeRanks(counts[, cells_s, drop = FALSE])
  knee <- S4Vectors::metadata(br)$knee
  inflection <- S4Vectors::metadata(br)$inflection

  barcode_stats <- rbind(
    barcode_stats,
    data.frame(sample = s, knee = knee, inflection = inflection)
  )

  make_barcode_rank_plot(
    br,
    s,
    knee,
    inflection,
    file.path(barcode_plot_dir, paste0("QC_barcode_rank_", safe_filename(s), ".png"))
  )
}

write.csv(barcode_stats, file.path(table_dir, "barcode_rank_thresholds.csv"), row.names = FALSE)
obs$umi_cutoff <- barcode_stats$inflection[match(as.character(obs$sample), barcode_stats$sample)]
rm(counts)

cell_count_stage_table <- rbind(
  cell_count_stage_table,
  sample_counts("Post filter 1 transcript count", obs$sample[obs$nCount_RNA > obs$umi_cutoff], sample_levels)
)

qc_before <- obs@meta.data %>%
  group_by(sample) %>%
  summarise(
    cells = n(),
    median_nCount_RNA = median(nCount_RNA),
    median_nFeature_RNA = median(nFeature_RNA),
    median_percent_mito = median(percent.mito),
    .groups = "drop"
  )
write.csv(qc_before, file.path(table_dir, "QC_summary_before_filtering.csv"), row.names = FALSE)

# FILTERS 2 AND 3: MITO CUTOFF + GENE/TRANSCRIPT SPLINE

obs$log10_transcript_counts <- log10(obs$nCount_RNA + 1)
obs$log10_gene_counts <- log10(obs$nFeature_RNA + 1)
obs$pass_umi_mito <- obs$nCount_RNA > obs$umi_cutoff & obs$percent.mito < max_percent_mito
obs$gene_tx_fit <- NA_real_
obs$gene_tx_lower <- NA_real_
obs$gene_tx_upper <- NA_real_
obs$pass_gene_tx <- FALSE

gene_tx_stats <- data.frame()

for (s in sample_levels) {
  cells_s <- colnames(obs)[as.character(obs$sample) == s & obs$pass_umi_mito]
  df_s <- obs@meta.data[cells_s, ]

  fit <- lm(
    log10_gene_counts ~ splines::bs(log10_transcript_counts, df = gene_tx_spline_df, degree = 3),
    data = df_s
  )

  pred <- predict(fit, newdata = df_s, interval = "prediction", level = gene_tx_prediction_interval)
  obs@meta.data[cells_s, "gene_tx_fit"] <- pred[, "fit"]
  obs@meta.data[cells_s, "gene_tx_lower"] <- pred[, "lwr"]
  obs@meta.data[cells_s, "gene_tx_upper"] <- pred[, "upr"]
  obs@meta.data[cells_s, "pass_gene_tx"] <-
    df_s$log10_gene_counts >= pred[, "lwr"] & df_s$log10_gene_counts <= pred[, "upr"]

  x_grid <- data.frame(
    log10_transcript_counts = seq(
      min(df_s$log10_transcript_counts),
      max(df_s$log10_transcript_counts),
      length.out = 200
    )
  )
  pred_grid <- predict(fit, newdata = x_grid, interval = "prediction", level = gene_tx_prediction_interval)
  line_df <- data.frame(
    log10_transcript_counts = x_grid$log10_transcript_counts,
    lower = pred_grid[, "lwr"],
    upper = pred_grid[, "upr"]
  )

  p <- ggplot(df_s, aes(x = log10_transcript_counts, y = log10_gene_counts)) +
    geom_point(size = 0.25, alpha = 0.5, colour = "blue") +
    geom_line(data = line_df, aes(y = upper), colour = "red", linetype = "dashed") +
    geom_line(data = line_df, aes(y = lower), colour = "red", linetype = "dashed") +
    theme_bw() +
    labs(
      x = "log10 [transcript counts]",
      y = "log10 [gene counts]",
      title = paste0("Gene counts vs transcript counts filter: ", s)
    )

  ggsave(
    file.path(gene_tx_plot_dir, paste0("QC_gene_counts_vs_transcript_counts_filter_", safe_filename(s), ".png")),
    p,
    width = 7,
    height = 5,
    dpi = 300
  )

  gene_tx_stats <- rbind(
    gene_tx_stats,
    data.frame(
      sample = s,
      cells_before_gene_tx = length(cells_s),
      cells_passing_gene_tx = sum(obs@meta.data[cells_s, "pass_gene_tx"]),
      cells_removed_gene_tx = length(cells_s) - sum(obs@meta.data[cells_s, "pass_gene_tx"])
    )
  )
}

write.csv(
  obs@meta.data[, c(
    "sample",
    "nCount_RNA",
    "nFeature_RNA",
    "percent.mito",
    "umi_cutoff",
    "pass_umi_mito",
    "log10_transcript_counts",
    "log10_gene_counts",
    "gene_tx_lower",
    "gene_tx_upper",
    "pass_gene_tx"
  )],
  file.path(table_dir, "gene_counts_vs_transcript_counts_filter.csv"),
  row.names = TRUE
)
write.csv(gene_tx_stats, file.path(table_dir, "gene_counts_vs_transcript_counts_filter_summary.csv"), row.names = FALSE)

cell_count_stage_table <- rbind(
  cell_count_stage_table,
  sample_counts("Post filter 2 mitochondrial", obs$sample[obs$pass_umi_mito], sample_levels)
)

keep_cells <- obs$pass_umi_mito & obs$pass_gene_tx
obs_qc <- subset(obs, cells = colnames(obs)[keep_cells])

cell_count_stage_table <- rbind(
  cell_count_stage_table,
  sample_counts("Post filter 3 gene vs transcript", obs_qc$sample, sample_levels)
)

saveRDS(obs_qc, file.path(object_dir, "01_filters1_3_counts.rds"))

cell_counts <- data.frame(
  sample = sample_levels,
  cells_before = as.integer(table(factor(obs$sample, levels = sample_levels))),
  cells_after_filters1_3 = as.integer(table(factor(obs_qc$sample, levels = sample_levels)))
)
cell_counts$cells_removed_filters1_3 <- cell_counts$cells_before - cell_counts$cells_after_filters1_3
write.csv(cell_counts, file.path(table_dir, "cell_counts_before_after_filters1_3.csv"), row.names = FALSE)

# FILTER 4: DOUBLET FINDER

doublet_calls <- dplyr::bind_rows(lapply(sample_levels, function(s) {
  run_doubletfinder_one_sample(obs_qc, s)
}))
doublet_calls <- as.data.frame(doublet_calls)
rownames(doublet_calls) <- doublet_calls$cell
write.csv(doublet_calls, file.path(table_dir, "DoubletFinder_cell_calls.csv"), row.names = FALSE)

obs_qc$DoubletFinder_score <- doublet_calls[colnames(obs_qc), "DoubletFinder_score"]
obs_qc$DoubletFinder_class <- doublet_calls[colnames(obs_qc), "DoubletFinder_class"]
obs_qc$DoubletFinder_pK <- doublet_calls[colnames(obs_qc), "DoubletFinder_pK"]
obs_qc$DoubletFinder_nExp_adj <- doublet_calls[colnames(obs_qc), "DoubletFinder_nExp_adj"]

doublet_stats <- doublet_calls %>%
  group_by(sample) %>%
  summarise(
    cells_input = n(),
    expected_rate = first_non_na(DoubletFinder_expected_rate),
    pK = first_non_na(DoubletFinder_pK),
    expected_doublets_unadjusted = first_non_na(DoubletFinder_nExp_poi),
    homotypic_prop = first_non_na(DoubletFinder_homotypic_prop),
    expected_doublets_adjusted = first_non_na(DoubletFinder_nExp_adj),
    called_singlets = sum(DoubletFinder_class == "Singlet", na.rm = TRUE),
    called_doublets = sum(DoubletFinder_class == "Doublet", na.rm = TRUE),
    not_run = sum(DoubletFinder_class == "not_run", na.rm = TRUE),
    DoubletFinder_score_threshold = if (any(DoubletFinder_class == "Doublet", na.rm = TRUE)) {
      min(DoubletFinder_score[DoubletFinder_class == "Doublet"], na.rm = TRUE)
    } else {
      NA_real_
    },
    .groups = "drop"
  )
write.csv(doublet_stats, file.path(table_dir, "DoubletFinder_summary_by_sample.csv"), row.names = FALSE)

p <- ggplot(doublet_calls, aes(x = DoubletFinder_score, fill = DoubletFinder_class)) +
  geom_histogram(bins = 50, alpha = 0.7, position = "identity", na.rm = TRUE) +
  facet_wrap(~ sample, scales = "free_y") +
  theme_bw() +
  labs(
    x = "DoubletFinder pANN score",
    y = "Number of cells",
    title = "DoubletFinder scores by sample"
  )
ggsave(file.path(plot_dir, "DoubletFinder_score_histograms_by_sample.png"), p, width = 10, height = 6, dpi = 300)

if (remove_doublets) {
  keep_singlets <- obs_qc$DoubletFinder_class %in% c("Singlet", "not_run")
  obs_qc <- subset(obs_qc, cells = colnames(obs_qc)[keep_singlets])
  saveRDS(obs_qc, file.path(object_dir, "02_filtered_DoubletFinder_singlets_counts.rds"))
} else {
  saveRDS(obs_qc, file.path(object_dir, "02_filtered_DoubletFinder_annotated_not_removed_counts.rds"))
}

cell_count_stage_table <- rbind(
  cell_count_stage_table,
  sample_counts("Post filter 4 DoubletFinder", obs_qc$sample, sample_levels)
)

cell_counts_after_doubletfinder <- doublet_calls %>%
  group_by(sample) %>%
  summarise(
    cells_after_filters1_3 = n(),
    called_doublets = sum(DoubletFinder_class == "Doublet", na.rm = TRUE),
    cells_after_DoubletFinder = sum(DoubletFinder_class %in% c("Singlet", "not_run"), na.rm = TRUE),
    .groups = "drop"
  )
cell_counts_after_doubletfinder$cells_removed_DoubletFinder <-
  cell_counts_after_doubletfinder$cells_after_filters1_3 -
  cell_counts_after_doubletfinder$cells_after_DoubletFinder
write.csv(cell_counts_after_doubletfinder, file.path(table_dir, "cell_counts_after_DoubletFinder.csv"), row.names = FALSE)

# FILTER 5: REMOVE GENES DETECTED IN ZERO RETAINED CELLS

counts_qc <- GetAssayData(obs_qc, assay = "RNA", layer = "counts")
gene_n_cells_detected <- Matrix::rowSums(counts_qc > 0)
gene_total_counts <- Matrix::rowSums(counts_qc)
gene_mean_counts <- Matrix::rowMeans(counts_qc)

gene_metrics <- data.frame(
  feature_id = names(gene_n_cells_detected),
  gene_symbol = obs_qc@misc$gene_annotations[names(gene_n_cells_detected), "gene_symbol"],
  n_cells_detected = as.integer(gene_n_cells_detected),
  pct_cells_detected = 100 * as.numeric(gene_n_cells_detected) / ncol(obs_qc),
  total_counts = as.numeric(gene_total_counts),
  mean_counts = as.numeric(gene_mean_counts),
  stringsAsFactors = FALSE
)
write.csv(gene_metrics, file.path(table_dir, "post_QC_gene_metrics_before_zero_gene_filter.csv"), row.names = FALSE)

keep_genes <- names(gene_n_cells_detected)[gene_n_cells_detected > 0]
obs_qc <- subset(obs_qc, features = keep_genes)
obs_qc@misc$gene_annotations <- obs_qc@misc$gene_annotations[rownames(obs_qc), , drop = FALSE]
saveRDS(obs_qc, file.path(object_dir, "02b_filtered_counts_post_zero_gene_filtering.rds"))

cell_count_stage_table <- rbind(
  cell_count_stage_table,
  sample_counts("Post filter 5 zero gene filtering", obs_qc$sample, sample_levels)
)
write.csv(cell_count_stage_table, file.path(table_dir, "cell_counts_by_filter_stage.csv"), row.names = FALSE)

rm(counts_qc, gene_n_cells_detected, gene_total_counts, gene_mean_counts)
gc()

# AFTER-FILTERING PLOTS, SUMMARY

obs_qc$log10_nFeature_RNA <- log10(obs_qc$nFeature_RNA + 1)
obs_qc$log10_nCount_RNA <- log10(obs_qc$nCount_RNA + 1)

plot_cells_qc <- unlist(lapply(sample_levels, function(s) {
  cells_s <- colnames(obs_qc)[as.character(obs_qc$sample) == s]
  if (length(cells_s) == 0) return(character(0))
  sample(cells_s, min(length(cells_s), plot_cells_per_sample))
}))
obs_qc_plot <- subset(obs_qc, cells = plot_cells_qc)

p <- VlnPlot(obs_qc_plot, features = "log10_nFeature_RNA", group.by = "sample", pt.size = 0.1, layer = "counts") + NoLegend()
ggsave(file.path(plot_dir, "QC_violin_log10_nFeature_RNA_after_filtering.png"), p, width = 8, height = 5, dpi = 300)

p <- VlnPlot(obs_qc_plot, features = "log10_nCount_RNA", group.by = "sample", pt.size = 0.1, layer = "counts") + NoLegend()
ggsave(file.path(plot_dir, "QC_violin_log10_nCount_RNA_after_filtering.png"), p, width = 8, height = 5, dpi = 300)

p <- VlnPlot(obs_qc_plot, features = "percent.mito", group.by = "sample", pt.size = 0.1, layer = "counts") + NoLegend()
ggsave(file.path(plot_dir, "QC_violin_percent_mito_after_filtering.png"), p, width = 8, height = 5, dpi = 300)

p <- FeatureScatter(obs_qc_plot, feature1 = "nCount_RNA", feature2 = "nFeature_RNA", group.by = "sample")
ggsave(file.path(plot_dir, "QC_scatter_counts_vs_features_after_filtering.png"), p, width = 7, height = 5, dpi = 300)

p <- FeatureScatter(obs_qc_plot, feature1 = "nFeature_RNA", feature2 = "percent.mito", group.by = "sample")
ggsave(file.path(plot_dir, "QC_scatter_features_vs_mito_after_filtering.png"), p, width = 7, height = 5, dpi = 300)

qc_after <- obs_qc@meta.data %>%
  group_by(sample) %>%
  summarise(
    cells = n(),
    median_nCount_RNA = median(nCount_RNA),
    median_nFeature_RNA = median(nFeature_RNA),
    median_percent_mito = median(percent.mito),
    .groups = "drop"
  )
write.csv(qc_after, file.path(table_dir, "QC_summary_after_filtering.csv"), row.names = FALSE)

message("Done")
