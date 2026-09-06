library(targets)

# Read the one analysis-configuration file when the pipeline is loaded.
config <- yaml::read_yaml("config.yaml")

configured_path <- function(key) {
  file.path(config$paths$io_root, config$paths[[key]])
}

require_paths <- function(paths, label = "Required file or directory") {
  missing <- paths[!file.exists(paths)]

  if (length(missing) > 0L) {
    stop(
      label,
      " not found:\n",
      paste0("  - ", missing, collapse = "\n"),
      call. = FALSE
    )
  }

  paths
}

run_analysis <- function(script, expected_outputs) {
  sys.source(script, envir = new.env(parent = globalenv()))
  require_paths(expected_outputs, "Expected output")
}

run_marker_umaps <- function(script, output_directory) {
  sys.source(script, envir = new.env(parent = globalenv()))

  plot_files <- list.files(
    output_directory,
    pattern = "[.]png$",
    full.names = TRUE
  )

  if (length(plot_files) == 0L) {
    stop("No marker UMAP files were created in: ", output_directory)
  }

  plot_files
}

# Restricted inputs and all generated outputs live outside this repository.
RAW_DGE <- configured_path("raw_dge")
SAMPLE_METADATA <- configured_path("sample_metadata")

QC_OBJECT <- file.path(
  configured_path("qc"),
  "objects",
  "02b_filtered_counts_post_zero_gene_filtering.rds"
)

EPCAM_OBJECT <- file.path(
  configured_path("epcam_subset"),
  "objects",
  "02c_Epcam_positive_counts_post_QC.rds"
)

PCA_OBJECT <- file.path(
  configured_path("midprocessing"),
  "normalization_dimenreduction",
  "objects",
  "03b_normalized_scaled_PCA.rds"
)

BATCH_LOG <- file.path(
  configured_path("midprocessing"),
  "visualize_batchdiagnose",
  "logs",
  "sessionInfo.txt"
)

RESOLUTION_TABLE <- file.path(
  configured_path("clustering"),
  "tables",
  "UMAP_unintegrated_embeddings_with_resolution_clusters.csv"
)

MARKER_UMAP_DIRECTORY <- file.path(
  configured_path("midprocessing"),
  "gene_expression_umaps"
)

SAMPLE_DOTPLOT <- file.path(
  configured_path("midprocessing"),
  "gene_dotplots_by_sample",
  config$sample_dotplot$filename
)

FINAL_OBJECT <- file.path(
  configured_path("clustering"),
  "objects",
  "04_final_broad_clustered.rds"
)

SEURAT_SUBCLUSTER_OBJECT <- file.path(
  configured_path("subclustering"),
  "objects",
  "05_candidate_revSC_subclustered.rds"
)

scissors_clusters <- sort(unique(as.integer(
  unlist(config$scissors$candidate_broad_clusters, use.names = FALSE)
)))
scissors_cluster_text <- paste(scissors_clusters, collapse = "_")

if (length(scissors_clusters) == 1L) {
  scissors_folder <- paste0("subclustering_cluster", scissors_cluster_text)
  scissors_tag <- paste0("cluster", scissors_cluster_text)
} else if (isTRUE(config$scissors$merge_selected_clusters)) {
  scissors_folder <- paste0(
    "subclustering_clusters",
    scissors_cluster_text,
    "_merged"
  )
  scissors_tag <- paste0("clusters", scissors_cluster_text, "_merged")
} else {
  scissors_folder <- paste0(
    "subclustering_clusters",
    scissors_cluster_text,
    "_separate"
  )
  scissors_tag <- NULL
}

if (is.null(scissors_tag)) {
  SCISSORS_OBJECTS <- file.path(
    configured_path("scissors"),
    scissors_folder,
    "objects",
    paste0("SCISSORS_cluster", scissors_clusters, "_subclustered.rds")
  )
} else {
  SCISSORS_OBJECTS <- file.path(
    configured_path("scissors"),
    scissors_folder,
    "objects",
    paste0("SCISSORS_", scissors_tag, "_subclustered.rds")
  )
}

SCISSORS_DOTPLOT_LOG <- file.path(
  configured_path("scissors"),
  scissors_folder,
  "logs",
  "cluster_by_biological_replicate_DotPlots",
  "sessionInfo.txt"
)

list(
  # Repository files are targets too, so changing a script or config reruns the
  # appropriate downstream step.
  tar_target(config_file, "config.yaml", format = "file"),
  tar_target(script_01, "scripts/01_quality_control.R", format = "file"),
  tar_target(script_02, "scripts/02_filter_epcam.R", format = "file"),
  tar_target(script_03, "scripts/03_normalize_reduce_dimensions.R", format = "file"),
  tar_target(script_04, "scripts/04_diagnose_batch.R", format = "file"),
  tar_target(script_05, "scripts/05_optimize_resolution.R", format = "file"),
  tar_target(script_06, "scripts/06_plot_marker_umaps.R", format = "file"),
  tar_target(script_07, "scripts/07_plot_genes_by_sample.R", format = "file"),
  tar_target(script_08, "scripts/08_set_final_resolution.R", format = "file"),
  tar_target(script_09, "scripts/09_subcluster_seurat.R", format = "file"),
  tar_target(script_10, "scripts/10_subcluster_scissors.R", format = "file"),
  tar_target(script_11, "scripts/11_plot_scissors.R", format = "file"),

  tar_target(
    raw_dge,
    require_paths(RAW_DGE, "Restricted input directory"),
    format = "file"
  ),
  tar_target(
    sample_metadata,
    require_paths(SAMPLE_METADATA, "Restricted sample metadata"),
    format = "file"
  ),

  tar_target(
    qc_object,
    {
      config_file
      script_01
      raw_dge
      sample_metadata
      run_analysis(script_01, QC_OBJECT)
    },
    format = "file"
  ),
  tar_target(
    epcam_object,
    {
      config_file
      qc_object
      run_analysis(script_02, EPCAM_OBJECT)
    },
    format = "file"
  ),
  tar_target(
    pca_object,
    {
      config_file
      epcam_object
      run_analysis(script_03, PCA_OBJECT)
    },
    format = "file"
  ),
  tar_target(
    batch_log,
    {
      config_file
      pca_object
      run_analysis(script_04, BATCH_LOG)
    },
    format = "file"
  ),
  tar_target(
    resolution_table,
    {
      config_file
      pca_object
      run_analysis(script_05, RESOLUTION_TABLE)
    },
    format = "file"
  ),
  tar_target(
    marker_umaps,
    {
      config_file
      pca_object
      resolution_table
      run_marker_umaps(script_06, MARKER_UMAP_DIRECTORY)
    },
    format = "file"
  ),
  tar_target(
    sample_dotplot,
    {
      config_file
      pca_object
      run_analysis(script_07, SAMPLE_DOTPLOT)
    },
    format = "file"
  ),
  tar_target(
    final_object,
    {
      config_file
      pca_object
      resolution_table
      run_analysis(script_08, FINAL_OBJECT)
    },
    format = "file"
  ),
  tar_target(
    seurat_subcluster_object,
    {
      config_file
      final_object
      run_analysis(script_09, SEURAT_SUBCLUSTER_OBJECT)
    },
    format = "file"
  ),
  tar_target(
    scissors_objects,
    {
      config_file
      final_object
      run_analysis(script_10, SCISSORS_OBJECTS)
    },
    format = "file"
  ),
  tar_target(
    scissors_dotplot_log,
    {
      config_file
      scissors_objects
      run_analysis(script_11, SCISSORS_DOTPLOT_LOG)
    },
    format = "file"
  )
)
