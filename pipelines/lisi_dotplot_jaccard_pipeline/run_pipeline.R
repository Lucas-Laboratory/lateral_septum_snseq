#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  library(tools)
})

source("R/file_utils.R")
source("R/data_prep_utils.R")
source("R/ilisi_utils.R")
source("R/dotplot_utils.R")
source("R/jaccard_utils.R")

args <- commandArgs(trailingOnly = TRUE)

options <- list(
  config = "config/pipeline_config.R",
  stages = NULL,
  dry_run = FALSE,
  group_pairs = NULL
)

parse_arg <- function(arg) {
  if (arg == "--args") return(invisible(NULL))
  if (arg %in% c("-h", "--help")) {
    cat(
      "Usage: Rscript run_pipeline.R [--config=PATH] [--stages=stage1,stage2] [--dry-run] [--group_pairs=pattern=label;pattern=label]\n",
      "Stages: prep, ilisi, dotplots, jaccard\n",
      sep = ""
    )
    quit(status = 0)
  } else if (grepl("^--config=", arg)) {
    options$config <<- sub("^--config=", "", arg)
  } else if (grepl("^--stages=", arg)) {
    stages_str <- sub("^--stages=", "", arg)
    options$stages <<- unlist(strsplit(stages_str, ","))
  } else if (grepl("^--group_pairs=", arg)) {
    options$group_pairs <<- sub("^--group_pairs=", "", arg)
  } else if (arg == "--dry-run") {
    options$dry_run <<- TRUE
  } else {
    stop("Unrecognized argument: ", arg)
  }
}

invisible(lapply(args, parse_arg))

if (is.null(options$stages)) {
  options$stages <- c("prep", "ilisi", "dotplots", "jaccard")
}

options$stages <- unique(tolower(options$stages))

if (!file.exists(options$config)) stop("Config file not found: ", options$config)
config <- source(options$config)$value

execute <- function(label, fun) {
  message(if (options$dry_run) "[DRY RUN] " else "", label)
  if (!options$dry_run) fun()
}

parse_group_pairs <- function(raw) {
  if (is.null(raw) || !nzchar(raw)) return(NULL)
  chunks <- unlist(strsplit(raw, ";", fixed = TRUE))
  chunks <- chunks[nzchar(chunks)]
  if (length(chunks) == 0) stop("--group_pairs did not contain any pairs.")
  patterns <- character(0)
  labels <- character(0)
  for (chunk in chunks) {
    parts <- strsplit(chunk, "=", fixed = TRUE)[[1]]
    if (length(parts) != 2) stop("Invalid --group_pairs entry (expected pattern=label): ", chunk)
    pattern <- trimws(parts[[1]])
    label <- trimws(parts[[2]])
    if (!nzchar(pattern) || !nzchar(label)) {
      stop("Invalid --group_pairs entry (empty pattern or label): ", chunk)
    }
    patterns <- c(patterns, pattern)
    labels <- c(labels, label)
  }
  data.frame(pattern = patterns, label = labels, stringsAsFactors = FALSE)
}

normalize_group_pairs <- function(pairs) {
  if (is.null(pairs)) return(NULL)
  if (is.data.frame(pairs)) return(pairs)
  if (is.list(pairs)) {
    if (length(pairs) == 0) return(NULL)
    patterns <- character(0)
    labels <- character(0)
    for (entry in pairs) {
      if (is.null(entry$pattern) || is.null(entry$label)) {
        stop("Each ilisi$group_pairs entry must include 'pattern' and 'label'.")
      }
      patterns <- c(patterns, as.character(entry$pattern))
      labels <- c(labels, as.character(entry$label))
    }
    return(data.frame(pattern = patterns, label = labels, stringsAsFactors = FALSE))
  }
  stop("Unsupported ilisi$group_pairs format.")
}

stage_enabled <- function(stage) stage %in% options$stages

if (stage_enabled("prep")) {
  execute("Combining differential expression CSVs (prep stage)", function() {
    prep_cfg <- config$prep
    invisible(lapply(names(prep_cfg), function(name) {
      cfg <- prep_cfg[[name]]
      combine_de_tables(
        input_dir = cfg$input_dir,
        output_dir = cfg$output_dir
      )
    }))
  })
}

if (stage_enabled("ilisi")) {
  execute("Computing iLISI scores", function() {
    ilisi_cfg <- config$ilisi
    modes <- ilisi_cfg$neighbor_modes
    group_pairs <- if (!is.null(options$group_pairs)) {
      parse_group_pairs(options$group_pairs)
    } else {
      normalize_group_pairs(ilisi_cfg$group_pairs)
    }
    if (is.null(group_pairs)) {
      stop("iLISI requires --group_pairs or config$ilisi$group_pairs.")
    }
    success <- FALSE
    for (mode in modes) {
      res <- compute_ilisi(
        coords_csv = ilisi_cfg$coords_csv,
        latent_csv = ilisi_cfg$latent_csv,
        neighbors_csv = ilisi_cfg$neighbors_csv,
        output_dir = ilisi_cfg$output_dir,
        base_filename = ilisi_cfg$base_filename,
        k_neighbors = ilisi_cfg$k_neighbors,
        group_pairs = group_pairs,
        neighbor_mode = mode
      )
      if (!is.null(res)) success <- TRUE
    }
    if (!success) message("No iLISI outputs were generated (missing prerequisites?).")
  })
}

if (stage_enabled("dotplots")) {
  execute("Generating dot plots", function() {
    dot_cfg <- config$dotplots
    for (dataset_name in names(dot_cfg)) {
      cfg <- dot_cfg[[dataset_name]]
      de_path <- resolve_single_csv(
        cfg$de_dir %||% cfg$de_csv,
        required_cols = c("gene", "cluster", "lfc_mean"),
        label = paste0(dataset_name, " DE")
      )
      if (is.null(de_path)) {
        message("No dot plots generated for dataset '", dataset_name, "' (DE file unavailable).")
        next
      }
      if (!dir.exists(cfg$markers_dir)) {
        message("Skipping dot plot dataset '", dataset_name, "' (missing marker directory): ", cfg$markers_dir)
        next
      }
      markers <- list.files(cfg$markers_dir, pattern = "\\.csv$", full.names = TRUE)
      if (length(markers) == 0) {
        message("Skipping dot plot dataset '", dataset_name, "' (no marker CSVs).")
        next
      }
      if (!dir.exists(cfg$output_dir)) dir.create(cfg$output_dir, recursive = TRUE)
      dataset_success <- FALSE
      for (marker_file in markers) {
        base <- file_path_sans_ext(basename(marker_file))
        output_pdf <- file.path(cfg$output_dir, sprintf("dotplot_%s_%s.pdf", dataset_name, base))
        res <- generate_dotplot(
          de_csv = de_path,
          markers_csv = marker_file,
          output_pdf = output_pdf,
          dataset_label = sprintf("%s - %s", dataset_name, base),
          size_mode = cfg$size_mode,
          lfc_multiplier = cfg$lfc_multiplier %||% 1,
          max_bubble_size = cfg$max_bubble_size %||% 5,
          plot_height = cfg$plot_height %||% 10,
          plot_width = cfg$plot_width %||% 8
        )
        if (!is.null(res)) dataset_success <- TRUE
      }
      if (!dataset_success) message("No dot plots generated for dataset '", dataset_name, "'.")
    }
  })
}

if (stage_enabled("jaccard")) {
  execute("Running weighted Jaccard analysis", function() {
    jac_cfg <- config$jaccard
    de_path <- resolve_single_csv(
      jac_cfg$de_dir %||% jac_cfg$de_csv,
      required_cols = c("gene", "cluster", "lfc_mean"),
      label = "Jaccard DE"
    )
    if (is.null(de_path)) {
      message("Weighted Jaccard skipped (DE input unavailable).")
      return(invisible(NULL))
    }
    base <- file_path_sans_ext(basename(de_path))
    if (!dir.exists(jac_cfg$lfc_wide_dir)) dir.create(jac_cfg$lfc_wide_dir, recursive = TRUE)
    if (!dir.exists(jac_cfg$fc_linear_dir)) dir.create(jac_cfg$fc_linear_dir, recursive = TRUE)

    wide_path <- pivot_de_to_wide(
      input_csv = de_path,
      output_csv = file.path(jac_cfg$lfc_wide_dir, paste0(base, "_lfc_mean_wide_matrix.csv"))
    )
    if (is.null(wide_path)) {
      message("Skipping weighted Jaccard (wide pivot not created).")
      return(invisible(NULL))
    }

    linear_path <- reverse_log2fc_matrix(
      input_csv = wide_path,
      output_csv = file.path(jac_cfg$fc_linear_dir, paste0(base, "_lfc_mean_wide_matrix_reversed_log2FC.csv"))
    )
    if (is.null(linear_path)) {
      message("Skipping weighted Jaccard (linear matrix not created).")
      return(invisible(NULL))
    }

    res <- compute_weighted_jaccard_for_file(
      input_csv = linear_path,
      output_dir = jac_cfg$output_dir,
      enable_clustering = jac_cfg$enable_clustering
    )
    if (is.null(res)) message("Weighted Jaccard outputs were not generated.")
  })
}

message("Pipeline complete.")
