#!/usr/bin/env Rscript

## UTR3_main.R
## Entry point for the 3'UTR pipeline.

rm(list = ls())
graphics.off()

## ----------------------------------------------------------------------
## 1) Load required libraries
## ----------------------------------------------------------------------

suppressPackageStartupMessages({
  library(jsonlite)
  library(yaml)
  library(dplyr)
  library(readr)
  library(tidyr)
  library(stringr)
  library(purrr)
  library(forcats)
  library(ggplot2)
  library(ComplexUpset)
  library(ComplexHeatmap)
  library(circlize)
  library(clusterProfiler)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
  library(openxlsx)
})

## ----------------------------------------------------------------------
## 2) Collect input arguments and read shared config
## ----------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1L) args[1] else "../shared/config.yml"

if (!file.exists(config_path)) {
  stop("Config file not found: ", config_path)
}

config_path <- normalizePath(config_path, mustWork = TRUE)
message("Using shared config: ", config_path)
cfg_shared <- yaml::read_yaml(config_path)

if (is.null(cfg_shared$utr3)) {
  stop("Shared config must contain a 'utr3' section.")
}

cfg <- cfg_shared$utr3

project_root  <- cfg_shared$project_roots$utr3
pipeline_root <- cfg_shared$pipeline_roots$utr3

if (is.null(project_root) || !nzchar(project_root)) {
  stop("project_roots$utr3 must be defined in shared config.")
}
if (is.null(pipeline_root) || !nzchar(pipeline_root)) {
  stop("pipeline_roots$utr3 must be defined in shared config.")
}

project_root  <- normalizePath(project_root, mustWork = FALSE)
pipeline_root <- normalizePath(pipeline_root, mustWork = FALSE)

if (!dir.exists(project_root)) {
  stop("Project root does not exist: ", project_root,
       "\nPlease create it or correct project_roots$utr3 in shared config.")
}
if (!dir.exists(pipeline_root)) {
  stop("Pipeline root does not exist: ", pipeline_root,
       "\nPlease create it or correct pipeline_roots$utr3 in shared config.")
}

## ----------------------------------------------------------------------
## 3) Source shared + pipeline utilities
## ----------------------------------------------------------------------

shared_utils_path <- file.path(dirname(pipeline_root), "shared", "99_utils.R")
if (file.exists(shared_utils_path)) {
  message("Sourcing shared utilities: ", shared_utils_path)
  source(shared_utils_path)
} else {
  stop("Could not find shared/99_utils.R at: ", shared_utils_path)
}

utr_utils_path <- file.path(pipeline_root, "scripts", "99_utils_3utr.R")
if (file.exists(utr_utils_path)) {
  message("Sourcing 3'UTR utilities: ", utr_utils_path)
  source(utr_utils_path)
} else {
  stop("Required file not found: ", utr_utils_path)
}

## ----------------------------------------------------------------------
## 4) Check project structure (cluster, config, logs, output)
## ----------------------------------------------------------------------

init_project_root(project_root)

## Reuse global condition colors, with aliases for raw condition names
## (EWSR1KO -> same color as EWS, FUSKO -> FUS, etc.)
if (is.null(cfg$colors)) {
  cfg$colors <- build_color_palette(cfg_shared)
}

## ----------------------------------------------------------------------
## 5) Global objects used by step scripts
## ----------------------------------------------------------------------

assign("cfg_shared",    cfg_shared,    envir = .GlobalEnv)
assign("cfg",           cfg,           envir = .GlobalEnv)
assign("PROJECT_ROOT",  project_root,  envir = .GlobalEnv)
assign("PIPELINE_ROOT", pipeline_root, envir = .GlobalEnv)

## ----------------------------------------------------------------------
## 6) Start R log file
## ----------------------------------------------------------------------

log_dir <- file.path(project_root, "logs")
log_file <- file.path(
  log_dir,
  paste0("UTR3_pipeline_R_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log")
)
message("R log file: ", log_file)

zz <- file(log_file, open = "wt")
sink(zz, type = "output", split = TRUE)
sink(zz, type = "message")

message("3'UTR Pipeline v1 started")
message("Project root : ", project_root)
message("Pipeline root: ", pipeline_root)
message("Config file  : ", config_path)
cat("\n")

## (Utilities already sourced in Section 3, before init_project_root)

## ----------------------------------------------------------------------
## 8) Source and run numbered step scripts
## ----------------------------------------------------------------------

steps_dir <- file.path(pipeline_root, "scripts")
step_files <- list.files(
  steps_dir,
  pattern    = "^[0-9]{2}_.+\\.R$",
  full.names = TRUE
)
step_files <- sort(step_files)

if (length(step_files) == 0L) {
  stop("No step scripts found in: ", steps_dir)
}

stop_after_step <- if (!is.null(cfg$stop_after_step)) {
  as.character(cfg$stop_after_step)
} else {
  NULL
}

# Determine which metrics to process
# Support: usage_metrics (list/vector) or usage_metric (single value) or "all"
# Valid values: "RUD", "PUD", "DUD", "all", or a list/vector of these
if (!is.null(cfg$shift$usage_metrics)) {
  metrics_input <- cfg$shift$usage_metrics
  # Handle "all" as a special case
  if (is.character(metrics_input) && length(metrics_input) == 1 && tolower(metrics_input) == "all") {
    metrics_to_process <- c("RUD", "PUD", "DUD")
  } else if (is.character(metrics_input)) {
    # Validate metrics
    valid_metrics <- c("RUD", "PUD", "DUD")
    metrics_to_process <- intersect(metrics_input, valid_metrics)
    if (length(metrics_to_process) == 0) {
      stop("No valid metrics found in shift$usage_metrics. Valid values: RUD, PUD, DUD, or 'all'")
    }
  } else {
    stop("shift$usage_metrics must be a character vector or 'all'")
  }
} else if (!is.null(cfg$shift$usage_metric)) {
  # Fallback to single usage_metric for backward compatibility
  if (is.character(cfg$shift$usage_metric) && length(cfg$shift$usage_metric) == 1) {
    if (tolower(cfg$shift$usage_metric) == "all") {
      metrics_to_process <- c("RUD", "PUD", "DUD")
    } else {
      valid_metrics <- c("RUD", "PUD", "DUD")
      if (cfg$shift$usage_metric %in% valid_metrics) {
        metrics_to_process <- cfg$shift$usage_metric
      } else {
        stop("Invalid usage_metric: ", cfg$shift$usage_metric, ". Valid values: RUD, PUD, DUD, or 'all'")
      }
    }
  } else {
    stop("shift$usage_metric must be a single character value")
  }
} else {
  # Default: process all three metrics
  metrics_to_process <- c("RUD", "PUD", "DUD")
}

message("\n=== Processing metrics: ", paste(metrics_to_process, collapse = ", "), " ===\n")

# Store original metric setting
original_metric <- cfg$shift$usage_metric

# Step 00 (WT1/zeros from unfiltered data) runs once before metric loop
step_00_file <- step_files[grepl("^00_", basename(step_files))]
if (length(step_00_file) > 0) {
  step_00_file <- step_00_file[1]
  step_name <- basename(step_00_file)
  message("\n--- Running step: ", step_name, " (WT1/zeros from unfiltered data, runs once) ---")
  source(step_00_file, chdir = FALSE)
  message("Completed step: ", step_name)
  step_files <- step_files[!grepl("^00_", basename(step_files))]
}

# Step 01 (data loading) runs once before metric loop
step_01_file <- step_files[grepl("^01_", basename(step_files))]
if (length(step_01_file) > 0) {
  step_01_file <- step_01_file[1]
  step_name <- basename(step_01_file)
  message("\n--- Running step: ", step_name, " (data loading, runs once) ---")
  source(step_01_file, chdir = FALSE)
  message("Completed step: ", step_name)
  
  # Remove step 01 from the list so it doesn't run again
  step_files <- step_files[!grepl("^01_", basename(step_files))]
}

# Reorder remaining steps so that PCA/SVD QC (03) runs
# before downstream steps that depend on filtered samples.
# This allows steps 02/04/05/06 to operate on either
# unfiltered or filtered data, depending on config.
if (length(step_files) > 0) {
  step_basenames <- basename(step_files)
  pca_step_name <- "03_pca_svd_qc.R"
  pca_idx <- which(step_basenames == pca_step_name)
  if (length(pca_idx) == 1L) {
    pca_file <- step_files[pca_idx]
    other_files <- step_files[-pca_idx]
    # Run PCA/SVD QC first, then all other steps in their
    # existing (sorted) order.
    step_files <- c(pca_file, other_files)
  }
}

# Now process each metric
for (current_metric in metrics_to_process) {
  message("\n", rep("=", 80))
  message("PROCESSING METRIC: ", current_metric)
  message(rep("=", 80), "\n")
  
  # Set current metric in config
  cfg$shift$usage_metric <- current_metric
  assign("cfg", cfg, envir = .GlobalEnv)
  assign("CURRENT_METRIC", current_metric, envir = .GlobalEnv)
  
  for (step_file in step_files) {
    step_name <- basename(step_file)
    message("\n--- Running step: ", step_name, " (metric: ", current_metric, ") ---")
    source(step_file, chdir = FALSE)
    message("Completed step: ", step_name, " (metric: ", current_metric, ")")

    if (!is.null(stop_after_step) && grepl(stop_after_step, step_name, fixed = TRUE)) {
      message("\nPipeline stopped after step: ", step_name,
              " (as requested in config: stop_after_step = ", stop_after_step, ")")
      message("Remove or modify 'stop_after_step' in config.yml to continue.")
      break
    }
  }
  
  # Clear metric-specific global variables to avoid confusion
  if (exists("SHIFT_RESULTS", envir = .GlobalEnv)) {
    rm("SHIFT_RESULTS", envir = .GlobalEnv)
  }
  if (exists("SHIFT_SETS", envir = .GlobalEnv)) {
    rm("SHIFT_SETS", envir = .GlobalEnv)
  }
  if (exists("OVERLAP_RESULTS", envir = .GlobalEnv)) {
    rm("OVERLAP_RESULTS", envir = .GlobalEnv)
  }
  if (exists("GO_RESULTS", envir = .GlobalEnv)) {
    rm("GO_RESULTS", envir = .GlobalEnv)
  }
}

# Restore original metric setting
cfg$shift$usage_metric <- original_metric
assign("cfg", cfg, envir = .GlobalEnv)

message("\n", rep("=", 80))
message("All metrics processed successfully.")
message(rep("=", 80), "\n")

## ----------------------------------------------------------------------
## 9) Close log file
## ----------------------------------------------------------------------

sink(type = "message")
sink(type = "output")
close(zz)
