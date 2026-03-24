#!/usr/bin/env Rscript

## ISMARA_main.R
## Entry point for the ISMARA transcription factor activity pipeline.

rm(list = ls())
graphics.off()

## ----------------------------------------------------------------------
## 1) Load required libraries
## ----------------------------------------------------------------------

suppressPackageStartupMessages({
  library(yaml)
  library(dplyr)
  library(readr)
  library(tidyr)
  library(purrr)
  library(ggplot2)
  library(openxlsx)
  library(ComplexUpset)
  library(clusterProfiler)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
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

if (is.null(cfg_shared$ismara)) {
  stop("Shared config must contain an 'ismara' section.")
}

cfg <- cfg_shared$ismara

project_root  <- cfg_shared$project_roots$ismara
pipeline_root <- cfg_shared$pipeline_roots$ismara

if (is.null(project_root) || !nzchar(project_root)) {
  stop("project_roots$ismara must be defined in shared config.")
}
if (is.null(pipeline_root) || !nzchar(pipeline_root)) {
  stop("pipeline_roots$ismara must be defined in shared config.")
}

project_root  <- normalizePath(project_root, mustWork = FALSE)
pipeline_root <- normalizePath(pipeline_root, mustWork = FALSE)

if (!dir.exists(project_root)) {
  stop("Project root does not exist: ", project_root,
       "\nPlease create it or correct project_roots$ismara in shared config.")
}
if (!dir.exists(pipeline_root)) {
  stop("Pipeline root does not exist: ", pipeline_root,
       "\nPlease create it or correct pipeline_roots$ismara in shared config.")
}

## ----------------------------------------------------------------------
## 3) Source shared utilities
## ----------------------------------------------------------------------

shared_utils_path <- file.path(dirname(pipeline_root), "shared", "99_utils.R")
if (file.exists(shared_utils_path)) {
  message("Sourcing shared utilities: ", shared_utils_path)
  source(shared_utils_path)
} else {
  stop("Could not find shared/99_utils.R at: ", shared_utils_path)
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

## Paths to ISMARA averaged_report tables from config
assign("ISMARA_ACTIVITY_TABLE", cfg$ismara$activity_table, envir = .GlobalEnv)
assign("ISMARA_DELTA_TABLE",    cfg$ismara$delta_table,    envir = .GlobalEnv)
assign("ISMARA_ACTIVE_MATRICES", cfg$ismara$active_matrices, envir = .GlobalEnv)

## Output directory for ISMARA-specific results
output_dir <- file.path(project_root, "output", "ISMARA")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
assign("output_dir", output_dir, envir = .GlobalEnv)

## ----------------------------------------------------------------------
## 6) Start R log file
## ----------------------------------------------------------------------

log_dir <- file.path(project_root, "logs")
log_file <- file.path(
  log_dir,
  paste0("ISMARA_pipeline_R_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log")
)
message("R log file: ", log_file)

zz <- file(log_file, open = "wt")
sink(zz, type = "output", split = TRUE)
sink(zz, type = "message")

message("ISMARA Pipeline started")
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

for (step_file in step_files) {
  step_name <- basename(step_file)
  message("\n--- Running step: ", step_name, " ---")
  source(step_file, chdir = FALSE)
  message("Completed step: ", step_name)

  if (!is.null(stop_after_step) && grepl(stop_after_step, step_name, fixed = TRUE)) {
    message("\nPipeline stopped after step: ", step_name,
            " (as requested in config: stop_after_step = ", stop_after_step, ")")
    message("Remove or modify 'stop_after_step' in config.yml to continue.")
    break
  }
}

if (is.null(stop_after_step)) {
  message("\nAll ISMARA steps completed successfully.")
}

## ----------------------------------------------------------------------
## 9) Close log file
## ----------------------------------------------------------------------

sink(type = "message")
sink(type = "output")
close(zz)

