#!/usr/bin/env Rscript

## DE_main.R
## Entry point for Kallisto-based quantification + downstream DE analysis.
## Uses config/config.yml for configuration.

rm(list = ls())
graphics.off()

## ----------------------------------------------------------------------
## 1) Collect input arguments
## ----------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)

## ----------------------------------------------------------------------
## 2) Load required libraries
## ----------------------------------------------------------------------

suppressPackageStartupMessages({
  library(yaml)
  library(DESeq2)
  library(dplyr)
  library(org.Hs.eg.db)
  library(writexl)
  library(fgsea)
  library(msigdbr)
  library(readr)
  library(tibble)
  library(purrr)
  library(AnnotationDbi)
  library(clusterProfiler)
  library(biomaRt)
  library(ComplexUpset)
  library(tidyr)
  library(openxlsx)
  library(ggplot2)
  library(scales)
  library(grid)
  library(grDevices)
  library(VennDiagram)
  library(ComplexHeatmap)
  library(circlize)
  library(forcats)
})

## ----------------------------------------------------------------------
## 3) Read config file
## ----------------------------------------------------------------------

config_path <- if (length(args) >= 1) args[1] else "config/config.yml"

if (!file.exists(config_path)) {
  stop("Config file not found: ", config_path)
}

message("Using config: ", config_path)
cfg <- yaml::read_yaml(config_path)

## ----------------------------------------------------------------------
## 4) Resolve paths from config
## ----------------------------------------------------------------------

# Helper: resolve absolute or config-relative path
resolve_path <- function(path, base_dir) {
  if (is.null(path) || !nzchar(path)) {
    return(NULL)
  }
  ## Absolute if starts with "/" or drive letter
  if (grepl("^(/|[A-Za-z]:)", path)) {
    normalizePath(path, mustWork = FALSE)
  } else {
    normalizePath(file.path(base_dir, path), mustWork = FALSE)
  }
}

config_dir <- normalizePath(dirname(config_path), mustWork = TRUE)

if (is.null(cfg$project_root) || !nzchar(cfg$project_root)) {
  stop("Config file must define 'project_root'.")
}
if (is.null(cfg$pipeline_root) || !nzchar(cfg$pipeline_root)) {
  stop("Config file must define 'pipeline_root'.")
}

project_root  <- resolve_path(cfg$project_root,  base_dir = config_dir)
pipeline_root <- resolve_path(cfg$pipeline_root, base_dir = config_dir)

if (!dir.exists(project_root)) {
  stop("Project root does not exist: ", project_root,
       "\nPlease create it or correct 'project_root' in config.")
}
if (!dir.exists(pipeline_root)) {
  stop("Pipeline root does not exist: ", pipeline_root,
       "\nPlease create it or correct 'pipeline_root' in config.")
}

## Set working directory to project_root
setwd(project_root)
message("Project structure OK. Working directory set to: ", getwd())

## ----------------------------------------------------------------------
## 5) Check project structure
## ----------------------------------------------------------------------

required_root_dirs <- c("cluster", "config", "logs", "output")
dir_project_paths  <- file.path(project_root, required_root_dirs)
missing_project_dirs <- required_root_dirs[!dir.exists(dir_project_paths)]

if (length(missing_project_dirs) > 0L) {
  for (d in missing_project_dirs) {
    dir_to_create <- file.path(project_root, d)
    dir.create(dir_to_create, recursive = TRUE, showWarnings = FALSE)
  }
  
  stop(
    "Project root '", project_root,
    "' was missing required subdirectories. ",
    "The following directories were created: ",
    paste(missing_project_dirs, collapse = ", "),
    "\nPlease check them (especially 'config') and rerun."
  )
}

## ----------------------------------------------------------------------
## 6) Validate config parameters
## ----------------------------------------------------------------------

if (is.null(cfg$sets) || !is.list(cfg$sets) || length(cfg$sets) == 0) {
  stop("cfg$sets must be a non-empty list")
}

if (!is.null(cfg$de$reference) && !cfg$de$reference %in% names(cfg$sets)) {
  stop("Reference condition '", cfg$de$reference, "' not found in cfg$sets")
}

if (!is.null(cfg$de$padj) && (cfg$de$padj <= 0 || cfg$de$padj > 1)) {
  stop("cfg$de$padj must be between 0 and 1, got: ", cfg$de$padj)
}

if (is.null(cfg$kallisto_dir)) {
  stop("cfg$kallisto_dir must be defined")
}

## ----------------------------------------------------------------------
## 7) Set up paths and directories
## ----------------------------------------------------------------------

# Kallisto directory
kallisto_dir <- resolve_path(cfg$kallisto_dir, base_dir = config_dir)
kallisto_dir <- normalizePath(kallisto_dir, mustWork = TRUE)

# Output directory
output_dir <- file.path(project_root, "output")
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

# Resources / caches (relative to pipeline_root)
rds_dir <- if (!is.null(cfg$rds_dir)) {
  file.path(pipeline_root, cfg$rds_dir)
} else {
  file.path(pipeline_root, "resources", "rds")
}

tx2gene_rds   <- file.path(rds_dir, cfg$cache$tx2gene)
msigdb_c5_rds <- file.path(rds_dir, cfg$msigdb_c5)

message("Project root: ", project_root)
message("Pipeline root: ", pipeline_root)
message("Kallisto directory: ", kallisto_dir)
message("Output directory: ", output_dir)
message("tx2gene RDS: ", tx2gene_rds)
message("MSigDB C5 RDS: ", msigdb_c5_rds)

## ----------------------------------------------------------------------
## 8) Global analysis parameters from YAML
## ----------------------------------------------------------------------

DE_LFC   <- cfg$de$lfc
DE_PADJ  <- cfg$de$padj
DE_QVAL  <- cfg$de$q_value

GO_ONTOLOGY         <- cfg$go$ontology
GO_SIMPLIFY_CUTOFF  <- cfg$go$simplify_cutoff
GO_COUNT_MIN        <- cfg$go$count_min
GO_COUNT_MAX        <- cfg$go$count_max

COLOR_KO <- cfg$colors  
GO_TOP_N <- if (!is.null(cfg$go$top_n)) cfg$go$top_n else 5L

FGSEA_NPERM        <- cfg$fgsea$nperm
FGSEA_TOP_N        <- cfg$fgsea$top_n
FGSEA_PADJ_MAX     <- cfg$fgsea$padj_max
FGSEA_ABS_NES_MIN  <- cfg$fgsea$abs_nes_min
FGSEA_MAX_PATHWAYS <- cfg$fgsea$max_pathways

## ----------------------------------------------------------------------
## 9) Samples and mapping to Kallisto folders
## ----------------------------------------------------------------------

sets <- cfg$sets
conditions <- names(sets)
if (is.null(conditions) || length(conditions) == 0) {
  stop("No 'sets' defined in config.yml.")
}

samples <- unlist(sets, use.names = FALSE)
sample_conditions <- rep(conditions, lengths(sets))
sample_info <- data.frame(
  sample    = samples,
  condition = sample_conditions,
  stringsAsFactors = FALSE
)
rownames(sample_info) <- sample_info$sample

# List Kallisto subdirectories
all_dirs <- list.dirs(kallisto_dir, full.names = FALSE, recursive = FALSE)
if (length(all_dirs) == 0) {
  stop("No subdirectories found in Kallisto dir: ", kallisto_dir)
}

sample_dirs <- setNames(character(length(samples)), samples)

for (s in samples) {
  prefix <- paste0(s, "_")
  matches <- all_dirs[startsWith(all_dirs, prefix)]
  if (length(matches) == 0L) {
    stop("No Kallisto folder found for sample '", s,
         "' (expected something like '", s, "_XXXX').")
  }
  if (length(matches) > 1L) {
    stop("Multiple Kallisto folders match sample '", s, "': ",
         paste(matches, collapse = ", "))
  }
  sample_dirs[s] <- matches
}

kallisto_paths <- file.path(kallisto_dir, sample_dirs, "abundance.tsv")
names(kallisto_paths) <- names(sample_dirs)

# Simple check that all files exist
missing_tsv <- kallisto_paths[!file.exists(kallisto_paths)]
if (length(missing_tsv) > 0L) {
  stop("These Kallisto abundance.tsv files are missing:\n",
       paste(missing_tsv, collapse = "\n"))
}

# Store sample info in a data frame for downstream use (DESeq2 colData)
SAMPLE_INFO <- data.frame(
  sample    = samples,
  condition = sample_conditions,
  row.names = samples,
  stringsAsFactors = FALSE
)

## Make configuration and roots available to sourced scripts
assign("cfg",           cfg,           envir = .GlobalEnv)
assign("PROJECT_ROOT",  project_root,  envir = .GlobalEnv)
assign("PIPELINE_ROOT", pipeline_root, envir = .GlobalEnv)

## These objects are now global and can be used by the helper scripts:
##   kallisto_paths : named vector sample -> abundance.tsv path
##   SAMPLE_INFO    : sample / condition table
##   output_dir     : where to write all results
##   tx2gene_rds    : cached tx2gene if you use it
##   msigdb_c5_rds  : cached MSigDB if you use it
##   DE_LFC, DE_PADJ, GO_* : thresholds
##   COLOR_KO       : condition colors

## ----------------------------------------------------------------------
## 10) Start R log file
## ----------------------------------------------------------------------

log_dir <- file.path(project_root, "logs")

log_file <- file.path(
  log_dir,
  paste0("DE_pipeline_R_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log")
)
message("R log file: ", log_file)

zz <- file(log_file, open = "wt")
sink(zz, type = "output", split = TRUE)
sink(zz, type = "message")

message("DE Pipeline v2 started")
message("Project root: ", project_root)
message("Pipeline root: ", pipeline_root)
message("Config file: ", config_path)
message("Kallisto directory: ", kallisto_dir)
message("Output directory: ", output_dir)
cat("\n")

## ----------------------------------------------------------------------
## 11) Source shared utilities
## ----------------------------------------------------------------------

shared_utils_path <- file.path(dirname(pipeline_root), "shared", "99_utils.R")
if (file.exists(shared_utils_path)) {
  message("Sourcing shared utilities: ", shared_utils_path)
  source(shared_utils_path)
} else {
  stop("Could not find shared/99_utils.R at: ", shared_utils_path)
}

## ----------------------------------------------------------------------
## 12) Source and run numbered step scripts
## ----------------------------------------------------------------------

steps_dir <- file.path(pipeline_root, "scripts", "Differential_expression_scripts")
if (!dir.exists(steps_dir)) {
  stop("Steps directory not found: ", steps_dir,
       "\nCheck 'pipeline_root' in config.yml.")
}

step_files <- list.files(
  steps_dir,
  pattern    = "^[0-9].+\\.R$",
  full.names = TRUE
)
step_files <- sort(step_files)

if (length(step_files) == 0L) {
  stop("No step scripts found in: ", steps_dir)
}

# Check if early stop is requested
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
  
  # Check if we should stop after this step
  if (!is.null(stop_after_step) && grepl(stop_after_step, step_name, fixed = TRUE)) {
    message("\nPipeline stopped after step: ", step_name, " (as requested in config: stop_after_step = ", stop_after_step, ")")
    message("You can inspect the results and then remove or modify 'stop_after_step' in config.yml to continue.")
    break
  }
}

if (is.null(stop_after_step) || !grepl(stop_after_step, step_name, fixed = TRUE)) {
  message("\nAll steps completed successfully.")
}

## ----------------------------------------------------------------------
## 13) Close log file
## ----------------------------------------------------------------------

sink(type = "message")
sink(type = "output")
close(zz)


