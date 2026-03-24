#!/usr/bin/env Rscript
# run_steps_10_99.R
#
# Script to run only steps 10, 10b and 99 (RBP intersection, detailed analysis, and PDF combination)
# This assumes all previous steps have completed successfully.
# This script sources the main AS_main.R setup code to ensure proper environment.

# Get config path from command line or use default
args <- commandArgs(trailingOnly = TRUE)
config_path <- if (length(args) >= 1L) args[1] else "config/config.yml"

# Source the main script setup (this will set up all the environment)
# We'll source it up to the point where it's ready to run steps
source_until_steps <- function() {
  # Read the main script and execute it up to the step execution part
  main_script <- "/hdd/home/roman/RNAseq/AS_pipeline_cursor/scripts/AS_main.R"
  
  # Read and evaluate the setup portion
  lines <- readLines(main_script)
  
  # Find where step execution starts (line with "## 8) Source and run numbered step scripts")
  step_start <- grep("## 8) Source and run numbered step scripts", lines)
  
  if (length(step_start) > 0) {
    # Execute everything up to (but not including) step execution
    setup_code <- paste(lines[1:(step_start-1)], collapse = "\n")
    eval(parse(text = setup_code), envir = .GlobalEnv)
  } else {
    stop("Could not find step execution section in AS_main.R")
  }
}

# Run the setup
source_until_steps()

# Now run just steps 10, 10b and 99
pipeline_root <- get("pipeline_root", envir = .GlobalEnv)
PROJECT_ROOT <- get("PROJECT_ROOT", envir = .GlobalEnv)

# Load required objects from previous steps
message("Loading objects from previous steps...")

# Load FILTERED_EVENTS from step 01
filtered_rds <- file.path(PROJECT_ROOT, "output", "01_filter", "filtered_splicing_tables.rds")
if (file.exists(filtered_rds)) {
  filtered_tables <- readRDS(filtered_rds)
  assign("FILTERED_EVENTS", filtered_tables, envir = .GlobalEnv)
  message(sprintf("Loaded FILTERED_EVENTS from %s", filtered_rds))
} else {
  stop("FILTERED_EVENTS RDS file not found. Please run step 01 first.")
}

# Load EVENT_SPLITS from step 03 (if needed)
event_splits_rds <- file.path(PROJECT_ROOT, "output", "03_event_types", "event_splits.rds")
if (file.exists(event_splits_rds)) {
  event_splits <- readRDS(event_splits_rds)
  assign("EVENT_SPLITS", event_splits, envir = .GlobalEnv)
  message("Loaded EVENT_SPLITS")
}

# Load EVENT_MEMBERSHIP from step 06 (if needed)
membership_rds <- file.path(PROJECT_ROOT, "output", "06_event_overlap", "event_membership_matrices.rds")
if (file.exists(membership_rds)) {
  membership_matrices <- readRDS(membership_rds)
  assign("EVENT_MEMBERSHIP", membership_matrices, envir = .GlobalEnv)
  message("Loaded EVENT_MEMBERSHIP")
}

# Load GO_RESULTS from step 05 (if needed)
go_rds <- file.path(PROJECT_ROOT, "output", "05_go_fgsea", "go_results.rds")
if (file.exists(go_rds)) {
  go_results <- readRDS(go_rds)
  assign("GO_RESULTS", go_results, envir = .GlobalEnv)
  message("Loaded GO_RESULTS")
}

message("\n--- Running step: 10_rbp_intersection_analysis.R ---")
source(file.path(pipeline_root, "scripts", "10_rbp_intersection_analysis.R"), chdir = FALSE)
message("Completed step: 10_rbp_intersection_analysis.R")

message("\n--- Running step: 10b_rbp_detailed_analysis.R ---")
source(file.path(pipeline_root, "scripts", "10b_rbp_detailed_analysis.R"), chdir = FALSE)
message("Completed step: 10b_rbp_detailed_analysis.R")

message("\n--- Running step: 99_combine_pdfs.R ---")
source(file.path(pipeline_root, "scripts", "99_combine_pdfs.R"), chdir = FALSE)
message("Completed step: 99_combine_pdfs.R")

message("\nSteps 10, 10b and 99 completed successfully.")
