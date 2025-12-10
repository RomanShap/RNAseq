# #!/usr/bin/env Rscript
# # AS_main.R
# # Main orchestrator for the alternative splicing (AS) pipeline.
# #
# # This script reads a YAML configuration file, sets up paths and logging,
# # and sequentially sources numbered step scripts located in
# # `scripts/Alternative_splicing_scripts`.  It expects the current working
# # directory to be the project root where `config/`, `logs/` and
# # `output/` reside.  The pipeline root is inferred from the location of this
# # file.

# ## -------------------------------------------------------------------
# ## Load required libraries for the AS pipeline
# ## -------------------------------------------------------------------
# suppressPackageStartupMessages({
#   # library(optparse)        # command-line parsing
#   library(yaml)            # configuration files

#   library(dplyr)           # data manipulation
#   library(readr)           # fast I/O
#   library(tidyr)           # data reshaping
#   library(stringr)         # string utilities
#   library(purrr)           # functional programming helpers
#   library(forcats)         # factor handling

#   library(ggplot2)         # plotting
#   # library(ggrepel)       # uncomment if you use repelled labels

#   ## For overlaps/UpSet plots
#   library(ComplexUpset)

#   ## For heatmaps and similar visualizations
#   library(ComplexHeatmap)
#   library(circlize)

#   ## For GO/functional enrichment (if used in this pipeline)
#   library(clusterProfiler)
#   library(org.Hs.eg.db)
# })
# suppressMessages({
#   if (!requireNamespace("yaml", quietly = TRUE)) {
#     stop("Package 'yaml' is required but not installed")
#   }
# })

# ## Determine configuration file ------------------------------------------------
# args <- commandArgs(trailingOnly = TRUE)
# if (length(args) < 1) {
#   stop("Usage: Rscript AS_main.R /path/to/config.yml")
# }
# config_path <- normalizePath(args[[1]], mustWork = TRUE)

# ## Determine project root and pipeline root -----------------------------------
# # The project root is the current working directory.  All outputs will be
# # written under this directory.
# project_root <- normalizePath(getwd(), mustWork = TRUE)

# # Determine the directory of this script by parsing the --file argument
# get_script_path <- function() {
#   cmd_args <- commandArgs(trailingOnly = FALSE)
#   file_arg <- grep("^--file=", cmd_args, value = TRUE)
#   if (length(file_arg) == 0) {
#     return(NULL)
#   }
#   return(normalizePath(sub("^--file=", "", file_arg)))
# }
# this_file <- get_script_path()
# if (!is.null(this_file)) {
#   pipeline_root <- normalizePath(dirname(this_file), mustWork = TRUE)
# } else {
#   # Fallback: assume AS_main.R resides in the working directory
#   pipeline_root <- normalizePath(file.path(project_root, "AS_pipeline_v2"), mustWork = FALSE)
# }

# ## Create required directories -------------------------------------------------
# dirs_to_create <- c("cluster", "config", "logs", "output")
# for (d in dirs_to_create) {
#   dir_path <- file.path(project_root, d)
#   if (!dir.exists(dir_path)) {
#     dir.create(dir_path, recursive = TRUE)
#     message(sprintf("Created directory: %s", dir_path))
#   }
# }

# ## Read configuration ----------------------------------------------------------
# cfg <- yaml::read_yaml(config_path)
# message(sprintf("Loaded configuration from %s", config_path))

# ## Set up global environment ---------------------------------------------------
# # Make the configuration accessible to all sourced scripts via a global
# # variable.  The scripts will reference `cfg` directly.
# assign("cfg", cfg, envir = .GlobalEnv)

# # Define project and pipeline roots globally as well
# assign("PROJECT_ROOT", project_root, envir = .GlobalEnv)
# assign("PIPELINE_ROOT", pipeline_root, envir = .GlobalEnv)

# # ## Open log file ---------------------------------------------------------------
# # log_file <- file.path(project_root, "logs", sprintf("AS_pipeline_%s.log", format(Sys.time(), "%Y%m%d_%H%M%S")))
# # log_con <- file(log_file, open = "wt")
# # sink(log_con, type = "output", split = TRUE)
# # sink(log_con, type = "message", append = TRUE, split = TRUE)
# # message("Alternative Splicing Pipeline v2 started")
# # message(sprintf("Project root: %s", project_root))
# # message(sprintf("Pipeline root: %s", pipeline_root))
# ## ----------------------------------------------------------------------
# ## Start R log file
# ## ----------------------------------------------------------------------

# log_dir <- file.path(project_root, "logs")
# if (!dir.exists(log_dir)) {
#   dir.create(log_dir, recursive = TRUE, showWarnings = FALSE)
# }

# log_file <- file.path(
#   log_dir,
#   paste0("AS_pipeline_R_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log")
# )
# message("R log file   : ", log_file)

# zz <- file(log_file, open = "wt")

# ## Send normal output both to console and log file
# sink(zz, type = "output", split = TRUE)

# ## Redirect messages to the log file
# sink(zz, type = "message")

# message("Alternative Splicing Pipeline v2 started")
# message("Project root : ", project_root)
# message("Pipeline root: ", pipeline_root)
# message("Config file  : ", config_path)

# if (!is.null(cfg$vast_tools_dir)) {
#   message("VAST-TOOLS dir: ", cfg$vast_tools_dir)
# }
# cat("\n")


# ## Source helper utilities -----------------------------------------------------
# # Load common utilities from the shared repository.  This file must exist
# # relative to the pipeline root (e.g. ../shared/99_utils.R).  You may need
# # to adjust this path depending on your repository structure.
# shared_utils_path <- file.path(dirname(pipeline_root), "shared", "99_utils.R")
# if (file.exists(shared_utils_path)) {
#   source(shared_utils_path)
#   message(sprintf("Sourced shared utilities from %s", shared_utils_path))
# } else {
#   warning(sprintf("Could not find shared/99_utils.R at %s", shared_utils_path))
# }

# # Load splicing‑specific utilities
# splicing_utils_path <- file.path(pipeline_root, "scripts", "Alternative_splicing_scripts", "99_utils_as.R")
# if (file.exists(splicing_utils_path)) {
#   source(splicing_utils_path)
#   message(sprintf("Sourced splicing utilities from %s", splicing_utils_path))
# } else {
#   stop(sprintf("Required file not found: %s", splicing_utils_path))
# }

# ## Source and run step scripts -------------------------------------------------
# # Identify all step scripts in the Alternative_splicing_scripts folder.  Files
# # starting with two digits followed by an underscore are considered steps and
# # are executed in lexicographical order.  The utility file 99_utils_as.R is
# # skipped.
# steps_dir <- file.path(pipeline_root, "scripts", "Alternative_splicing_scripts")
# step_files <- list.files(steps_dir, pattern = "^[0-9]{2}_.+\\.R$", full.names = TRUE)
# step_files <- sort(step_files)

# for (step_file in step_files) {
#   step_name <- basename(step_file)
#   message(sprintf("\n--- Running step: %s ---", step_name))
#   source(step_file)
#   message(sprintf("Completed step: %s", step_name))
# }

# message("\nAll steps completed successfully")
# sink(type = "message")
# sink(type = "output")
# close(log_con)
#!/usr/bin/env Rscript
## AS_main.R
## Entry point for VAST-TOOLS-based alternative splicing pipeline.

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
  library(stringr)
  library(purrr)
  library(forcats)

  library(ggplot2)
  # library(ggrepel)   # enable if repelled labels are needed

  ## Overlaps / UpSet plots
  library(ComplexUpset)

  ## Heatmaps and similar visualizations
  library(ComplexHeatmap)
  library(circlize)

  ## GO / functional enrichment
  library(clusterProfiler)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

## ----------------------------------------------------------------------
## 2) Collect input arguments and read config
## ----------------------------------------------------------------------

args <- commandArgs(trailingOnly = TRUE)

## If no argument is provided, default to config/config.yml
config_path <- if (length(args) >= 1L) args[1] else "config/config.yml"

if (!file.exists(config_path)) {
  stop("Config file not found: ", config_path)
}

## Normalize path and remember directory containing the config
config_path <- normalizePath(config_path, mustWork = TRUE)
config_dir  <- normalizePath(dirname(config_path), mustWork = TRUE)

message("Using config: ", config_path)

cfg <- yaml::read_yaml(config_path)

## ----------------------------------------------------------------------
## 3) Resolve project_root and pipeline_root from YAML
## ----------------------------------------------------------------------

## Helper: resolve absolute or config-relative path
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

## ----------------------------------------------------------------------
## 4) Check project structure (cluster, config, logs, output)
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

## Check that AS scripts directory exists under pipeline_root
steps_dir <- file.path(pipeline_root, "scripts")
if (!dir.exists(steps_dir)) {
  stop("Steps directory not found: ", steps_dir,
       "\nCheck 'pipeline_root' in config.yml.")
}

## Set working directory to project_root (as in DE pipeline)
setwd(project_root)
message("Project structure OK. Working directory set to: ", getwd())

## ----------------------------------------------------------------------
## 5) Global objects used by step scripts
## ----------------------------------------------------------------------

## Make configuration and roots available to sourced scripts
assign("cfg",           cfg,           envir = .GlobalEnv)
assign("PROJECT_ROOT",  project_root,  envir = .GlobalEnv)
assign("PIPELINE_ROOT", pipeline_root, envir = .GlobalEnv)

## ----------------------------------------------------------------------
## 6) Start R log file (same pattern as DE pipeline)
## ----------------------------------------------------------------------

log_dir <- file.path(project_root, "logs")
log_file <- file.path(
  log_dir,
  paste0("AS_pipeline_R_", format(Sys.time(), "%Y%m%d_%H%M%S"), ".log")
)
message("R log file   : ", log_file)

zz <- file(log_file, open = "wt")

## Send normal output both to console and log file
sink(zz, type = "output", split = TRUE)

## Redirect messages to the log file
sink(zz, type = "message")

message("Alternative Splicing Pipeline v2 started")
message("Project root : ", project_root)
message("Pipeline root: ", pipeline_root)
message("Config file  : ", config_path)

if (!is.null(cfg$vast_tools_dir)) {
  message("VAST-TOOLS dir: ", cfg$vast_tools_dir)
}
cat("\n")
## ----------------------------------------------------------------------
## 7) Source helper utilities
## ----------------------------------------------------------------------

## shared/99_utils.R is expected in the parent of pipeline_root
shared_utils_path <- file.path(dirname(pipeline_root), "shared", "99_utils.R")
if (file.exists(shared_utils_path)) {
  message("Sourcing shared utilities: ", shared_utils_path)
  source(shared_utils_path)
} else {
  stop("Could not find shared/99_utils.R at: ", shared_utils_path)
}

## AS-specific utilities
splicing_utils_path <- file.path(
  pipeline_root, "scripts", "99_utils_as.R"
)
if (file.exists(splicing_utils_path)) {
  message("Sourcing AS utilities: ", splicing_utils_path)
  source(splicing_utils_path)
} else {
  stop("Required file not found: ", splicing_utils_path)
}

## ----------------------------------------------------------------------
## 8) Source and run numbered step scripts
## ----------------------------------------------------------------------

step_files <- list.files(
  steps_dir,
  pattern    = "^[0-9]{2}_.+\\.R$",
  full.names = TRUE
)
step_files <- sort(step_files)

if (length(step_files) == 0L) {
  stop("No step scripts found in: ", steps_dir)
}

for (step_file in step_files) {
  step_name <- basename(step_file)
  message("\n--- Running step: ", step_name, " ---")
  source(step_file, chdir = FALSE)
  message("Completed step: ", step_name)
}

message("\nAll steps completed successfully.")

## ----------------------------------------------------------------------
## 9) Close log file
## ----------------------------------------------------------------------

sink(type = "message")
sink(type = "output")
close(zz)
