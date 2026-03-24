#!/usr/bin/env Rscript

## render_all_reports.R
## Render the AS HTML report (and related integrated figures) using
## the RNAseq outputs and shared configuration.

suppressPackageStartupMessages({
  library(rmarkdown)
  library(yaml)
})

args <- commandArgs(trailingOnly = TRUE)
shared_config_path <- if (length(args) >= 1L) args[1L] else "../shared/config.yml"

if (!file.exists(shared_config_path)) {
  stop("Shared config not found: ", shared_config_path)
}

cfg_shared <- yaml::read_yaml(shared_config_path)

output_root <- cfg_shared$output_root
as_output_name <- cfg_shared$outputs$as

if (is.null(output_root) || is.null(as_output_name)) {
  stop("Shared config must define output_root and outputs$as.")
}

as_output_dir <- file.path(output_root, as_output_name)

report_rmd <- "AS_Results_Report.Rmd"
if (!file.exists(report_rmd)) {
  stop("AS report Rmd not found in current directory: ", report_rmd)
}

message("Rendering AS HTML report from: ", getwd())
message("Using AS output directory: ", as_output_dir)

render(
  input  = report_rmd,
  output_format = "html_document",
  params = list(
    shared_config_path = normalizePath(shared_config_path, mustWork = TRUE),
    as_output_dir = as_output_dir,
    de_output_dir = file.path(output_root, cfg_shared$outputs$de),
    utr3_output_dir = file.path(output_root, cfg_shared$outputs$utr3),
    ismara_output_dir = file.path(output_root, cfg_shared$outputs$ismara)
  ),
  envir = new.env(parent = globalenv())
)

message("AS HTML report rendering completed.")

