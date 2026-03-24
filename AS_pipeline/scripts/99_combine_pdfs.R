# Step 99: Combine PDF files per folder and create master PDF.
#
# This script combines all PDF files in each output folder into a single PDF
# per folder, and then creates a master PDF containing all plots.

message("Step 99: Combining PDF files")

## Check if pdftools is available ----------------------------------------------
if (!requireNamespace("pdftools", quietly = TRUE)) {
  warning("Package 'pdftools' not available. Install with: install.packages('pdftools')")
  message("Skipping PDF combination step")
  quit(save = "no", status = 0)
}

library(pdftools)

## Get project root ------------------------------------------------------------
project_output <- file.path(PROJECT_ROOT, "output")

if (!dir.exists(project_output)) {
  stop("Output directory does not exist: ", project_output)
}

## Function to find all PDF files in a directory -------------------------------
find_pdfs <- function(dir_path) {
  pdf_files <- list.files(dir_path, pattern = "\\.pdf$", full.names = TRUE, recursive = TRUE)
  # Exclude already-combined PDFs
  pdf_files <- pdf_files[!grepl("_combined\\.pdf$|_all_plots\\.pdf$", pdf_files)]
  pdf_files
}

## Function to combine PDFs in a directory -------------------------------------
combine_pdfs_in_dir <- function(dir_path, output_name = "combined_plots.pdf") {
  pdf_files <- find_pdfs(dir_path)
  
  if (length(pdf_files) == 0) {
    message(sprintf("No PDF files found in %s", dir_path))
    return(invisible(NULL))
  }
  
  # Sort files for consistent ordering
  pdf_files <- sort(pdf_files)
  
  output_file <- file.path(dir_path, output_name)
  
  tryCatch({
    pdftools::pdf_combine(pdf_files, output = output_file)
    message(sprintf("Combined %d PDFs in %s -> %s", length(pdf_files), basename(dir_path), output_name))
  }, error = function(e) {
    warning(sprintf("Failed to combine PDFs in %s: %s", dir_path, e$message))
  })
  
  invisible(output_file)
}

## Combine PDFs in each output subdirectory ------------------------------------
output_dirs <- list.dirs(project_output, recursive = FALSE)

for (output_dir in output_dirs) {
  dir_name <- basename(output_dir)
  message(sprintf("Processing directory: %s", dir_name))
  
  # Combine PDFs in this directory
  combine_pdfs_in_dir(output_dir, paste0(dir_name, "_combined_plots.pdf"))
  
  # Also check subdirectories
  subdirs <- list.dirs(output_dir, recursive = FALSE)
  for (subdir in subdirs) {
    subdir_name <- basename(subdir)
    combine_pdfs_in_dir(subdir, paste0(subdir_name, "_combined_plots.pdf"))
  }
}

## Create master PDF with all plots --------------------------------------------
all_pdfs <- find_pdfs(project_output)
all_pdfs <- sort(all_pdfs)

if (length(all_pdfs) > 0) {
  master_pdf <- file.path(project_output, "all_plots_combined.pdf")
  
  tryCatch({
    pdftools::pdf_combine(all_pdfs, output = master_pdf)
    message(sprintf("Created master PDF with %d plots: %s", length(all_pdfs), master_pdf))
  }, error = function(e) {
    warning(sprintf("Failed to create master PDF: %s", e$message))
  })
} else {
  message("No PDF files found to combine into master PDF")
}

message("Step 99 completed")


