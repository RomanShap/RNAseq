# Step 10: Comprehensive RBP gene intersection analysis.
#
# This script creates:
# - 4 combined heatmaps (1 DE RBPs log2FC, 1 AS RBPs dPSI, 1 DE_AS RBPs log2FC, 1 DE_AS RBPs dPSI)
#   All heatmaps show all conditions on a single heatmap with all genes from all conditions
#   FET proteins (EWSR1, FUS, TAF15) are excluded from all heatmaps
# - 4 tables matching the heatmaps with expression/dPSI values
# - GO enrichment on DE RBPs, AS RBPs, and shared groups
# - UpSet plots for shared DE and AS RBPs
# - GO enrichment on shared groups

message("Step 10: Comprehensive RBP gene intersection analysis")

## Check prerequisites ---------------------------------------------------------
if (!exists("FILTERED_EVENTS", envir = .GlobalEnv)) {
  stop("FILTERED_EVENTS object is missing; please run step 01 first")
}
filtered_tables <- get("FILTERED_EVENTS", envir = .GlobalEnv)

if (!exists("cfg", envir = .GlobalEnv)) {
  stop("'cfg' not found (configuration list).")
}

## Create output directories -----------------------------------------------------
step_output <- ensure_dir(PROJECT_ROOT, "output", "10_rbp_intersection")
heatmap_dir <- ensure_dir(step_output, "heatmaps")
table_dir <- ensure_dir(step_output, "tables")
go_dir <- ensure_dir(step_output, "go_enrichment")
upset_dir <- ensure_dir(step_output, "upset_plots")

## Load required libraries -----------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ComplexHeatmap)
  library(circlize)
  library(ggplot2)
  library(org.Hs.eg.db)
  library(clusterProfiler)
  library(AnnotationDbi)
  library(openxlsx)
})

## Load RBP gene list ----------------------------------------------------------
rbp_file <- "/hdd/home/roman/FETseq/Resourses/RNA_binding_proteins.csv"
if (!file.exists(rbp_file)) {
  stop("RBP file not found: ", rbp_file)
}

rbp_df <- readr::read_csv(rbp_file, show_col_types = FALSE)
rbp_genes <- unique(rbp_df[[1]])  # First column contains gene names
rbp_genes <- rbp_genes[!is.na(rbp_genes) & nzchar(rbp_genes)]
message(sprintf("Loaded %d unique RBP genes from %s", length(rbp_genes), basename(rbp_file)))

## Get AS genes and data from filtered events -----------------------------------
as_genes_by_cond <- list()
as_data_by_cond <- list()

for (cond in names(filtered_tables)) {
  df <- filtered_tables[[cond]]
  gene_col <- intersect(c("GeneName", "GENEID", "GENE"), names(df))
  dpsi_col <- intersect(c("E.dPsi.", "E[dPsi]", "dPsi", "DeltaPSI"), names(df))
  
  if (length(gene_col) > 0) {
    genes <- unique(df[[gene_col[1]]])
    genes <- genes[!is.na(genes) & nzchar(genes)]
    as_genes_by_cond[[cond]] <- genes
    
    # Store AS data for later use
    as_data_by_cond[[cond]] <- df
  }
}

## Get DE genes and data (if available) ----------------------------------------
de_genes_by_cond <- list()
de_data_by_cond <- list()

if (!is.null(cfg$de_as_overlap) && isTRUE(cfg$de_as_overlap$enabled)) {
  de_rds <- cfg$de_as_overlap$de_results_rds
  if (file.exists(de_rds)) {
    de_obj <- readRDS(de_rds)
    
    # Helper to extract DE genes from DE results
    get_de_genes <- function(df, padj_max = 0.05, abs_lfc_min = 0) {
      if (!is.data.frame(df)) return(character(0))
      
      padj_col <- intersect(c("padj", "FDR", "adj.P.Val"), names(df))
      lfc_col  <- intersect(c("log2FoldChange", "logFC"), names(df))
      gene_col <- intersect(c("symbol", "SYMBOL", "gene", "Gene", "gene_name"), names(df))
      
      if (length(gene_col) == 0) {
        gene_col <- rownames(df)
      } else {
        gene_col <- df[[gene_col[1]]]
      }
      
      keep <- rep(TRUE, nrow(df))
      if (length(padj_col)) {
        keep <- keep & !is.na(df[[padj_col[1]]]) & (df[[padj_col[1]]] <= padj_max)
      }
      if (length(lfc_col) && is.finite(abs_lfc_min) && abs_lfc_min > 0) {
        keep <- keep & !is.na(df[[lfc_col[1]]]) & (abs(df[[lfc_col[1]]]) >= abs_lfc_min)
      }
      
      unique(gene_col[keep])
    }
    
    # Extract DE genes and data for each condition
    padj_max <- if (!is.null(cfg$de_as_overlap$de_padj_max)) cfg$de_as_overlap$de_padj_max else 0.05
    abs_lfc_min <- if (!is.null(cfg$de_as_overlap$de_abs_lfc_min)) cfg$de_as_overlap$de_abs_lfc_min else 0
    
    if (is.data.frame(de_obj)) {
      de_genes <- get_de_genes(de_obj, padj_max = padj_max, abs_lfc_min = abs_lfc_min)
      de_genes_by_cond[["all"]] <- de_genes
      de_data_by_cond[["all"]] <- de_obj
    } else if (is.list(de_obj)) {
      for (cond in names(de_obj)) {
        if (is.data.frame(de_obj[[cond]])) {
          de_genes <- get_de_genes(de_obj[[cond]], padj_max = padj_max, abs_lfc_min = abs_lfc_min)
          de_genes_by_cond[[cond]] <- de_genes
          de_data_by_cond[[cond]] <- de_obj[[cond]]
        }
      }
    }
    
    message(sprintf("Loaded DE data for %d conditions", length(de_genes_by_cond)))
  } else {
    warning("DE results RDS not found at: ", de_rds)
  }
} else {
  warning("DE-AS overlap is disabled in config; DE RBP analysis will be limited")
}

## Find intersections for all conditions ---------------------------------------
conditions <- names(filtered_tables)
ko_conditions <- setdiff(conditions, c("WT", "Control", "CTRL"))

# Define FET proteins to exclude from heatmaps
fet_proteins <- c("EWSR1", "FUS", "TAF15")

# Get RBP intersections per condition
rbp_de_by_cond <- list()
rbp_as_by_cond <- list()
rbp_de_as_by_cond <- list()

for (cond in ko_conditions) {
  # RBP ∩ DE
  if (cond %in% names(de_genes_by_cond)) {
    rbp_de_by_cond[[cond]] <- intersect(rbp_genes, de_genes_by_cond[[cond]])
  } else if ("all" %in% names(de_genes_by_cond)) {
    rbp_de_by_cond[[cond]] <- intersect(rbp_genes, de_genes_by_cond[["all"]])
  } else {
    rbp_de_by_cond[[cond]] <- character(0)
  }
  
  # RBP ∩ AS
  if (cond %in% names(as_genes_by_cond)) {
    rbp_as_by_cond[[cond]] <- intersect(rbp_genes, as_genes_by_cond[[cond]])
  } else {
    rbp_as_by_cond[[cond]] <- character(0)
  }
  
  # RBP ∩ DE ∩ AS
  rbp_de_as_by_cond[[cond]] <- intersect(rbp_de_by_cond[[cond]], rbp_as_by_cond[[cond]])
  
  # Exclude FET proteins from all lists
  rbp_de_by_cond[[cond]] <- setdiff(rbp_de_by_cond[[cond]], fet_proteins)
  rbp_as_by_cond[[cond]] <- setdiff(rbp_as_by_cond[[cond]], fet_proteins)
  rbp_de_as_by_cond[[cond]] <- setdiff(rbp_de_as_by_cond[[cond]], fet_proteins)
  
  message(sprintf("%s: RBP∩DE=%d, RBP∩AS=%d, RBP∩DE∩AS=%d (after FET exclusion)", 
                  cond, length(rbp_de_by_cond[[cond]]), 
                  length(rbp_as_by_cond[[cond]]), 
                  length(rbp_de_as_by_cond[[cond]])))
}

## Helper: Get log2FC for a gene from DE data ----------------------------------
get_log2fc <- function(gene, cond, de_data_by_cond) {
  de_df <- NULL
  if (cond %in% names(de_data_by_cond)) {
    de_df <- de_data_by_cond[[cond]]
  } else if ("all" %in% names(de_data_by_cond)) {
    de_df <- de_data_by_cond[["all"]]
  }
  
  if (is.null(de_df)) return(NA_real_)
  
  lfc_col <- intersect(c("log2FoldChange", "logFC"), names(de_df))
  gene_col_de <- intersect(c("symbol", "SYMBOL", "gene", "Gene", "gene_name"), names(de_df))
  
  if (length(lfc_col) == 0) return(NA_real_)
  
  if (length(gene_col_de) == 0) {
    gene_idx <- which(rownames(de_df) == gene)
  } else {
    gene_idx <- which(de_df[[gene_col_de[1]]] == gene)
  }
  
  if (length(gene_idx) > 0) {
    return(de_df[[lfc_col[1]]][gene_idx[1]])
  }
  return(NA_real_)
}

## Helper: Get dPSI for a gene from AS data ------------------------------------
get_dpsi <- function(gene, cond, as_data_by_cond) {
  if (!cond %in% names(as_data_by_cond)) return(NA_real_)
  
  df <- as_data_by_cond[[cond]]
  gene_col <- intersect(c("GeneName", "GENEID", "GENE"), names(df))
  dpsi_col <- intersect(c("E.dPsi.", "E[dPsi]", "dPsi", "DeltaPSI"), names(df))
  
  if (length(gene_col) == 0 || length(dpsi_col) == 0) return(NA_real_)
  
  gene_idx <- which(df[[gene_col[1]]] == gene)
      if (length(gene_idx) > 0) {
    dpsi_vals <- df[[dpsi_col[1]]][gene_idx]
        dpsi_vals <- dpsi_vals[!is.na(dpsi_vals)]
        if (length(dpsi_vals) > 0) {
      return(mean(dpsi_vals))
    }
  }
  return(NA_real_)
}

## Helper: Get AS event type from event ID ------------------------------------
event_type_from_event_id <- function(event_id) {
  if (is.na(event_id) || !nzchar(event_id)) return("UNKNOWN")
  event_id <- as.character(event_id)
  if (grepl("^HsaEX", event_id, ignore.case = TRUE)) return("EX")
  if (grepl("^HsaINT", event_id, ignore.case = TRUE)) return("INT")
  if (grepl("^HsaALTA", event_id, ignore.case = TRUE)) return("ALTA")
  if (grepl("^HsaALTD", event_id, ignore.case = TRUE)) return("ALTD")
  return("OTHER")
}

## Helper: Summarize AS event type for a gene across all conditions ------------
summarise_gene_event_type <- function(gene, as_data_by_cond) {
  event_types <- character(0)
  
  for (cond in names(as_data_by_cond)) {
    df <- as_data_by_cond[[cond]]
    gene_col <- intersect(c("GeneName", "GENEID", "GENE"), names(df))
    event_col <- intersect(c("EVENT", "Event", "event_id"), names(df))
    
    if (length(gene_col) == 0 || length(event_col) == 0) next
    
    gene_idx <- which(df[[gene_col[1]]] == gene)
    if (length(gene_idx) == 0) next
    
    event_ids <- df[[event_col[1]]][gene_idx]
    event_types <- c(event_types, vapply(event_ids, event_type_from_event_id, character(1)))
  }
  
  event_types <- unique(event_types[!is.na(event_types) & nzchar(event_types)])
  if (length(event_types) == 0) return("UNKNOWN")
  
  if (all(event_types %in% "EX")) return("EX")
  if (all(event_types %in% "INT")) return("INT")
  if (all(event_types %in% c("EX", "INT"))) return("EX+INT")
  if (all(event_types %in% c("ALTA", "ALTD"))) return("ALT")
  return("OTHER")
}

## Helper: Build event type labels for a gene list -----------------------------
get_event_types_for_genes <- function(genes, as_data_by_cond) {
  if (length(genes) == 0) return(character(0))
  types <- vapply(genes, summarise_gene_event_type, character(1), as_data_by_cond = as_data_by_cond)
  names(types) <- genes
  types
}

## Helper: Build 0/1 matrix of event type presence (EX, INT, ALTA, ALTD) for dot annotation
get_event_type_dots_matrix <- function(genes, as_data_by_cond) {
  event_cols <- c("EX", "INT", "ALTA", "ALTD")
  out <- matrix(0L, nrow = length(genes), ncol = length(event_cols),
                dimnames = list(genes, event_cols))
  for (g in genes) {
    types <- character(0)
    for (cond in names(as_data_by_cond)) {
      df <- as_data_by_cond[[cond]]
      gene_col <- intersect(c("GeneName", "GENEID", "GENE"), names(df))
      event_col <- intersect(c("EVENT", "Event", "event_id"), names(df))
      if (length(gene_col) == 0 || length(event_col) == 0) next
      gene_idx <- which(df[[gene_col[1]]] == g)
      if (length(gene_idx) == 0) next
      event_ids <- df[[event_col[1]]][gene_idx]
      types <- c(types, vapply(event_ids, event_type_from_event_id, character(1)))
    }
    types <- unique(types[types %in% event_cols])
    for (t in types) out[g, t] <- 1L
  }
  out
}

## Helper: Build 12-column 0/1 matrix: EX, INT, ALTA, ALTD for each of 3 conditions (EWSR1, FUS, TAF)
get_event_type_dots_matrix_12col <- function(genes, as_data_by_cond, cond_order) {
  event_cols <- c("EX", "INT", "ALTA", "ALTD")
  cond_order <- intersect(cond_order, names(as_data_by_cond))
  col_names <- as.vector(outer(event_cols, cond_order, function(etype, c) paste0(etype, "_", c)))
  out <- matrix(0L, nrow = length(genes), ncol = length(col_names), dimnames = list(genes, col_names))
  for (g in genes) {
    for (cond in cond_order) {
      df <- as_data_by_cond[[cond]]
      gene_col <- intersect(c("GeneName", "GENEID", "GENE"), names(df))
      event_col <- intersect(c("EVENT", "Event", "event_id"), names(df))
      if (length(gene_col) == 0 || length(event_col) == 0) next
      gene_idx <- which(df[[gene_col[1]]] == g)
      if (length(gene_idx) == 0) next
      event_ids <- df[[event_col[1]]][gene_idx]
      types <- unique(vapply(event_ids, event_type_from_event_id, character(1)))
      types <- types[types %in% event_cols]
      for (t in types) out[g, paste0(t, "_", cond)] <- 1L
    }
  }
  out
}

## Helper: Get padj for a gene from DE data ------------------------------------
get_padj <- function(gene, cond, de_data_by_cond) {
  de_df <- NULL
  if (cond %in% names(de_data_by_cond)) {
    de_df <- de_data_by_cond[[cond]]
  } else if ("all" %in% names(de_data_by_cond)) {
    de_df <- de_data_by_cond[["all"]]
  }
  
  if (is.null(de_df)) return(NA_real_)
  
  padj_col <- intersect(c("padj", "FDR", "adj.P.Val"), names(de_df))
  gene_col_de <- intersect(c("symbol", "SYMBOL", "gene", "Gene", "gene_name"), names(de_df))
  
  if (length(padj_col) == 0) return(NA_real_)
  
  if (length(gene_col_de) == 0) {
    gene_idx <- which(rownames(de_df) == gene)
        } else {
    gene_idx <- which(de_df[[gene_col_de[1]]] == gene)
        }
  
  if (length(gene_idx) > 0) {
    return(de_df[[padj_col[1]]][gene_idx[1]])
      }
  return(NA_real_)
    }
    
## Helper: Get expression values (baseMean or similar) -------------------------
get_expression <- function(gene, cond, de_data_by_cond) {
    de_df <- NULL
    if (cond %in% names(de_data_by_cond)) {
      de_df <- de_data_by_cond[[cond]]
    } else if ("all" %in% names(de_data_by_cond)) {
      de_df <- de_data_by_cond[["all"]]
    }
    
  if (is.null(de_df)) return(NA_real_)
  
  expr_col <- intersect(c("baseMean", "AveExpr", "logCPM"), names(de_df))
      gene_col_de <- intersect(c("symbol", "SYMBOL", "gene", "Gene", "gene_name"), names(de_df))
  
  if (length(expr_col) == 0) return(NA_real_)
      
      if (length(gene_col_de) == 0) {
    gene_idx <- which(rownames(de_df) == gene)
      } else {
    gene_idx <- which(de_df[[gene_col_de[1]]] == gene)
  }
  
  if (length(gene_idx) > 0) {
    return(de_df[[expr_col[1]]][gene_idx[1]])
  }
  return(NA_real_)
}

## Create heatmaps and tables for each category --------------------------------

# Helper function to determine if clustering is safe
# Clustering requires at least 2 rows with overlapping non-NA values
can_cluster_rows <- function(mat) {
  # #region agent log
  write(paste0('{"sessionId":"debug-session","runId":"run1","hypothesisId":"H4","location":"10_rbp_intersection_analysis.R:289","message":"can_cluster_rows called","data":{"nrow":nrow(mat),"ncol":ncol(mat)},"timestamp":',as.numeric(Sys.time())*1000,'}'), file = "/hdd/home/roman/.cursor/debug.log", append = TRUE)
  # #endregion
  
  if (nrow(mat) < 2) {
    # #region agent log
    write(paste0('{"sessionId":"debug-session","runId":"run1","hypothesisId":"H4","location":"10_rbp_intersection_analysis.R:293","message":"can_cluster_rows: too few rows","data":{"nrow":nrow(mat)},"timestamp":',as.numeric(Sys.time())*1000,'}'), file = "/hdd/home/roman/.cursor/debug.log", append = TRUE)
    # #endregion
    return(FALSE)
  }
  
  # Check for Inf/NaN and replace with NA
  mat[is.infinite(mat)] <- NA_real_
  mat[is.nan(mat)] <- NA_real_
  
  # Count non-NA values per row
  non_na_per_row <- apply(mat, 1, function(x) sum(!is.na(x) & is.finite(x)))
  rows_with_2plus <- sum(non_na_per_row >= 2)
  
  # #region agent log
  write(paste0('{"sessionId":"debug-session","runId":"run1","hypothesisId":"H1,H4","location":"10_rbp_intersection_analysis.R:305","message":"can_cluster_rows: checking rows","data":{"rows_with_2plus":rows_with_2plus,"min_non_na":min(non_na_per_row),"max_non_na":max(non_na_per_row)},"timestamp":',as.numeric(Sys.time())*1000,'}'), file = "/hdd/home/roman/.cursor/debug.log", append = TRUE)
  # #endregion
  
  if (rows_with_2plus < 2) {
    # #region agent log
    write(paste0('{"sessionId":"debug-session","runId":"run1","hypothesisId":"H4","location":"10_rbp_intersection_analysis.R:310","message":"can_cluster_rows: insufficient rows with 2+ values","data":{"rows_with_2plus":rows_with_2plus},"timestamp":',as.numeric(Sys.time())*1000,'}'), file = "/hdd/home/roman/.cursor/debug.log", append = TRUE)
    # #endregion
    return(FALSE)
  }
  
  # Check if we can actually compute a distance matrix without errors
  # We need at least 2 rows with at least 2 overlapping non-NA values each
  # This ensures the distance calculation won't fail
  rows_with_sufficient_overlap <- 0
  for (i in 1:nrow(mat)) {
    # Count how many other rows share at least 2 non-NA columns with this row
    overlap_count <- 0
    for (j in 1:nrow(mat)) {
      if (i != j) {
        shared_cols <- sum(!is.na(mat[i,]) & !is.na(mat[j,]))
        if (shared_cols >= 2) {
          overlap_count <- overlap_count + 1
        }
      }
    }
    if (overlap_count >= 1) {
      rows_with_sufficient_overlap <- rows_with_sufficient_overlap + 1
    }
  }
  
  # #region agent log
  write(paste0('{"sessionId":"debug-session","runId":"run1","hypothesisId":"H4","location":"10_rbp_intersection_analysis.R:325","message":"can_cluster_rows: checking sufficient overlap","data":{"rows_with_sufficient_overlap":rows_with_sufficient_overlap},"timestamp":',as.numeric(Sys.time())*1000,'}'), file = "/hdd/home/roman/.cursor/debug.log", append = TRUE)
  # #endregion
  
  if (rows_with_sufficient_overlap < 2) {
    # #region agent log
    write(paste0('{"sessionId":"debug-session","runId":"run1","hypothesisId":"H4","location":"10_rbp_intersection_analysis.R:330","message":"can_cluster_rows: insufficient rows with 2+ overlapping values","data":{"rows_with_sufficient_overlap":rows_with_sufficient_overlap},"timestamp":',as.numeric(Sys.time())*1000,'}'), file = "/hdd/home/roman/.cursor/debug.log", append = TRUE)
    # #endregion
    return(FALSE)
  }
  
    # Try to actually compute a distance matrix on the FULL matrix to see if it works
    # This is the most reliable check - we need to test the actual matrix that will be clustered
    tryCatch({
      # Remove columns that are all NA (these can't contribute to distance)
      mat_clean <- mat[, apply(mat, 2, function(x) sum(!is.na(x))) > 0, drop = FALSE]
      
      if (ncol(mat_clean) < 2 || nrow(mat_clean) < 2) {
        # #region agent log
        write(paste0('{"sessionId":"debug-session","runId":"run1","hypothesisId":"H5","location":"10_rbp_intersection_analysis.R:350","message":"can_cluster_rows: cleaned matrix too small","data":{"nrow":nrow(mat_clean),"ncol":ncol(mat_clean)},"timestamp":',as.numeric(Sys.time())*1000,'}'), file = "/hdd/home/roman/.cursor/debug.log", append = TRUE)
        # #endregion
        return(FALSE)
      }
      
      # Try computing distance on the FULL matrix - if this fails, clustering will fail
      # Use the same method that ComplexHeatmap likely uses (Euclidean by default)
      dist_result <- tryCatch({
        stats::dist(mat_clean)
      }, error = function(e) {
        # #region agent log
        write(paste0('{"sessionId":"debug-session","runId":"run1","hypothesisId":"H5","location":"10_rbp_intersection_analysis.R:360","message":"can_cluster_rows: distance calculation failed","data":{"error":"',gsub('"','\\"',toString(e)),'"},"timestamp":',as.numeric(Sys.time())*1000,'}'), file = "/hdd/home/roman/.cursor/debug.log", append = TRUE)
        # #endregion
        NULL
      })
      
      if (is.null(dist_result)) {
        # #region agent log
        write(paste0('{"sessionId":"debug-session","runId":"run1","hypothesisId":"H5","location":"10_rbp_intersection_analysis.R:366","message":"can_cluster_rows: distance result is NULL","data":{},"timestamp":',as.numeric(Sys.time())*1000,'}'), file = "/hdd/home/roman/.cursor/debug.log", append = TRUE)
        # #endregion
        return(FALSE)
      }
      
      # Check for Inf/NaN in distance matrix
      if (any(!is.finite(dist_result))) {
        # #region agent log
        write(paste0('{"sessionId":"debug-session","runId":"run1","hypothesisId":"H5","location":"10_rbp_intersection_analysis.R:372","message":"can_cluster_rows: distance contains Inf/NaN","data":{"has_inf":any(is.infinite(dist_result)),"has_nan":any(is.nan(dist_result)),"inf_count":sum(is.infinite(dist_result)),"nan_count":sum(is.nan(dist_result))},"timestamp":',as.numeric(Sys.time())*1000,'}'), file = "/hdd/home/roman/.cursor/debug.log", append = TRUE)
        # #endregion
        return(FALSE)
      }
      
      # Try to compute hclust on the distance matrix - this is what actually fails
      hclust_result <- tryCatch({
        stats::hclust(dist_result, method = "complete")
      }, error = function(e) {
        # #region agent log
        write(paste0('{"sessionId":"debug-session","runId":"run1","hypothesisId":"H5","location":"10_rbp_intersection_analysis.R:382","message":"can_cluster_rows: hclust failed","data":{"error":"',gsub('"','\\"',toString(e)),'"},"timestamp":',as.numeric(Sys.time())*1000,'}'), file = "/hdd/home/roman/.cursor/debug.log", append = TRUE)
        # #endregion
        NULL
      })
      
      if (is.null(hclust_result)) {
        # #region agent log
        write(paste0('{"sessionId":"debug-session","runId":"run1","hypothesisId":"H5","location":"10_rbp_intersection_analysis.R:388","message":"can_cluster_rows: hclust result is NULL","data":{},"timestamp":',as.numeric(Sys.time())*1000,'}'), file = "/hdd/home/roman/.cursor/debug.log", append = TRUE)
        # #endregion
        return(FALSE)
      }
      
      # #region agent log
      write(paste0('{"sessionId":"debug-session","runId":"run1","hypothesisId":"H5","location":"10_rbp_intersection_analysis.R:393","message":"can_cluster_rows: full distance and hclust succeeded","data":{"dist_length":length(dist_result),"nrow":nrow(mat_clean)},"timestamp":',as.numeric(Sys.time())*1000,'}'), file = "/hdd/home/roman/.cursor/debug.log", append = TRUE)
      # #endregion
      return(TRUE)
    }, error = function(e) {
      # #region agent log
      write(paste0('{"sessionId":"debug-session","runId":"run1","hypothesisId":"H5","location":"10_rbp_intersection_analysis.R:397","message":"can_cluster_rows: error in validation","data":{"error":"',gsub('"','\\"',toString(e)),'"},"timestamp":',as.numeric(Sys.time())*1000,'}'), file = "/hdd/home/roman/.cursor/debug.log", append = TRUE)
      # #endregion
      return(FALSE)
    })
}

# Collect all unique genes across conditions for combined heatmaps
all_de_rbp_genes <- unique(unlist(rbp_de_by_cond))
all_as_rbp_genes <- unique(unlist(rbp_as_by_cond))
all_de_as_rbp_genes <- unique(unlist(rbp_de_as_by_cond))

# Event type labels for AS-related heatmaps
event_type_colors <- c(
  EX = "#F8766D",
  INT = "#7CAE00",
  `EX+INT` = "#619CFF",
  ALT = "#00BFC4",
  OTHER = "grey70",
  UNKNOWN = "grey85"
)

# 3-color scale for additional heatmaps: yellow = up, blue = down, grey = none
col_fun_3col <- circlize::colorRamp2(c(-1, 0, 1), c("#1E88E5", "#D3D3D3", "#FFC107"))
padj_max_3col <- if (!is.null(cfg$de_as_overlap$de_padj_max)) cfg$de_as_overlap$de_padj_max else 0.05
abs_lfc_min_3col <- if (!is.null(cfg$de_as_overlap$de_abs_lfc_min)) cfg$de_as_overlap$de_abs_lfc_min else 0
event_types_as <- get_event_types_for_genes(all_as_rbp_genes, as_data_by_cond)
event_types_de_as <- get_event_types_for_genes(all_de_as_rbp_genes, as_data_by_cond)

# 1. DE RBPs heatmaps (log2FC) - Single combined heatmap with all conditions
if (length(all_de_rbp_genes) > 0) {
  # Build matrix: genes x conditions (all conditions)
  mat <- matrix(NA_real_, nrow = length(all_de_rbp_genes), ncol = length(ko_conditions))
  rownames(mat) <- all_de_rbp_genes
  colnames(mat) <- ko_conditions
  
  for (g in all_de_rbp_genes) {
    for (c in ko_conditions) {
      mat[g, c] <- get_log2fc(g, c, de_data_by_cond)
    }
  }
  
  # Filter out rows with all NA values (but keep genes with at least 1 value)
  rows_to_keep <- apply(mat, 1, function(x) {
    non_na_count <- sum(!is.na(x) & is.finite(x))
    non_na_count >= 1  # Keep genes with at least 1 non-NA value (even if only in one condition)
  })
  
  if (sum(rows_to_keep) == 0) {
    warning("All rows filtered out for DE RBPs heatmap; skipping")
  } else {
    mat <- mat[rows_to_keep, , drop = FALSE]
  }
  
  # Create heatmap with missing values as light grey
  if (nrow(mat) > 0) {
    # Check for Inf/NaN and replace with NA
    mat[is.infinite(mat)] <- NA_real_
    mat[is.nan(mat)] <- NA_real_
    
    mat_range <- range(mat, na.rm = TRUE)
    
    # Check if range is valid
    if (!is.finite(mat_range[1]) || !is.finite(mat_range[2]) || mat_range[1] == mat_range[2]) {
      # If range is invalid, use a default range
      if (!is.finite(mat_range[1]) || !is.finite(mat_range[2])) {
        mat_range <- c(-1, 1)
      } else {
        mat_range <- c(mat_range[1] - 0.1, mat_range[2] + 0.1)
      }
    }
    
    col_fun <- circlize::colorRamp2(
      breaks = c(mat_range[1], mat_range[2]),
      colors = c("yellow", "blue")
    )
    
    # Column annotation for conditions
    ha_col <- ComplexHeatmap::HeatmapAnnotation(
      Condition = ko_conditions,
      col = list(Condition = unlist(cfg$colors[ko_conditions])),
      annotation_legend_param = list(title = "Condition")
    )
    
    # #region agent log
    write(paste0('{"sessionId":"debug-session","runId":"run1","hypothesisId":"H3,H4,H5","location":"10_rbp_intersection_analysis.R:365","message":"DE RBPs clustering check","data":{"nrow":nrow(mat),"can_cluster":can_cluster_rows(mat)},"timestamp":',as.numeric(Sys.time())*1000,'}'), file = "/hdd/home/roman/.cursor/debug.log", append = TRUE)
    # #endregion
    
    ht <- ComplexHeatmap::Heatmap(
      mat,
      name = "log2FC",
      col = col_fun,
      na_col = "#D3D3D3",  # Light grey for missing values
      top_annotation = ha_col,
      cluster_rows = can_cluster_rows(mat),  # Only cluster if we have sufficient overlapping data
      cluster_columns = FALSE,
      show_row_names = TRUE,
      row_names_gp = grid::gpar(fontsize = 8),
      column_names_gp = grid::gpar(fontsize = 10),
      heatmap_legend_param = list(title = "log2FC")
    )
  
    pdf_path <- file.path(heatmap_dir, "DE_RBPs_log2FC_all.pdf")
    png_path <- file.path(heatmap_dir, "DE_RBPs_log2FC_all.png")
    
    pdf(pdf_path, width = 10, height = max(6, nrow(mat) * 0.15))
    ComplexHeatmap::draw(ht)
    dev.off()
    
    png(png_path, width = 2000, height = max(1200, nrow(mat) * 30), res = 300)
    ComplexHeatmap::draw(ht)
    dev.off()
    
    message(sprintf("Saved combined DE RBPs heatmap with %d genes", nrow(mat)))

    # 3-color DE RBPs heatmap (yellow = up, blue = down, grey = none)
    dir_mat <- matrix(0, nrow = nrow(mat), ncol = ncol(mat))
    rownames(dir_mat) <- rownames(mat)
    colnames(dir_mat) <- colnames(mat)
    for (g in rownames(mat)) {
      for (c in colnames(mat)) {
        lfc <- mat[g, c]
        padj <- get_padj(g, c, de_data_by_cond)
        if (!is.na(lfc) && !is.na(padj) && is.finite(lfc) && padj < padj_max_3col) {
          if (lfc >= abs_lfc_min_3col) dir_mat[g, c] <- 1
          else if (lfc <= -abs_lfc_min_3col) dir_mat[g, c] <- -1
        }
      }
    }
    ht_3col <- ComplexHeatmap::Heatmap(
      dir_mat,
      name = "Direction",
      col = col_fun_3col,
      na_col = "#D3D3D3",
      top_annotation = ha_col,
      cluster_rows = can_cluster_rows(mat),
      cluster_columns = FALSE,
      show_row_names = TRUE,
      row_names_gp = grid::gpar(fontsize = 8),
      column_names_gp = grid::gpar(fontsize = 10),
      heatmap_legend_param = list(title = "Direction", at = c(-1, 0, 1), labels = c("Down", "None", "Up"))
    )
    pdf(file.path(heatmap_dir, "DE_RBPs_log2FC_all_3col.pdf"), width = 10, height = max(6, nrow(mat) * 0.15))
    ComplexHeatmap::draw(ht_3col)
    dev.off()
    png(file.path(heatmap_dir, "DE_RBPs_log2FC_all_3col.png"), width = 2000, height = max(1200, nrow(mat) * 30), res = 300)
    ComplexHeatmap::draw(ht_3col)
    dev.off()
    
    # Create table (use original gene list, not filtered)
    table_data <- data.frame(
      Gene = all_de_rbp_genes,
      stringsAsFactors = FALSE
    )
    
    # Rebuild full matrix for table
    mat_full <- matrix(NA_real_, nrow = length(all_de_rbp_genes), ncol = length(ko_conditions))
    rownames(mat_full) <- all_de_rbp_genes
    colnames(mat_full) <- ko_conditions
    for (g in all_de_rbp_genes) {
      for (c in ko_conditions) {
        mat_full[g, c] <- get_log2fc(g, c, de_data_by_cond)
      }
    }
    
    for (c in ko_conditions) {
      table_data[[paste0("log2FC_", c)]] <- mat_full[all_de_rbp_genes, c]
      table_data[[paste0("padj_", c)]] <- sapply(all_de_rbp_genes, function(g) get_padj(g, c, de_data_by_cond))
      table_data[[paste0("expression_", c)]] <- sapply(all_de_rbp_genes, function(g) get_expression(g, c, de_data_by_cond))
    }
    
    table_tsv <- file.path(table_dir, "DE_RBPs_log2FC_all.tsv")
    table_xlsx <- file.path(table_dir, "DE_RBPs_log2FC_all.xlsx")
    readr::write_tsv(table_data, table_tsv)
    openxlsx::write.xlsx(table_data, table_xlsx, rowNames = FALSE)
  } else {
    message("No valid rows for DE RBPs heatmap after filtering; skipping")
  }
} else {
  message("No DE RBPs found across all conditions; skipping heatmap")
}

# 2. AS RBPs heatmaps (dPSI) - Single combined heatmap with all conditions
if (length(all_as_rbp_genes) > 0) {
  # Build matrix: genes x conditions
  mat <- matrix(NA_real_, nrow = length(all_as_rbp_genes), ncol = length(ko_conditions))
  rownames(mat) <- all_as_rbp_genes
  colnames(mat) <- ko_conditions
  
  for (g in all_as_rbp_genes) {
    for (c in ko_conditions) {
      mat[g, c] <- get_dpsi(g, c, as_data_by_cond)
    }
  }
  
  # Filter out rows with all NA values (but keep genes with at least 1 value)
  rows_to_keep <- apply(mat, 1, function(x) {
    non_na_count <- sum(!is.na(x) & is.finite(x))
    non_na_count >= 1  # Keep genes with at least 1 non-NA value (even if only in one condition)
  })
  
  # #region agent log
  write(paste0('{"sessionId":"debug-session","runId":"run1","hypothesisId":"H1,H3,H4","location":"10_rbp_intersection_analysis.R:420","message":"AS RBPs matrix stats before filtering","data":{"total_genes":length(all_as_rbp_genes),"rows_to_keep":sum(rows_to_keep),"total_rows":nrow(mat),"has_inf":any(is.infinite(mat)),"has_nan":any(is.nan(mat)),"has_na":any(is.na(mat))},"timestamp":',as.numeric(Sys.time())*1000,'}'), file = "/hdd/home/roman/.cursor/debug.log", append = TRUE)
  # #endregion
  
  if (sum(rows_to_keep) == 0) {
    warning("All rows filtered out for AS RBPs heatmap; skipping")
  } else {
    mat <- mat[rows_to_keep, , drop = FALSE]
    
    # #region agent log
    non_na_per_row <- apply(mat, 1, function(x) sum(!is.na(x) & is.finite(x)))
    genes_with_1_value <- sum(non_na_per_row == 1)
    genes_with_2plus_values <- sum(non_na_per_row >= 2)
    write(paste0('{"sessionId":"debug-session","runId":"run1","hypothesisId":"H1,H4","location":"10_rbp_intersection_analysis.R:428","message":"AS RBPs matrix stats after filtering","data":{"filtered_rows":nrow(mat),"genes_with_1_value":genes_with_1_value,"genes_with_2plus_values":genes_with_2plus_values,"min_non_na":min(non_na_per_row),"max_non_na":max(non_na_per_row)},"timestamp":',as.numeric(Sys.time())*1000,'}'), file = "/hdd/home/roman/.cursor/debug.log", append = TRUE)
    # #endregion
  }
  
    # Create heatmap
  if (nrow(mat) > 0) {
    # Check for Inf/NaN values and replace them
    # #region agent log
    inf_count <- sum(is.infinite(mat))
    nan_count <- sum(is.nan(mat))
    write(paste0('{"sessionId":"debug-session","runId":"run1","hypothesisId":"H2","location":"10_rbp_intersection_analysis.R:435","message":"Checking for Inf/NaN in matrix","data":{"inf_count":inf_count,"nan_count":nan_count},"timestamp":',as.numeric(Sys.time())*1000,'}'), file = "/hdd/home/roman/.cursor/debug.log", append = TRUE)
    # #endregion
    
    mat[is.infinite(mat)] <- NA_real_
    mat[is.nan(mat)] <- NA_real_
    
    mat_range <- range(mat, na.rm = TRUE)
    
    # Check if range is valid
    if (!is.finite(mat_range[1]) || !is.finite(mat_range[2]) || mat_range[1] == mat_range[2]) {
      # If range is invalid, use a default range
      if (!is.finite(mat_range[1]) || !is.finite(mat_range[2])) {
        mat_range <- c(-1, 1)
      } else {
        mat_range <- c(mat_range[1] - 0.1, mat_range[2] + 0.1)
      }
    }
    
    col_fun <- circlize::colorRamp2(
      breaks = c(mat_range[1], mat_range[2]),
      colors = c("yellow", "blue")
    )
  
    ha_col <- ComplexHeatmap::HeatmapAnnotation(
      Condition = ko_conditions,
      col = list(Condition = unlist(cfg$colors[ko_conditions])),
      annotation_legend_param = list(title = "Condition")
    )
    
    # #region agent log
    can_cluster <- tryCatch({
      result <- can_cluster_rows(mat)
      write(paste0('{"sessionId":"debug-session","runId":"run1","hypothesisId":"H3,H4,H5","location":"10_rbp_intersection_analysis.R:515","message":"AS RBPs can_cluster_rows result","data":{"result":result,"nrow":nrow(mat)},"timestamp":',as.numeric(Sys.time())*1000,'}'), file = "/hdd/home/roman/.cursor/debug.log", append = TRUE)
      result
    }, error = function(e) {
      write(paste0('{"sessionId":"debug-session","runId":"run1","hypothesisId":"H5","location":"10_rbp_intersection_analysis.R:518","message":"Error in can_cluster_rows","data":{"error":"',gsub('"','\\"',toString(e)),'"},"timestamp":',as.numeric(Sys.time())*1000,'}'), file = "/hdd/home/roman/.cursor/debug.log", append = TRUE)
      FALSE
    })
    # #endregion
    
    row_anno <- ComplexHeatmap::rowAnnotation(
      AS_type = event_types_as[rownames(mat)],
      col = list(AS_type = event_type_colors),
      annotation_legend_param = list(AS_type = list(title = "AS type"))
    )
    
    ht <- ComplexHeatmap::Heatmap(
      mat,
      name = "dPSI",
      col = col_fun,
      na_col = "#D3D3D3",
      top_annotation = ha_col,
      right_annotation = row_anno,
      cluster_rows = can_cluster,  # Only cluster if we have sufficient overlapping data
      cluster_columns = FALSE,
      show_row_names = TRUE,
      row_names_gp = grid::gpar(fontsize = 8),
      column_names_gp = grid::gpar(fontsize = 10),
      heatmap_legend_param = list(title = "dPSI")
    )
    
    pdf_path <- file.path(heatmap_dir, "AS_RBPs_dPSI_all.pdf")
    png_path <- file.path(heatmap_dir, "AS_RBPs_dPSI_all.png")
    
    pdf(pdf_path, width = 10, height = max(6, nrow(mat) * 0.15))
    ComplexHeatmap::draw(ht)
    dev.off()
    
    png(png_path, width = 2000, height = max(1200, nrow(mat) * 30), res = 300)
    ComplexHeatmap::draw(ht)
    dev.off()
    
    message(sprintf("Saved combined AS RBPs heatmap with %d genes", nrow(mat)))

    # AS RBPs dPSI heatmap with event-type dot table (columns: FUS, EWSR1, TAF horizontal; right: 12 cols EX, INT, ALTA, ALTD per condition)
    as_cond_order <- c("FUS", "EWSR1", "TAF")
    as_cond_order <- intersect(as_cond_order, ko_conditions)
    if (length(as_cond_order) > 0) {
      mat_ordered <- mat[, as_cond_order, drop = FALSE]
      event_dot_mat <- get_event_type_dots_matrix_12col(rownames(mat_ordered), as_data_by_cond, as_cond_order)
      # Column labels for event table: EX, INT, ALTA, ALTD repeated per condition
      event_col_labels <- rep(c("EX", "INT", "ALTA", "ALTD"), times = length(as_cond_order))
      colnames(event_dot_mat) <- paste0("C", seq_len(ncol(event_dot_mat)))
      ht_main_ord <- ComplexHeatmap::Heatmap(
        mat_ordered,
        name = "dPSI",
        col = col_fun,
        na_col = "#D3D3D3",
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        show_row_names = TRUE,
        row_labels = rownames(mat_ordered),
        row_names_side = "left",
        row_names_gp = grid::gpar(fontsize = 9),
        row_names_max_width = unit(3, "cm"),
        column_names_gp = grid::gpar(fontsize = 10),
        column_names_side = "top",
        column_names_rot = 0,
        column_names_centered = TRUE,
        show_heatmap_legend = TRUE,
        heatmap_legend_param = list(title = "dPSI", direction = "vertical"),
        width = unit(3.5 * 1.15, "cm")
      )
      # Event-type table: 12 columns (EX, INT, ALTA, ALTD x FUS, EWSR1, TAF); order fixed via factor so blocks stay FUS, EWS, TAF
      event_col_split <- factor(rep(as_cond_order, each = 4), levels = as_cond_order)
      ht_events <- ComplexHeatmap::Heatmap(
        event_dot_mat,
        name = "Event type",
        col = c("0" = "#f0f0f0", "1" = "#f0f0f0"),
        column_labels = event_col_labels,
        column_split = event_col_split,
        column_title = levels(event_col_split),
        column_title_side = "top",
        column_title_gp = grid::gpar(fontsize = 10, fontface = "bold"),
        cell_fun = function(j, i, x, y, w, h, fill) {
          if (event_dot_mat[i, j] == 1) {
            grid.points(x, y, pch = 20, size = unit(2.5, "mm"), gp = grid::gpar(col = "black"))
          }
        },
        show_heatmap_legend = FALSE,
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        show_row_names = FALSE,
        column_names_gp = grid::gpar(fontsize = 10),
        column_names_side = "top",
        column_names_rot = 0,
        column_names_centered = TRUE,
        column_names_max_height = unit(1.2, "cm"),
        width = unit(9 * 1.15, "cm")
      )
      ht_combined <- ht_main_ord + ht_events
      pdf_path_et <- file.path(heatmap_dir, "AS_RBPs_dPSI_all_with_event_table.pdf")
      png_path_et <- file.path(heatmap_dir, "AS_RBPs_dPSI_all_with_event_table.png")
      pdf(pdf_path_et, width = 14, height = max(6, nrow(mat_ordered) * 0.15))
      ComplexHeatmap::draw(ht_combined, heatmap_legend_side = "right", padding = unit(c(2, 14, 2, 2), "mm"))
      dev.off()
      png(png_path_et, width = 2800, height = max(1200, nrow(mat_ordered) * 30), res = 300)
      ComplexHeatmap::draw(ht_combined, heatmap_legend_side = "right", padding = unit(c(2, 14, 2, 2), "mm"))
      dev.off()
      message(sprintf("Saved AS RBPs dPSI heatmap with event-type table (%d genes)", nrow(mat_ordered)))

      # 3-color dPSI heatmap (yellow = positive, grey = neutral, blue = negative) with same event table on the right
      dir_mat_ordered <- matrix(0L, nrow = nrow(mat_ordered), ncol = ncol(mat_ordered))
      rownames(dir_mat_ordered) <- rownames(mat_ordered)
      colnames(dir_mat_ordered) <- colnames(mat_ordered)
      dir_mat_ordered[!is.na(mat_ordered) & mat_ordered > 0] <- 1L
      dir_mat_ordered[!is.na(mat_ordered) & mat_ordered < 0] <- -1L
      ht_main_3col <- ComplexHeatmap::Heatmap(
        dir_mat_ordered,
        name = "Direction",
        col = col_fun_3col,
        na_col = "#D3D3D3",
        cluster_rows = FALSE,
        cluster_columns = FALSE,
        show_row_names = TRUE,
        row_labels = rownames(dir_mat_ordered),
        row_names_side = "left",
        row_names_gp = grid::gpar(fontsize = 9),
        row_names_max_width = unit(3, "cm"),
        column_names_gp = grid::gpar(fontsize = 10),
        column_names_side = "top",
        column_names_rot = 0,
        column_names_centered = TRUE,
        show_heatmap_legend = TRUE,
        heatmap_legend_param = list(title = "Direction", at = c(-1, 0, 1), labels = c("Down", "None", "Up"), direction = "vertical"),
        width = unit(3.5 * 1.15, "cm")
      )
      ht_combined_3col <- ht_main_3col + ht_events
      pdf_path_3col_et <- file.path(heatmap_dir, "AS_RBPs_dPSI_all_3col_with_event_table.pdf")
      png_path_3col_et <- file.path(heatmap_dir, "AS_RBPs_dPSI_all_3col_with_event_table.png")
      pdf(pdf_path_3col_et, width = 14, height = max(6, nrow(mat_ordered) * 0.15))
      ComplexHeatmap::draw(ht_combined_3col, heatmap_legend_side = "right", padding = unit(c(2, 14, 2, 2), "mm"))
      dev.off()
      png(png_path_3col_et, width = 2800, height = max(1200, nrow(mat_ordered) * 30), res = 300)
      ComplexHeatmap::draw(ht_combined_3col, heatmap_legend_side = "right", padding = unit(c(2, 14, 2, 2), "mm"))
      dev.off()
      message(sprintf("Saved AS RBPs dPSI 3col heatmap with event-type table (%d genes)", nrow(mat_ordered)))
    }

    # 3-color AS RBPs heatmap (yellow = up, blue = down, grey = none)
    dir_mat <- matrix(0, nrow = nrow(mat), ncol = ncol(mat))
    rownames(dir_mat) <- rownames(mat)
    colnames(dir_mat) <- colnames(mat)
    dir_mat[!is.na(mat) & mat > 0] <- 1
    dir_mat[!is.na(mat) & mat < 0] <- -1
    ht_3col <- ComplexHeatmap::Heatmap(
      dir_mat,
      name = "Direction",
      col = col_fun_3col,
      na_col = "#D3D3D3",
      top_annotation = ha_col,
      right_annotation = row_anno,
      cluster_rows = can_cluster,
      cluster_columns = FALSE,
      show_row_names = TRUE,
      row_names_gp = grid::gpar(fontsize = 8),
      column_names_gp = grid::gpar(fontsize = 10),
      heatmap_legend_param = list(title = "Direction", at = c(-1, 0, 1), labels = c("Down", "None", "Up"))
    )
    pdf(file.path(heatmap_dir, "AS_RBPs_dPSI_all_3col.pdf"), width = 10, height = max(6, nrow(mat) * 0.15))
    ComplexHeatmap::draw(ht_3col)
    dev.off()
    png(file.path(heatmap_dir, "AS_RBPs_dPSI_all_3col.png"), width = 2000, height = max(1200, nrow(mat) * 30), res = 300)
    ComplexHeatmap::draw(ht_3col)
    dev.off()
    
    # Create table (use original gene list, not filtered)
    table_data <- data.frame(
      Gene = all_as_rbp_genes,
      AS_type = event_types_as[all_as_rbp_genes],
      stringsAsFactors = FALSE
    )
    
    # Rebuild full matrix for table
    mat_full <- matrix(NA_real_, nrow = length(all_as_rbp_genes), ncol = length(ko_conditions))
    rownames(mat_full) <- all_as_rbp_genes
    colnames(mat_full) <- ko_conditions
    for (g in all_as_rbp_genes) {
      for (c in ko_conditions) {
        mat_full[g, c] <- get_dpsi(g, c, as_data_by_cond)
      }
    }
    
    for (c in ko_conditions) {
      table_data[[paste0("dPSI_", c)]] <- mat_full[all_as_rbp_genes, c]
    }
  
    table_tsv <- file.path(table_dir, "AS_RBPs_dPSI_all.tsv")
    table_xlsx <- file.path(table_dir, "AS_RBPs_dPSI_all.xlsx")
    readr::write_tsv(table_data, table_tsv)
    openxlsx::write.xlsx(table_data, table_xlsx, rowNames = FALSE)
  } else {
    message("No valid rows for AS RBPs heatmap after filtering; skipping")
  }
} else {
  message("No AS RBPs found across all conditions; skipping heatmap")
}

# 3. DE_AS RBPs heatmaps (log2FC) - Single combined heatmap with all conditions
if (length(all_de_as_rbp_genes) > 0) {
  # Build matrix: genes x conditions
  mat <- matrix(NA_real_, nrow = length(all_de_as_rbp_genes), ncol = length(ko_conditions))
  rownames(mat) <- all_de_as_rbp_genes
  colnames(mat) <- ko_conditions
  
  for (g in all_de_as_rbp_genes) {
    for (c in ko_conditions) {
      mat[g, c] <- get_log2fc(g, c, de_data_by_cond)
    }
  }
  
  # Filter out rows with all NA values (but keep genes with at least 1 value)
  rows_to_keep <- apply(mat, 1, function(x) {
    non_na_count <- sum(!is.na(x) & is.finite(x))
    non_na_count >= 1  # Keep genes with at least 1 non-NA value (even if only in one condition)
  })
  
  if (sum(rows_to_keep) == 0) {
    warning("All rows filtered out for DE_AS RBPs log2FC heatmap; skipping")
  } else {
    mat <- mat[rows_to_keep, , drop = FALSE]
  }
  
  # Create heatmap
  if (nrow(mat) > 0) {
    # Check for Inf/NaN and replace with NA
    mat[is.infinite(mat)] <- NA_real_
    mat[is.nan(mat)] <- NA_real_
    
    mat_range <- range(mat, na.rm = TRUE)
    
    # Check if range is valid
    if (!is.finite(mat_range[1]) || !is.finite(mat_range[2]) || mat_range[1] == mat_range[2]) {
      # If range is invalid, use a default range
      if (!is.finite(mat_range[1]) || !is.finite(mat_range[2])) {
        mat_range <- c(-1, 1)
      } else {
        mat_range <- c(mat_range[1] - 0.1, mat_range[2] + 0.1)
      }
    }
    
    col_fun <- circlize::colorRamp2(
      breaks = c(mat_range[1], mat_range[2]),
      colors = c("yellow", "blue")
    )
    
    ha_col <- ComplexHeatmap::HeatmapAnnotation(
      Condition = ko_conditions,
      col = list(Condition = unlist(cfg$colors[ko_conditions])),
      annotation_legend_param = list(title = "Condition")
    )
    
    row_anno <- ComplexHeatmap::rowAnnotation(
      AS_type = event_types_de_as[rownames(mat)],
      col = list(AS_type = event_type_colors),
      annotation_legend_param = list(AS_type = list(title = "AS type"))
    )
    
    ht <- ComplexHeatmap::Heatmap(
      mat,
      name = "log2FC",
      col = col_fun,
      na_col = "#D3D3D3",
      top_annotation = ha_col,
      right_annotation = row_anno,
      cluster_rows = can_cluster_rows(mat),  # Only cluster if we have sufficient overlapping data
      cluster_columns = FALSE,
      show_row_names = TRUE,
      row_names_gp = grid::gpar(fontsize = 8),
      column_names_gp = grid::gpar(fontsize = 10),
      heatmap_legend_param = list(title = "log2FC")
    )
    
    pdf_path <- file.path(heatmap_dir, "DE_AS_RBPs_log2FC_all.pdf")
    png_path <- file.path(heatmap_dir, "DE_AS_RBPs_log2FC_all.png")
    
    pdf(pdf_path, width = 10, height = max(6, nrow(mat) * 0.15))
    ComplexHeatmap::draw(ht)
    dev.off()
    
    png(png_path, width = 2000, height = max(1200, nrow(mat) * 30), res = 300)
    ComplexHeatmap::draw(ht)
    dev.off()
    
    message(sprintf("Saved combined DE_AS RBPs log2FC heatmap with %d genes", nrow(mat)))

    # 3-color DE_AS RBPs log2FC heatmap (yellow = up, blue = down, grey = none)
    dir_mat <- matrix(0, nrow = nrow(mat), ncol = ncol(mat))
    rownames(dir_mat) <- rownames(mat)
    colnames(dir_mat) <- colnames(mat)
    for (g in rownames(mat)) {
      for (c in colnames(mat)) {
        lfc <- mat[g, c]
        padj <- get_padj(g, c, de_data_by_cond)
        if (!is.na(lfc) && !is.na(padj) && is.finite(lfc) && padj < padj_max_3col) {
          if (lfc >= abs_lfc_min_3col) dir_mat[g, c] <- 1
          else if (lfc <= -abs_lfc_min_3col) dir_mat[g, c] <- -1
        }
      }
    }
    ht_3col <- ComplexHeatmap::Heatmap(
      dir_mat,
      name = "Direction",
      col = col_fun_3col,
      na_col = "#D3D3D3",
      top_annotation = ha_col,
      right_annotation = row_anno,
      cluster_rows = can_cluster_rows(mat),
      cluster_columns = FALSE,
      show_row_names = TRUE,
      row_names_gp = grid::gpar(fontsize = 8),
      column_names_gp = grid::gpar(fontsize = 10),
      heatmap_legend_param = list(title = "Direction", at = c(-1, 0, 1), labels = c("Down", "None", "Up"))
    )
    pdf(file.path(heatmap_dir, "DE_AS_RBPs_log2FC_all_3col.pdf"), width = 10, height = max(6, nrow(mat) * 0.15))
    ComplexHeatmap::draw(ht_3col)
    dev.off()
    png(file.path(heatmap_dir, "DE_AS_RBPs_log2FC_all_3col.png"), width = 2000, height = max(1200, nrow(mat) * 30), res = 300)
    ComplexHeatmap::draw(ht_3col)
    dev.off()
    
    # Create table (use original gene list, not filtered)
    table_data <- data.frame(
      Gene = all_de_as_rbp_genes,
      AS_type = event_types_de_as[all_de_as_rbp_genes],
      stringsAsFactors = FALSE
    )
    
    # Rebuild full matrix for table
    mat_full <- matrix(NA_real_, nrow = length(all_de_as_rbp_genes), ncol = length(ko_conditions))
    rownames(mat_full) <- all_de_as_rbp_genes
    colnames(mat_full) <- ko_conditions
    for (g in all_de_as_rbp_genes) {
      for (c in ko_conditions) {
        mat_full[g, c] <- get_log2fc(g, c, de_data_by_cond)
      }
    }
    
    for (c in ko_conditions) {
      table_data[[paste0("log2FC_", c)]] <- mat_full[all_de_as_rbp_genes, c]
      table_data[[paste0("padj_", c)]] <- sapply(all_de_as_rbp_genes, function(g) get_padj(g, c, de_data_by_cond))
      table_data[[paste0("expression_", c)]] <- sapply(all_de_as_rbp_genes, function(g) get_expression(g, c, de_data_by_cond))
    }
    
    table_tsv <- file.path(table_dir, "DE_AS_RBPs_log2FC_all.tsv")
    table_xlsx <- file.path(table_dir, "DE_AS_RBPs_log2FC_all.xlsx")
    readr::write_tsv(table_data, table_tsv)
    openxlsx::write.xlsx(table_data, table_xlsx, rowNames = FALSE)
  } else {
    message("No valid rows for DE_AS RBPs log2FC heatmap after filtering; skipping")
  }
} else {
  message("No DE_AS RBPs found across all conditions; skipping heatmap")
}

# 4. DE_AS RBPs heatmaps (dPSI) - Single combined heatmap with all conditions
# Use the same all_de_as_rbp_genes from section 3
if (length(all_de_as_rbp_genes) > 0) {
  # Build matrix: genes x conditions
  mat <- matrix(NA_real_, nrow = length(all_de_as_rbp_genes), ncol = length(ko_conditions))
  rownames(mat) <- all_de_as_rbp_genes
  colnames(mat) <- ko_conditions
  
  for (g in all_de_as_rbp_genes) {
    for (c in ko_conditions) {
      mat[g, c] <- get_dpsi(g, c, as_data_by_cond)
    }
  }
  
  # Filter out rows with all NA values (but keep genes with at least 1 value)
  rows_to_keep <- apply(mat, 1, function(x) {
    non_na_count <- sum(!is.na(x) & is.finite(x))
    non_na_count >= 1  # Keep genes with at least 1 non-NA value (even if only in one condition)
  })
  
  if (sum(rows_to_keep) == 0) {
    warning("All rows filtered out for DE_AS RBPs dPSI heatmap; skipping")
  } else {
    mat <- mat[rows_to_keep, , drop = FALSE]
  }
  
  # Create heatmap
  if (nrow(mat) > 0) {
    # Check for Inf/NaN and replace with NA
    mat[is.infinite(mat)] <- NA_real_
    mat[is.nan(mat)] <- NA_real_
    
    mat_range <- range(mat, na.rm = TRUE)
    
    # Check if range is valid
    if (!is.finite(mat_range[1]) || !is.finite(mat_range[2]) || mat_range[1] == mat_range[2]) {
      # If range is invalid, use a default range
      if (!is.finite(mat_range[1]) || !is.finite(mat_range[2])) {
        mat_range <- c(-1, 1)
      } else {
        mat_range <- c(mat_range[1] - 0.1, mat_range[2] + 0.1)
      }
    }
    
    col_fun <- circlize::colorRamp2(
      breaks = c(mat_range[1], mat_range[2]),
      colors = c("yellow", "blue")
    )
    
    ha_col <- ComplexHeatmap::HeatmapAnnotation(
      Condition = ko_conditions,
      col = list(Condition = unlist(cfg$colors[ko_conditions])),
      annotation_legend_param = list(title = "Condition")
    )
  
    row_anno <- ComplexHeatmap::rowAnnotation(
      AS_type = event_types_de_as[rownames(mat)],
      col = list(AS_type = event_type_colors),
      annotation_legend_param = list(AS_type = list(title = "AS type"))
    )
    
    ht <- ComplexHeatmap::Heatmap(
      mat,
      name = "dPSI",
      col = col_fun,
      na_col = "#D3D3D3",
      top_annotation = ha_col,
      right_annotation = row_anno,
      cluster_rows = can_cluster_rows(mat),  # Only cluster if we have sufficient overlapping data
      cluster_columns = FALSE,
      show_row_names = TRUE,
      row_names_gp = grid::gpar(fontsize = 8),
      column_names_gp = grid::gpar(fontsize = 10),
      heatmap_legend_param = list(title = "dPSI")
    )
    
    pdf_path <- file.path(heatmap_dir, "DE_AS_RBPs_dPSI_all.pdf")
    png_path <- file.path(heatmap_dir, "DE_AS_RBPs_dPSI_all.png")
    
    pdf(pdf_path, width = 10, height = max(6, nrow(mat) * 0.15))
    ComplexHeatmap::draw(ht)
    dev.off()
    
    png(png_path, width = 2000, height = max(1200, nrow(mat) * 30), res = 300)
    ComplexHeatmap::draw(ht)
    dev.off()
    
    message(sprintf("Saved combined DE_AS RBPs dPSI heatmap with %d genes", nrow(mat)))

    # 3-color DE_AS RBPs dPSI heatmap (yellow = up, blue = down, grey = none)
    dir_mat <- matrix(0, nrow = nrow(mat), ncol = ncol(mat))
    rownames(dir_mat) <- rownames(mat)
    colnames(dir_mat) <- colnames(mat)
    dir_mat[!is.na(mat) & mat > 0] <- 1
    dir_mat[!is.na(mat) & mat < 0] <- -1
    ht_3col <- ComplexHeatmap::Heatmap(
      dir_mat,
      name = "Direction",
      col = col_fun_3col,
      na_col = "#D3D3D3",
      top_annotation = ha_col,
      right_annotation = row_anno,
      cluster_rows = can_cluster_rows(mat),
      cluster_columns = FALSE,
      show_row_names = TRUE,
      row_names_gp = grid::gpar(fontsize = 8),
      column_names_gp = grid::gpar(fontsize = 10),
      heatmap_legend_param = list(title = "Direction", at = c(-1, 0, 1), labels = c("Down", "None", "Up"))
    )
    pdf(file.path(heatmap_dir, "DE_AS_RBPs_dPSI_all_3col.pdf"), width = 10, height = max(6, nrow(mat) * 0.15))
    ComplexHeatmap::draw(ht_3col)
    dev.off()
    png(file.path(heatmap_dir, "DE_AS_RBPs_dPSI_all_3col.png"), width = 2000, height = max(1200, nrow(mat) * 30), res = 300)
    ComplexHeatmap::draw(ht_3col)
    dev.off()
    
    # Create table (use original gene list, not filtered)
    table_data <- data.frame(
      Gene = all_de_as_rbp_genes,
      AS_type = event_types_de_as[all_de_as_rbp_genes],
      stringsAsFactors = FALSE
    )
    
    # Rebuild full matrix for table
    mat_full <- matrix(NA_real_, nrow = length(all_de_as_rbp_genes), ncol = length(ko_conditions))
    rownames(mat_full) <- all_de_as_rbp_genes
    colnames(mat_full) <- ko_conditions
    for (g in all_de_as_rbp_genes) {
      for (c in ko_conditions) {
        mat_full[g, c] <- get_dpsi(g, c, as_data_by_cond)
      }
    }
    
    for (c in ko_conditions) {
      table_data[[paste0("dPSI_", c)]] <- mat_full[all_de_as_rbp_genes, c]
    }
    
    table_tsv <- file.path(table_dir, "DE_AS_RBPs_dPSI_all.tsv")
    table_xlsx <- file.path(table_dir, "DE_AS_RBPs_dPSI_all.xlsx")
    readr::write_tsv(table_data, table_tsv)
    openxlsx::write.xlsx(table_data, table_xlsx, rowNames = FALSE)
  } else {
    message("No valid rows for DE_AS RBPs dPSI heatmap after filtering; skipping")
  }
} else {
  message("No DE_AS RBPs found across all conditions; skipping heatmap")
}

## GO Enrichment Analysis ------------------------------------------------------

# Helper: Plot GO barplots for RBP analysis
plot_go_barplots_for_rbp <- function(go_obj, cond, category, out_dir, top_n = 5) {
  if (is.null(go_obj)) return(invisible(NULL))
  
  df <- as.data.frame(go_obj)
  if (!nrow(df)) return(invisible(NULL))
  
  # If enrichGO was run with ont="ALL", clusterProfiler usually provides ONTOLOGY
  if (!("ONTOLOGY" %in% names(df))) {
    df$ONTOLOGY <- "ALL"
  }
  
  # Only plot BP/CC/MF when available
  ont_levels <- intersect(c("BP", "CC", "MF"), unique(as.character(df$ONTOLOGY)))
  if (!length(ont_levels)) ont_levels <- unique(as.character(df$ONTOLOGY))
  
  # Use condition-specific color from config
  # Get cfg from global environment
  if (exists("cfg", envir = .GlobalEnv)) {
    cfg_local <- get("cfg", envir = .GlobalEnv)
    # Extract condition name from cond (might be "EWSR1", "FUS", "TAF", or a shared group name)
    cond_clean <- gsub("_.*$", "", cond)  # Remove suffixes like "_EWSR1_FUS"
    if (!is.null(cfg_local$colors) && cond_clean %in% names(cfg_local$colors)) {
      fill_col <- cfg_local$colors[[cond_clean]]
    } else if (!is.null(cfg_local$colors) && cond %in% names(cfg_local$colors)) {
      fill_col <- cfg_local$colors[[cond]]
    } else {
      # Default to green if condition not found
      fill_col <- "#33A02C"
    }
  } else {
    # Default to green if cfg not available
    fill_col <- "#33A02C"
  }
  
  for (ont in ont_levels) {
    sub <- df[df$ONTOLOGY == ont, , drop = FALSE]
    if (!nrow(sub)) next
    
    sub <- sub[order(sub$p.adjust), , drop = FALSE]
    top_k <- min(top_n, nrow(sub))
    sub <- sub[seq_len(top_k), , drop = FALSE]
    
    sub$neglog10 <- -log10(pmax(sub$p.adjust, .Machine$double.xmin))
    
    # Get input n from GeneRatio
    input_n <- NA_integer_
    if ("GeneRatio" %in% names(sub) && nrow(sub) > 0) {
      gr <- as.character(sub$GeneRatio[1])
      if (nzchar(gr) && grepl("/", gr, fixed = TRUE)) {
        denom <- suppressWarnings(as.integer(sub("^\\d+/(\\d+)$", "\\1", gr)))
        if (!is.na(denom) && denom > 0) {
          input_n <- denom
        }
      }
    }
    
    if (is.na(input_n) || input_n <= 0) {
      sub$label <- sprintf("n=%d", sub$Count)
  } else {
      r_pct <- 100 * (sub$Count / input_n)
      sub$label <- sprintf("n=%d  r=%.1f%%", sub$Count, r_pct)
    }
    
    sub$Description <- factor(sub$Description, levels = rev(sub$Description))
    
    p <- ggplot2::ggplot(sub, ggplot2::aes(x = neglog10, y = Description)) +
      ggplot2::geom_col(fill = fill_col) +
      ggplot2::geom_text(ggplot2::aes(label = label), hjust = -0.05, size = 5) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.18))) +
      ggplot2::labs(
        title = sprintf("GO enrichment: %s (%s) - %s", category, cond, ont),
        x = expression(-log[10]("adjusted p")),
        y = "GO term"
      ) +
      ggplot2::theme_minimal(base_size = 16) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(size = 20, face = "bold", hjust = 0.5),
        plot.margin = ggplot2::margin(10, 40, 10, 10)
      )
    
    out_png <- file.path(out_dir, sprintf("GO_bar_%s_%s_%s.png", category, cond, ont))
    out_pdf <- file.path(out_dir, sprintf("GO_bar_%s_%s_%s.pdf", category, cond, ont))
    ggplot2::ggsave(out_png, p, width = 16, height = 6, dpi = 150)
    ggplot2::ggsave(out_pdf, p, width = 16, height = 6)
  }
  
  invisible(NULL)
}

# Helper: Convert gene symbols to ENTREZ IDs
symbol_to_entrez <- function(symbols) {
  if (length(symbols) == 0) return(character(0))
  tryCatch({
    map <- AnnotationDbi::mapIds(
      org.Hs.eg.db,
      keys = unique(symbols),
      column = "ENTREZID",
      keytype = "SYMBOL",
      multiVals = "first"
    )
    entrez <- map[!is.na(map)]
    names(entrez) <- NULL
    entrez
  }, error = function(e) {
    warning("Error in symbol_to_entrez: ", e$message)
    character(0)
  })
}

# GO enrichment parameters
go_ontology <- if (!is.null(cfg$go$ontology)) cfg$go$ontology else "ALL"
go_simplify_cutoff <- if (!is.null(cfg$go$simplify_cutoff)) cfg$go$simplify_cutoff else 0.6
go_count_min <- if (!is.null(cfg$go$count_min)) cfg$go$count_min else 5
go_count_max <- if (!is.null(cfg$go$count_max)) cfg$go$count_max else 500
go_top_n <- if (!is.null(cfg$go$top_n)) cfg$go$top_n else 5

# 1. GO on DE RBPs (per condition)
for (cond in ko_conditions) {
  genes <- rbp_de_by_cond[[cond]]
  if (length(genes) == 0) next
  
  entrez_ids <- symbol_to_entrez(genes)
  if (length(entrez_ids) == 0) {
    message(sprintf("No ENTREZ IDs found for DE RBPs in %s; skipping GO", cond))
    next
  }
  
  tryCatch({
    ego <- clusterProfiler::enrichGO(
      gene = entrez_ids,
      OrgDb = org.Hs.eg.db,
      ont = go_ontology,
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.2,
      minGSSize = go_count_min,
      maxGSSize = go_count_max,
      readable = TRUE
    )
    
    if (!is.null(ego) && nrow(ego) > 0) {
      # Simplify if requested
      if (go_simplify_cutoff < 1) {
        ego <- clusterProfiler::simplify(ego, cutoff = go_simplify_cutoff)
      }
      
      # Save results
      go_df <- as.data.frame(ego)
      go_tsv <- file.path(go_dir, sprintf("GO_DE_RBPs_%s.tsv", cond))
      go_xlsx <- file.path(go_dir, sprintf("GO_DE_RBPs_%s.xlsx", cond))
      readr::write_tsv(go_df, go_tsv)
      openxlsx::write.xlsx(go_df, go_xlsx, rowNames = FALSE)
      
      # Create GO barplots
      plot_go_barplots_for_rbp(ego, cond, "DE_RBPs", go_dir, go_top_n)
      
      message(sprintf("GO enrichment for DE RBPs in %s: %d terms", cond, nrow(go_df)))
    }
  }, error = function(e) {
    warning(sprintf("Error in GO enrichment for DE RBPs in %s: %s", cond, e$message))
  })
}

# 2. GO on AS RBPs (per condition)
for (cond in ko_conditions) {
  genes <- rbp_as_by_cond[[cond]]
  if (length(genes) == 0) next
  
  entrez_ids <- symbol_to_entrez(genes)
  if (length(entrez_ids) == 0) {
    message(sprintf("No ENTREZ IDs found for AS RBPs in %s; skipping GO", cond))
    next
  }
  
  tryCatch({
    ego <- clusterProfiler::enrichGO(
      gene = entrez_ids,
      OrgDb = org.Hs.eg.db,
      ont = go_ontology,
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.2,
      minGSSize = go_count_min,
      maxGSSize = go_count_max,
      readable = TRUE
    )
    
    if (!is.null(ego) && nrow(ego) > 0) {
      if (go_simplify_cutoff < 1) {
        ego <- clusterProfiler::simplify(ego, cutoff = go_simplify_cutoff)
      }
      
      go_df <- as.data.frame(ego)
      go_tsv <- file.path(go_dir, sprintf("GO_AS_RBPs_%s.tsv", cond))
      go_xlsx <- file.path(go_dir, sprintf("GO_AS_RBPs_%s.xlsx", cond))
      readr::write_tsv(go_df, go_tsv)
      openxlsx::write.xlsx(go_df, go_xlsx, rowNames = FALSE)
      
      # Create GO barplots
      plot_go_barplots_for_rbp(ego, cond, "AS_RBPs", go_dir, go_top_n)
      
      message(sprintf("GO enrichment for AS RBPs in %s: %d terms", cond, nrow(go_df)))
    }
  }, error = function(e) {
    warning(sprintf("Error in GO enrichment for AS RBPs in %s: %s", cond, e$message))
  })
}

## UpSet Plots for Shared RBPs -------------------------------------------------

# Build binary matrices for UpSet plots
if (requireNamespace("ComplexUpset", quietly = TRUE)) {
  # UpSet for DE RBPs
  de_rbp_sets <- rbp_de_by_cond[ko_conditions]
  if (length(de_rbp_sets) > 0 && any(lengths(de_rbp_sets) > 0)) {
    bm_de <- build_binary_matrix_from_sets(de_rbp_sets)
    plot_upset_complex(
      bm = bm_de,
      outfile = file.path(upset_dir, "UpSet_DE_RBPs.png"),
      title = "Shared DE RBPs across conditions",
      set_colors = cfg$colors[ko_conditions]
    )
    plot_upset_complex(
      bm = bm_de,
      outfile = file.path(upset_dir, "UpSet_DE_RBPs.pdf"),
      title = "Shared DE RBPs across conditions",
      set_colors = cfg$colors[ko_conditions]
    )
  }
  
  # UpSet for AS RBPs
  as_rbp_sets <- rbp_as_by_cond[ko_conditions]
  if (length(as_rbp_sets) > 0 && any(lengths(as_rbp_sets) > 0)) {
    bm_as <- build_binary_matrix_from_sets(as_rbp_sets)
    plot_upset_complex(
      bm = bm_as,
      outfile = file.path(upset_dir, "UpSet_AS_RBPs.png"),
      title = "Shared AS RBPs across conditions",
      set_colors = cfg$colors[ko_conditions]
    )
    plot_upset_complex(
      bm = bm_as,
      outfile = file.path(upset_dir, "UpSet_AS_RBPs.pdf"),
      title = "Shared AS RBPs across conditions",
      set_colors = cfg$colors[ko_conditions]
    )
  }
  
  # UpSet for DE_AS RBPs
  de_as_rbp_sets <- rbp_de_as_by_cond[ko_conditions]
  if (length(de_as_rbp_sets) > 0 && any(lengths(de_as_rbp_sets) > 0)) {
    bm_de_as <- build_binary_matrix_from_sets(de_as_rbp_sets)
    plot_upset_complex(
      bm = bm_de_as,
      outfile = file.path(upset_dir, "UpSet_DE_AS_RBPs.png"),
      title = "Shared DE_AS RBPs across conditions",
      set_colors = cfg$colors[ko_conditions]
    )
    plot_upset_complex(
      bm = bm_de_as,
      outfile = file.path(upset_dir, "UpSet_DE_AS_RBPs.pdf"),
      title = "Shared DE_AS RBPs across conditions",
      set_colors = cfg$colors[ko_conditions]
    )
  }
}

## GO on Shared Groups from UpSet ----------------------------------------------

# Get shared groups using build_exact_membership_groups
if (exists("bm_de") && !is.null(bm_de) && nrow(bm_de) > 0) {
  shared_groups_de <- build_exact_membership_groups(bm_de[, -1, drop = FALSE])
  
  for (group_name in names(shared_groups_de)) {
    genes <- shared_groups_de[[group_name]]
    if (length(genes) < 5) next  # Skip very small groups
    
    entrez_ids <- symbol_to_entrez(genes)
    if (length(entrez_ids) == 0) next
    
    tryCatch({
      ego <- clusterProfiler::enrichGO(
        gene = entrez_ids,
        OrgDb = org.Hs.eg.db,
        ont = go_ontology,
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        qvalueCutoff = 0.2,
        minGSSize = go_count_min,
        maxGSSize = go_count_max,
        readable = TRUE
      )
      
      if (!is.null(ego) && nrow(ego) > 0) {
        if (go_simplify_cutoff < 1) {
          ego <- clusterProfiler::simplify(ego, cutoff = go_simplify_cutoff)
        }
        
        go_df <- as.data.frame(ego)
        safe_group_name <- gsub("[^A-Za-z0-9_]", "_", group_name)
        go_tsv <- file.path(go_dir, sprintf("GO_shared_DE_RBPs_%s.tsv", safe_group_name))
        go_xlsx <- file.path(go_dir, sprintf("GO_shared_DE_RBPs_%s.xlsx", safe_group_name))
        readr::write_tsv(go_df, go_tsv)
        openxlsx::write.xlsx(go_df, go_xlsx, rowNames = FALSE)
        
        # Create GO barplots for shared groups
        plot_go_barplots_for_rbp(ego, safe_group_name, "shared_DE_RBPs", go_dir, go_top_n)
      }
    }, error = function(e) {
      warning(sprintf("Error in GO for shared DE RBPs group %s: %s", group_name, e$message))
    })
  }
}

if (exists("bm_as") && !is.null(bm_as) && nrow(bm_as) > 0) {
  shared_groups_as <- build_exact_membership_groups(bm_as[, -1, drop = FALSE])
  
  for (group_name in names(shared_groups_as)) {
    genes <- shared_groups_as[[group_name]]
    if (length(genes) < 5) next
    
    entrez_ids <- symbol_to_entrez(genes)
    if (length(entrez_ids) == 0) next
    
    tryCatch({
      ego <- clusterProfiler::enrichGO(
        gene = entrez_ids,
        OrgDb = org.Hs.eg.db,
        ont = go_ontology,
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        qvalueCutoff = 0.2,
        minGSSize = go_count_min,
        maxGSSize = go_count_max,
        readable = TRUE
      )
      
      if (!is.null(ego) && nrow(ego) > 0) {
        if (go_simplify_cutoff < 1) {
          ego <- clusterProfiler::simplify(ego, cutoff = go_simplify_cutoff)
        }
        
        go_df <- as.data.frame(ego)
        safe_group_name <- gsub("[^A-Za-z0-9_]", "_", group_name)
        go_tsv <- file.path(go_dir, sprintf("GO_shared_AS_RBPs_%s.tsv", safe_group_name))
        go_xlsx <- file.path(go_dir, sprintf("GO_shared_AS_RBPs_%s.xlsx", safe_group_name))
        readr::write_tsv(go_df, go_tsv)
        openxlsx::write.xlsx(go_df, go_xlsx, rowNames = FALSE)
        
        # Create GO barplots for shared groups
        plot_go_barplots_for_rbp(ego, safe_group_name, "shared_AS_RBPs", go_dir, go_top_n)
      }
    }, error = function(e) {
      warning(sprintf("Error in GO for shared AS RBPs group %s: %s", group_name, e$message))
    })
  }
}

if (exists("bm_de_as") && !is.null(bm_de_as) && nrow(bm_de_as) > 0) {
  shared_groups_de_as <- build_exact_membership_groups(bm_de_as[, -1, drop = FALSE])
  
  for (group_name in names(shared_groups_de_as)) {
    genes <- shared_groups_de_as[[group_name]]
    if (length(genes) < 5) next
    
    entrez_ids <- symbol_to_entrez(genes)
    if (length(entrez_ids) == 0) next
    
    tryCatch({
      ego <- clusterProfiler::enrichGO(
        gene = entrez_ids,
        OrgDb = org.Hs.eg.db,
        ont = go_ontology,
        pAdjustMethod = "BH",
        pvalueCutoff = 0.05,
        qvalueCutoff = 0.2,
        minGSSize = go_count_min,
        maxGSSize = go_count_max,
        readable = TRUE
      )
      
      if (!is.null(ego) && nrow(ego) > 0) {
        if (go_simplify_cutoff < 1) {
          ego <- clusterProfiler::simplify(ego, cutoff = go_simplify_cutoff)
        }
        
        go_df <- as.data.frame(ego)
        safe_group_name <- gsub("[^A-Za-z0-9_]", "_", group_name)
        go_tsv <- file.path(go_dir, sprintf("GO_shared_DE_AS_RBPs_%s.tsv", safe_group_name))
        go_xlsx <- file.path(go_dir, sprintf("GO_shared_DE_AS_RBPs_%s.xlsx", safe_group_name))
        readr::write_tsv(go_df, go_tsv)
        openxlsx::write.xlsx(go_df, go_xlsx, rowNames = FALSE)
        
        # Create GO barplots for shared groups
        plot_go_barplots_for_rbp(ego, safe_group_name, "shared_DE_AS_RBPs", go_dir, go_top_n)
      }
    }, error = function(e) {
      warning(sprintf("Error in GO for shared DE_AS RBPs group %s: %s", group_name, e$message))
    })
  }
}

message("Step 10: Comprehensive RBP analysis completed")
