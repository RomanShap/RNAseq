# 06_go_overlap_upset.R
#
# Step 6: UpSet of GO terms across conditions for proximal/distal shifts.

message("Step 06: GO term overlap UpSet plots")

if (!exists("GO_RESULTS", envir = .GlobalEnv)) {
  stop("GO_RESULTS not found; run step 05 first.")
}

go_results <- get("GO_RESULTS", envir = .GlobalEnv)

cond_order <- cfg$conditions$order
if (is.null(cond_order) || !length(cond_order)) {
  cond_order <- names(cfg$conditions$sets)
}
ref_cond <- cfg$shift$reference_condition
ko_conditions <- setdiff(cond_order, ref_cond)

# Organize outputs by metric
current_metric <- if (exists("CURRENT_METRIC", envir = .GlobalEnv)) {
  get("CURRENT_METRIC", envir = .GlobalEnv)
} else {
  if (!is.null(cfg$shift$usage_metric)) cfg$shift$usage_metric else "RUD"
}
out_dir <- ensure_dir(PROJECT_ROOT, "output", "06_go_overlap", current_metric)

for (dataset_name in names(go_results)) {
  ds_dir <- ensure_dir(out_dir, dataset_name)
  for (dirn in c("Proximal_shift", "Distal_shift", "Mixed_shift")) {
    term_sets <- list()
    for (cond in ko_conditions) {
      ego <- go_results[[dataset_name]][[dirn]][[cond]]
      if (!is.null(ego)) {
        df <- as.data.frame(ego)
        if (nrow(df)) {
          term_sets[[cond]] <- df$Description
        } else {
          term_sets[[cond]] <- character(0)
        }
      } else {
        term_sets[[cond]] <- character(0)
      }
    }

    if (all(lengths(term_sets) == 0)) {
      next
    }

    bm <- build_binary_matrix_from_sets(term_sets)
    plot_title <- paste0("GO overlap ", dirn, " - ", dataset_name)
    plot_png <- file.path(ds_dir, paste0("GO_UpSet_", dirn, ".png"))
    plot_pdf <- sub("\\.png$", ".pdf", plot_png)

    plot_upset_complex(
      bm         = bm[, ko_conditions, drop = FALSE],
      outfile    = plot_png,
      title      = plot_title,
      set_colors = cfg$colors
    )
    plot_upset_complex(
      bm         = bm[, ko_conditions, drop = FALSE],
      outfile    = plot_pdf,
      title      = plot_title,
      set_colors = cfg$colors
    )

    # Save membership matrix with GO term descriptions as first column
    bm_df <- data.frame(
      Description = rownames(bm),
      bm,
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    
    # Add metrics from step 5 GO results for each condition
    # Metrics to extract: ID, ONTOLOGY, pvalue, p.adjust, qvalue, Count, GeneRatio, BgRatio
    metric_cols <- c("ID", "ONTOLOGY", "pvalue", "p.adjust", "qvalue", "Count", "GeneRatio", "BgRatio")
    
    for (cond in ko_conditions) {
      ego <- go_results[[dataset_name]][[dirn]][[cond]]
      if (!is.null(ego)) {
        go_df <- as.data.frame(ego)
        if (nrow(go_df) > 0 && "Description" %in% colnames(go_df)) {
          # Create a lookup by Description
          go_lookup <- go_df[, c("Description", metric_cols[metric_cols %in% colnames(go_df)]), drop = FALSE]
          rownames(go_lookup) <- go_lookup$Description
          
          # Add metrics for each term that exists in this condition
          for (metric in metric_cols) {
            if (metric %in% colnames(go_lookup)) {
              col_name <- paste0(cond, "_", metric)
              bm_df[[col_name]] <- NA
              
              # Match by Description and fill in values
              matching_idx <- match(bm_df$Description, go_lookup$Description)
              valid_idx <- !is.na(matching_idx)
              if (any(valid_idx)) {
                bm_df[valid_idx, col_name] <- go_lookup[matching_idx[valid_idx], metric]
              }
            }
          }
        }
      }
    }
    
    readr::write_csv(
      bm_df,
      file.path(ds_dir, paste0("GO_terms_membership_", dirn, ".csv"))
    )

    # GO overlap table and shared terms (like DE pipeline 03.1)
    # Table: GO_term + one column per condition (0/1) + which terms are shared
    overlap_table <- data.frame(
      GO_term = rownames(bm),
      bm[, ko_conditions, drop = FALSE],
      check.names = FALSE,
      stringsAsFactors = FALSE
    )
    overlap_table$N_conditions <- rowSums(bm[, ko_conditions, drop = FALSE])
    overlap_table <- overlap_table[order(-overlap_table$N_conditions, overlap_table$GO_term), , drop = FALSE]

    xlsx_sheets <- list(
      GO_terms = overlap_table,
      Shared_terms = overlap_table[overlap_table$N_conditions >= 2L, , drop = FALSE]
    )
    if (nrow(xlsx_sheets$Shared_terms) == 0L) {
      xlsx_sheets$Shared_terms <- data.frame(
        note = "No GO terms shared across 2+ conditions",
        stringsAsFactors = FALSE
      )
    }
    openxlsx::write.xlsx(
      xlsx_sheets,
      file.path(ds_dir, paste0("GO_overlap_", dirn, ".xlsx")),
      rowNames = FALSE
    )
  }
}

message("Step 06 completed")
