# 07_go_shared_groups.R
#
# Step 7: GO enrichment on shared gene groups from step 04.
#         For each of Distal_shift and Proximal_shift, runs GO on genes that have
#         events only in EWS, only in FUS, only in TAF, EWS+FUS, EWS+TAF,
#         FUS+TAF, or EWS+FUS+TAF.

message("Step 07: GO on shared gene groups (04 results)")

if (!exists("OVERLAP_RESULTS", envir = .GlobalEnv)) {
  stop("OVERLAP_RESULTS not found; run step 04 first.")
}

overlap_results <- get("OVERLAP_RESULTS", envir = .GlobalEnv)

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
out_dir <- ensure_dir(PROJECT_ROOT, "output", "07_go_shared_groups", current_metric)

write_go_xlsx <- function(go_obj, out_xlsx) {
  if (is.null(go_obj)) {
    openxlsx::write.xlsx(
      list(note = data.frame(note = "No significant GO terms")),
      out_xlsx
    )
    return(invisible(NULL))
  }
  go_df <- as.data.frame(go_obj)
  if (!nrow(go_df)) {
    openxlsx::write.xlsx(
      list(note = data.frame(note = "No significant GO terms")),
      out_xlsx
    )
    return(invisible(NULL))
  }
  openxlsx::write.xlsx(list(ALL = go_df), out_xlsx)
}

# Fill color for a group: use condition color for single-KO, neutral for combinations
group_fill_color <- function(grp) {
  if (!is.null(cfg$colors) && grp %in% names(cfg$colors)) {
    return(cfg$colors[[grp]])
  }
  "grey50"
}

run_go_for_group <- function(genes, out_prefix, plot_title, fill_color = "grey60") {
  genes <- unique(na.omit(genes))
  if (!length(genes)) {
    return(NULL)
  }
  res_df <- data.frame(gene_symbol = genes, stringsAsFactors = FALSE)
  ego <- run_enrich_go_for_result(
    res_df            = res_df,
    ontology          = cfg$go$ontology,
    padj_threshold    = 0.05,
    q_value_threshold = 0.2,
    simplify_cutoff   = cfg$go$simplify_cutoff,
    count_min         = cfg$go$count_min,
    count_max         = cfg$go$count_max,
    id_col            = "gene_symbol",
    id_keytype        = "auto"
  )

  out_xlsx <- paste0(out_prefix, ".xlsx")
  write_go_xlsx(ego, out_xlsx)

  if (!is.null(ego)) {
    plot_go_top_terms(
      go_df      = as.data.frame(ego),
      n_top      = cfg$go$top_n,
      title      = plot_title,
      fill_color = fill_color,
      outfile    = paste0(out_prefix, ".png")
    )
  }

  ego
}

# Process Distal_shift and Proximal_shift only (as requested)
for (dirn in c("Distal_shift", "Proximal_shift")) {
  dirn_label <- gsub("_", " ", dirn)

  for (dataset_name in names(overlap_results)) {
    if (is.null(overlap_results[[dataset_name]][[dirn]])) {
      next
    }
    groups <- overlap_results[[dataset_name]][[dirn]]$groups
    if (!length(groups)) {
      next
    }

    ds_dir <- ensure_dir(out_dir, dataset_name, dirn)

    for (grp in names(groups)) {
      genes <- groups[[grp]]
      # Human-readable group label for plots
      grp_label <- gsub("&", " & ", grp)
      out_prefix <- file.path(ds_dir, paste0("GO_", grp, "_", dirn))
      plot_title <- paste0(grp_label, " - ", dirn_label, " - ", dataset_name)
      fill_col <- group_fill_color(grp)

      ego <- run_go_for_group(
        genes      = genes,
        out_prefix = out_prefix,
        plot_title = plot_title,
        fill_color = fill_col
      )

      # Cache GO results per dataset/direction/group for a shared-terms heatmap
      if (!is.null(ego)) {
        key <- paste0(dataset_name, "::", dirn, "::", grp)
        if (!exists("GO_SHARED_UTR3_INTERNAL", envir = .GlobalEnv)) {
          assign("GO_SHARED_UTR3_INTERNAL", list(), envir = .GlobalEnv)
        }
        tmp_list <- get("GO_SHARED_UTR3_INTERNAL", envir = .GlobalEnv)
        tmp_list[[key]] <- as.data.frame(ego)
        assign("GO_SHARED_UTR3_INTERNAL", tmp_list, envir = .GlobalEnv)
      }
    }
  }
}

# After all groups are processed, build GO shared-terms heatmaps across 3'UTR groups.
try({
  if (exists("GO_SHARED_UTR3_INTERNAL", envir = .GlobalEnv)) {
    go_all <- get("GO_SHARED_UTR3_INTERNAL", envir = .GlobalEnv)
    if (length(go_all)) {
      for (dirn in c("Distal_shift", "Proximal_shift")) {
        go_sub <- list()
        for (nm in names(go_all)) {
          # keys are dataset::dirn::group
          if (grepl(paste0("::", dirn, "::"), nm, fixed = TRUE)) {
            go_sub[[nm]] <- go_all[[nm]]
          }
        }
        if (length(go_sub)) {
          base <- file.path(out_dir, paste0("GO_shared_heatmap_", dirn))
          make_go_shared_heatmap(
            go_list          = go_sub,
            outfile_basename = base,
            title            = paste0("GO Terms Heatmap (3'UTR shared groups – ", dirn, ")"),
            max_terms        = cfg$go$top_n * 10L,
            description_col  = "Description",
            id_col           = "ID",
            score_col        = NULL
          )
        }
      }
    }
  }
}, silent = TRUE)

message("Step 07 completed")
