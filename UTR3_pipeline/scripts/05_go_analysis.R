# 05_go_analysis.R
#
# Step 5: GO enrichment for proximal/distal shifts and shared/non-shared sets.

message("Step 05: GO enrichment")
message("Running GO analysis sequentially")

if (!exists("SHIFT_SETS", envir = .GlobalEnv)) {
  stop("SHIFT_SETS not found; run step 02 first.")
}
if (!exists("OVERLAP_RESULTS", envir = .GlobalEnv)) {
  stop("OVERLAP_RESULTS not found; run step 04 first.")
}

shift_sets <- get("SHIFT_SETS", envir = .GlobalEnv)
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
go_dir <- ensure_dir(PROJECT_ROOT, "output", "05_go", current_metric)
go_cond_dir <- ensure_dir(go_dir, "condition_sets")
go_shared_dir <- ensure_dir(go_dir, "shared_sets")
go_plot_dir <- ensure_dir(go_dir, "plots")

go_results <- list()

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

run_go_for_genes <- function(genes, out_prefix, plot_title, fill_color = "grey60") {
  genes <- unique(na.omit(genes))
  if (!length(genes)) {
    return(NULL)
  }
  res_df <- data.frame(gene_symbol = genes, stringsAsFactors = FALSE)
  ego <- run_enrich_go_for_result(
    res_df          = res_df,
    ontology        = cfg$go$ontology,
    padj_threshold  = 0.05,
    q_value_threshold = 0.2,
    simplify_cutoff = cfg$go$simplify_cutoff,
    count_min       = cfg$go$count_min,
    count_max       = cfg$go$count_max,
    id_col          = "gene_symbol",
    id_keytype      = "auto"
  )

  out_xlsx <- paste0(out_prefix, ".xlsx")
  write_go_xlsx(ego, out_xlsx)

  # Optional plot
  if (!is.null(ego)) {
    plot_go_top_terms(
      go_df   = as.data.frame(ego),
      n_top   = cfg$go$top_n,
      title   = plot_title,
      fill_color = fill_color,
      outfile = paste0(out_prefix, ".png")
    )
  }

  ego
}

# Prepare all GO analysis tasks
go_tasks <- list()

for (dataset_name in names(shift_sets)) {
  go_results[[dataset_name]] <- list(
    Proximal_shift = list(),
    Distal_shift   = list(),
    Mixed_shift    = list()
  )

  # Condition-specific GO (proximal/distal/mixed)
  for (dirn in c("Proximal_shift", "Distal_shift", "Mixed_shift")) {
    for (cond in ko_conditions) {
      genes <- shift_sets[[dataset_name]][[cond]][[dirn]]
      out_prefix <- file.path(
        go_cond_dir,
        paste0("GO_", dataset_name, "_", cond, "_", dirn)
      )
      fill_col <- if (!is.null(cfg$colors[[cond]])) cfg$colors[[cond]] else "grey60"
      
      task_id <- paste(dataset_name, dirn, cond, "condition", sep = "|")
      go_tasks[[task_id]] <- list(
        genes = genes,
        out_prefix = out_prefix,
        plot_title = paste0(cond, " ", dirn, " - ", dataset_name),
        fill_color = fill_col,
        dataset_name = dataset_name,
        dirn = dirn,
        cond = cond,
        type = "condition"
      )
    }
  }

  # Shared/non-shared GO using exact membership groups
  for (dirn in c("Proximal_shift", "Distal_shift", "Mixed_shift")) {
    if (is.null(overlap_results[[dataset_name]][[dirn]])) {
      next
    }
    groups <- overlap_results[[dataset_name]][[dirn]]$groups
    if (length(groups)) {
      for (grp in names(groups)) {
        genes <- groups[[grp]]
        out_prefix <- file.path(
          go_shared_dir,
          paste0("GO_", dataset_name, "_", grp, "_", dirn)
        )
        
        task_id <- paste(dataset_name, dirn, grp, "shared", sep = "|")
        go_tasks[[task_id]] <- list(
          genes = genes,
          out_prefix = out_prefix,
          plot_title = paste0(grp, " ", dirn, " - ", dataset_name),
          fill_color = "grey50",
          dataset_name = dataset_name,
          dirn = dirn,
          grp = grp,
          type = "shared"
        )
      }
    }
  }
}

# Run GO analysis sequentially
if (length(go_tasks) > 0) {
  message("Running ", length(go_tasks), " GO analyses sequentially...")
  
  for (task_id in names(go_tasks)) {
    task <- go_tasks[[task_id]]
    ego <- run_go_for_genes(
      genes      = task$genes,
      out_prefix = task$out_prefix,
      plot_title = task$plot_title,
      fill_color = task$fill_color
    )
    
    if (task$type == "condition") {
      go_results[[task$dataset_name]][[task$dirn]][[task$cond]] <- ego
    } else if (task$type == "shared") {
      # Store GO results for shared event groups (for downstream use / consistency with DE step 05)
      if (!exists("shared", go_results[[task$dataset_name]][[task$dirn]], inherits = FALSE)) {
        go_results[[task$dataset_name]][[task$dirn]]$shared <- list()
      }
      go_results[[task$dataset_name]][[task$dirn]]$shared[[task$grp]] <- ego
    }
  }
}

assign("GO_RESULTS", go_results, envir = .GlobalEnv)

## ----------------------------------------------------------------------
## Shared GO-terms heatmaps across 3'UTR condition sets (step 05)
## ----------------------------------------------------------------------

try({
  # Build per-direction lists of GO data.frames for condition-level sets
  cond_go_lists <- list(
    Proximal_shift = list(),
    Distal_shift   = list(),
    Mixed_shift    = list()
  )

  for (dataset_name in names(go_results)) {
    for (dirn in names(cond_go_lists)) {
      if (is.null(go_results[[dataset_name]][[dirn]])) next
      cond_entry <- go_results[[dataset_name]][[dirn]]
      for (cond in ko_conditions) {
        ego <- cond_entry[[cond]]
        if (is.null(ego)) next
        key <- paste0(dataset_name, "::", cond)
        cond_go_lists[[dirn]][[key]] <- as.data.frame(ego)
      }
    }
  }

  for (dirn in names(cond_go_lists)) {
    go_list <- cond_go_lists[[dirn]]
    if (!length(go_list)) next
    base <- file.path(go_plot_dir, paste0("GO_shared_heatmap_condition_", dirn))
    make_go_shared_heatmap(
      go_list          = go_list,
      outfile_basename = base,
      title            = paste0("GO Terms Heatmap (3'UTR condition sets – ", dirn, ")"),
      max_terms        = cfg$go$top_n * 10L,
      description_col  = "Description",
      id_col           = "ID",
      score_col        = NULL
    )
  }
}, silent = TRUE)

message("Step 05 completed")
