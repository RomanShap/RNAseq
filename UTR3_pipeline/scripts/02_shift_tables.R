# 02_shift_tables.R
#
# Step 2: Compute proximal/distal shifts per condition vs WT using RUD differences.

message("Step 02: Computing 3'UTR shift tables")

if (!exists("PAIRS_TABLES", envir = .GlobalEnv)) {
  stop("PAIRS_TABLES not found; run step 01 first.")
}

pairs_tables <- get("PAIRS_TABLES", envir = .GlobalEnv)

if (exists("log_ndjson", mode = "function")) {
  log_ndjson(
    location = "02_shift_tables.R:startup",
    message  = "Step 02 context",
    data     = list(
      search_path = search(),
      select_found = find("select"),
      dplyr_loaded = "package:dplyr" %in% search()
    ),
    hypothesis_id = "H1"
  )
}

cond_order <- cfg$conditions$order
if (is.null(cond_order) || !length(cond_order)) {
  cond_order <- names(cfg$conditions$sets)
}

ref_cond <- cfg$shift$reference_condition
if (is.null(ref_cond) || !ref_cond %in% cond_order) {
  stop("Reference condition not found in cfg$conditions$order: ", ref_cond)
}

ko_conditions <- setdiff(cond_order, ref_cond)
pval_prefix <- cfg$shift$pvalue_col_prefix
if (is.null(pval_prefix) || !nzchar(pval_prefix)) {
  pval_prefix <- "adjusted_fisher_pvalue_"
}

usage_metric <- cfg$shift$usage_metric
if (is.null(usage_metric) || !nzchar(usage_metric)) {
  usage_metric <- "RUD"
}

pval_thresh <- cfg$shift$pvalue_threshold
if (is.null(pval_thresh) || !is.finite(pval_thresh)) {
  pval_thresh <- 0.05
}

# Organize outputs by metric
current_metric <- if (exists("CURRENT_METRIC", envir = .GlobalEnv)) {
  get("CURRENT_METRIC", envir = .GlobalEnv)
} else {
  usage_metric
}
out_dir <- ensure_dir(PROJECT_ROOT, "output", "02_shift_tables", current_metric)
usage_dir <- ensure_dir(PROJECT_ROOT, "output", "02_usage_tables")

shift_results <- list()
shift_sets <- list()

for (dataset_name in names(pairs_tables)) {
  df <- pairs_tables[[dataset_name]]
  shift_results[[dataset_name]] <- list()
  shift_sets[[dataset_name]] <- list()

  ref_prefix <- get_condition_prefix(cfg, ref_cond)
  ref_usage_col <- paste0(usage_metric, "_", ref_prefix)
  if (!ref_usage_col %in% names(df)) {
    stop("Missing reference usage column: ", ref_usage_col)
  }

  # Save usage summary table (per-condition PUD/RUD/DUD)
  usage_cols <- c()
  for (cond in cond_order) {
    pref <- get_condition_prefix(cfg, cond)
    usage_cols <- c(
      usage_cols,
      paste0("PUD_", pref),
      paste0("RUD_", pref),
      paste0("DUD_", pref)
    )
  }
  usage_cols <- intersect(usage_cols, names(df))
  if (exists("log_ndjson", mode = "function")) {
    log_ndjson(
      location = "02_shift_tables.R:usage_table",
      message  = "Preparing usage table",
      data     = list(
        dataset = dataset_name,
        df_class = class(df),
        usage_cols_n = length(usage_cols),
        usage_cols_head = utils::head(usage_cols, 5)
      ),
      hypothesis_id = "H2"
    )
  }
  usage_out <- df[, c("gene_symbol", "gene", "proximal_id", "distal_id", usage_cols), drop = FALSE]
  readr::write_csv(
    usage_out,
    file.path(usage_dir, paste0("usage_by_condition_", dataset_name, ".csv"))
  )

  for (cond in ko_conditions) {
    cond_prefix <- get_condition_prefix(cfg, cond)
    pval_col <- paste0(pval_prefix, cond_prefix, "_", ref_prefix)
    usage_col <- paste0(usage_metric, "_", cond_prefix)

    if (!pval_col %in% names(df)) {
      stop("Missing p-value column: ", pval_col)
    }
    if (!usage_col %in% names(df)) {
      stop("Missing usage column: ", usage_col)
    }

    if (exists("log_ndjson", mode = "function")) {
      log_ndjson(
        location = "02_shift_tables.R:select",
        message  = "Before select() in shift table",
        data     = list(
          dataset = dataset_name,
          condition = cond,
          df_class = class(df),
          select_found = find("select"),
          dplyr_loaded = "package:dplyr" %in% search()
        ),
        hypothesis_id = "H1"
      )
    }

    res <- df %>%
      dplyr::filter(.data[[pval_col]] < pval_thresh) %>%
      dplyr::mutate(
        usage_diff = .data[[usage_col]] - .data[[ref_usage_col]],
        shift_direction = dplyr::case_when(
          usage_diff > 0  ~ "Proximal_shift",
          usage_diff < 0  ~ "Distal_shift",
          TRUE            ~ "No_shift"
        )
      ) %>%
      dplyr::select(
        gene_symbol,
        gene,
        proximal_id,
        distal_id,
        all_of(usage_col),
        all_of(ref_usage_col),
        usage_diff,
        all_of(pval_col),
        shift_direction
      )

    shift_results[[dataset_name]][[cond]] <- res

    # Gene sets for overlaps
    shift_sets[[dataset_name]][[cond]] <- list(
      Proximal_shift = unique(res$gene_symbol[res$shift_direction == "Proximal_shift"]),
      Distal_shift   = unique(res$gene_symbol[res$shift_direction == "Distal_shift"])
    )

    # Save per-condition shift table
    out_csv <- file.path(
      out_dir,
      paste0(dataset_name, "_", cond, "_vs_", ref_cond, "_shift.csv")
    )
    readr::write_csv(res, out_csv)
  }

  # Mixed-shift gene sets: genes with any shift (proximal or distal) per condition.
  # Per-condition union of Proximal_shift and Distal_shift for overlap and GO analyses.
  for (cond in ko_conditions) {
    prox_cond <- shift_sets[[dataset_name]][[cond]]$Proximal_shift
    dist_cond <- shift_sets[[dataset_name]][[cond]]$Distal_shift
    shift_sets[[dataset_name]][[cond]]$Mixed_shift <- unique(c(
      if (length(prox_cond)) prox_cond else character(0),
      if (length(dist_cond)) dist_cond else character(0)
    ))
  }
}

assign("SHIFT_RESULTS", shift_results, envir = .GlobalEnv)
assign("SHIFT_SETS", shift_sets, envir = .GlobalEnv)

message("Step 02 completed")
