# 02_summary_metrics.R
#
# Step 2: Compute general summary metrics for filtered splicing events.
#
# This script consumes the list of filtered event tables produced in step 01
# (available as the global object `FILTERED_EVENTS`) and computes basic
# statistics for each condition using `compute_splicing_metrics()`.  It also
# produces simple histograms of ΔPSI and MV.dPsi distributions for quick
# inspection.  Results are saved to the output directory `02_metrics/`.

message("Step 02: Computing summary metrics")

## Create output directory -----------------------------------------------------
step_output <- file.path(PROJECT_ROOT, "output", "02_metrics")
if (!dir.exists(step_output)) dir.create(step_output, recursive = TRUE)

# Check that filtered events are available
if (!exists("FILTERED_EVENTS", envir = .GlobalEnv)) {
  stop("FILTERED_EVENTS object is missing; please run step 01 first")
}
filtered_tables <- get("FILTERED_EVENTS", envir = .GlobalEnv)

## Compute metrics per condition ----------------------------------------------
metrics_list <- purrr::map(filtered_tables, compute_splicing_metrics)
metrics_df <- dplyr::bind_rows(metrics_list, .id = "condition")

## Save metrics to disk --------------------------------------------------------
metrics_tsv <- file.path(step_output, "summary_metrics.tsv")
readr::write_tsv(metrics_df, metrics_tsv)
metrics_rds <- file.path(step_output, "summary_metrics.rds")
saveRDS(metrics_df, metrics_rds)
message(sprintf("Summary metrics saved to %s and %s", metrics_tsv, metrics_rds))

# ## Plot distributions ----------------------------------------------------------
hist_output_mv    <- file.path(step_output, "mv_distribution.png")
hist_output_dpsi  <- file.path(step_output, "dpsi_distribution.png")
hist_mv_by_cond   <- file.path(step_output, "mv_distribution_by_condition.png")
hist_dpsi_by_cond <- file.path(step_output, "dpsi_distribution_by_condition.png")

## Collect MV and dPSI values across all conditions (long format)
mv_long   <- list()
dpsi_long <- list()

for (cond in names(filtered_tables)) {
  df <- filtered_tables[[cond]]

  mv_col <- intersect(
    c("MV.dPsi._at_0.95", "MV[dPsi]_at_0.95", "MV"),
    names(df)
  )
  dpsi_col <- intersect(
    c("E.dPsi.", "E[dPsi]", "dPsi", "DeltaPSI"),
    names(df)
  )

  if (length(mv_col) > 0) {
    mv_long[[cond]] <- data.frame(
      Condition = cond,
      MV        = df[[mv_col[1]]]
    )
  }

  if (length(dpsi_col) > 0) {
    dpsi_long[[cond]] <- data.frame(
      Condition = cond,
      dPSI      = df[[dpsi_col[1]]]
    )
  }
}

mv_long   <- if (length(mv_long))   dplyr::bind_rows(mv_long)   else NULL
dpsi_long <- if (length(dpsi_long)) dplyr::bind_rows(dpsi_long) else NULL

## 1) Global MV histogram (all conditions pooled) ------------------------------
if (!is.null(mv_long) && nrow(mv_long) > 0) {
  p_mv <- ggplot(mv_long, aes(x = MV)) +
    geom_histogram(binwidth = 0.02, fill = "grey60", colour = "white") +
    labs(
      title = "Distribution of MV[dPsi] (all conditions)",
      x     = "MV[dPsi]",
      y     = "Count"
    ) +
    theme_minimal()

  ggsave(hist_output_mv, p_mv, width = 6, height = 4)
  message(sprintf("MV distribution plot saved to %s", hist_output_mv))

  ## 2) MV histogram by condition (facet per KO) ------------------------------
  p_mv_by_cond <- ggplot(mv_long, aes(x = MV)) +
    geom_histogram(binwidth = 0.02, fill = "grey60", colour = "white") +
    facet_wrap(~ Condition, ncol = 2) +
    labs(
      title = "Distribution of MV[dPsi] by condition",
      x     = "MV[dPsi]",
      y     = "Count"
    ) +
    theme_minimal()

  ggsave(hist_mv_by_cond, p_mv_by_cond, width = 8, height = 6)
  message(sprintf("MV by-condition distribution plot saved to %s", hist_mv_by_cond))
} else {
  warning("No MV values found; MV distribution plots not generated")
}

## 3) Global ΔPSI histogram (all conditions pooled) ---------------------------
if (!is.null(dpsi_long) && nrow(dpsi_long) > 0) {
  p_dpsi <- ggplot(dpsi_long, aes(x = dPSI)) +
    geom_histogram(binwidth = 0.01, fill = "firebrick", colour = "white") +
    labs(
      title = "Distribution of ΔPSI (all conditions)",
      x     = "ΔPSI",
      y     = "Count"
    ) +
    theme_minimal()

  ggsave(hist_output_dpsi, p_dpsi, width = 6, height = 4)
  message(sprintf("ΔPSI distribution plot saved to %s", hist_output_dpsi))

  ## 4) ΔPSI histogram by condition (facet per KO) ----------------------------
  p_dpsi_by_cond <- ggplot(dpsi_long, aes(x = dPSI)) +
    geom_histogram(binwidth = 0.01, fill = "firebrick", colour = "white") +
    facet_wrap(~ Condition, ncol = 2) +
    labs(
      title = "Distribution of ΔPSI by condition",
      x     = "ΔPSI",
      y     = "Count"
    ) +
    theme_minimal()

  ggsave(hist_dpsi_by_cond, p_dpsi_by_cond, width = 8, height = 6)
  message(sprintf("ΔPSI by-condition distribution plot saved to %s", hist_dpsi_by_cond))
} else {
  warning("No ΔPSI values found; ΔPSI distribution plots not generated")
}

if (length(mv_values) > 0) {
  p_mv <- ggplot(data.frame(MV = mv_values), aes(x = MV)) +
    geom_histogram(binwidth = 0.02, fill = "steelblue", colour = "white") +
    labs(title = "Distribution of MV.dPsi", x = "MV.dPsi", y = "Count") +
    theme_minimal()
  ggsave(hist_output_mv, p_mv, width = 6, height = 4)
  message(sprintf("MV distribution plot saved to %s", hist_output_mv))
} else {
  warning("No MV values found; MV distribution plot not generated")
}

if (length(dpsi_values) > 0) {
  p_dpsi <- ggplot(data.frame(dPSI = dpsi_values), aes(x = dPSI)) +
    geom_histogram(binwidth = 0.01, fill = "firebrick", colour = "white") +
    labs(title = "Distribution of ΔPSI", x = "ΔPSI", y = "Count") +
    theme_minimal()
  ggsave(hist_output_dpsi, p_dpsi, width = 6, height = 4)
  message(sprintf("ΔPSI distribution plot saved to %s", hist_output_dpsi))
} else {
  warning("No ΔPSI values found; ΔPSI distribution plot not generated")
}

## Return metrics to global environment ---------------------------------------
assign("SUMMARY_METRICS", metrics_df, envir = .GlobalEnv)
message("Step 02 completed")