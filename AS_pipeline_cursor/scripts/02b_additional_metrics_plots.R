# Step 2b: Additional summary metrics and visualization plots.
#
# This script creates additional visualization plots for the alternative splicing
# pipeline, including event counts by condition, dPSI magnitude distributions,
# and quality control plots.

message("Step 02b: Creating additional metrics plots")

## Create output directories -----------------------------------------------------
step_output <- ensure_dir(PROJECT_ROOT, "output", "02_metrics")
qc_dir <- ensure_dir(step_output, "qc_plots")

## Check prerequisites ---------------------------------------------------------
if (!exists("FILTERED_EVENTS", envir = .GlobalEnv)) {
  stop("FILTERED_EVENTS object is missing; please run step 01 first")
}
filtered_tables <- get("FILTERED_EVENTS", envir = .GlobalEnv)

## Collect data for plotting ----------------------------------------------------
dpsi_long <- list()
mv_long <- list()

for (cond in names(filtered_tables)) {
  df <- filtered_tables[[cond]]
  
  dpsi_col <- intersect(
    c("E.dPsi.", "E[dPsi]", "dPsi", "DeltaPSI"),
    names(df)
  )
  mv_col <- intersect(
    c("MV.dPsi._at_0.95", "MV[dPsi]_at_0.95", "MV"),
    names(df)
  )
  
  if (length(dpsi_col) > 0) {
    dpsi_long[[cond]] <- data.frame(
      Condition = cond,
      dPSI = df[[dpsi_col[1]]],
      abs_dPSI = abs(df[[dpsi_col[1]]])
    )
  }
  
  if (length(mv_col) > 0 && length(dpsi_col) > 0) {
    mv_long[[cond]] <- data.frame(
      Condition = cond,
      MV = df[[mv_col[1]]],
      dPSI = df[[dpsi_col[1]]]
    )
  }
}

dpsi_long <- if (length(dpsi_long)) dplyr::bind_rows(dpsi_long) else NULL
mv_long <- if (length(mv_long)) dplyr::bind_rows(mv_long) else NULL

## 1) Event counts by condition (stacked bar chart) ----------------------------
event_counts <- data.frame(
  Condition = names(filtered_tables),
  Count = sapply(filtered_tables, nrow)
)

p_event_counts <- ggplot(event_counts, aes(x = Condition, y = Count, fill = Condition)) +
  geom_col() +
  geom_text(aes(label = Count), vjust = -0.5, size = 5) +
  scale_fill_manual(values = cfg$colors[names(cfg$colors) %in% event_counts$Condition]) +
  labs(
    title = "Total AS events by condition",
    x = "Condition",
    y = "Number of events"
  ) +
  theme_minimal() +
  theme(
    plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
    axis.text.x = element_text(size = 12),
    axis.text.y = element_text(size = 12),
    axis.title = element_text(size = 14),
    legend.position = "none"
  )

event_counts_path <- file.path(step_output, "event_counts_by_condition")
save_plot_png_pdf(p_event_counts, event_counts_path, width = 8, height = 6)

## 2) dPSI magnitude distribution (violin/boxplot) -----------------------------
if (!is.null(dpsi_long) && nrow(dpsi_long) > 0) {
  p_dpsi_mag <- ggplot(dpsi_long, aes(x = Condition, y = abs_dPSI, fill = Condition)) +
    geom_violin(alpha = 0.7, trim = FALSE) +
    geom_boxplot(width = 0.2, alpha = 0.8, outlier.size = 0.5) +
    scale_fill_manual(values = cfg$colors[names(cfg$colors) %in% unique(dpsi_long$Condition)]) +
    labs(
      title = "Distribution of |ΔPSI| by condition",
      x = "Condition",
      y = "|ΔPSI|"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      axis.text.x = element_text(size = 12),
      axis.text.y = element_text(size = 12),
      axis.title = element_text(size = 14),
      legend.position = "none"
    )
  
  dpsi_mag_path <- file.path(step_output, "dpsi_magnitude_distribution")
  save_plot_png_pdf(p_dpsi_mag, dpsi_mag_path, width = 10, height = 6)
}

## 3) MV vs dPSI scatter plot (QC) ---------------------------------------------
if (!is.null(mv_long) && nrow(mv_long) > 0) {
  p_mv_dpsi <- ggplot(mv_long, aes(x = MV, y = abs(dPSI), color = Condition)) +
    geom_point(alpha = 0.5, size = 0.5) +
    scale_color_manual(values = cfg$colors[names(cfg$colors) %in% unique(mv_long$Condition)]) +
    labs(
      title = "MV[dPsi] vs |ΔPSI|",
      x = "MV[dPsi]",
      y = "|ΔPSI|"
    ) +
    theme_minimal() +
    theme(
      plot.title = element_text(size = 16, face = "bold", hjust = 0.5),
      axis.text = element_text(size = 12),
      axis.title = element_text(size = 14),
      legend.position = "right"
    )
  
  mv_dpsi_path <- file.path(qc_dir, "mv_vs_dpsi_scatter")
  save_plot_png_pdf(p_mv_dpsi, mv_dpsi_path, width = 10, height = 6)
}

message("Step 02b completed")


