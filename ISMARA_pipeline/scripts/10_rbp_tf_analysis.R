#!/usr/bin/env Rscript

## 10_rbp_tf_analysis.R
## RBP analysis for ISMARA TF activity (ISMARA pipeline).
##
## This step:
##  - quantifies how many significantly changed TFs are RBPs per condition
##  - tests enrichment vs the TF-wide RBP background
##  - writes summary tables and barplots for inclusion in the HTML report

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(ggplot2)
  library(tidyr)
})

message("Step 10: RBP analysis for ISMARA TFs")

## Check prerequisites ---------------------------------------------------------
if (!exists("output_dir", envir = .GlobalEnv)) {
  stop("'output_dir' not found. Please run from ISMARA_main.R or a runner script.")
}
if (!exists("cfg", envir = .GlobalEnv)) {
  stop("'cfg' not found (configuration list).")
}

if (!exists("ensure_dir", mode = "function")) {
  stop("'ensure_dir' not found – make sure shared/99_utils.R is sourced.")
}

## Output directories ----------------------------------------------------------
tf_root  <- ensure_dir(output_dir, "03_diff_TF")
rbp_dir  <- ensure_dir(tf_root, "rbp_tf_analysis")

## Load RBP gene list ----------------------------------------------------------
if (is.null(cfg_shared$rbp_file)) {
  stop("cfg_shared$rbp_file is not defined in the shared configuration.")
}
rbp_genes <- load_rbp_genes(cfg_shared$rbp_file)
message(sprintf("Loaded %d unique RBP genes from %s",
                length(rbp_genes),
                basename(cfg_shared$rbp_file)))

## Load TF z-score table -------------------------------------------------------
tf_z_path <- file.path(tf_root, "ISMARA_TF_z_scores_all_conditions.tsv")
if (!file.exists(tf_z_path)) {
  stop("TF z-score table not found: ", tf_z_path,
       "\nPlease run 03_diff_tfs_and_plots.R first.")
}

tf_all <- readr::read_tsv(tf_z_path, show_col_types = FALSE)

if (!all(c("TF", "z", "condition") %in% names(tf_all))) {
  stop("Expected columns 'TF', 'z', and 'condition' in: ", tf_z_path)
}

## Normalise condition names using shared configuration ------------------------
if (is.null(cfg_shared$conditions)) {
  stop("cfg_shared$conditions is not defined in the shared configuration.")
}

tf_all <- tf_all %>%
  mutate(
    condition = normalize_condition_names(condition, cfg_shared$conditions)
  )

## Threshold for significant TFs -----------------------------------------------
z_cut <- if (!is.null(cfg$ismara$z_threshold) && is.finite(cfg$ismara$z_threshold)) {
  cfg$ismara$z_threshold
} else {
  1.5
}

message("Using TF significance threshold |z| >= ", z_cut)

## Per-condition TF and RBP counts ---------------------------------------------
tf_stats <- tf_all %>%
  group_by(condition) %>%
  summarise(
    n_tf_total = dplyr::n(),
    n_tf_sig   = sum(!is.na(z) & abs(z) >= z_cut),
    n_rbp_sig  = sum(!is.na(z) & abs(z) >= z_cut & TF %in% rbp_genes),
    .groups    = "drop"
  ) %>%
  mutate(
    rbp_fraction_sig = ifelse(n_tf_sig > 0, n_rbp_sig / n_tf_sig, NA_real_),
    rbp_per_100_sig  = rbp_fraction_sig * 100
  )

## Enrichment vs TF background -------------------------------------------------
tf_background <- unique(tf_all$TF)
n_tf_background <- length(tf_background)
n_rbp_total <- sum(tf_background %in% rbp_genes)

enrichment <- tf_stats %>%
  rowwise() %>%
  mutate({
    enr <- hypergeom_enrichment(
      n_in_set         = n_rbp_sig,
      set_size         = n_tf_sig,
      total_successes  = n_rbp_total,
      total_population = n_tf_background,
      p_cutoff         = 0.05
    )
    data.frame(
      expected_rbp      = enr$expected,
      enrichment_ratio  = enr$ratio,
      p_value           = enr$p_value,
      significant       = enr$significant,
      p_value_formatted = format_p_value(enr$p_value)
    )
  }) %>%
  ungroup()

## Save tables -----------------------------------------------------------------
readr::write_tsv(
  tf_stats,
  file.path(rbp_dir, "rbp_tf_stats.tsv")
)
readr::write_tsv(
  enrichment,
  file.path(rbp_dir, "rbp_tf_enrichment.tsv")
)

## Plots -----------------------------------------------------------------------

## Enforce canonical condition order for plots
cond_order <- cfg_shared$conditions$order
tf_stats$condition <- factor(tf_stats$condition,
                             levels = cond_order[cond_order %in% tf_stats$condition])

# 1) RBP TFs per 100 significant TFs
p_counts <- ggplot(tf_stats, aes(x = condition, y = rbp_per_100_sig, fill = condition)) +
  geom_col(alpha = 0.8) +
  geom_text(
    aes(label = sprintf("%.2f", rbp_per_100_sig)),
    vjust = -0.5,
    size  = 4
  ) +
  scale_fill_manual(values = unlist(cfg_shared$colors), guide = "none") +
  labs(
    title = "RBP TFs among significant ISMARA TFs",
    x = "Condition",
    y = "RBP TFs per 100 significant TFs"
  ) +
  theme_minimal()

ggsave(
  filename = file.path(rbp_dir, "rbp_tf_counts.png"),
  plot     = p_counts,
  width    = 6,
  height   = 4,
  dpi      = 300
)

# 2) Enrichment ratio vs TF background
enrichment$condition <- factor(enrichment$condition,
                               levels = cond_order[cond_order %in% enrichment$condition])
p_enrich <- ggplot(enrichment, aes(x = condition, y = enrichment_ratio, fill = significant)) +
  geom_col(alpha = 0.8) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red", alpha = 0.7) +
  geom_text(
    aes(label = sprintf("%.2fx\n(p=%s)", enrichment_ratio, p_value_formatted)),
    vjust = -0.5,
    size  = 3.5
  ) +
  scale_fill_manual(
    values = c(`TRUE` = "#d53031", `FALSE` = "gray70"),
    name   = "p < 0.05"
  ) +
  labs(
    title = "RBP TF enrichment among significant ISMARA TFs",
    x = "Condition",
    y = "Enrichment ratio (observed / expected)"
  ) +
  theme_minimal()

ggsave(
  filename = file.path(rbp_dir, "rbp_tf_enrichment.png"),
  plot     = p_enrich,
  width    = 6,
  height   = 4,
  dpi      = 300
)
###
### Per-RBP presence tables and heatmaps (up- and down-regulated TFs)
###

# Subset to RBP TFs with valid z-scores
tf_rbp_all <- tf_all %>%
  filter(TF %in% rbp_genes, !is.na(z))

if (nrow(tf_rbp_all) > 0) {
  # Helper to build presence matrix (RBP TF x condition) for a given direction
  build_tf_presence <- function(df, direction = c("up", "down")) {
    direction <- match.arg(direction)

    if (direction == "up") {
      df_dir <- df %>% filter(z >= z_cut)
    } else {
      df_dir <- df %>% filter(z <= -z_cut)
    }

    if (!nrow(df_dir)) {
      return(NULL)
    }

    df_dir %>%
      distinct(TF, condition) %>%
      mutate(present = 1L) %>%
      tidyr::pivot_wider(
        id_cols = TF,
        names_from = condition,
        values_from = present,
        values_fill = list(present = 0L)
      ) %>%
      dplyr::arrange(TF)
  }

  directions <- c("up", "down")

  for (dirn in directions) {
    presence_mat <- build_tf_presence(tf_rbp_all, dirn)

    if (is.null(presence_mat) || nrow(presence_mat) == 0) {
      next
    }

    # Save table
    out_tsv <- file.path(
      rbp_dir,
      paste0("rbp_tf_presence_", dirn, ".tsv")
    )
    readr::write_tsv(presence_mat, out_tsv)

    # Long format for heatmap
    presence_long <- presence_mat %>%
      tidyr::pivot_longer(
        cols = -TF,
        names_to = "condition",
        values_to = "present"
      ) %>%
      mutate(
        condition = factor(
          condition,
          levels = cfg_shared$conditions$order
        )
      )

    title_text <- if (dirn == "up") {
      "RBP TFs among significantly upregulated ISMARA TFs"
    } else {
      "RBP TFs among significantly downregulated ISMARA TFs"
    }

    p_heat <- ggplot(
      presence_long,
      aes(x = condition, y = TF, fill = present)
    ) +
      geom_tile(color = "grey90") +
      scale_fill_gradient(
        low = "white",
        high = "#0072B2",
        breaks = c(0, 1),
        limits = c(0, 1),
        name = "Present"
      ) +
      labs(
        title = title_text,
        x = "Condition",
        y = "RBP TF motif"
      ) +
      theme_minimal(base_size = 10) +
      theme(
        axis.text.y = element_text(size = 6),
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank()
      )

    out_png <- file.path(
      rbp_dir,
      paste0("rbp_tf_heatmap_", dirn, ".png")
    )

    n_rbps <- length(unique(presence_long$TF))
    heat_h <- max(4, min(12, n_rbps / 8))

    ggsave(
      filename = out_png,
      plot     = p_heat,
      width    = 5,
      height   = heat_h,
      dpi      = 300
    )
  }
} else {
  message("No per-RBP TF heatmaps generated (no RBP TFs with valid z-scores).")
}

message("TF RBP analysis completed. Results written to: ", rbp_dir)

