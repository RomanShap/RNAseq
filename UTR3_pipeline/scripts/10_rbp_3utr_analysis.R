#!/usr/bin/env Rscript

## 10_rbp_3utr_analysis.R
## RBP analysis for 3'UTR usage shifts (3UTR pipeline).
##
## This step:
##  - counts how many 3'UTR-shifted genes are RBPs in each KO condition
##  - performs a simple enrichment test vs a genome-wide RBP background
##  - writes summary tables and barplots for inclusion in the HTML report

suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
})

message("Step 10: RBP analysis for 3'UTR shifts")

## Check prerequisites ---------------------------------------------------------
if (!exists("PROJECT_ROOT", envir = .GlobalEnv)) {
  stop("PROJECT_ROOT not found. Please run from UTR3_main.R or a runner script.")
}

## Shared helpers (ensure_dir, etc.) are expected from shared/99_utils.R
if (!exists("ensure_dir", mode = "function")) {
  stop("'ensure_dir' not found – make sure shared/99_utils.R is sourced.")
}

## Output directories ----------------------------------------------------------
step_output <- ensure_dir(PROJECT_ROOT, "output", "10_rbp_3utr")
tables_dir  <- ensure_dir(step_output, "tables")
plots_dir   <- ensure_dir(step_output, "plots")

## Load RBP gene list ----------------------------------------------------------
if (!exists("cfg", envir = .GlobalEnv)) {
  stop("'cfg' not found (configuration list).")
}
if (is.null(cfg_shared$rbp_file)) {
  stop("cfg_shared$rbp_file is not defined in the shared configuration.")
}
rbp_genes <- load_rbp_genes(cfg_shared$rbp_file)
message(sprintf("Loaded %d unique RBP genes from %s",
                length(rbp_genes),
                basename(cfg_shared$rbp_file)))

## Load 3'UTR top/bottom genes (current metric, from step 04) -------------------
current_metric <- if (exists("CURRENT_METRIC", envir = .GlobalEnv)) {
  get("CURRENT_METRIC", envir = .GlobalEnv)
} else {
  if (exists("cfg", envir = .GlobalEnv) && !is.null(get("cfg", envir = .GlobalEnv)$shift$usage_metric)) {
    get("cfg", envir = .GlobalEnv)$shift$usage_metric
  } else {
    "RUD"
  }
}
overlap_base <- file.path(PROJECT_ROOT, "output", "04_overlap", current_metric)
dataset_names <- list.dirs(overlap_base, recursive = FALSE, full.names = FALSE)
top_bottom_path <- NULL
for (ds in dataset_names) {
  cand <- file.path(overlap_base, ds, paste0("top_bottom_genes_", current_metric, "_by_condition.csv"))
  if (file.exists(cand)) {
    top_bottom_path <- cand
    break
  }
}
if (is.null(top_bottom_path)) {
  stop("Top/bottom 3'UTR gene table not found under: ", overlap_base, " (looked for top_bottom_genes_", current_metric, "_by_condition.csv)")
}

top_bottom <- readr::read_csv(top_bottom_path, show_col_types = FALSE)

if (!"gene_symbol" %in% names(top_bottom)) {
  stop("Expected column 'gene_symbol' in 3'UTR overlap table: ", top_bottom_path)
}
if (!"condition" %in% names(top_bottom)) {
  stop("Expected column 'condition' in 3'UTR overlap table: ", top_bottom_path)
}

## Normalise condition names using shared configuration ------------------------
if (is.null(cfg_shared$conditions)) {
  stop("cfg_shared$conditions is not defined in the shared configuration.")
}

top_bottom <- top_bottom %>%
  mutate(
    condition = normalize_condition_names(condition, cfg_shared$conditions)
  )

## Build per-condition gene sets ----------------------------------------------
utr_sets <- top_bottom %>%
  group_by(condition) %>%
  summarise(
    genes = list(unique(gene_symbol)),
    .groups = "drop"
  )

## Count RBPs per condition ----------------------------------------------------
rbp_counts <- utr_sets %>%
  rowwise() %>%
  mutate(
    n_genes_total = length(genes),
    n_rbp         = sum(genes %in% rbp_genes),
    rbp_per_100_genes = if (n_genes_total > 0) (n_rbp / n_genes_total) * 100 else NA_real_
  ) %>%
  ungroup() %>%
  dplyr::select(condition, n_genes_total, n_rbp, rbp_per_100_genes)

## Simple enrichment vs genome-wide RBP background ----------------------------
total_genes_background <- 20000L  # Approximate protein-coding genes in human
n_rbp_total <- length(rbp_genes)

enrichment <- rbp_counts %>%
  rowwise() %>%
  mutate({
    enr <- hypergeom_enrichment(
      n_in_set         = n_rbp,
      set_size         = n_genes_total,
      total_successes  = n_rbp_total,
      total_population = total_genes_background,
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
  rbp_counts,
  file.path(tables_dir, "rbp_3utr_counts.tsv")
)
readr::write_tsv(
  enrichment,
  file.path(tables_dir, "rbp_3utr_enrichment.tsv")
)

## Plots -----------------------------------------------------------------------

# 1) RBPs per 100 genes
## Enforce canonical condition order for plots
cond_order <- cfg_shared$conditions$order
rbp_counts$condition <- factor(rbp_counts$condition,
                               levels = cond_order[cond_order %in% rbp_counts$condition])

p_counts <- ggplot(rbp_counts, aes(x = condition, y = rbp_per_100_genes, fill = condition)) +
  geom_col(alpha = 0.8) +
  geom_text(
    aes(label = sprintf("%.2f", rbp_per_100_genes)),
    vjust = -0.5,
    size = 4
  ) +
  scale_fill_manual(
    values = unlist(cfg_shared$colors),
    guide = "none"
  ) +
  labs(
    title = "RBPs among 3'UTR-shifted genes",
    x = "Condition",
    y = "RBP genes per 100 3'UTR-shifted genes"
  ) +
  theme_minimal()

ggsave(
  filename = file.path(plots_dir, "rbp_3utr_counts.png"),
  plot     = p_counts,
  width    = 6,
  height   = 4,
  dpi      = 300
)

# 2) Enrichment ratio vs expectation
enrichment$condition <- factor(enrichment$condition,
                               levels = cond_order[cond_order %in% enrichment$condition])
p_enrich <- ggplot(enrichment, aes(x = condition, y = enrichment_ratio, fill = significant)) +
  geom_col(alpha = 0.8) +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red", alpha = 0.7) +
  geom_text(
    aes(label = sprintf("%.2fx\n(p=%s)", enrichment_ratio, p_value_formatted)),
    vjust = -0.5,
    size = 3.5
  ) +
  scale_fill_manual(
    values = c(`TRUE` = "#d53031", `FALSE` = "gray70"),
    name   = "p < 0.05"
  ) +
  labs(
    title = "RBP enrichment among 3'UTR-shifted genes",
    x = "Condition",
    y = "Enrichment ratio (observed / expected)"
  ) +
  theme_minimal()

ggsave(
  filename = file.path(plots_dir, "rbp_3utr_enrichment.png"),
  plot     = p_enrich,
  width    = 6,
  height   = 4,
  dpi      = 300
)

###
### Per-RBP presence tables and heatmaps (by shift direction)
###

# Subset to RBP genes with shift annotation
rbp_top_bottom <- top_bottom %>%
  filter(gene_symbol %in% rbp_genes)

if (nrow(rbp_top_bottom) > 0 && "shift_direction" %in% names(rbp_top_bottom)) {
  # Normalise shift direction labels
  rbp_top_bottom <- rbp_top_bottom %>%
    mutate(
      shift_direction = as.character(shift_direction),
      shift_direction = ifelse(
        is.na(shift_direction), "Unknown", shift_direction
      )
    )

  # Helper to build presence matrix (RBP x condition) for a given shift type
  build_presence_matrix <- function(df, shift_type) {
    df %>%
      filter(shift_direction == shift_type) %>%
      distinct(gene_symbol, condition) %>%
      mutate(present = 1L) %>%
      tidyr::pivot_wider(
        id_cols = gene_symbol,
        names_from = condition,
        values_from = present,
        values_fill = list(present = 0L)
      ) %>%
      arrange(gene_symbol)
  }

  shift_types <- c("Proximal_shift", "Distal_shift", "Mixed_shift")

  for (st in shift_types) {
    presence_mat <- build_presence_matrix(rbp_top_bottom, st)

    if (nrow(presence_mat) == 0) {
      next
    }

    # Save table
    out_tsv <- file.path(
      tables_dir,
      paste0("rbp_3utr_presence_", st, ".tsv")
    )
    readr::write_tsv(presence_mat, out_tsv)

    # Long format for heatmap
    presence_long <- presence_mat %>%
      tidyr::pivot_longer(
        cols = -gene_symbol,
        names_to = "condition",
        values_to = "present"
      )

    # Order conditions consistently using shared config
    presence_long <- presence_long %>%
      mutate(
        condition = factor(
          condition,
          levels = cfg_shared$conditions$order
        )
      )

    # Heatmap
    title_text <- paste0(
      "RBP presence in 3'UTR-shifted genes (", st, ")"
    )

    p_heat <- ggplot(
      presence_long,
      aes(x = condition, y = gene_symbol, fill = present)
    ) +
      geom_tile(color = "grey90") +
      scale_fill_gradient(
        low = "white",
        high = "#d53031",
        breaks = c(0, 1),
        limits = c(0, 1),
        name = "Present"
      ) +
      labs(
        title = title_text,
        x = "Condition",
        y = "RBP gene"
      ) +
      theme_minimal(base_size = 10) +
      theme(
        axis.text.y = element_text(size = 6),
        axis.text.x = element_text(angle = 45, hjust = 1),
        panel.grid = element_blank()
      )

    out_png <- file.path(
      plots_dir,
      paste0("rbp_3utr_heatmap_", st, ".png")
    )

    # Height scales with number of RBPs, but cap it
    n_rbps <- length(unique(presence_long$gene_symbol))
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
  message("No per-RBP 3'UTR heatmaps generated (no RBPs found or 'shift_direction' missing).")
}

message("3'UTR RBP analysis completed. Results written to: ", step_output)

