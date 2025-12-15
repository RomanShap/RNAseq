# # 04_pca_svd_qc.R
# #
# # Step 4: PCA and SVD quality control.
# #
# # This script performs principal component analysis (PCA) and singular
# # value decomposition (SVD) on the filtered PSI matrix produced in step 01.
# # PCA and SVD are run separately for each major event type (EX, INT, ALTA,
# # ALTD).  If fewer than two events or two samples remain for a given type
# # the analysis is skipped for that type.  Results include PC1/PC2 scatter
# # plots, SVD scree plots and, optionally, SVD on the residual matrix with
# # the first component removed.  All results are written to the output
# # directory `04_pca/`.

# message("Step 04: Performing PCA and SVD QC")

# ## Check if PCA/SVD is enabled -----------------------------------------------
# if (!isTRUE(cfg$pca$enabled)) {
#   message("PCA is disabled in configuration; skipping step 04")
#   return(invisible(NULL))
# }

# ## Create output directory -----------------------------------------------------
# step_output <- file.path(PROJECT_ROOT, "output", "04_pca")
# if (!dir.exists(step_output)) dir.create(step_output, recursive = TRUE)

# ## Retrieve PSI matrix and event splits ---------------------------------------
# if (!exists("PSI_MATRIX", envir = .GlobalEnv)) {
#   stop("PSI_MATRIX object is missing; please run step 01 first")
# }
# psi_mat <- get("PSI_MATRIX", envir = .GlobalEnv)

# ## Determine sample information ------------------------------------------------
# sample_info <- data.frame(
#   sample = unlist(cfg$sets),
#   condition = rep(names(cfg$sets), lengths(cfg$sets)),
#   stringsAsFactors = FALSE
# )
# rownames(sample_info) <- sample_info$sample

# ## Loop over event types -------------------------------------------------------
# event_types <- c("EX", "INT", "ALTA", "ALTD")

# for (etype in event_types) {
#   message(sprintf("Processing event type: %s", etype))
  
#   # Select events belonging to this type based on EVENT prefix
#   event_idx <- grepl(etype, rownames(psi_mat))
#   mat <- psi_mat[event_idx, , drop = FALSE]
  
#   # Basic check: enough rows/columns
#   if (nrow(mat) < 2L || ncol(mat) < 2L) {
#     warning(sprintf("Skipping PCA/SVD for %s: too few events or samples", etype))
#     next
#   }
  
#   # ---------------------------------------------------------------------------
#   # Clean the matrix BEFORE feeding it to generic helpers:
#   #  - remove events with zero/NA variance across samples
#   #  - drop all-NA rows
#   #  - impute remaining NAs with row medians
#   # ---------------------------------------------------------------------------
  
#   row_var <- apply(mat, 1L, var, na.rm = TRUE)
#   keep    <- is.finite(row_var) & (row_var > 0)
  
#   if (!any(keep) || sum(keep) < 2L) {
#     warning(sprintf(
#       "Skipping PCA/SVD for %s: not enough variable events after variance filter",
#       etype
#     ))
#     next
#   }
  
#   mat <- mat[keep, , drop = FALSE]
  
#   # Impute any remaining NAs with row medians (event-wise)
#   if (anyNA(mat)) {
#     for (i in seq_len(nrow(mat))) {
#       row_vals <- mat[i, ]
#       if (all(is.na(row_vals))) {
#         next  # fully NA rows should not exist after 'keep', but stay defensive
#       }
#       row_med <- median(row_vals, na.rm = TRUE)
#       row_vals[is.na(row_vals)] <- row_med
#       mat[i, ] <- row_vals
#     }
#   }
  
#   # ---------------------------------------------------------------------------
#   # PCA using generalized helper pca_from_counts()
#   # ---------------------------------------------------------------------------
#   pca_res <- tryCatch(
#     {
#       pca_from_counts(
#         counts        = mat,
#         sample_info   = sample_info,
#         log_transform = FALSE,       # PSI values, no log on this side
#         pseudocount   = 1,
#         n_top_var     = cfg$pca$n_top_var  # can be NULL -> all variable events
#       )
#     },
#     error = function(e) {
#       warning(sprintf(
#         "Skipping PCA for %s due to error in pca_from_counts: %s",
#         etype, conditionMessage(e)
#       ))
#       NULL
#     }
#   )
  
#   if (!is.null(pca_res)) {
#     # Use shared plotting helper to keep style consistent across pipelines
#     p_pca <- plot_pca_scores(
#       pca_result       = pca_res,
#       title            = sprintf("PCA of PSI values (%s)", etype),
#       group_colors     = cfg$colors,
#       label_replicates = TRUE
#     )
    
#     pca_plot_path <- file.path(step_output, sprintf("PCA_%s_PC1_PC2.png", etype))
#     ggsave(pca_plot_path, p_pca, width = 6, height = 4)
    
#     pca_rds_path <- file.path(step_output, sprintf("PCA_%s.rds", etype))
#     saveRDS(pca_res, pca_rds_path)
#   }
  
#   # ---------------------------------------------------------------------------
#   # SVD using generalized helper run_svd()
#   # ---------------------------------------------------------------------------
#   if (isTRUE(cfg$pca$svd$enabled)) {
#     svd_res <- tryCatch(
#       {
#         run_svd(
#           counts             = mat,
#           sample_info        = sample_info,
#           log_pseudocount    = 1,    # log2(PSI + 1)
#           quantile_normalise = FALSE, # PSI, not raw counts
#           subtract_pc1       = isTRUE(cfg$pca$svd$subtract_pc1)
#         )
#       },
#       error = function(e) {
#         warning(sprintf(
#           "Skipping SVD for %s due to error in run_svd: %s",
#           etype, conditionMessage(e)
#         ))
#         NULL
#       }
#     )
    
#     if (!is.null(svd_res)) {
#       # 1) Scree plot
#       svd_scree_plot <- plot_svd_scree(
#         variance_df = svd_res$variance_full,
#         title       = sprintf("SVD scree (%s)", etype)
#       )
      
#       svd_plot_path <- file.path(step_output, sprintf("SVD_scree_%s.png", etype))
#       ggsave(svd_plot_path, svd_scree_plot, width = 6, height = 4)
      
#       # 2) Mean ± SD plots per condition for selected components
#       comps_to_plot <- cfg$pca$svd$components_to_plot
      
#       if (is.null(comps_to_plot)) {
#         comp_cols <- grep("^PC", colnames(svd_res$sample_scores), value = TRUE)
#         comps_to_plot <- seq_along(comp_cols)
#       } else {
#         max_pc <- length(grep("^PC", colnames(svd_res$sample_scores)))
#         comps_to_plot <- comps_to_plot[comps_to_plot <= max_pc]
#       }
      
#       for (comp in comps_to_plot) {
#         p_comp <- plot_svd_component_means(
#           svd_result = svd_res,
#           component  = comp,
#           palette    = cfg$colors,
#           title      = sprintf("Mean of PC%d by Condition (%s)", comp, etype)
#         )
        
#         outfile_comp <- file.path(
#           step_output,
#           sprintf("SVD_PC%d_means_%s.png", comp, etype)
#         )
#         ggsave(outfile_comp, p_comp, width = 6, height = 5)
#       }
      
#       svd_rds_path <- file.path(step_output, sprintf("SVD_%s.rds", etype))
#       saveRDS(svd_res, svd_rds_path)
#     }
#   }
# }

# message("Step 04 completed")
# stop("Step 04 completed")





# 04_pca_svd_qc.R
#
# Step 4: PCA / SVD QC on PSI matrices
# Legacy-aligned implementation:
#  - PSI used directly (no log transform)
#  - no MV / dPSI prefiltering
#  - na.omit on events
#  - optional PC1 subtraction
#  - scree plots computed on residual variance
#  - PLUS: per-condition PC mean ± SD plots (like legacy)

message("Step 04: PCA / SVD QC (legacy-aligned)")

## ----------------------------------------------------------------------
## Guard
## ----------------------------------------------------------------------

if (!isTRUE(cfg$pca$enabled)) {
  message("PCA/SVD disabled in config; skipping step 04")
  return(invisible(NULL))
}

## ----------------------------------------------------------------------
## Output directory
## ----------------------------------------------------------------------

step_output <- file.path(PROJECT_ROOT, "output", "04_pca")
if (!dir.exists(step_output)) dir.create(step_output, recursive = TRUE)

## ----------------------------------------------------------------------
## Inputs
## ----------------------------------------------------------------------

if (!exists("PSI_MATRIX", envir = .GlobalEnv)) {
  stop("PSI_MATRIX not found. Run step 01 first.")
}
psi_mat <- get("PSI_MATRIX", envir = .GlobalEnv)

## sample_info must match PSI columns
sample_info <- data.frame(
  sample    = unlist(cfg$sets),
  condition = rep(names(cfg$sets), lengths(cfg$sets)),
  stringsAsFactors = FALSE
)
rownames(sample_info) <- sample_info$sample

## ----------------------------------------------------------------------
## Helpers
## ----------------------------------------------------------------------

subtract_pc1 <- function(mat) {
  sv <- svd(mat)
  u1 <- sv$u[, 1, drop = FALSE]
  v1 <- sv$v[, 1, drop = FALSE]
  d1 <- sv$d[1]
  mat - (u1 %*% t(v1)) * d1
}

svd_variance_df <- function(svd_obj) {
  v <- (svd_obj$d ^ 2)
  v <- v / sum(v)
  data.frame(
    Component          = seq_along(v),
    ExplainedVariance  = v,
    CumulativeVariance = cumsum(v)
  )
}

plot_svd_pc_means <- function(scores_df, pc_col, etype, outpath, palette = NULL) {
  # scores_df: Sample, Condition, PC1..PCn
  df <- scores_df[, c("Condition", pc_col), drop = FALSE]
  colnames(df) <- c("Condition", "Score")

  sum_df <- df |>
    dplyr::group_by(Condition) |>
    dplyr::summarise(
      mean_score = mean(Score, na.rm = TRUE),
      sd_score   = stats::sd(Score, na.rm = TRUE),
      .groups    = "drop"
    )

  p <- ggplot2::ggplot(sum_df, ggplot2::aes(x = Condition, y = mean_score, color = Condition)) +
    ggplot2::geom_point(size = 3) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = mean_score - sd_score, ymax = mean_score + sd_score),
      width = 0.15
    ) +
    ggplot2::labs(
      title = sprintf("Mean of %s by Condition (SVD, %s)", pc_col, etype),
      x = "Condition",
      y = sprintf("%s score", pc_col),
      color = "Condition"
    ) +
    ggplot2::theme_bw()

  if (!is.null(palette)) {
    p <- p + ggplot2::scale_color_manual(values = palette)
  }

  ggplot2::ggsave(outpath, p, width = 6, height = 5)
}

## ----------------------------------------------------------------------
## Event types
## ----------------------------------------------------------------------

event_types <- c("EX", "INT", "ALTA", "ALTD")

for (etype in event_types) {

  message("Processing event type: ", etype)

  ## Select events by VAST prefix
  idx <- grepl(paste0("^Hsa", etype), rownames(psi_mat))
  mat <- psi_mat[idx, , drop = FALSE]

  if (nrow(mat) < 2 || ncol(mat) < 2) {
    warning("Skipping ", etype, ": not enough events/samples")
    next
  }

  ## --------------------------------------------------------------------
  ## Legacy cleaning
  ## --------------------------------------------------------------------

  # Drop rows with any NA (legacy na.omit behaviour)
  mat <- stats::na.omit(mat)

  # Drop zero-variance events
  rv <- apply(mat, 1, var)
  mat <- mat[is.finite(rv) & rv > 0, , drop = FALSE]

  if (nrow(mat) < 2) {
    warning("Skipping ", etype, ": no variable events after filtering")
    next
  }

  ## --------------------------------------------------------------------
  ## PCA (PSI directly, no transform)
  ## --------------------------------------------------------------------

  pca_res <- tryCatch(
    prcomp(t(mat), center = TRUE, scale. = TRUE),
    error = function(e) {
      warning("PCA failed for ", etype, ": ", conditionMessage(e))
      NULL
    }
  )

  if (!is.null(pca_res)) {
    var_expl <- (pca_res$sdev ^ 2) / sum(pca_res$sdev ^ 2)

    scores <- data.frame(
      Sample    = rownames(pca_res$x),
      PC1       = pca_res$x[, 1],
      PC2       = pca_res$x[, 2],
      Condition = sample_info[rownames(pca_res$x), "condition"],
      stringsAsFactors = FALSE
    )

    p_pca <- ggplot2::ggplot(scores, ggplot2::aes(PC1, PC2, color = Condition)) +
      ggplot2::geom_point(size = 3) +
      ggplot2::labs(
        title = sprintf("PCA (PSI, legacy) – %s", etype),
        x = sprintf("PC1 (%.1f%%)", 100 * var_expl[1]),
        y = sprintf("PC2 (%.1f%%)", 100 * var_expl[2])
      ) +
      ggplot2::theme_bw()

    if (!is.null(cfg$colors)) {
      p_pca <- p_pca + ggplot2::scale_color_manual(values = cfg$colors)
    }

    ggplot2::ggsave(
      file.path(step_output, sprintf("PCA_%s_PC1_PC2.png", etype)),
      p_pca, width = 6, height = 4
    )

    saveRDS(
      list(pca = pca_res, variance = var_expl),
      file.path(step_output, sprintf("PCA_%s.rds", etype))
    )
  }

  ## --------------------------------------------------------------------
  ## SVD (legacy rules)
  ## --------------------------------------------------------------------

  if (!isTRUE(cfg$pca$svd$enabled)) next

  mat_for_svd <- mat
  used_residual <- FALSE

  if (isTRUE(cfg$pca$svd$subtract_pc1)) {
    mat_for_svd <- subtract_pc1(mat_for_svd)
    used_residual <- TRUE
  }

  svd_res <- svd(mat_for_svd)

  ## Scree on RESIDUAL variance (always)
  var_df <- svd_variance_df(svd_res)

  p_scree <- ggplot2::ggplot(var_df, ggplot2::aes(Component, ExplainedVariance)) +
    ggplot2::geom_col(fill = "grey60") +
    ggplot2::geom_line(group = 1) +
    ggplot2::geom_point() +
    ggplot2::labs(
      title = sprintf("SVD scree (residual variance) – %s", etype),
      x = "Component",
      y = "Variance explained"
    ) +
    ggplot2::theme_minimal()

  ggplot2::ggsave(
    file.path(step_output, sprintf("SVD_scree_%s.png", etype)),
    p_scree, width = 6, height = 4
  )

  ## Sample scores (use V * D to match “projections” style)
  # mat_for_svd is events x samples
  # svd_res$v is samples x components
  # mat_for_svd is events x samples -> sample names are the column names
  sample_names <- colnames(mat_for_svd)

  # Ensure we have exactly one name per row in V
  if (is.null(sample_names) || length(sample_names) != nrow(svd_res$v)) {
    stop("SVD sample name mismatch: colnames(mat_for_svd) must match nrow(svd_res$v).")
  }

  # Sample scores: use V * D (projections)
  scores_mat <- sweep(svd_res$v, 2, svd_res$d, `*`)
  colnames(scores_mat) <- paste0("PC", seq_len(ncol(scores_mat)))
  rownames(scores_mat) <- sample_names

  # Align conditions
  if (!all(sample_names %in% rownames(sample_info))) {
    missing <- setdiff(sample_names, rownames(sample_info))
    stop("sample_info is missing these samples: ", paste(missing, collapse = ", "))
  }

  sample_scores <- data.frame(
    Sample    = sample_names,
    scores_mat,
    Condition = sample_info[sample_names, "condition"],
    stringsAsFactors = FALSE
  )


  ## Optional SVD scatter (PC1 vs PC2)
  if (ncol(scores_mat) >= 2) {
    p_svd_scatter <- ggplot2::ggplot(sample_scores, ggplot2::aes(PC1, PC2, color = Condition)) +
      ggplot2::geom_point(size = 3) +
      ggplot2::labs(
        title = sprintf("SVD sample scores (PSI, %s)", etype),
        x = "PC1 score",
        y = "PC2 score"
      ) +
      ggplot2::theme_bw()

    if (!is.null(cfg$colors)) {
      p_svd_scatter <- p_svd_scatter + ggplot2::scale_color_manual(values = cfg$colors)
    }

    ggplot2::ggsave(
      file.path(step_output, sprintf("SVD_%s_PC1_PC2.png", etype)),
      p_svd_scatter, width = 6, height = 4
    )
  }

  ## Mean ± SD plots per condition (the missing part you want)
  comps_to_plot <- cfg$pca$svd$components_to_plot
  if (is.null(comps_to_plot)) {
    # default: first 5 PCs or all if fewer
    comps_to_plot <- seq_len(min(5L, ncol(scores_mat)))
  } else {
    comps_to_plot <- as.integer(comps_to_plot)
    comps_to_plot <- comps_to_plot[is.finite(comps_to_plot)]
    comps_to_plot <- comps_to_plot[comps_to_plot >= 1L & comps_to_plot <= ncol(scores_mat)]
    if (!length(comps_to_plot)) {
      comps_to_plot <- seq_len(min(5L, ncol(scores_mat)))
    }
  }

  for (comp in comps_to_plot) {
    pc_col <- paste0("PC", comp)
    outpath <- file.path(step_output, sprintf("SVD_%s_means_%s.png", pc_col, etype))

    plot_svd_pc_means(
      scores_df = sample_scores,
      pc_col    = pc_col,
      etype     = etype,
      outpath   = outpath,
      palette   = cfg$colors
    )
  }

  saveRDS(
    list(
      svd            = svd_res,
      variance       = var_df,
      sample_scores  = sample_scores,
      residual_used  = used_residual
    ),
    file.path(step_output, sprintf("SVD_%s.rds", etype))
  )
}

message("Step 04 completed (legacy-aligned)")

stop("Step 04 completed (legacy-aligned)")