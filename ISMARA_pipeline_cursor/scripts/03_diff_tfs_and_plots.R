## 03_diff_tfs_and_plots.R
## Differential TF activity vs WT, UpSet of shared TFs, pie charts, and GO.

if (!exists("ACTIVITY_MAT")) stop("'ACTIVITY_MAT' not found – run 01_read_ismara_tables.R first.")
if (!exists("SAMPLE_INFO"))  stop("'SAMPLE_INFO' not found – run 01_read_ismara_tables.R first.")
if (!exists("output_dir"))   stop("'output_dir' not found.")

out_dir <- ensure_dir(output_dir, "03_diff_TF")

activity_mat <- ACTIVITY_MAT   # samples x TFs (replicate level)
sample_info  <- SAMPLE_INFO

## ----------------------------------------------------------------------
## 1) Identify WT condition and contrasts (based on SAMPLE_INFO$condition)
## ----------------------------------------------------------------------

wt_name <- cfg$ismara$wt_condition
if (is.null(wt_name) || !nzchar(wt_name)) {
  stop("cfg$ismara$wt_condition must be defined (e.g. 'WT').")
}

if (!wt_name %in% sample_info$condition) {
  stop("WT condition '", wt_name, "' not found in SAMPLE_INFO$condition: ",
       paste(unique(sample_info$condition), collapse = ", "))
}

all_conditions <- unique(sample_info$condition)
ko_conditions  <- setdiff(all_conditions, wt_name)
if (!length(ko_conditions)) {
  stop("No non-WT conditions found in activity matrix.")
}

## ----------------------------------------------------------------------
## 2) Differential z-scores per condition vs WT
##    If DELTA_MAT is available (legacy style): z = (av1 - av2) / sqrt(del1² + del2²)
##    Otherwise (replicates): z = (mean_KO - mean_WT) / sqrt(sd_KO^2 / n_KO + sd_WT^2 / n_WT)
## ----------------------------------------------------------------------

compute_z_one_contrast <- function(cond, wt, A_mat, D_mat = NULL) {
  ## A_mat: samples x TFs (or conditions x TFs if averaged)
  ## D_mat: delta_table (standard errors), same dimensions as A_mat (optional)
  
  if (!all(rownames(A_mat) %in% rownames(sample_info))) {
    stop("Row names of ACTIVITY_MAT must match SAMPLE_INFO$sample.")
  }

  idx_ko <- which(sample_info$condition == cond)
  idx_wt <- which(sample_info$condition == wt)

  if (length(idx_ko) < 1L || length(idx_wt) < 1L) {
    stop("Need at least one sample for both KO (", cond,
         ") and WT (", wt, ") to compute z-scores.")
  }

  ## If delta_table is available, use legacy formula: z = (av1 - av2) / sqrt(del1² + del2²)
  if (!is.null(D_mat) && all(rownames(D_mat) == rownames(A_mat)) && 
      all(colnames(D_mat) == colnames(A_mat))) {
    av_ko <- A_mat[idx_ko[1], , drop = FALSE]  # Take first row if multiple
    av_wt <- A_mat[idx_wt[1], , drop = FALSE]
    del_ko <- D_mat[idx_ko[1], , drop = FALSE]
    del_wt <- D_mat[idx_wt[1], , drop = FALSE]
    
    av_diff <- as.numeric(av_ko) - as.numeric(av_wt)
    combined_error <- sqrt(as.numeric(del_ko)^2 + as.numeric(del_wt)^2)
    combined_error[combined_error == 0] <- NA_real_
    
    z <- av_diff / combined_error
    
  } else {
    ## Otherwise, compute from replicates
    A_ko <- A_mat[idx_ko, , drop = FALSE]
    A_wt <- A_mat[idx_wt, , drop = FALSE]

    m_ko <- colMeans(A_ko, na.rm = TRUE)
    m_wt <- colMeans(A_wt, na.rm = TRUE)

    ## Use unbiased variance
    var_safe <- function(m) {
      v <- apply(m, 2L, stats::var, na.rm = TRUE)
      v[is.na(v)] <- 0
      v
    }

    v_ko <- var_safe(A_ko)
    v_wt <- var_safe(A_wt)

    n_ko <- sum(!apply(is.na(A_ko), 1L, all))
    n_wt <- sum(!apply(is.na(A_wt), 1L, all))

    se   <- sqrt(v_ko / n_ko + v_wt / n_wt)
    se[se == 0] <- NA_real_

    z <- (m_ko - m_wt) / se
  }
  
  tibble::tibble(
    TF = colnames(A_mat),
    z  = as.numeric(z)
  )
}

diff_list <- lapply(ko_conditions, function(cond) {
  df <- compute_z_one_contrast(cond, wt_name, activity_mat, DELTA_MAT)
  df$condition <- cond
  df
})
names(diff_list) <- ko_conditions

diff_tbl <- dplyr::bind_rows(diff_list)
readr::write_tsv(diff_tbl, file.path(out_dir, "ISMARA_TF_z_scores_all_conditions.tsv"))

## Save per-condition Excel tables --------------------------------------

for (cond in ko_conditions) {
  df <- diff_list[[cond]]
  out_xlsx <- file.path(out_dir, paste0("ISMARA_TF_z_scores_", cond, ".xlsx"))
  openxlsx::write.xlsx(df, out_xlsx, overwrite = TRUE)
}

## ----------------------------------------------------------------------
## 3) Thresholded TF sets (all / up / down) per condition
## ----------------------------------------------------------------------

z_cut <- if (!is.null(cfg$ismara$z_threshold) && is.finite(cfg$ismara$z_threshold)) {
  cfg$ismara$z_threshold
} else {
  1.5
}

tf_sets_all  <- list()
tf_sets_up   <- list()
tf_sets_down <- list()

## Keep simple counts for later summary / combined pies
tf_counts <- tibble::tibble(
  condition = character(),
  direction = character(),
  n         = integer()
)

for (cond in ko_conditions) {
  df <- diff_list[[cond]]
  sig_all  <- df %>% dplyr::filter(!is.na(z) & abs(z) >= z_cut)
  sig_up   <- df %>% dplyr::filter(!is.na(z) & z >=  z_cut)
  sig_down <- df %>% dplyr::filter(!is.na(z) & z <= -z_cut)

  tf_sets_all[[cond]]  <- sig_all$TF
  tf_sets_up[[cond]]   <- sig_up$TF
  tf_sets_down[[cond]] <- sig_down$TF

  tf_counts <- dplyr::bind_rows(
    tf_counts,
    tibble::tibble(
      condition = cond,
      direction = c("Upregulated", "Downregulated"),
      n         = c(nrow(sig_up), nrow(sig_down))
    )
  )

  ## Per-condition pie: up vs down --------------------------------------
  pie_df <- tibble::tibble(
    direction = c("Upregulated", "Downregulated"),
    n         = c(nrow(sig_up), nrow(sig_down))
  ) %>%
    dplyr::filter(n > 0)

  if (nrow(pie_df) > 0) {
    pie_df <- pie_df %>%
      dplyr::mutate(
        frac = n / sum(n),
        label = paste0(direction, " (", n, ")")
      )

    p_pie <- ggplot2::ggplot(pie_df, ggplot2::aes(x = "", y = frac, fill = direction)) +
      ggplot2::geom_col(width = 1, color = "white") +
      ggplot2::coord_polar("y", start = 0) +
      ggplot2::scale_fill_manual(
        values = c(Upregulated = "#d73027", Downregulated = "#4575b4")
      ) +
      ggplot2::labs(
        title = paste0("Up/Down-regulated TFs (", cond, " vs ", wt_name, ", |z| ≥ ", z_cut, ")"),
        fill  = "Direction"
      ) +
      ggplot2::theme_void() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(hjust = 0.5, face = "bold")
      ) +
      ggplot2::geom_text(
        ggplot2::aes(label = label),
        position = ggplot2::position_stack(vjust = 0.5),
        size = 4,
        color = "white"
      )

    ggplot2::ggsave(
      filename = file.path(out_dir, paste0("Pie_TFs_up_down_", cond, "_vs_", wt_name, ".pdf")),
      plot     = p_pie,
      width    = 5,
      height   = 5,
      device   = "pdf"
    )
    ggplot2::ggsave(
      filename = file.path(out_dir, paste0("Pie_TFs_up_down_", cond, "_vs_", wt_name, ".png")),
      plot     = p_pie,
      width    = 5,
      height   = 5,
      dpi      = 300
    )
  }
}

## ----------------------------------------------------------------------
## 3b) Combined pie layout across all conditions
##     (three pies in one figure; radius proportional to total n)
## ----------------------------------------------------------------------

if (nrow(tf_counts) > 0) {
  tf_counts <- tf_counts %>%
    dplyr::group_by(condition, direction) %>%
    dplyr::summarise(n = sum(n), .groups = "drop")

  totals <- tf_counts %>%
    dplyr::group_by(condition) %>%
    dplyr::summarise(total = sum(n), .groups = "drop")

  if (nrow(totals) > 0 && max(totals$total) > 0) {
    ## Normalize totals to get relative sizes (min size = 0.5, max = 1.0)
    totals <- totals %>%
      dplyr::mutate(
        size_scale = 0.5 + 0.5 * (total / max(total)),
        size_scale = pmax(size_scale, 0.3)  # minimum 30% size
      )
    
    pie_plots <- list()
    for (i in seq_len(nrow(totals))) {
      cond <- totals$condition[i]
      total_n <- totals$total[i]
      
      pie_df_cond <- tf_counts %>%
        dplyr::filter(condition == cond, n > 0) %>%
        dplyr::mutate(
          frac  = n / sum(n),
          label = paste0(direction, " (", n, ")")
        )
      
      if (nrow(pie_df_cond) > 0) {
        p_pie <- ggplot2::ggplot(
          pie_df_cond,
          ggplot2::aes(x = "", y = frac, fill = direction)
        ) +
          ggplot2::geom_col(width = 1, color = "white") +
          ggplot2::coord_polar("y", start = 0) +
          ggplot2::scale_fill_manual(
            values = c(Upregulated = "#d73027", Downregulated = "#4575b4"),
            guide = "none"
          ) +
          ggplot2::geom_text(
            ggplot2::aes(label = label),
            position = ggplot2::position_stack(vjust = 0.5),
            size = 3,
            color = "white"
          ) +
          ggplot2::geom_text(
            ggplot2::aes(x = 0, y = 0, label = paste0("Total:\n", total_n)),
            inherit.aes = FALSE,
            size = 3.5,
            color = "black",
            fontface = "bold"
          ) +
          ggplot2::labs(
            title = cond,
            x = NULL,
            y = NULL
          ) +
          ggplot2::theme_void() +
          ggplot2::theme(
            plot.title = ggplot2::element_text(
              hjust = 0.5,
              face = "bold",
              size = 12
            ),
            plot.margin = ggplot2::margin(5, 5, 5, 5)
          )
        
        pie_plots[[cond]] <- p_pie
      }
    }
    
    if (length(pie_plots) > 0) {
      ## Use patchwork to arrange pies with proportional sizes
      if (requireNamespace("patchwork", quietly = TRUE)) {
        ## Calculate relative widths/heights based on totals
        max_total <- max(totals$total)
        widths <- vapply(totals$condition, function(c) {
          if (c %in% names(pie_plots)) {
            totals$total[totals$condition == c] / max_total
          } else {
            1
          }
        }, numeric(1))
        widths <- pmax(widths, 0.3)  # minimum 30% width
        
        ## Arrange plots
        p_combined <- Reduce(`+`, pie_plots) +
          patchwork::plot_layout(nrow = 1, widths = widths) +
          patchwork::plot_annotation(
            title = paste0(
              "Up/Down-regulated TFs per condition (|z| ≥ ", z_cut, ")\n",
              "Pie sizes proportional to total number of TFs"
            ),
            theme = ggplot2::theme(
              plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 14)
            )
          )
        
        ggplot2::ggsave(
          filename = file.path(out_dir, "Pie_TFs_up_down_all_conditions.pdf"),
          plot     = p_combined,
          width    = 12,
          height   = 5,
          device   = "pdf"
        )
        ggplot2::ggsave(
          filename = file.path(out_dir, "Pie_TFs_up_down_all_conditions.png"),
          plot     = p_combined,
          width    = 12,
          height   = 5,
          dpi      = 300
        )
      } else {
        ## Fallback: use facet_wrap if patchwork not available
        pie_all_df <- tf_counts %>%
          dplyr::left_join(totals, by = "condition") %>%
          dplyr::filter(n > 0) %>%
          dplyr::group_by(condition) %>%
          dplyr::mutate(
            frac  = n / sum(n),
            label = paste0(direction, " (", n, ")")
          ) %>%
          dplyr::ungroup()
        
        p_all <- ggplot2::ggplot(
          pie_all_df,
          ggplot2::aes(x = "", y = frac, fill = direction)
        ) +
          ggplot2::geom_col(width = 1, color = "white") +
          ggplot2::coord_polar("y", start = 0) +
          ggplot2::scale_fill_manual(
            values = c(Upregulated = "#d73027", Downregulated = "#4575b4")
          ) +
          ggplot2::facet_wrap(~ condition) +
          ggplot2::geom_text(
            ggplot2::aes(label = label),
            position = ggplot2::position_stack(vjust = 0.5),
            size = 3,
            color = "white"
          ) +
          ggplot2::geom_text(
            data = totals,
            ggplot2::aes(x = 0, y = 0, label = paste0("Total: ", total)),
            inherit.aes = FALSE,
            size = 3,
            color = "black"
          ) +
          ggplot2::labs(
            title = paste0(
              "Up/Down-regulated TFs per condition (|z| ≥ ", z_cut, ")"
            ),
            fill = "Direction"
          ) +
          ggplot2::theme_void() +
          ggplot2::theme(
            plot.title = ggplot2::element_text(hjust = 0.5, face = "bold")
          )
        
        ggplot2::ggsave(
          filename = file.path(out_dir, "Pie_TFs_up_down_all_conditions.pdf"),
          plot     = p_all,
          width    = 10,
          height   = 4,
          device   = "pdf"
        )
        ggplot2::ggsave(
          filename = file.path(out_dir, "Pie_TFs_up_down_all_conditions.png"),
          plot     = p_all,
          width    = 10,
          height   = 4,
          dpi      = 300
        )
      }
    }
  }
}

## ----------------------------------------------------------------------
## 4) UpSet of shared TFs (all / up / down)
## ----------------------------------------------------------------------

make_upset_from_sets <- function(sets_list, outfile, title) {
  sets_list <- sets_list[!vapply(sets_list, function(x) is.null(x) || length(x) == 0L, logical(1))]
  if (length(sets_list) < 2L) {
    message("Skipping UpSet for '", title, "' – need at least 2 non-empty sets.")
    return(invisible(NULL))
  }

  ## Map condition names to shorter names expected by plot_upset_complex
  ## (EWSR1KO -> EWSR1, FUSKO -> FUS, TAF15KO -> TAF15)
  name_map <- c(
    "EWSR1KO" = "EWSR1",
    "FUSKO"   = "FUS",
    "TAF15KO" = "TAF15"
  )
  
  names_mapped <- names(sets_list)
  for (old in names(name_map)) {
    names_mapped <- sub(paste0("^", old, "$"), name_map[old], names_mapped)
  }
  names(sets_list) <- names_mapped

  bm <- build_binary_matrix_from_sets(sets_list)
  
  # Use ComplexUpset directly with a custom wrapper to avoid scale conflicts
  if (!requireNamespace("ComplexUpset", quietly = TRUE)) {
    stop("Package 'ComplexUpset' is required for UpSet plots.")
  }
  
  df <- as.data.frame(bm, stringsAsFactors = FALSE)
  sets_all <- colnames(df)
  
  ## Reorder sets if we have the expected pattern
  if (all(c("FUS", "EWSR1", "TAF15") %in% sets_all) || 
      all(c("FUS", "EWSR1", "TAF") %in% sets_all)) {
    if (all(c("FUS", "EWSR1", "TAF15") %in% sets_all)) {
      sets <- c("FUS", "EWSR1", "TAF15")
    } else {
      sets <- c("FUS", "EWSR1", "TAF")
    }
  } else {
    sets <- sets_all
  }
  
  df <- df[, c(sets, setdiff(colnames(df), sets)), drop = FALSE]
  
  ## Convert membership columns to logical
  df[sets] <- lapply(df[sets], function(x) {
    if (is.logical(x)) {
      x
    } else if (is.numeric(x)) {
      x != 0
    } else {
      as.logical(x != 0)
    }
  })
  
  ## Single-set vs multi-set classification for bar coloring
  df$single_set <- apply(df[sets], 1L, function(row) {
    on <- which(row)
    if (length(on) == 1L) sets[on] else "multi"
  })
  df$single_set <- factor(df$single_set, levels = c(sets, "multi"))
  
  ## Colors
  set_colors <- if (exists("COLOR_KO")) COLOR_KO else NULL
  col_vec <- rep("black", length(sets))
  names(col_vec) <- sets
  
  if (!is.null(set_colors)) {
    sc <- set_colors
    if (is.list(sc)) sc <- unlist(sc, use.names = TRUE)
    if (!is.null(names(sc))) {
      # Map back from short names to full names for color lookup
      reverse_map <- setNames(names(name_map), name_map)
      for (short in names(reverse_map)) {
        if (short %in% sets && reverse_map[short] %in% names(sc)) {
          col_vec[short] <- sc[[reverse_map[short]]]
        } else if (short %in% sets && short %in% names(sc)) {
          col_vec[short] <- sc[[short]]
        }
      }
    }
  }
  
  scale_vals <- c(col_vec, multi = "black")
  
  ## Custom intersection order for 3 sets
  custom_intersections <- NULL
  if (length(sets) == 3L) {
    custom_intersections <- list(
      sets,                     # all three
      sets[c(1, 2)],            # first two
      sets[c(2, 3)],            # last two
      sets[c(1, 3)],            # first and last
      sets[1],                  # first only
      sets[2],                  # second only
      sets[3]                   # third only
    )
  }
  
  ## Build the plot
  p <- ComplexUpset::upset(
    df,
    intersect            = sets,
    intersections        = custom_intersections,
    sort_intersections   = FALSE,
    mode                 = "exclusive_intersection",
    set_sizes            = FALSE,
    encode_sets          = FALSE,
    base_annotations     = list(
      "Intersection size" =
        ComplexUpset::intersection_size(
          mode                = "exclusive_intersection",
          mapping             = ggplot2::aes(fill = single_set),
          counts              = TRUE,
          bar_number_threshold = 2,
          text                = list(size = 12)
        ) +
        ggplot2::scale_fill_manual(values = scale_vals, guide = "none")
    )
  )
  
  if (!is.null(title) && nzchar(title)) {
    p <- p + ggplot2::ggtitle(title)
  }
  
  ## Apply theme without forcing scale_y_continuous (which causes conflicts)
  p <- p +
    ggplot2::theme(
      text        = ggplot2::element_text(size = 18),
      axis.text.x = ggplot2::element_text(size = 12, angle = 0, hjust = 0.5),
      axis.text.y = ggplot2::element_text(size = 18),
      axis.title  = ggplot2::element_text(size = 16),
      plot.margin = ggplot2::margin(t = 60, r = 50, b = 40, l = 50)
    ) +
    ggplot2::coord_cartesian(clip = "off")
  
  ggplot2::ggsave(
    filename = outfile,
    plot     = p,
    width    = 16,
    height   = 14,
    units    = "in",
    dpi      = 300
  )
  
  invisible(outfile)
}

make_upset_from_sets(
  tf_sets_all,
  outfile = file.path(out_dir, "UpSet_TFs_all_conditions_all_directions.png"),
  title   = paste0("ISMARA TFs with |z| ≥ ", z_cut, " (all directions)")
)

make_upset_from_sets(
  tf_sets_up,
  outfile = file.path(out_dir, "UpSet_TFs_all_conditions_upregulated.png"),
  title   = paste0("ISMARA TFs with z ≥ ", z_cut, " (upregulated)")
)

make_upset_from_sets(
  tf_sets_down,
  outfile = file.path(out_dir, "UpSet_TFs_all_conditions_downregulated.png"),
  title   = paste0("ISMARA TFs with z ≤ -", z_cut, " (downregulated)")
)

assign("TF_SETS_ALL",  tf_sets_all,  envir = .GlobalEnv)
assign("TF_SETS_UP",   tf_sets_up,   envir = .GlobalEnv)
assign("TF_SETS_DOWN", envir = .GlobalEnv, value = tf_sets_down)

## GO barplots are produced by 04_ismara_go_barplots.R from ISMARA's own GO (parsed TSV),
## not from clusterProfiler on motif names (which was incorrect).

message("Differential TF analysis, UpSet, and pies completed in: ", out_dir)

