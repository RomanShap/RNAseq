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

## Enforce canonical condition order (FUS, EWS, TAF)
ko_order <- cfg_shared$conditions$order
if (!is.null(ko_order)) {
  ko_conditions <- ko_order[ko_order %in% ko_conditions]
  remaining <- setdiff(setdiff(all_conditions, wt_name), ko_conditions)
  ko_conditions <- c(ko_conditions, remaining)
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

pie_data <- list()
max_total_tf <- 0L

for (cond in ko_conditions) {
  df <- diff_list[[cond]]
  sig_all  <- df %>% dplyr::filter(!is.na(z) & abs(z) >= z_cut)
  sig_up   <- df %>% dplyr::filter(!is.na(z) & z >=  z_cut)
  sig_down <- df %>% dplyr::filter(!is.na(z) & z <= -z_cut)

  tf_sets_all[[cond]]  <- sig_all$TF
  tf_sets_up[[cond]]   <- sig_up$TF
  tf_sets_down[[cond]] <- sig_down$TF

  n_up  <- nrow(sig_up)
  n_dn  <- nrow(sig_down)
  n_tot <- n_up + n_dn

  if (n_tot > 0L) {
    ## Use canonical condition label for plotting (FUS, EWS, TAF)
    cond_disp <- normalize_condition_names(cond, cfg_shared$conditions)
    cond_disp <- as.character(cond_disp[[1]])

    pie_data[[cond_disp]] <- data.frame(
      condition = cond_disp,
      direction = factor(c("Upregulated", "Downregulated"),
                         levels = c("Upregulated", "Downregulated")),
      count     = c(n_up, n_dn),
      stringsAsFactors = FALSE
    )
    max_total_tf <- max(max_total_tf, n_tot)
  }
}

## ----------------------------------------------------------------------
## 3b) Combined pie (DE-style, matching DE pies: radius ∝ total, KO colors)
## ----------------------------------------------------------------------

if (length(pie_data) > 0L && max_total_tf > 0L) {
  ## Derive KO levels from the actual contrasts that were analysed,
  ## then order them according to the shared config. This prevents
  ## situations where some conditions are dropped from the combined
  ## pie (e.g. FUS/EWS) if names(pie_data) and cfg_shared$conditions$order
  ## get out of sync.
  ko_levels_raw <- ko_conditions
  ko_levels_norm <- normalize_condition_names(ko_levels_raw, cfg_shared$conditions)
  ko_levels_norm <- unique(ko_levels_norm)
  ko_levels <- cfg_shared$conditions$order
  ko_levels <- ko_levels[ko_levels %in% ko_levels_norm & ko_levels %in% names(pie_data)]
  up_keys   <- paste0("Up_", ko_levels)
  down_key  <- "Downregulated"

  ## Fill colors and legend labels: condition-specific up colors, shared down color
  fill_values <- c()
  fill_labels <- c()
  for (k in seq_along(ko_levels)) {
    cond_name <- ko_levels[[k]]
    key_name  <- up_keys[[k]]
    col_up <- if (exists("COLOR_KO") && cond_name %in% names(COLOR_KO)) {
      COLOR_KO[[cond_name]]
    } else if (cond_name %in% names(cfg_shared$colors)) {
      cfg_shared$colors[[cond_name]]
    } else {
      "#d53031"
    }
    fill_values[key_name] <- col_up
    fill_labels[key_name] <- paste0("Upregulated (", cond_name, ")")
  }
  fill_values[down_key] <- "grey30"
  fill_labels[down_key] <- "Downregulated"

  base_size <- 6.0
  pie_plots <- list()

  for (cond in ko_levels) {
    cond_data <- pie_data[[cond]]

    ## Add zero-count up rows for the *other* KO conditions so their colors
    ## appear in the shared legend (mirrors DE pies implementation).
    other_kos <- setdiff(ko_levels, cond)
    if (length(other_kos) > 0) {
      for (other in other_kos) {
        cond_data <- rbind(
          cond_data,
          data.frame(
            condition = cond,
            direction = factor(
              "Upregulated",
              levels = c("Upregulated", "Downregulated")
            ),
            count = 0,
            stringsAsFactors = FALSE
          )
        )
      }
    }

    total_count  <- sum(cond_data$count)
    radius_scale <- total_count / max_total_tf

    ## Track which KO each upregulated slice represents
    cond_data$up_cond <- ifelse(
      cond_data$direction == "Upregulated",
      cond,
      NA_character_
    )
    if (length(other_kos) > 0) {
      zero_idx <- with(
        cond_data,
        direction == "Upregulated" & count == 0
      )
      cond_data$up_cond[zero_idx] <- rep(
        other_kos,
        length.out = sum(zero_idx)
      )
    }

    cond_data$fill_key <- ifelse(
      cond_data$direction == "Downregulated",
      down_key,
      paste0("Up_", cond_data$up_cond)
    )

    p <- ggplot2::ggplot(
      cond_data,
      ggplot2::aes(x = radius_scale / 2, y = count, fill = fill_key)
    ) +
      ggplot2::geom_col(width = radius_scale, color = "white", linewidth = 0.5) +
      ggplot2::scale_x_continuous(limits = c(0, 1.2)) +
      ggplot2::coord_polar(theta = "y", start = 0) +
      ggplot2::scale_fill_manual(
        values = fill_values,
        breaks = names(fill_labels),
        labels = fill_labels
      ) +
      ggplot2::labs(
        title    = cond,
        subtitle = paste0("Total: ", total_count, " TFs"),
        x = NULL, y = NULL, fill = NULL
      ) +
      ggplot2::theme_void(base_size = 12) +
      ggplot2::theme(
        legend.position  = "right",
        plot.title       = ggplot2::element_text(hjust = 0.5, face = "bold"),
        plot.subtitle    = ggplot2::element_text(hjust = 0.5, size = 10)
      )

    ## Numeric labels on non-zero slices
    label_data <- cond_data[cond_data$count > 0, , drop = FALSE]
    if (nrow(label_data) > 0) {
      label_data$ypos  <- cumsum(label_data$count) - label_data$count / 2
      label_data$x_pos <- radius_scale + 0.08
      p <- p + ggplot2::geom_text(
        data = label_data,
        ggplot2::aes(x = x_pos, y = ypos, label = count),
        size = 4, fontface = "bold"
      )
    }

    pie_plots[[cond]] <- p

    ggplot2::ggsave(
      file.path(out_dir, paste0("Pie_TFs_up_down_", cond, "_vs_", wt_name, ".pdf")),
      p, width = base_size, height = base_size, device = "pdf"
    )
    ggplot2::ggsave(
      file.path(out_dir, paste0("Pie_TFs_up_down_", cond, "_vs_", wt_name, ".png")),
      p, width = base_size, height = base_size, dpi = 300
    )
  }

  if (length(pie_plots) > 1L && requireNamespace("patchwork", quietly = TRUE)) {
    pie_plots_combined <- pie_plots
    pie_plots_combined[[1]] <- pie_plots_combined[[1]] +
      ggplot2::theme(legend.position = "right")
    for (j in 2:length(pie_plots_combined)) {
      pie_plots_combined[[j]] <- pie_plots_combined[[j]] +
        ggplot2::theme(legend.position = "none")
    }

    p_combined <- Reduce(`+`, pie_plots_combined) +
      patchwork::plot_layout(ncol = length(pie_plots_combined), guides = "collect") +
      patchwork::plot_annotation(
        title    = paste0("Up/Down-regulated TFs per condition (|z| \u2265 ", z_cut, ")"),
        subtitle = "Pie diameter proportional to total number of TFs",
        theme = ggplot2::theme(
          plot.title    = ggplot2::element_text(hjust = 0.5, face = "bold", size = 14),
          plot.subtitle = ggplot2::element_text(hjust = 0.5, size = 11)
        )
      )

    ggplot2::ggsave(
      file.path(out_dir, "Pie_TFs_up_down_all_conditions.pdf"),
      p_combined, width = base_size * length(pie_plots) + 3, height = base_size, device = "pdf"
    )
    ggplot2::ggsave(
      file.path(out_dir, "Pie_TFs_up_down_all_conditions.png"),
      p_combined, width = base_size * length(pie_plots) + 3, height = base_size, dpi = 300
    )
  }
}

## ----------------------------------------------------------------------
## 4) UpSet of shared TFs (all / up / down)
## ----------------------------------------------------------------------

## #region agent log
debug_log <- function(hypothesisId, location, message, runId = "pre-fix") {
  log_path <- "/hdd/home/roman/.cursor/debug-4860c4.log"
  ts <- as.integer(as.numeric(Sys.time()) * 1000)
  safe_message <- gsub("\"", "'", as.character(message))
  line <- paste0(
    "{\"sessionId\":\"4860c4\",\"runId\":\"", runId,
    "\",\"hypothesisId\":\"", hypothesisId,
    "\",\"location\":\"", location,
    "\",\"message\":\"", safe_message,
    "\",\"timestamp\":", ts, "}\n"
  )
  con <- file(log_path, open = "a")
  tryCatch(
    {
      writeLines(line, con = con, sep = "")
    },
    error = function(e) {},
    finally = close(con)
  )
}
## #endregion

make_upset_from_sets <- function(sets_list, outfile, title) {
  ## Keep all named sets (even empty) so that we always include
  ## all KO conditions in the UpSet. Only skip if fewer than two
  ## conditions have any members.
  if (is.null(sets_list) || !length(sets_list)) {
    message("Skipping UpSet for '", title, "' – no sets provided.")
    return(invisible(NULL))
  }
  non_empty <- !vapply(sets_list, function(x) is.null(x) || length(x) == 0L, logical(1))
  if (sum(non_empty) < 2L) {
    message("Skipping UpSet for '", title, "' – need at least 2 non-empty sets.")
    return(invisible(NULL))
  }

  ## Normalize condition names to canonical form using shared config
  if (exists("cfg_shared", envir = .GlobalEnv) && !is.null(cfg_shared$conditions$mapping)) {
    names_mapped <- normalize_condition_names(names(sets_list), cfg_shared$conditions)
    names(sets_list) <- names_mapped
  }

  bm <- build_binary_matrix_from_sets(sets_list)

  ## #region agent log
  try(
    debug_log(
      hypothesisId = "H1",
      location     = "03_diff_tfs_and_plots.R:make_upset_from_sets",
      message      = paste0(
        "title=", title,
        "; outfile=", outfile,
        "; n_sets=", length(sets_list),
        "; n_items=", nrow(bm)
      )
    ),
    silent = TRUE
  )
  ## #endregion

  ## Use the shared plot_upset_complex function (handles ordering and colors)
  plot_upset_complex(
    bm         = bm,
    outfile    = outfile,
    title      = title,
    set_colors = if (exists("COLOR_KO")) COLOR_KO else cfg$colors
  )

  invisible(outfile)
}

make_upset_from_sets(
  tf_sets_all,
  outfile = file.path(out_dir, "UpSet_Transcription_Factors_all_directions.png"),
  title   = paste0("Transcription Factors UpSet (all directions, |z| \u2265 ", z_cut, ")")
)

make_upset_from_sets(
  tf_sets_up,
  outfile = file.path(out_dir, "UpSet_Transcription_Factors_upregulated.png"),
  title   = paste0("Transcription Factors UpSet (upregulated, z \u2265 ", z_cut, ")")
)

make_upset_from_sets(
  tf_sets_down,
  outfile = file.path(out_dir, "UpSet_Transcription_Factors_downregulated.png"),
  title   = paste0("Transcription Factors UpSet (downregulated, z \u2264 -", z_cut, ")")
)

assign("TF_SETS_ALL",  tf_sets_all,  envir = .GlobalEnv)
assign("TF_SETS_UP",   tf_sets_up,   envir = .GlobalEnv)
assign("TF_SETS_DOWN", envir = .GlobalEnv, value = tf_sets_down)

## ----------------------------------------------------------------------
## 5) UpSet of TF target genes (all / up / down)
## ----------------------------------------------------------------------

targets_dirs_cfg <- cfg$go$targets_dirs

if (is.null(targets_dirs_cfg) || !length(targets_dirs_cfg)) {
  message("Skipping TF targets UpSet – cfg$go$targets_dirs not configured.")
} else {

  ## Map canonical condition names (FUS, EWS, TAF) to targets_dirs keys (FUS, EWSR1, TAF15)
  targets_cond_names <- normalize_condition_names(names(targets_dirs_cfg), cfg_shared$conditions)
  ## Some target-dir keys use long aliases (e.g. TAF15) that are not in
  ## cfg_shared$conditions$mapping; normalize them to canonical display names.
  targets_cond_names <- ifelse(targets_cond_names == "TAF15", "TAF", targets_cond_names)
  targets_cond_names <- ifelse(targets_cond_names == "EWSR1", "EWS", targets_cond_names)
  cond_to_targets_key <- stats::setNames(
    names(targets_dirs_cfg),
    targets_cond_names
  )
  ## #region agent log
  try(
    debug_log(
      hypothesisId = "H3",
      location     = "03_diff_tfs_and_plots.R:targets_key_map",
      message      = paste0(
        "ko_conditions=", paste(ko_conditions, collapse = ","),
        "; map_names=", paste(names(cond_to_targets_key), collapse = ","),
        "; map_values=", paste(unname(cond_to_targets_key), collapse = ",")
      )
    ),
    silent = TRUE
  )
  ## #endregion

  parse_target_genes <- function(targets_dir, motifs) {
    if (!dir.exists(targets_dir) || is.null(motifs) || !length(motifs)) {
      return(character(0))
    }
    genes <- character(0)
    for (mot in motifs) {
      fpath <- file.path(targets_dir, paste0(mot, ".txt"))
      if (!file.exists(fpath)) next
      tab <- tryCatch(
        utils::read.delim(fpath, header = FALSE, stringsAsFactors = FALSE,
                          quote = "", comment.char = "", fill = TRUE),
        error = function(e) NULL
      )
      if (is.null(tab) || nrow(tab) == 0L || ncol(tab) < 4L) next
      trans_mat <- as.matrix(tab[, 4:ncol(tab), drop = FALSE])
      vals <- as.character(trans_mat)
      vals <- vals[!is.na(vals) & nzchar(vals)]
      if (!length(vals)) next
      parts <- strsplit(vals, "\\|", fixed = FALSE)
      syms <- vapply(parts, function(x) {
        if (length(x) >= 2L && nzchar(x[2L])) x[2L] else NA_character_
      }, character(1))
      genes <- c(genes, syms[!is.na(syms)])
    }
    sort(unique(genes))
  }

  tf_target_sets_all  <- list()
  tf_target_sets_up   <- list()
  tf_target_sets_down <- list()

  for (cond in ko_conditions) {
    tkey <- cond_to_targets_key[cond]
    ## #region agent log
    try(
      debug_log(
        hypothesisId = "H3",
        location     = "03_diff_tfs_and_plots.R:targets_loop",
        message      = paste0("cond=", cond, "; tkey=", as.character(tkey))
      ),
      silent = TRUE
    )
    ## #endregion
    if (is.na(tkey) || is.null(tkey)) next
    tdir <- targets_dirs_cfg[[tkey]]
    if (is.null(tdir) || !dir.exists(tdir)) next

    tf_target_sets_all[[cond]]  <- parse_target_genes(tdir, tf_sets_all[[cond]])
    tf_target_sets_up[[cond]]   <- parse_target_genes(tdir, tf_sets_up[[cond]])
    tf_target_sets_down[[cond]] <- parse_target_genes(tdir, tf_sets_down[[cond]])
  }

  make_upset_from_sets(
    tf_target_sets_all,
    outfile = file.path(out_dir, "UpSet_Transcription_Factors_Targets_all_directions.png"),
    title   = paste0("Transcription Factors Targets UpSet (all directions, |z| \u2265 ", z_cut, ")")
  )

  make_upset_from_sets(
    tf_target_sets_up,
    outfile = file.path(out_dir, "UpSet_Transcription_Factors_Targets_upregulated.png"),
    title   = paste0("Transcription Factors Targets UpSet (upregulated, z \u2265 ", z_cut, ")")
  )

  make_upset_from_sets(
    tf_target_sets_down,
    outfile = file.path(out_dir, "UpSet_Transcription_Factors_Targets_downregulated.png"),
    title   = paste0("Transcription Factors Targets UpSet (downregulated, z \u2264 -", z_cut, ")")
  )

  assign("TF_TARGET_SETS_ALL",  tf_target_sets_all,  envir = .GlobalEnv)
  assign("TF_TARGET_SETS_UP",   tf_target_sets_up,   envir = .GlobalEnv)
  assign("TF_TARGET_SETS_DOWN", tf_target_sets_down,  envir = .GlobalEnv)

  message("TF targets UpSet plots completed.")

  ## --------------------------------------------------------------------
  ## 6) UpSet of TF targets restricted to DE genes only
  ## --------------------------------------------------------------------

  de_files_cfg <- cfg$go$de_files
  if (!is.null(de_files_cfg) && length(de_files_cfg) > 0L) {
    de_lfc_thr  <- cfg_shared$de$de$lfc  %||% 1
    de_padj_thr <- cfg_shared$de$de$padj %||% 0.05

    de_gene_symbols <- list()
    for (de_name in names(de_files_cfg)) {
      de_path <- de_files_cfg[[de_name]]
      if (is.null(de_path) || !file.exists(de_path)) next
      de_df <- openxlsx::read.xlsx(de_path)
      sig <- de_df[!is.na(de_df$padj)            & de_df$padj < de_padj_thr &
                   !is.na(de_df$log2FoldChange)   & abs(de_df$log2FoldChange) >= de_lfc_thr, ]
      syms <- unique(sig$symbol[!is.na(sig$symbol) & nzchar(sig$symbol)])
      de_gene_symbols[[de_name]] <- syms
      message("  DE genes for ", de_name, ": ", length(syms))
    }

    tf_target_de_all  <- list()
    tf_target_de_up   <- list()
    tf_target_de_down <- list()

    for (cond in ko_conditions) {
      de_syms <- de_gene_symbols[[cond]]
      if (is.null(de_syms) || !length(de_syms)) next

      tf_target_de_all[[cond]]  <- intersect(tf_target_sets_all[[cond]]  %||% character(0), de_syms)
      tf_target_de_up[[cond]]   <- intersect(tf_target_sets_up[[cond]]   %||% character(0), de_syms)
      tf_target_de_down[[cond]] <- intersect(tf_target_sets_down[[cond]] %||% character(0), de_syms)
    }

    make_upset_from_sets(
      tf_target_de_all,
      outfile = file.path(out_dir, "UpSet_TF_Targets_DE_only_all_directions.png"),
      title   = paste0("TF Targets (DE only) UpSet (all directions, |z| \u2265 ", z_cut, ")")
    )
    make_upset_from_sets(
      tf_target_de_up,
      outfile = file.path(out_dir, "UpSet_TF_Targets_DE_only_upregulated.png"),
      title   = paste0("TF Targets (DE only) UpSet (upregulated, z \u2265 ", z_cut, ")")
    )
    make_upset_from_sets(
      tf_target_de_down,
      outfile = file.path(out_dir, "UpSet_TF_Targets_DE_only_downregulated.png"),
      title   = paste0("TF Targets (DE only) UpSet (downregulated, z \u2264 -", z_cut, ")")
    )

    message("DE-only TF targets UpSet plots completed.")
  } else {
    message("Skipping DE-only TF targets UpSet – cfg$go$de_files not configured.")
  }
}

message("Differential TF analysis, UpSet, and pies completed in: ", out_dir)

