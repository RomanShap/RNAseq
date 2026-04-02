## scripts/99_utils.R
## Generic helpers used by all RNAseq_publish pipelines (DE, AS, 3'UTR, ISMARA).

## ----------------------------------------------------------------------
## Directory and config helpers
## ----------------------------------------------------------------------

ensure_dir <- function(...) {
  path <- file.path(...)
  if (!dir.exists(path)) {
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
    message("Created directory: ", normalizePath(path, mustWork = FALSE))
  }
  path
}

## Resolve absolute or config-relative path
resolve_path <- function(path, base_dir) {
  if (is.null(path) || !nzchar(path)) {
    return(NULL)
  }
  if (grepl("^(/|[A-Za-z]:)", path)) {
    normalizePath(path, mustWork = FALSE)
  } else {
    normalizePath(file.path(base_dir, path), mustWork = FALSE)
  }
}

## Initialize project_root: ensure cluster/config/logs/output exist and setwd()
init_project_root <- function(project_root) {
  required_root_dirs <- c("cluster", "config", "logs", "output")
  dir_project_paths  <- file.path(project_root, required_root_dirs)
  missing_project_dirs <- required_root_dirs[!dir.exists(dir_project_paths)]

  if (length(missing_project_dirs) > 0L) {
    for (d in missing_project_dirs) {
      dir_to_create <- file.path(project_root, d)
      dir.create(dir_to_create, recursive = TRUE, showWarnings = FALSE)
    }

    stop(
      "Project root '", project_root,
      "' was missing required subdirectories. ",
      "The following directories were created: ",
      paste(missing_project_dirs, collapse = ", "),
      "\nPlease check them (especially 'config') and rerun."
    )
  }

  setwd(project_root)
  message("Project structure OK. Working directory set to: ", getwd())
}

## Load shared top-level config (RNAseq_publish/shared/config.yml)
load_shared_config <- function(config_path = NULL) {
  if (is.null(config_path) || !nzchar(config_path)) {
    stop("Shared config path must be provided.")
  }
  if (!file.exists(config_path)) {
    stop("Shared config file not found: ", config_path)
  }
  yaml::read_yaml(config_path)
}

## ----------------------------------------------------------------------
## RBP helpers and generic enrichment
## ----------------------------------------------------------------------

load_rbp_genes <- function(rbp_file) {
  if (is.null(rbp_file) || !nzchar(rbp_file)) {
    stop("rbp_file path is NULL/empty in config.")
  }
  if (!file.exists(rbp_file)) {
    stop("RBP file not found: ", rbp_file)
  }
  df <- readr::read_csv(rbp_file, show_col_types = FALSE)
  genes <- unique(df[[1]])
  genes <- genes[!is.na(genes) & nzchar(genes)]
  as.character(genes)
}

format_p_value <- function(p) {
  if (is.na(p)) return(NA_character_)
  if (p < 0.001) {
    sprintf("%.2e", p)
  } else {
    sprintf("%.4f", p)
  }
}

hypergeom_enrichment <- function(n_in_set,
                                 set_size,
                                 total_successes,
                                 total_population,
                                 p_cutoff = 0.05) {
  if (set_size <= 0 || total_population <= 0) {
    return(list(
      expected = NA_real_,
      ratio = NA_real_,
      p_value = NA_real_,
      significant = FALSE
    ))
  }

  expected <- (total_successes / total_population) * set_size
  ratio <- if (!is.na(expected) && expected > 0) n_in_set / expected else NA_real_

  p_val <- stats::phyper(
    q = max(0, n_in_set - 1L),
    m = total_successes,
    n = total_population - total_successes,
    k = set_size,
    lower.tail = FALSE
  )

  list(
    expected    = expected,
    ratio       = ratio,
    p_value     = p_val,
    significant = is.finite(p_val) && !is.na(p_val) && p_val < p_cutoff
  )
}
## ----------------------------------------------------------------------
## Split title by multiple rows
## ----------------------------------------------------------------------
wrap_title_once <- function(x, width = 45L) {
  # Handle NA or non-character input defensively
  if (is.null(x) || is.na(x)) return(x)
  x <- as.character(x)
  
  # If short enough, return unchanged
  if (nchar(x) <= width) return(x)
  
  # Find all spaces
  space_pos <- gregexpr(" ", x, fixed = TRUE)[[1]]
  # Keep only spaces before or at 'width'
  space_pos <- space_pos[space_pos <= width]
  
  if (length(space_pos) == 0) {
    # No space before 'width': hard split
    return(
      paste0(
        substr(x, 1L, width),
        "\n",
        substr(x, width + 1L, nchar(x))
      )
    )
  }
  
  # Split at the last space before 'width'
  split_pos <- max(space_pos)
  part1 <- substr(x, 1L, split_pos - 1L)
  part2 <- substr(x, split_pos + 1L, nchar(x))
  
  paste0(part1, "\n", part2)
}

## ----------------------------------------------------------------------
## Condition helpers (canonical names and ordering)
## ----------------------------------------------------------------------

normalize_condition_names <- function(x, cfg_conditions) {
  if (is.null(x)) return(x)
  x_chr <- as.character(x)
  mapping <- cfg_conditions$mapping
  if (is.null(mapping)) return(x_chr)
  mapped <- vapply(
    x_chr,
    function(v) {
      if (!is.null(mapping[[v]])) mapping[[v]] else v
    },
    character(1)
  )
  mapped
}

condition_factor <- function(x, cfg_conditions, include_wt = TRUE) {
  x_norm <- normalize_condition_names(x, cfg_conditions)
  order_vec <- cfg_conditions$order
  if (isTRUE(include_wt) && "WT" %in% cfg_conditions$display && !"WT" %in% order_vec) {
    order_vec <- c(order_vec, "WT")
  }
  factor(x_norm, levels = order_vec)
}

## Build a color palette that maps both canonical AND raw condition names
## to the same hex values. Canonical names come from cfg_shared$colors;
## raw aliases (EWSR1KO, FUSKO, TAF15KO, ...) are derived from the mapping.
build_color_palette <- function(cfg_shared) {
  colors <- cfg_shared$colors
  if (is.null(colors)) return(list())
  mapping <- cfg_shared$conditions$mapping
  if (!is.null(mapping)) {
    for (raw_name in names(mapping)) {
      canon <- mapping[[raw_name]]
      if (!is.null(colors[[canon]]) && is.null(colors[[raw_name]])) {
        colors[[raw_name]] <- colors[[canon]]
      }
    }
  }
  colors
}

## ----------------------------------------------------------------------
## Generic presence matrix and plotting helpers
## ----------------------------------------------------------------------

build_presence_matrix_from_long <- function(df,
                                            id_col = "gene_symbol",
                                            condition_col = "condition") {
  if (!all(c(id_col, condition_col) %in% names(df))) {
    stop("Data frame must contain columns '", id_col, "' and '", condition_col, "'.")
  }
  df_sub <- df[, c(id_col, condition_col), drop = FALSE]
  df_sub <- df_sub[!is.na(df_sub[[id_col]]) & !is.na(df_sub[[condition_col]]), , drop = FALSE]
  if (!nrow(df_sub)) {
    return(NULL)
  }
  df_sub$present <- 1L
  wide <- tidyr::pivot_wider(
    df_sub,
    id_cols = dplyr::all_of(id_col),
    names_from = dplyr::all_of(condition_col),
    values_from = "present",
    values_fill = list(present = 0L)
  )
  as.data.frame(wide)
}

plot_presence_heatmap <- function(df_long,
                                  id_col = "gene_symbol",
                                  condition_col = "condition",
                                  present_col = "present",
                                  title = NULL,
                                  fill_high = "#d53031") {
  if (!all(c(id_col, condition_col, present_col) %in% names(df_long))) {
    stop("df_long must contain columns: ", id_col, ", ", condition_col, ", ", present_col)
  }
  ggplot2::ggplot(
    df_long,
    ggplot2::aes_string(x = condition_col, y = id_col, fill = present_col)
  ) +
    ggplot2::geom_tile(color = "grey90") +
    ggplot2::scale_fill_gradient(
      low = "white",
      high = fill_high,
      breaks = c(0, 1),
      limits = c(0, 1),
      name = "Present"
    ) +
    ggplot2::labs(
      title = title,
      x = "Condition",
      y = NULL
    ) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(size = 6),
      axis.text.x = ggplot2::element_text(angle = 45, hjust = 1),
      panel.grid  = ggplot2::element_blank()
    )
}


## ----------------------------------------------------------------------
## tx2gene and MSigDB caching
## ----------------------------------------------------------------------

load_or_build_tx2gene <- function(tx2gene_rds, transcript_ids,
                                  dataset = "hsapiens_gene_ensembl") {
  transcript_ids <- unique(transcript_ids)
  
  if (!is.null(tx2gene_rds) && file.exists(tx2gene_rds)) {
    message("Loading tx2gene mapping from RDS: ", tx2gene_rds)
    tx2gene <- readRDS(tx2gene_rds)
    return(tx2gene)
  }
  
  message("Building tx2gene mapping via biomaRt...")
  mart <- biomaRt::useMart("ensembl", dataset = dataset)
  
  tx2gene <- biomaRt::getBM(
    attributes = c("ensembl_transcript_id", "ensembl_gene_id"),
    filters    = "ensembl_transcript_id",
    values     = transcript_ids,
    mart       = mart
  )
  
  tx2gene <- tx2gene[!duplicated(tx2gene$ensembl_transcript_id), ]
  
  if (!is.null(tx2gene_rds)) {
    ensure_dir(dirname(tx2gene_rds))
    saveRDS(tx2gene, tx2gene_rds)
    message("Saved tx2gene mapping to: ", tx2gene_rds)
  }
  
  tx2gene
}

load_or_build_msigdb_c5 <- function(msigdb_c5_rds,
                                    species = "Homo sapiens",
                                    collection = "C5") {
  if (!is.null(msigdb_c5_rds) && file.exists(msigdb_c5_rds)) {
    message("Loading MSigDB C5 from RDS: ", msigdb_c5_rds)
    return(readRDS(msigdb_c5_rds))
  }
  
  message("Downloading MSigDB C5 gene sets via msigdbr...")
  msig <- msigdbr::msigdbr(species = species, collection = collection)
  ensure_dir(dirname(msigdb_c5_rds))
  saveRDS(msig, msigdb_c5_rds)
  msig
}

## ----------------------------------------------------------------------
## ID / annotation helpers
## ----------------------------------------------------------------------

add_gene_symbols <- function(res_df,
                             keycol = "ensembl_id",
                             orgdb = org.Hs.eg.db,
                             new_col = "symbol") {
  if (!keycol %in% names(res_df)) {
    stop("Column '", keycol, "' not found in result data frame.")
  }
  keys <- res_df[[keycol]]
  symbols <- AnnotationDbi::mapIds(
    orgdb,
    keys      = keys,
    column    = "SYMBOL",
    keytype   = "ENSEMBL",
    multiVals = "first"
  )
  res_df[[new_col]] <- unname(symbols)
  res_df
}

gene_label_from_res <- function(res_df,
                                id_col = "ensembl_id",
                                sym_col = "symbol") {
  id  <- res_df[[id_col]]
  sym <- if (sym_col %in% names(res_df)) res_df[[sym_col]] else NA_character_
  ifelse(is.na(sym) | sym == "", id, sym)
}

## ----------------------------------------------------------------------
## Bimodal expression filter
## ----------------------------------------------------------------------

bimodal_filter_counts <- function(counts,
                                  groups,
                                  max_sd   = 5,
                                  plot     = FALSE,
                                  plot_dir = NULL) {
  # Basic checks ------------------------------------------------------------
  if (!is.matrix(counts) && !is.data.frame(counts)) {
    stop("'counts' must be a matrix or data.frame.")
  }
  counts <- as.matrix(counts)
  
  if (length(groups) != ncol(counts)) {
    stop("Length of 'groups' must match number of columns in 'counts'.")
  }
  groups <- factor(groups)
  
  # Log-transform counts ----------------------------------------------------
  counts_log <- log2(1 + counts)
  
  # Fit 2-component Gaussian mixtures per sample ----------------------------
  bimdens <- lapply(seq_len(ncol(counts_log)), function(ix) {
    mclust::densityMclust(data = counts_log[, ix], G = 2, plot = FALSE)
  })
  
  # Derive per-sample thresholds (99% quantile of lower-mean component) -----
  lims <- vapply(bimdens, function(x) {
    lower_index      <- which.min(x$parameters$mean)
    background_mean  <- x$parameters$mean[lower_index]
    background_sd    <- sqrt(x$parameters$variance$sigmasq[lower_index])
    
    # Clamp extremely large SDs to avoid absurd thresholds
    if (background_sd > max_sd) {
    message("Warning: background SD (", background_sd,
                ") exceeds max_sd (", max_sd, "). Using max_sd.")
      background_sd <- max_sd
    }
    
    stats::qnorm(0.99, mean = background_mean, sd = background_sd)
  }, numeric(1))
  
  # Plot distributions and thresholds -----------------------------
  if (plot) {
    if (!is.null(plot_dir)) {
      # Use your helper if available; otherwise dir.create
      if (exists("ensure_dir", mode = "function")) {
        ensure_dir(plot_dir)
      } else {
        if (!dir.exists(plot_dir)) {
          dir.create(plot_dir, recursive = TRUE, showWarnings = FALSE)
        }
      }
    }
    
    for (ix in seq_len(ncol(counts_log))) {
      sample_name <- colnames(counts_log)[ix]
      this_log    <- counts_log[, ix]
      thr         <- lims[ix]
      
      if (is.null(sample_name) || sample_name == "") {
        sample_name <- paste0("sample_", ix)
      }
      
      # Decide device: PNG if plot_dir set, otherwise just plot to current device
      if (!is.null(plot_dir)) {
        file_out <- file.path(
          plot_dir,
          paste0("bimodal_", sample_name, ".png")
        )
        png(file_out, width = 1200, height = 900, res = 150)
      }
      
      hist(
        this_log,
        breaks = 100,
        main   = paste0("Bimodal fit: ", sample_name),
        xlab   = "log2(1 + counts)",
        ylab   = "Frequency"
      )
      abline(v = thr, lwd = 2, lty = 2)
      legend(
        "topright",
        legend = sprintf("Threshold = %.2f", thr),
        bty    = "n"
      )
      
      if (!is.null(plot_dir)) {
        dev.off()
      }
    }
  }
  
  # Per-sample expression calls ---------------------------------------------
  is_expr_samples <- sapply(seq_len(ncol(counts_log)), function(ix) {
    counts_log[, ix] > lims[ix]
  })
  is_expr_samples <- as.matrix(is_expr_samples)
  colnames(is_expr_samples) <- colnames(counts)
  rownames(is_expr_samples) <- rownames(counts)
  
  # Per-group expression: must be TRUE in all samples of the group ----------
  is_expr_groups <- t(apply(is_expr_samples, 1L, function(z) {
    tapply(z, INDEX = groups, FUN = function(w) sum(w) == length(w))
  }))
  
  # Global mask: expressed in at least one group ----------------------------
  is_expr_global <- rowSums(is_expr_groups) >= 1
  
  # Return -------------------------------------------------------------------
  list(
    mask       = is_expr_global,
    per_sample = is_expr_samples,
    per_group  = is_expr_groups,
    thresholds = lims
  )
}

## ----------------------------------------------------------------------
## DESeq2 with bimodal filter and multiple contrasts
## ----------------------------------------------------------------------

run_deseq_bimodal <- function(counts,
                              sample_info,
                              ref_level,
                              padj_threshold = 1) {
  if (!"condition" %in% colnames(sample_info)) {
    stop("sample_info must contain a 'condition' column.")
  }
  
  counts <- as.matrix(counts)
  
  if (!all(colnames(counts) %in% rownames(sample_info))) {
    stop("All count matrix columns must be present in rownames(sample_info).")
  }
  
  sample_info <- sample_info[colnames(counts), , drop = FALSE]
  groups <- factor(sample_info$condition)
  
  filt <- bimodal_filter_counts(
    counts   = counts,       
    groups   = groups,
    plot     = TRUE,
    plot_dir = file.path(output_dir, "02_deseq", "bimodal_plots")
    )

  counts_filt <- counts[filt$mask, , drop = FALSE]
  counts_filt <- round(counts_filt)
  coldata <- data.frame(
    sample_info,
    row.names = rownames(sample_info),
    stringsAsFactors = FALSE
    )
  coldata$condition <- factor(coldata$condition)

  dds <- DESeq2::DESeqDataSetFromMatrix(
    countData = counts_filt,
    colData   = coldata,
    design    = ~ condition
  )
  
  dds$condition <- relevel(dds$condition, ref = ref_level)
  dds <- DESeq2::DESeq(dds)
  
  cond_levels <- setdiff(levels(dds$condition), ref_level)
  
  res_list <- vector("list", length(cond_levels))
  names(res_list) <- cond_levels
  
  for (cond in cond_levels) {
    res <- DESeq2::results(dds, contrast = c("condition", cond, ref_level))
    res_df <- as.data.frame(res)
    res_df$ensembl_id <- gsub("\\..*", "", rownames(res_df))
    res_df <- add_gene_symbols(res_df, keycol = "ensembl_id")
    
    res_list[[cond]] <- res_df
  }
  
  list(
    dds      = dds,
    results  = res_list,
    mask     = filt$mask,
    groups   = groups,
    filters  = filt,
    filtered_counts = counts_filt
  )
}

## ============================================================================
## PCA HELPERS
## ============================================================================

# Prepare a matrix for PCA: log-transform, remove zero-variance genes,
# and optionally keep only the most variable genes.
prepare_pca_matrix <- function(counts,
                               log_transform = TRUE,
                               pseudocount = 1,
                               n_top_var = NULL) {
  counts <- as.matrix(counts)
  storage.mode(counts) <- "double"
  
  if (log_transform) {
    mat <- log2(counts + pseudocount)
  } else {
    mat <- counts
  }
  
  # Remove rows with any non-finite values (Inf, NaN, NA)
  # This is critical because PCA cannot handle infinite or missing values
  row_has_nonfinite <- apply(mat, 1L, function(x) any(!is.finite(x)))
  mat <- mat[!row_has_nonfinite, , drop = FALSE]
  
  # Remove genes with zero variance (cannot contribute to PCA)
  var_vec <- apply(mat, 1L, var, na.rm = TRUE)
  keep <- is.finite(var_vec) & (var_vec > 0)
  mat <- mat[keep, , drop = FALSE]
  var_vec <- var_vec[keep]
  
  # Optionally keep only the most variable genes
  if (!is.null(n_top_var) && is.finite(n_top_var) && n_top_var < nrow(mat)) {
    o <- order(var_vec, decreasing = TRUE)
    sel <- o[seq_len(n_top_var)]
    mat <- mat[sel, , drop = FALSE]
  }
  
  if (ncol(mat) < 2L || nrow(mat) < 2L) {
    stop("Not enough samples or features for PCA after preprocessing.")
  }
  
  mat
}

# Compute PCA on a count matrix using sample_info to define groups.
pca_from_counts <- function(counts,
                            sample_info,
                            log_transform = TRUE,
                            pseudocount = 1,
                            n_top_var = 2000) {
  counts <- as.matrix(counts)
  
  # Align sample_info rows to count matrix columns
  if (!all(colnames(counts) %in% rownames(sample_info))) {
    stop("All columns in 'counts' must be present in rownames(sample_info).")
  }
  sample_info <- sample_info[colnames(counts), , drop = FALSE]
  
  if (!"condition" %in% colnames(sample_info)) {
    stop("Column 'condition' not found in sample_info.")
  }
  
  mat <- prepare_pca_matrix(
    counts       = counts,
    log_transform = log_transform,
    pseudocount   = pseudocount,
    n_top_var     = n_top_var
  )
  
  # PCA expects rows = observations (samples), columns = variables (genes)
  pca <- prcomp(t(mat), center = TRUE, scale. = TRUE)
  var_expl <- (pca$sdev^2) / sum(pca$sdev^2)
  
  groups <- factor(sample_info$condition)
  
  scores <- data.frame(
    sample = rownames(pca$x),
    PC1    = pca$x[, 1L],
    PC2    = pca$x[, 2L],
    group  = groups,
    stringsAsFactors = FALSE
  )
  
  list(
    pca        = pca,
    scores     = scores,
    var_expl   = var_expl,
    sample_info = sample_info
  )
}

# Simple PC1 vs PC2 plot, with optional replicate labels.
# plot_pca_scores <- function(pca_result,
#                             title = "PCA on filtered counts",
#                             group_colors = NULL,
#                             label_replicates = TRUE) {
#   scores   <- pca_result$scores
#   var_expl <- pca_result$var_expl
  
#   # Derive a concise replicate label from sample names.
#   # Example: "SHSY5Y_WT_1" -> "1".
#   # If the pattern is not found, use the full sample name.
#   rep_lab <- sub(".*_(\\d+)$", "\\1", scores$sample)
#   # If nothing changed (no underscore/number at the end), fall back to sample name.
#   no_match <- rep_lab == scores$sample
#   rep_lab[no_match] <- scores$sample
#   scores$replicate_label <- rep_lab
  
#   pc1_lab <- paste0("PC1 (", scales::percent(var_expl[1L]), ")")
#   pc2_lab <- paste0("PC2 (", scales::percent(var_expl[2L]), ")")
  
#   p <- ggplot(scores, aes(x = PC1, y = PC2, color = group)) +
#     geom_point(size = 3)
  
#   if (isTRUE(label_replicates)) {
#     p <- p +
#       geom_text(
#         aes(label = replicate_label),
#         vjust = -1.0,
#         size  = 3
#       )
#   }
  
#   p <- p +
#     labs(
#       title = title,
#       x     = pc1_lab,
#       y     = pc2_lab,
#       color = "Group"
#     ) +
#     theme_bw()
  
#   if (!is.null(group_colors)) {
#     # Keep only colors for groups that actually appear
#     used_groups <- levels(scores$group)
#     vals <- group_colors[used_groups]
#     p <- p + scale_color_manual(values = vals)
#   }
  
#   p
# }
plot_pca_scores <- function(pca_result,
                            title = "PCA on filtered counts",
                            group_colors = NULL,
                            label_replicates = TRUE,
                            label_mode = c("replicate", "condition_replicate", "sample"),
                            use_repel = TRUE) {
  label_mode <- match.arg(label_mode)

  scores   <- pca_result$scores
  var_expl <- pca_result$var_expl

  # -------------------------------------------------------------------
  # Derive replicate labels robustly:
  #  1) If sample_info has a replicate-like column, use it.
  #  2) Otherwise fall back to parsing trailing "_<digits>" from sample names.
  # -------------------------------------------------------------------
  rep_lab <- NULL

  si <- pca_result$sample_info
  if (!is.null(si) && is.data.frame(si) && nrow(si) > 0L) {
    # common column names people use
    rep_cols <- intersect(
      c("replicate", "rep", "Replicate", "REP", "rep_id", "replicate_id"),
      colnames(si)
    )
    if (length(rep_cols) >= 1L) {
      # sample ids are rownames(si); scores$sample are sample ids
      tmp <- si[scores$sample, rep_cols[1L], drop = TRUE]
      tmp <- as.character(tmp)
      if (any(!is.na(tmp) & nzchar(tmp))) {
        rep_lab <- tmp
      }
    }
  }

  if (is.null(rep_lab)) {
    rep_lab <- sub(".*_(\\d+)$", "\\1", scores$sample)
    no_match <- rep_lab == scores$sample
    rep_lab[no_match] <- scores$sample
  }

  scores$replicate_label <- rep_lab

  # Optional combined label
  if (label_mode == "condition_replicate") {
    scores$point_label <- paste(scores$group, scores$replicate_label, sep = "_")
  } else if (label_mode == "sample") {
    scores$point_label <- scores$sample
  } else {
    scores$point_label <- scores$replicate_label
  }

  pc1_lab <- paste0("PC1 (", scales::percent(var_expl[1L]), ")")
  pc2_lab <- paste0("PC2 (", scales::percent(var_expl[2L]), ")")

  p <- ggplot2::ggplot(scores, ggplot2::aes(x = PC1, y = PC2, color = group)) +
    ggplot2::geom_point(size = 8) +
    ggplot2::labs(
      title = title,
      x     = pc1_lab,
      y     = pc2_lab,
      color = "Group"
    ) +
    ggplot2::theme_bw() +
    # Prevent labels from being cut off at the panel border
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::theme(
      plot.margin = ggplot2::margin(t = 5.5, r = 25, b = 5.5, l = 5.5)
    )

  if (isTRUE(label_replicates)) {
    if (isTRUE(use_repel) && requireNamespace("ggrepel", quietly = TRUE)) {
      p <- p + ggrepel::geom_text_repel(
        ggplot2::aes(label = point_label),
        size = 3,
        max.overlaps = Inf,
        box.padding = 0.4,
        point.padding = 0.2,
        show.legend = FALSE
      )
    } else {
      p <- p + ggplot2::geom_text(
        ggplot2::aes(label = point_label),
        vjust = -0.8,
        size  = 3,
        show.legend = FALSE
      )
    }
  }

  if (!is.null(group_colors)) {
    used_groups <- levels(scores$group)
    vals <- group_colors[used_groups]
    p <- p + ggplot2::scale_color_manual(values = vals)
  }

  p
}

plot_pca_variance_heatmap <- function(pca_results,
                                      dataset_labels = NULL,
                                      n_pc = 12,
                                      digits = 1,
                                      title = "PCA variance explained per dataset") {
  # Accept either a single pca_result or a list of them
  if (!is.list(pca_results) || (!is.null(pca_results$var_expl) && !is.null(pca_results$scores))) {
    pca_results <- list(pca_results)
  }

  # Derive dataset labels
  if (is.null(dataset_labels)) {
    dataset_labels <- names(pca_results)
    if (is.null(dataset_labels) || any(!nzchar(dataset_labels))) {
      dataset_labels <- paste0("Dataset_", seq_along(pca_results))
    }
  }
  if (length(dataset_labels) != length(pca_results)) {
    stop("Length of dataset_labels must match length of pca_results.")
  }

  pcs <- paste0("PC", seq_len(n_pc))

  # Build long data.frame: rows = datasets, cols = PCs
  df_list <- lapply(seq_along(pca_results), function(i) {
    ve <- pca_results[[i]]$var_expl
    if (is.null(ve) || !is.numeric(ve)) {
      stop("Each pca_result must contain a numeric 'var_expl' vector.")
    }

    ve_out <- rep(NA_real_, n_pc)
    ve_out[seq_len(min(n_pc, length(ve)))] <- ve[seq_len(min(n_pc, length(ve)))]

    data.frame(
      dataset = dataset_labels[i],
      PC      = factor(pcs, levels = pcs),
      var_expl = ve_out,
      stringsAsFactors = FALSE
    )
  })

  df <- do.call(rbind, df_list)

  # Keep the row order as provided (top-to-bottom)
  df$dataset <- factor(df$dataset, levels = rev(dataset_labels))

  df$label <- ifelse(
    is.na(df$var_expl),
    "",
    sprintf(paste0("%.", digits, "f%%"), df$var_expl * 100)
  )

  ggplot2::ggplot(df, ggplot2::aes(x = PC, y = dataset, fill = var_expl)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.3) +
    ggplot2::geom_text(ggplot2::aes(label = label), fontface = "bold", size = 6) +
    ggplot2::scale_fill_gradient(
      low = "white",
      high = "orange",
      limits = c(0, 1),
      breaks = c(0, 0.25, 0.5, 0.75, 1),
      labels = scales::percent_format(accuracy = 1),
      na.value = "grey95",
      name = "Variance\nexplained"
    ) +
    ggplot2::labs(title = title, x = NULL, y = NULL) +
    ggplot2::theme_minimal(base_size = 18) +
    ggplot2::theme(
      panel.grid   = ggplot2::element_blank(),
      axis.text.x  = ggplot2::element_text(size = 15),
      axis.text.y  = ggplot2::element_text(size = 15),
      plot.title   = ggplot2::element_text(face = "bold", size = 20),
      legend.title = ggplot2::element_text(size = 15),
      legend.text  = ggplot2::element_text(size = 9)
    )

}


## ============================================================================
## Sample hierarchical clustering from expression matrix (pre-PCA)
##  - counts:       gene x sample matrix (filtered counts)
##  - sample_info:  data.frame with rownames = sample IDs, column 'condition'
##  - uses prepare_pca_matrix() to log-transform and (optionally) select
##    top-variable genes, then clusters samples on that matrix.
##  - dist_type:
##      "pearson"   -> distance = 1 - Pearson correlation between samples
##      "euclidean" -> Euclidean distance on log2 expression
## ============================================================================

sample_hclust_from_matrix <- function(counts,
                                      sample_info,
                                      log_transform = TRUE,
                                      pseudocount   = 1,
                                      n_top_var     = NULL,
                                      dist_type     = c("pearson", "euclidean"),
                                      dist_method   = "euclidean",
                                      hclust_method = "complete") {
  counts <- as.matrix(counts)
  
  # Align sample_info rows to count matrix columns (samples)
  if (!all(colnames(counts) %in% rownames(sample_info))) {
    stop("All columns in 'counts' must be present in rownames(sample_info).")
  }
  sample_info <- sample_info[colnames(counts), , drop = FALSE]
  
  # Preprocess counts: log2, remove zero-variance genes, optional top-var selection
  mat <- prepare_pca_matrix(
    counts        = counts,        # genes x samples
    log_transform = log_transform,
    pseudocount   = pseudocount,
    n_top_var     = n_top_var
  )
  # mat: genes x samples
  
  dist_type <- match.arg(dist_type)
  
  if (dist_type == "pearson") {
    # Pearson correlation between SAMPLES (columns of mat)
    cor_mat <- stats::cor(
      mat,
      method = "pearson",
      use    = "pairwise.complete.obs"
    )
    d <- stats::as.dist(1 - cor_mat)
    
    # Labels are sample IDs
    labels <- colnames(mat)
  } else {
    # Euclidean (or other) distance on expression: rows must be samples
    X <- t(mat)  # samples x genes
    d <- stats::dist(X, method = dist_method)
    
    labels <- rownames(X)  # sample IDs
  }
  
  hc <- stats::hclust(d, method = hclust_method)
  hc$labels <- labels
  
  hc
}




## ============================================================================
## Sample hierarchical clustering based on PCA scores
## ============================================================================

# Build an hclust object using the first n_pcs principal components.
# This clusters samples (replicates) in the same space used by PCA.
sample_hclust_from_pca <- function(pca_result,
                                   n_pcs = 5L,
                                   dist_method = "euclidean",
                                   hclust_method = "complete") {
  if (is.null(pca_result$pca) || is.null(pca_result$pca$x)) {
    stop("pca_result$pca$x is required to compute sample clustering.")
  }
  
  X <- pca_result$pca$x
  if (!is.matrix(X)) {
    X <- as.matrix(X)
  }
  
  # Limit the number of PCs to a sensible value
  n_pcs <- as.integer(n_pcs)
  if (!is.finite(n_pcs) || n_pcs <= 0L) {
    n_pcs <- 5L
  }
  n_pcs <- min(n_pcs, ncol(X))
  
  X_sub <- X[, seq_len(n_pcs), drop = FALSE]
  
  d  <- dist(X_sub, method = dist_method)
  hc <- stats::hclust(d, method = hclust_method)
  
  hc
}


## ============================================================================
## Raphaëlle-style SVD helpers
##  - input: gene x sample counts
##  - steps: log2(1 + counts) -> quantile normalisation -> SVD
##           optionally remove PC1 and recompute SVD on residual matrix
##  - sample coordinates: columns of V
##  - gene projections: U %*% diag(D)
## ============================================================================

run_svd <- function(counts,
                              sample_info,
                              log_pseudocount      = 1,
                              log_transform        = TRUE,
                              quantile_normalise   = TRUE,
                              subtract_pc1         = TRUE) {
  # Basic checks -------------------------------------------------------------
  counts <- as.matrix(counts)
  storage.mode(counts) <- "double"
  
  if (!all(colnames(counts) %in% rownames(sample_info))) {
    stop("All columns of 'counts' must be present in rownames(sample_info).")
  }
  sample_info <- sample_info[colnames(counts), , drop = FALSE]
  
  if (!"condition" %in% colnames(sample_info)) {
    stop("sample_info must contain a 'condition' column.")
  }
  
  if (nrow(counts) < 2L || ncol(counts) < 2L) {
    stop("Not enough genes or samples for SVD.")
  }
  
  # Step 1: log2(1 + counts) or use raw counts ------------------------------
  if (isTRUE(log_transform)) {
    mat_log <- log2(counts + log_pseudocount)
  } else {
    mat_log <- counts
  }
  
  # Step 2: quantile normalisation across samples ---------------------------
  if (isTRUE(quantile_normalise)) {
    if (!requireNamespace("limma", quietly = TRUE)) {
      stop("Package 'limma' is required for quantile normalisation. ",
           "Please install it (install.packages('limma')).")
    }
    mat_norm <- limma::normalizeQuantiles(mat_log)
    rownames(mat_norm) <- rownames(mat_log)
    colnames(mat_norm) <- colnames(mat_log)
  } else {
    mat_norm <- mat_log
  }
  
  dat1 <- mat_norm
  
  # Step 3: first SVD on full matrix ---------------------------------------
  svd_full <- svd(dat1)
  pi       <- (svd_full$d ^ 2) / sum(svd_full$d ^ 2)
  
  variance_full_df <- data.frame(
    Component          = seq_along(pi),
    ExplainedVariance  = pi,
    CumulativeVariance = cumsum(pi)
  )
  
  # Step 4: optionally remove PC1 and recompute SVD -------------------------
  if (isTRUE(subtract_pc1)) {
    u1 <- svd_full$u[, 1L, drop = FALSE]
    v1 <- svd_full$v[, 1L, drop = FALSE]
    d1 <- svd_full$d[1L]
    
    dat_res <- dat1 - (u1 %*% t(v1)) * d1
    
    svd_res <- svd(dat_res)
    pip     <- (svd_res$d ^ 2) / sum(svd_res$d ^ 2)
    
    variance_res_df <- data.frame(
      Component          = seq_along(pip),
      ExplainedVariance  = pip,
      CumulativeVariance = cumsum(pip)
    )
  } else {
    dat_res          <- dat1
    svd_res          <- svd_full
    variance_res_df  <- variance_full_df
  }
  
  # Step 5: gene projections (U * D) ----------------------------------------
  gene_proj <- svd_res$u %*% diag(svd_res$d)
  rownames(gene_proj) <- rownames(dat1)
  colnames(gene_proj) <- paste0("PC", seq_len(ncol(gene_proj)))
  
  # Step 6: sample coordinates (V) ------------------------------------------
  sample_mat <- svd_res$v
  rownames(sample_mat) <- colnames(dat1)
  colnames(sample_mat) <- paste0("PC", seq_len(ncol(sample_mat)))
  
  sample_df <- data.frame(
    Sample    = rownames(sample_mat),
    sample_mat,
    Condition = sample_info$condition,
    stringsAsFactors = FALSE
  )
  # Keep condition as factor in original order (preserve factor levels if set)
  cond_lvl <- if (is.factor(sample_info$condition)) {
    levels(sample_info$condition)
  } else {
    unique(sample_info$condition)
  }
  sample_df$Condition <- factor(sample_df$Condition, levels = cond_lvl)
  
  # Step 7: per-condition summary (mean ± SD per PC) ------------------------
  comp_cols <- grep("^PC", names(sample_df), value = TRUE)
  
  sample_summary <- sample_df |>
    dplyr::group_by(Condition) |>
    dplyr::summarise(
      dplyr::across(
        dplyr::all_of(comp_cols),
        list(Mean = mean, SD = sd),
        .names = "{.col}_{.fn}"
      ),
      .groups = "drop"
    )
  
  list(
    mat_log           = mat_log,
    mat_norm          = mat_norm,
    mat_residual      = dat_res,
    svd_full          = svd_full,
    svd_residual      = svd_res,
    variance_full     = variance_full_df,
    variance_residual = variance_res_df,
    gene_projections  = gene_proj,
    sample_scores     = sample_df,
    sample_summary    = sample_summary
  )
}

# Scree plot for SVD variance (works on the data.frame returned above)
# Scree plot for SVD variance (bars only; light-blue style)
plot_svd_scree <- function(variance_df,
                           title = "Variance explained by SVD components",
                           fill  = "lightblue2",
                           alpha = 0.8,
                           border_col = "white") {
  if (!is.data.frame(variance_df)) {
    stop("variance_df must be a data.frame.")
  }

  # Accept both common column namings
  if ("VarianceExplained" %in% names(variance_df) &&
      !"ExplainedVariance" %in% names(variance_df)) {
    variance_df$ExplainedVariance <- variance_df$VarianceExplained
  }

  if (!all(c("Component", "ExplainedVariance") %in% names(variance_df))) {
    stop("variance_df must contain 'Component' and 'ExplainedVariance' (or 'VarianceExplained').")
  }

  ggplot2::ggplot(
    variance_df,
    ggplot2::aes(x = Component, y = ExplainedVariance)
  ) +
    ggplot2::geom_col(
      fill  = fill,
      alpha = alpha,
      color = border_col
    ) +
    ggplot2::labs(
      title = title,
      x     = "Principal Component",
      y     = "Variance Explained"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor   = ggplot2::element_blank()
    )
}


# # Mean ± SD of a given PC by condition
# plot_svd_component_means <- function(svd_result,
#                                      component = 1L,
#                                      palette   = NULL,
#                                      title     = NULL) {
#   scores <- svd_result$sample_scores
  
#   comp_idx  <- as.integer(component)
#   comp_name <- paste0("PC", comp_idx)
  
#   if (!comp_name %in% colnames(scores)) {
#     stop("Component column not found in sample_scores: ", comp_name)
#   }
#   if (!"Condition" %in% colnames(scores)) {
#     stop("'sample_scores' in svd_result must contain a 'Condition' column.")
#   }
  
#   df <- scores[, c("Condition", comp_name)]
#   colnames(df) <- c("Condition", "Score")
  
#   df$Condition <- factor(df$Condition, levels = unique(df$Condition))
  
#   summary_df <- df |>
#     dplyr::group_by(Condition) |>
#     dplyr::summarise(
#       mean_score = mean(Score, na.rm = TRUE),
#       sd_score   = stats::sd(Score, na.rm = TRUE),
#       .groups    = "drop"
#     )
  
#   if (is.null(title)) {
#     title <- sprintf("Mean of %s by Condition", comp_name)
#   }
#   y_lab <- sprintf("Component %s Value", comp_name)
  
#   p <- ggplot2::ggplot(
#     summary_df,
#     ggplot2::aes(x = Condition, y = mean_score, color = Condition)
#   ) +
#     ggplot2::geom_point(size = 3) +
#     ggplot2::geom_errorbar(
#       ggplot2::aes(
#         ymin = mean_score - sd_score,
#         ymax = mean_score + sd_score
#       ),
#       width = 0.15
#     ) +
#     ggplot2::labs(
#       title = title,
#       x     = "Condition",
#       y     = y_lab,
#       color = "Condition"
#     ) +
#     ggplot2::theme_bw()
  
#   if (!is.null(palette)) {
#     p <- p + ggplot2::scale_color_manual(values = palette)
#   }
  
#   p
# }
plot_svd_component_means <- function(svd_result,
                                     component = 1L,
                                     palette   = NULL,
                                     title     = NULL,
                                     variance_explained = NULL,
                                     point_size = 4,
                                     errorbar_width = 0.22,
                                     errorbar_linewidth = 1.0,
                                     base_size = 16,
                                     title_size = 20,
                                     axis_title_size = 15,
                                     axis_text_size = 13,
                                     legend_title_size = 15,
                                     legend_text_size = 13) {
  scores <- svd_result$sample_scores

  comp_idx  <- as.integer(component)
  comp_name <- paste0("PC", comp_idx)

  if (!comp_name %in% colnames(scores)) {
    stop("Component column not found in sample_scores: ", comp_name)
  }
  if (!"Condition" %in% colnames(scores)) {
    stop("'sample_scores' in svd_result must contain a 'Condition' column.")
  }

  df <- scores[, c("Condition", comp_name)]
  colnames(df) <- c("Condition", "Score")

  if (!is.factor(df$Condition)) {
    df$Condition <- factor(df$Condition, levels = unique(df$Condition))
  }

  summary_df <- df |>
    dplyr::group_by(Condition) |>
    dplyr::summarise(
      mean_score = mean(Score, na.rm = TRUE),
      sd_score   = stats::sd(Score, na.rm = TRUE),
      .groups    = "drop"
    )

  if (is.null(title)) {
    title <- sprintf("Mean of %s by Condition", comp_name)
  }
  y_lab <- sprintf("Component %s Value", comp_name)
  if (!is.null(variance_explained) && is.finite(variance_explained) && variance_explained >= 0) {
    y_lab <- sprintf("%s (%.1f%% variance)", y_lab, 100 * variance_explained)
  }

  p <- ggplot2::ggplot(
    summary_df,
    ggplot2::aes(x = Condition, y = mean_score, color = Condition)
  ) +
    ggplot2::geom_point(size = point_size) +
    ggplot2::geom_errorbar(
      ggplot2::aes(
        ymin = mean_score - sd_score,
        ymax = mean_score + sd_score
      ),
      width = errorbar_width,
      linewidth = errorbar_linewidth
    ) +
    ggplot2::labs(
      title = title,
      x     = "Condition",
      y     = y_lab,
      color = "Condition"
    ) +
    ggplot2::theme_bw(base_size = base_size) +
    ggplot2::theme(
      plot.title   = ggplot2::element_text(size = title_size),
      axis.title.x = ggplot2::element_text(size = axis_title_size),
      axis.title.y = ggplot2::element_text(size = axis_title_size),
      axis.text.x  = ggplot2::element_text(size = axis_text_size),
      axis.text.y  = ggplot2::element_text(size = axis_text_size),
      legend.title = ggplot2::element_text(size = legend_title_size),
      legend.text  = ggplot2::element_text(size = legend_text_size)
    )

  if (!is.null(palette)) {
    p <- p + ggplot2::scale_color_manual(values = palette)
  }

  p
}


## ----------------------------------------------------------------------
## UpSet plot using ComplexUpset (colored intersections)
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

plot_upset_complex <- function(bm,
                               outfile,
                               title      = NULL,
                               set_colors = NULL) {

  if (!requireNamespace("ComplexUpset", quietly = TRUE)) {
    stop("Package 'ComplexUpset' is required.")
  }
  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Package 'ggplot2' is required.")
  }

  df   <- as.data.frame(bm, stringsAsFactors = FALSE)
  sets_all <- colnames(df)

  ## 1) Fix set (row) order: always FUS, EWS, TAF when possible
  sets <- sets_all
  if (exists("cfg_shared", envir = .GlobalEnv)) {
    cs <- get("cfg_shared", envir = .GlobalEnv)
    if (!is.null(cs$conditions)) {
      # Map raw labels to canonical names, then order by cfg_shared$conditions$order
      canon <- normalize_condition_names(sets_all, cs$conditions)
      ord_vec <- cs$conditions$order
      ord_idx <- order(match(canon, ord_vec, nomatch = length(ord_vec) + 1L))
      sets <- sets_all[ord_idx]
    }
  }

  ## Reorder columns so membership columns are in 'sets' order
  df <- df[, c(sets, setdiff(colnames(df), sets)), drop = FALSE]

  ## Convert membership columns to logical
  df[sets] <- lapply(df[sets], function(x) {
    if (is.logical(x)) {
      x
    } else if (is.numeric(x)) {
      x != 0
    } else if (is.factor(x)) {
      as.integer(x) != 0
    } else {
      x != 0
    }
  })

  ## 2) Single-set vs multi-set classification for bar coloring
  df$single_set <- apply(df[sets], 1L, function(row) {
    on <- which(row)
    if (length(on) == 1L) sets[on] else "multi"
  })
  df$single_set <- factor(df$single_set, levels = c(sets, "multi"))

  ## Colors: single-set intersections use KO colors, multi = black
  col_vec <- rep("black", length(sets))
  names(col_vec) <- sets

  if (!is.null(set_colors)) {
    sc <- set_colors
    if (is.list(sc)) sc <- unlist(sc, use.names = TRUE)
    if (!is.null(names(sc))) {
      common <- intersect(names(sc), sets)
      col_vec[common] <- sc[common]
    }
  }

  scale_vals <- c(col_vec, multi = "black")

  ## 3) Explicit intersection order: FET, FE, ET, FT, F, E, T
  custom_intersections <- NULL
  if (length(sets) == 3L) {
    custom_intersections <- list(
      sets,                     # F E T   (triple)
      sets[c(1, 2)],            # F E
      sets[c(2, 3)],            # E T
      sets[c(1, 3)],            # F T
      sets[1],                  # F
      sets[2],                  # E
      sets[3]                   # T
    )
  }

  ## #region agent log
  try(
    debug_log(
      hypothesisId = "H2",
      location     = "99_utils.R:plot_upset_complex",
      message      = paste0(
        "sets=", paste(sets, collapse = ","),
        "; n_rows=", nrow(df),
        "; n_cols=", ncol(df)
      )
    ),
    silent = TRUE
  )
  ## #endregion

  ## 4) Build the plot
  p <- tryCatch(
    {
      ComplexUpset::upset(
        df,
        intersect            = sets,
        intersections        = custom_intersections,
        sort_intersections   = FALSE,      # respect custom_intersections order
        mode                 = "exclusive_intersection",
        set_sizes            = FALSE,
        encode_sets          = FALSE,
        base_annotations     = list(
          "Intersection size" =
            ComplexUpset::intersection_size(
              mode                = "exclusive_intersection",
              mapping             = ggplot2::aes(fill = single_set),
              counts              = TRUE,
              bar_number_threshold = 2,    # always place numbers above bars
              text                = list(size = 12)
            ) +
            ggplot2::scale_fill_manual(values = scale_vals, guide = "none")
        )
      )
    },
    error = function(e) {
      warning(
        "Failed to build UpSet plot for '", outfile,
        "': ", conditionMessage(e)
      )
      NULL
    }
  )

  ## If UpSet construction failed, skip saving but keep pipeline running
  if (is.null(p)) {
    return(invisible(NULL))
  }

  if (!is.null(title) && nzchar(title)) {
    p <- p + ggplot2::ggtitle(title)
  }

  ## Larger fonts everywhere (moderate increase for readability)
  ## and enough extra space so that bar labels are not clipped,
  ## without creating a huge empty gap above the bars.
  p <- p +
    ggplot2::theme(
      text        = ggplot2::element_text(size = 18),
      # Keep UpSet column names horizontal (no tilt) so they are
      # easier to read and do not collide with each other.
      axis.text.x = ggplot2::element_text(size = 12, angle = 0, hjust = 0.5),
      axis.text.y = ggplot2::element_text(size = 18),
      axis.title  = ggplot2::element_text(size = 16),
      # Moderate top margin – large enough for labels, but not
      # creating a huge whitespace gap between bars and matrix.
      plot.margin = ggplot2::margin(t = 60, r = 50, b = 40, l = 50)
    ) +
    ggplot2::coord_cartesian(clip = "off")

  res <- tryCatch(
    {
      ggplot2::ggsave(
        filename = outfile,
        plot     = p,
        width    = 16,
        height   = 14,
        units    = "in",
        dpi      = 300
      )
      outfile
    },
    error = function(e) {
      warning("Failed to save UpSet plot to '", outfile, "': ", conditionMessage(e))
      NULL
    }
  )

  invisible(res)
}

## ----------------------------------------------------------------------
## Exact membership groups from a binary membership matrix
##  - membership_matrix: rows = items (events), columns = sets/conditions
##  - values: 0/1, logical, numeric, or factors
##  - returns: named list mapping patterns like "EWSR1&FUS" to item IDs
## ----------------------------------------------------------------------
build_exact_membership_groups <- function(membership_matrix) {
  if (!is.matrix(membership_matrix) && !is.data.frame(membership_matrix)) {
    stop("'membership_matrix' must be a matrix or data.frame.")
  }

  df <- as.data.frame(membership_matrix, stringsAsFactors = FALSE)

  if (is.null(rownames(df))) {
    stop("'membership_matrix' must have row names (item/event IDs).")
  }

  sets <- colnames(df)
  if (!length(sets)) {
    stop("'membership_matrix' must have at least one column.")
  }

  # Coerce membership columns to logical
  df[sets] <- lapply(df[sets], function(x) {
    if (is.logical(x)) {
      x
    } else if (is.numeric(x)) {
      x != 0
    } else if (is.factor(x)) {
      as.integer(x) != 0
    } else {
      x != 0
    }
  })

  # Build a pattern like "EWSR1&FUS" for each row
  keys <- apply(df[sets], 1L, function(row) {
    on <- sets[as.logical(row)]
    if (!length(on)) {
      NA_character_
    } else {
      paste(on, collapse = "&")
    }
  })

  valid <- !is.na(keys) & nzchar(keys)
  if (!any(valid)) {
    return(list())
  }

  split(rownames(df)[valid], keys[valid])
}


## ----------------------------------------------------------------------
## GO over-representation convenience
## ----------------------------------------------------------------------

run_enrich_go_for_result <- function(res_df,
                                     ontology,
                                     padj_threshold,
                                     q_value_threshold,
                                     simplify_cutoff,
                                     orgdb = org.Hs.eg.db,
                                     count_min = 0,
                                     count_max = Inf,
                                     id_col = "ensembl_id",
                                     id_keytype = c("auto", "ENSEMBL", "SYMBOL")) {
  # id_col: column in res_df containing gene identifiers (symbols or Ensembl)
  # id_keytype:
  #   "auto"   -> try to infer whether the IDs are ENSEMBL or SYMBOL
  #   "ENSEMBL" -> force treat as Ensembl IDs
  #   "SYMBOL"  -> force treat as gene symbols

  id_keytype <- match.arg(id_keytype)

  if (!is.data.frame(res_df)) {
    stop("'res_df' must be a data.frame.")
  }
  if (!id_col %in% names(res_df)) {
    stop("Column '", id_col, "' not found in 'res_df'.")
  }

  # Extract unique gene IDs -----------------------------------------------
  genes <- as.character(res_df[[id_col]])
  genes <- unique(na.omit(genes))
  if (!length(genes)) {
    return(NULL)
  }

  # Decide keytype for AnnotationDbi::mapIds ------------------------------
  decide_keytype <- function(ids) {
    # Very simple heuristic: if majority look like ENSEMBL, use ENSEMBL,
    # otherwise use SYMBOL.
    is_ens <- grepl("^ENSG[0-9]+", ids)
    if (sum(is_ens) >= 1L && sum(is_ens) / length(ids) >= 0.5) {
      "ENSEMBL"
    } else {
      "SYMBOL"
    }
  }

  kt <- switch(
    id_keytype,
    auto    = decide_keytype(genes),
    ENSEMBL = "ENSEMBL",
    SYMBOL  = "SYMBOL"
  )

  map_with_keytype <- function(keytype) {
    AnnotationDbi::mapIds(
      orgdb,
      keys      = genes,
      column    = "ENTREZID",
      keytype   = keytype,
      multiVals = "first"
    )
  }

  # Try mapping; if auto and first keytype fails completely, fall back ----
  entrez_raw <- tryCatch(
    map_with_keytype(kt),
    error = function(e) {
      if (id_keytype == "auto") {
        alt_kt <- if (kt == "ENSEMBL") "SYMBOL" else "ENSEMBL"
        tryCatch(
          map_with_keytype(alt_kt),
          error = function(e2) {
            # If both fail, return NAs and handle downstream
            rep(NA_character_, length(genes))
          }
        )
      } else {
        stop(e)
      }
    }
  )

  entrez <- unique(na.omit(unname(entrez_raw)))
  if (!length(entrez)) {
    # Nothing mappable; just return NULL gracefully
    return(NULL)
  }

  # Run enrichGO -----------------------------------------------------------
  ego <- clusterProfiler::enrichGO(
    gene          = entrez,
    OrgDb         = orgdb,
    keyType       = "ENTREZID",
    ont           = ontology,
    pAdjustMethod = "BH",
    pvalueCutoff  = padj_threshold,
    qvalueCutoff  = q_value_threshold,
    readable      = TRUE
  )
  if (is.null(ego) || nrow(as.data.frame(ego)) == 0L) {
    return(NULL)
  }

  # Simplify and filter by Count ------------------------------------------
  ego_simpl <- clusterProfiler::simplify(
    ego,
    cutoff     = simplify_cutoff,
    by         = "p.adjust",
    select_fun = min
  )

  if (!is.null(ego_simpl) && nrow(as.data.frame(ego_simpl)) > 0L) {
    ego_df <- as.data.frame(ego_simpl)

    if ("Count" %in% colnames(ego_df)) {
      ego_df <- ego_df[
        ego_df$Count >= count_min & ego_df$Count <= count_max,
        ,
        drop = FALSE
      ]
    }

    if (!nrow(ego_df)) {
      return(NULL)
    }

    ego_simpl@result <- ego_df
  }

  ego_simpl
}



## Helper: barplot of top N GO terms for one direction and one contrast
plot_go_top_terms <- function(go_df,
                              n_top,
                              title,
                              fill_color,
                              outfile) {
  # Nothing to plot
  if (is.null(go_df) || !nrow(go_df)) {
    return(invisible(NULL))
  }

  # Order by adjusted p-value (most significant first)
  go_df <- go_df[order(go_df$p.adjust), , drop = FALSE]

  n_top <- min(as.integer(n_top), nrow(go_df))
  if (!is.finite(n_top) || n_top < 1L) {
    return(invisible(NULL))
  }

  # Keep only top N
  go_df <- go_df[seq_len(n_top), , drop = FALSE]

  # -log10(adjusted p-value) for x-axis
  go_df$neg_log10_padj <- -log10(pmax(go_df$p.adjust, .Machine$double.xmin))

  # Factor for y-axis ordering (most significant on top)
  go_df$Description <- factor(
    go_df$Description,
    levels = rev(go_df$Description)
  )

  ## --------------------------------------------------------------------
  ## Compute n and r for labels: n = Count, r = Count / total_genes
  ## total_genes is taken from the denominator of GeneRatio (Count / N)
  ## --------------------------------------------------------------------
  total_genes <- NA_real_

  if ("GeneRatio" %in% colnames(go_df)) {
    gr <- as.character(go_df$GeneRatio)
    gr <- gr[!is.na(gr)]
    if (length(gr) >= 1L && grepl("/", gr[1L], fixed = TRUE)) {
      parts <- strsplit(gr[1L], "/", fixed = TRUE)[[1L]]
      if (length(parts) == 2L) {
        denom <- suppressWarnings(as.numeric(parts[2L]))
        if (!is.na(denom) && denom > 0) {
          total_genes <- denom
        }
      }
    }
  }

  # Fallback: if GeneRatio is missing or unparsable, use max Count
  if (is.na(total_genes) && "Count" %in% colnames(go_df)) {
    total_genes <- max(go_df$Count, na.rm = TRUE)
  }

  if (!is.na(total_genes) && "Count" %in% colnames(go_df)) {
    go_df$n_term <- go_df$Count
    go_df$r_term <- go_df$n_term / total_genes
    go_df$label  <- sprintf(
      "n=%d  r=%.1f%%",
      go_df$n_term,
      100 * go_df$r_term
    )
  } else {
    go_df$label <- NA_character_
  }

  # Range for x-axis, extended a bit to make space for labels
  max_x <- max(go_df$neg_log10_padj, na.rm = TRUE)
  if (!is.finite(max_x) || max_x <= 0) {
    max_x <- 1
  }

  # p <- ggplot2::ggplot(
  #   go_df,
  #   ggplot2::aes(x = neg_log10_padj, y = Description)
  # ) +
  #   ggplot2::geom_col(fill = fill_color) +
  #   ggplot2::geom_text(
  #     ggplot2::aes(label = label),
  #     hjust = -0.1,    # push label slightly to the right of bar end
  #     size  = 3,
  #     na.rm = TRUE
  #   ) +
  #   ggplot2::coord_cartesian(xlim = c(0, max_x * 1.15)) +
  #   ggplot2::labs(
  #     x     = expression(-log[10](adjusted~p)),
  #     y     = "GO term",
  #     title = title
  #   ) +
  #   ggplot2::theme_minimal(base_size = 12) +
  #   ggplot2::theme(
  #     panel.grid  = ggplot2::element_blank(),
  #     axis.text.y = ggplot2::element_text(size = 8)
  #   )

  wrapped_title <- wrap_title_once(title, width = 35L)

  p <- ggplot2::ggplot(
      go_df,
      ggplot2::aes(x = neg_log10_padj, y = Description)
    ) +
      ggplot2::geom_col(fill = fill_color) +
      ggplot2::geom_text(
        ggplot2::aes(label = label),
        hjust = -0.1,
        size  = 3,
        na.rm = TRUE
      ) +
      ggplot2::coord_cartesian(xlim = c(0, max_x * 1.15)) +
      ggplot2::labs(
        x     = expression(-log[10](adjusted~p)),
        y     = "GO term",
        title = wrapped_title
      ) +
      ggplot2::theme_minimal(base_size = 12) +
      ggplot2::theme(
        panel.grid  = ggplot2::element_blank(),
        axis.text.y = ggplot2::element_text(size = 8),
        plot.title  = ggplot2::element_text(
          size = ggplot2::rel(1.6),
          face = "bold"
        )
      )

  ggplot2::ggsave(
    filename = outfile,
    plot     = p,
    width    = 10,
    height   = max(3, 0.3 * n_top),
    dpi      = 300
  )
  invisible(p)
}



## ----------------------------------------------------------------------
## FGSEA convenience
## ----------------------------------------------------------------------

prepare_fgsea_ranks <- function(res_df,
                                lfc_col = "log2FoldChange",
                                symbol_col = "symbol") {
  if (!all(c(lfc_col, symbol_col) %in% names(res_df))) {
    stop("res_df must contain columns '", lfc_col, "' and '", symbol_col, "'.")
  }
  df <- res_df[!is.na(res_df[[lfc_col]]) & !is.na(res_df[[symbol_col]]), ]
  df <- df[!duplicated(df[[symbol_col]]), ]
  ranks <- df[[lfc_col]]
  names(ranks) <- df[[symbol_col]]
  sort(ranks, decreasing = TRUE)
}

## ----------------------------------------------------------------------
## Set / matrix helpers for UpSet and Venn
## ----------------------------------------------------------------------

build_binary_matrix_from_sets <- function(sets_list) {
  sets_list <- sets_list[!vapply(sets_list, is.null, logical(1))]
  if (!length(sets_list)) {
    stop("No sets provided.")
  }
  raw_items <- unlist(sets_list, use.names = FALSE)
  items <- sort(unique(as.character(raw_items[!is.na(raw_items) & nzchar(as.character(raw_items))])))
  mat <- matrix(
    0L,
    nrow = length(items),
    ncol = length(sets_list),
    dimnames = list(items, names(sets_list))
  )
  for (nm in names(sets_list)) {
    members <- as.character(sets_list[[nm]])
    keep <- !is.na(members) & nzchar(members) & (members %in% items)
    if (any(keep)) mat[members[keep], nm] <- 1L
  }
  as.data.frame(mat)
}

## ----------------------------------------------------------------------
## Generic GO shared-terms heatmap (used by multiple pipelines)
## ----------------------------------------------------------------------

#' Build a shared GO-terms heatmap across conditions or groups.
#'
#' This helper expects a named list of data.frames, each containing GO results
#' for one condition / group. It derives a numeric score per term and builds
#' a tile heatmap similar to the ISMARA GO shared-terms heatmap:
#'   - y-axis: GO term descriptions
#'   - x-axis: conditions / groups (names of the list)
#'   - fill: numeric score per term (e.g. total_log_likelihood or -log10(p.adjust))
#'
#' @param go_list      Named list of data.frames with GO results.
#' @param outfile_basename Character. Base filename (without extension) for PNG/PDF.
#' @param title        Character. Plot title.
#' @param max_terms    Integer. Maximum number of terms to show (top by total score).
#' @param description_col Column name for GO term description (default "Description").
#' @param id_col      Column name for GO term ID (default "ID"); if missing, description is used.
#' @param score_col   Optional numeric column name to use as score; if NULL, uses:
#'                      * "total_log_likelihood" when present
#'                      * otherwise -log10(p.adjust) when "p.adjust" exists.
make_go_shared_heatmap <- function(go_list,
                                   outfile_basename,
                                   title = "GO Terms Heatmap (shared)",
                                   max_terms = NULL,
                                   description_col = "Description",
                                   id_col = "ID",
                                   score_col = NULL) {
  if (is.null(go_list) || !length(go_list)) {
    message("make_go_shared_heatmap: empty go_list – skipping.")
    return(invisible(NULL))
  }

  # Derive max_terms from shared config if not given
  if (is.null(max_terms)) {
    if (exists("cfg_shared", envir = .GlobalEnv) &&
        !is.null(get("cfg_shared", envir = .GlobalEnv)$go$heatmap_max_terms)) {
      max_terms <- get("cfg_shared", envir = .GlobalEnv)$go$heatmap_max_terms
    } else {
      max_terms <- 60L
    }
  }
  if (!is.numeric(max_terms) || length(max_terms) != 1L || is.na(max_terms)) {
    max_terms <- 60L
  }
  max_terms <- as.integer(max(5L, max_terms))

  # Build a combined long table: term_id, description, condition, score
  rows <- list()
  for (cond in names(go_list)) {
    df <- go_list[[cond]]
    if (is.null(df) || !nrow(df)) next
    if (!description_col %in% names(df)) {
      message("make_go_shared_heatmap: skipping ", cond,
              " – missing description column '", description_col, "'.")
      next
    }

    # Choose score column
    sc_col <- score_col
    if (is.null(sc_col)) {
      if ("total_log_likelihood" %in% names(df)) {
        sc_col <- "total_log_likelihood"
      } else if ("p.adjust" %in% names(df)) {
        sc_col <- "p.adjust"
      }
    }
    if (is.null(sc_col) || !sc_col %in% names(df)) {
      message("make_go_shared_heatmap: skipping ", cond,
              " – no usable score column.")
      next
    }

    score <- df[[sc_col]]
    if (sc_col == "p.adjust") {
      score <- -log10(pmax(score, .Machine$double.xmin))
    }

    term_id <- if (id_col %in% names(df)) df[[id_col]] else df[[description_col]]
    this <- data.frame(
      term_id    = as.character(term_id),
      description = as.character(df[[description_col]]),
      condition  = cond,
      score      = as.numeric(score),
      stringsAsFactors = FALSE
    )
    this <- this[!is.na(this$term_id) & nzchar(this$term_id), , drop = FALSE]
    rows[[cond]] <- this
  }

  if (!length(rows)) {
    message("make_go_shared_heatmap: no usable GO tables – skipping.")
    return(invisible(NULL))
  }

  combined <- do.call(rbind, rows)
  if (!nrow(combined)) {
    message("make_go_shared_heatmap: combined table is empty – skipping.")
    return(invisible(NULL))
  }

  # Keep only terms present in >= 2 conditions
  term_presence <- combined %>%
    dplyr::group_by(term_id) %>%
    dplyr::summarise(n_cond = dplyr::n_distinct(condition), .groups = "drop")

  shared_terms <- term_presence$term_id[term_presence$n_cond >= 2L]
  if (!length(shared_terms)) {
    message("make_go_shared_heatmap: no terms shared across >= 2 conditions – skipping.")
    return(invisible(NULL))
  }

  heatmap_data <- combined[combined$term_id %in% shared_terms, , drop = FALSE]

  # Wide matrix: rows = terms, columns = conditions, values = score
  cond_order <- unique(heatmap_data$condition)
  ll_wide <- heatmap_data %>%
    tidyr::pivot_wider(
      id_cols     = c(term_id, description),
      names_from  = condition,
      values_from = score,
      values_fill = 0
    )

  for (cc in cond_order) {
    if (!cc %in% names(ll_wide)) ll_wide[[cc]] <- 0
  }
  ll_wide <- ll_wide[, c("term_id", "description", cond_order), drop = FALSE]

  # Rank terms by total score and keep top N
  ll_wide$row_sum <- rowSums(ll_wide[, cond_order, drop = FALSE], na.rm = TRUE)
  ll_wide <- ll_wide[order(-ll_wide$row_sum), , drop = FALSE]
  if (nrow(ll_wide) > max_terms) {
    ll_wide <- ll_wide[seq_len(max_terms), , drop = FALSE]
  }
  ll_wide$row_sum <- NULL

  hm_long <- ll_wide %>%
    tidyr::pivot_longer(
      cols      = dplyr::all_of(cond_order),
      names_to  = "condition",
      values_to = "score"
    ) %>%
    dplyr::mutate(
      description_short = ifelse(
        nchar(description) > 55,
        paste0(substr(description, 1, 52), "..."),
        description
      ),
      condition = factor(condition, levels = cond_order),
      description_short = factor(description_short,
                                 levels = rev(unique(description_short))),
      is_absent = (score == 0)
    )

  p_hm <- ggplot2::ggplot(
    hm_long,
    ggplot2::aes(x = condition, y = description_short, fill = score)
  ) +
    ggplot2::geom_tile(color = "grey80", linewidth = 0.3) +
    ggplot2::geom_tile(
      data = hm_long[hm_long$is_absent, , drop = FALSE],
      fill = "white", color = "grey80", linewidth = 0.3
    ) +
    ggplot2::scale_fill_gradientn(
      colours  = c("#f7fbff", "#c6dbef", "#6baed6", "#2171b5", "#08306b"),
      name     = "Score",
      na.value = "white"
    ) +
    ggplot2::labs(
      x     = NULL,
      y     = NULL,
      title = title
    ) +
    ggplot2::theme_minimal(base_size = 10) +
    ggplot2::theme(
      axis.text.x     = ggplot2::element_text(angle = 0, hjust = 0.5,
                                              face = "bold", size = 9),
      axis.text.y     = ggplot2::element_text(size = 6.5),
      plot.title      = ggplot2::element_text(face = "bold", size = 12),
      panel.grid      = ggplot2::element_blank(),
      legend.position = "right"
    )

  n_terms <- length(unique(hm_long$description_short))
  raw_hm_height <- max(4, n_terms * 0.28 + 1.5)
  raw_hm_width  <- max(6, 4 + max(nchar(as.character(hm_long$description_short))) * 0.065)
  hm_height <- min(raw_hm_height, 20)
  hm_width  <- min(raw_hm_width, 16)

  png_path <- paste0(outfile_basename, ".png")
  pdf_path <- paste0(outfile_basename, ".pdf")

  ggplot2::ggsave(
    png_path,
    p_hm, width = hm_width, height = hm_height, dpi = 300
  )
  ggplot2::ggsave(
    pdf_path,
    p_hm, width = hm_width, height = hm_height, device = "pdf"
  )

  invisible(list(plot = p_hm, png = png_path, pdf = pdf_path))
}

save_venn <- function(sets,
                      outfile,
                      fills       = NULL,
                      outline_col = "white",
                      alpha       = 0.6,
                      size        = 1200,
                      res         = 200) {
  n_sets <- length(sets)
  if (n_sets < 2L || n_sets > 4L) {
    message("Venn diagram only drawn for 2-4 sets. Got: ", n_sets)
    return(invisible(NULL))
  }
  if (is.null(fills)) {
    fills <- grDevices::rainbow(n_sets)
  }

  ## Keep VennDiagram from writing a log file to disk
  if (requireNamespace("futile.logger", quietly = TRUE)) {
    futile.logger::flog.threshold(
      futile.logger::ERROR,
      name = "VennDiagramLogger"
    )
    futile.logger::flog.appender(
      futile.logger::appender.console(),
      name = "VennDiagramLogger"
    )
  }

  vg <- VennDiagram::venn.diagram(
    x              = sets,
    category.names = names(sets),
    filename       = NULL,   # return a grob
    output         = FALSE,  # do not write image file directly
    fill           = fills,
    alpha          = alpha,
    lwd            = 2,
    col            = outline_col,
    cex            = 2.0,
    fontfamily     = "sans",
    cat.cex        = 1.8,
    cat.col        = fills,
    margin         = 0.18    # add extra padding so labels (e.g. 'EWSR1') are not clipped
  )

  grDevices::png(outfile, width = size, height = size, res = res)
  grid::grid.newpage()
  grid::grid.draw(vg)
  grDevices::dev.off()

  invisible(outfile)
}

## ----------------------------------------------------------------------
## Generic plot saving utilities (PNG + PDF, PDF combine)
## ----------------------------------------------------------------------

save_plot_png_pdf <- function(plot, filepath, width, height, dpi = 300) {
  filepath <- sub("\\.(png|pdf)$", "", filepath)
  png_path <- paste0(filepath, ".png")
  pdf_path <- paste0(filepath, ".pdf")

  ggplot2::ggsave(png_path, plot, width = width, height = height, dpi = dpi)
  ggplot2::ggsave(pdf_path, plot, width = width, height = height)

  invisible(list(png = png_path, pdf = pdf_path))
}

combine_pdfs <- function(pdf_files, output_file) {
  pdf_files <- pdf_files[file.exists(pdf_files)]
  if (length(pdf_files) == 0) {
    warning("No valid PDF files to combine")
    return(invisible(NULL))
  }

  if (requireNamespace("pdftools", quietly = TRUE)) {
    pdftools::pdf_combine(pdf_files, output = output_file)
    message(sprintf("Combined %d PDFs into %s", length(pdf_files), output_file))
  } else {
    warning("Package 'pdftools' not available; cannot combine PDFs. Install with: install.packages('pdftools')")
  }

  invisible(output_file)
}

## ----------------------------------------------------------------------
## FGSEA plotting helpers
## ----------------------------------------------------------------------

# Dotplot of top enriched pathways for a single contrast.
plot_fgsea_top_pathways <- function(fgsea_res,
                                    top_n   = 20L,
                                    padj_max = 0.05,
                                    title   = "Top enriched pathways (fgsea)") {
  if (is.null(fgsea_res) || !nrow(fgsea_res)) {
    message("fgsea_res is empty; no dotplot will be produced.")
    return(NULL)
  }
  
  required_cols <- c("pathway", "NES", "padj", "size")
  if (!all(required_cols %in% colnames(fgsea_res))) {
    stop(
      "fgsea_res must contain columns: ",
      paste(required_cols, collapse = ", ")
    )
  }
  
  df <- fgsea_res
  df <- df[order(df$padj, -abs(df$NES)), , drop = FALSE]
  
  if (!is.null(padj_max) && is.finite(padj_max)) {
    df <- df[df$padj <= padj_max, , drop = FALSE]
  }
  
  if (!nrow(df)) {
    message("No pathways pass padj_max = ", padj_max, " for fgsea dotplot.")
    return(NULL)
  }
  
  if (!is.null(top_n) && top_n > 0L && nrow(df) > top_n) {
    df <- df[seq_len(top_n), , drop = FALSE]
  }
  
  df$pathway <- factor(df$pathway, levels = rev(df$pathway))
  
  p <- ggplot2::ggplot(df, ggplot2::aes(x = NES, y = pathway)) +
    ggplot2::geom_point(ggplot2::aes(size = size, color = padj)) +
    ggplot2::scale_color_continuous(trans = "reverse") +
    ggplot2::labs(
      title = title,
      x     = "Normalized Enrichment Score (NES)",
      y     = NULL,
      size  = "Genes in set",
      color = "padj"
    ) +
    ggplot2::theme_bw() +
    ggplot2::theme(
      axis.text.y = ggplot2::element_text(size = 8)
    )
  
  p
}

# Build NES matrix (pathways x contrasts) from FGSEA_RESULTS.
build_fgsea_nes_matrix <- function(fgsea_results,
                                   padj_max     = 0.05,
                                   abs_nes_min  = 0,
                                   max_pathways = 50L) {
  if (is.null(fgsea_results) || !length(fgsea_results)) {
    message("fgsea_results is empty; NES matrix cannot be built.")
    return(NULL)
  }
  
  rows <- list()
  for (cond in names(fgsea_results)) {
    res <- fgsea_results[[cond]]
    if (is.null(res) || !nrow(res)) {
      next
    }
    required_cols <- c("pathway", "NES", "padj")
    if (!all(required_cols %in% colnames(res))) {
      stop(
        "Each fgsea result must contain columns: ",
        paste(required_cols, collapse = ", ")
      )
    }
    res$contrast <- cond
    rows[[cond]] <- res
  }
  
  if (!length(rows)) {
    message("No non-empty fgsea results to build NES matrix.")
    return(NULL)
  }
  
  df <- do.call(rbind, rows)
  df <- df[!is.na(df$padj) & !is.na(df$NES), , drop = FALSE]
  
  if (!is.null(padj_max) && is.finite(padj_max)) {
    df <- df[df$padj <= padj_max, , drop = FALSE]
  }
  
  if (!is.null(abs_nes_min) && abs_nes_min > 0) {
    df <- df[abs(df$NES) >= abs_nes_min, , drop = FALSE]
  }
  
  if (!nrow(df)) {
    message("No pathways pass fgsea filtering for NES heatmap.")
    return(NULL)
  }
  
  if (!is.null(max_pathways) && max_pathways > 0L) {
    min_p <- tapply(df$padj, df$pathway, min, na.rm = TRUE)
    min_p <- sort(min_p)
    sel_paths <- names(min_p)[seq_len(min(length(min_p), max_pathways))]
    df <- df[df$pathway %in% sel_paths, , drop = FALSE]
  }
  
  pathways  <- sort(unique(df$pathway))
  contrasts <- sort(unique(df$contrast))
  
  mat <- matrix(
    NA_real_,
    nrow = length(pathways),
    ncol = length(contrasts),
    dimnames = list(pathways, contrasts)
  )
  
  for (i in seq_len(nrow(df))) {
    pw <- df$pathway[i]
    ct <- df$contrast[i]
    mat[pw, ct] <- df$NES[i]
  }
  
  mat
}

# Create a ComplexHeatmap::Heatmap object for NES values.
make_fgsea_nes_heatmap <- function(nes_mat,
                                   name         = "NES",
                                   column_title = "FGSEA normalized enrichment scores") {
  if (is.null(nes_mat)) {
    return(NULL)
  }
  if (!is.matrix(nes_mat) || !is.numeric(nes_mat)) {
    stop("nes_mat must be a numeric matrix.")
  }
  if (!nrow(nes_mat) || !ncol(nes_mat)) {
    message("NES matrix is empty; nothing to plot.")
    return(NULL)
  }
  
  nes_lim <- max(abs(nes_mat), na.rm = TRUE)
  if (!is.finite(nes_lim) || nes_lim <= 0) {
    nes_lim <- 1
  }
  
  col_fun <- circlize::colorRamp2(
    c(-nes_lim, 0, nes_lim),
    c("#1E88E5", "white", "#FFC107")  # consistent with DE heatmap
  )
  
  ComplexHeatmap::Heatmap(
    nes_mat,
    name            = name,
    col             = col_fun,
    cluster_rows    = TRUE,
    cluster_columns = TRUE,
    column_title    = column_title,
    na_col          = "grey90"
  )
}

### --------------------------------------------------------------------------
### AS event ID and table filtering helpers
### --------------------------------------------------------------------------
guess_gene_id_type <- function(ids, frac_majority = 0.5) {
  ids <- as.character(ids)
  ids <- ids[!is.na(ids)]
  if (!length(ids)) return(NA_character_)
  is_ens <- grepl("^ENSG[0-9]+", ids)
  if (sum(is_ens) >= 1L && (sum(is_ens) / length(ids)) >= frac_majority) "ENSEMBL" else "SYMBOL"
}

map_gene_ids_vec <- function(ids,
                             from = c("ENSEMBL", "SYMBOL"),
                             to   = c("ENSEMBL", "SYMBOL")) {
  from <- match.arg(from)
  to   <- match.arg(to)

  ids <- as.character(ids)
  ids <- ids[!is.na(ids)]
  if (!length(ids)) return(character())

  if (!requireNamespace("AnnotationDbi", quietly = TRUE) ||
      !requireNamespace("org.Hs.eg.db", quietly = TRUE)) {
    stop("Mapping gene IDs requires packages 'AnnotationDbi' and 'org.Hs.eg.db'.")
  }

  mapped <- AnnotationDbi::mapIds(
    x         = org.Hs.eg.db::org.Hs.eg.db,
    keys      = ids,
    keytype   = from,
    column    = to,
    multiVals = "first"
  )

  unique(stats::na.omit(unname(mapped)))
}

# Match cfg sample IDs to matrix columns.
# Strategy: exact -> endswith -> contains. Fails hard if any sample is missing.
match_sample_columns <- function(colnames_vec, sample_ids, context = "matrix") {
  out <- character(0)

  for (sid in as.character(sample_ids)) {
    if (sid %in% colnames_vec) {
      out <- c(out, sid)
      next
    }

    hits <- grep(paste0(sid, "$"), colnames_vec, value = TRUE)
    if (!length(hits)) hits <- grep(sid, colnames_vec, value = TRUE)

    if (length(hits) > 1L) {
      warning(sprintf(
        "In %s, multiple columns matched sample '%s' (%s); using first.",
        context, sid, paste(hits, collapse = ", ")
      ))
    }

    if (!length(hits)) {
      stop(sprintf(
        "In %s, no column matched sample '%s'. Example columns: %s",
        context, sid, paste(utils::head(colnames_vec, 20), collapse = ", ")
      ))
    }

    out <- c(out, hits[1L])
  }

  if (anyDuplicated(out)) {
    dup <- unique(out[duplicated(out)])
    stop(sprintf(
      "In %s, column matching produced duplicates (%s). Fix sample naming ambiguity.",
      context, paste(dup, collapse = ", ")
    ))
  }

  out
}

# Compute "genes expressed in ALL KO groups" from a DE counts matrix.
# - expr_obj MUST be a matrix/data.frame of counts with rownames as gene IDs.
# - required_groups defaults to all cfg$sets groups excluding WT/CTRL.
# - a gene is considered expressed in a group if:
#     at least min_reps samples in that group have count >= min_count
get_expressed_genes_all_groups <- function(expr_obj,
                                           sets,
                                           id_type_out,
                                           required_groups = NULL,
                                           min_count = 1L,
                                           min_reps = 1L) {
  if (!(is.matrix(expr_obj) || is.data.frame(expr_obj))) {
    stop("expression_counts must be a counts matrix/data.frame (genes x samples).")
  }

  counts_mat <- as.matrix(expr_obj)

  if (is.null(rownames(counts_mat)) || !nrow(counts_mat)) {
    stop("expression_counts matrix must have rownames as gene IDs (ENSEMBL or SYMBOL).")
  }
  if (is.null(colnames(counts_mat)) || !ncol(counts_mat)) {
    stop("expression_counts matrix must have colnames as sample IDs.")
  }

  if (is.null(required_groups)) {
    required_groups <- setdiff(names(sets), c("WT", "Control", "CTRL"))
  }
  if (!length(required_groups)) {
    stop("No KO groups detected in cfg$sets after excluding WT/Control/CTRL.")
  }

  min_count <- as.integer(min_count)
  min_reps  <- as.integer(min_reps)

  if (is.na(min_count) || min_count < 0L) stop("min_count must be a non-negative integer.")
  if (is.na(min_reps)  || min_reps  < 1L) stop("min_reps must be an integer >= 1.")

  message(sprintf(
    "Expression filter source: DE counts matrix; rule per group: >= %d counts in >= %d replicate(s).",
    min_count, min_reps
  ))
  message("Expression filter required groups: ", paste(required_groups, collapse = ", "))

  group_pass <- list()

  for (g in required_groups) {
    if (is.null(sets[[g]]) || !length(sets[[g]])) {
      stop("cfg$sets has no samples for group: ", g)
    }

    matched_cols <- match_sample_columns(
      colnames_vec = colnames(counts_mat),
      sample_ids   = sets[[g]],
      context      = paste0("expression_counts (group ", g, ")")
    )

    m <- counts_mat[, matched_cols, drop = FALSE]

    # Ensure numeric comparison behaves
    storage.mode(m) <- "numeric"

    pass_g <- rowSums(m >= min_count, na.rm = TRUE) >= min_reps
    group_pass[[g]] <- pass_g

    message(sprintf(
      "Expression filter: group %s keeps %d/%d genes",
      g, sum(pass_g, na.rm = TRUE), length(pass_g)
    ))
  }

  pass_all <- Reduce(`&`, group_pass)
  genes_all <- rownames(counts_mat)[pass_all]
  genes_all <- unique(stats::na.omit(as.character(genes_all)))

  message("Expression filter: genes passing ALL required groups: ", length(genes_all))

  # Map IDs to desired output type (VAST tables may use SYMBOL while DE uses ENSG)
  in_type <- guess_gene_id_type(genes_all)
  if (!is.na(in_type) && !is.na(id_type_out) && in_type != id_type_out) {
    genes_all <- map_gene_ids_vec(genes_all, from = in_type, to = id_type_out)
  }

  unique(stats::na.omit(as.character(genes_all)))
}

# Filter a single diff table with independent switches for:
# - MV/ΔPSI filtering
# - expression filtering (genes expressed in ALL required KO groups)
# - min_valid_calls
filter_diff_table <- function(df,
                              enable_mv_dpsi,
                              mv_threshold,
                              dpsi_threshold,
                              enable_expr_all_groups,
                              genes_all_groups,
                              min_valid_calls,
                              gene_col = "GENE") {
  n <- nrow(df)
  if (!n) return(df)

  # Detect dPSI and MV columns in VAST diff tables
  dpsi_cols <- grep("dPsi", names(df), value = TRUE, ignore.case = TRUE)
  dpsi_col <- if (length(dpsi_cols)) dpsi_cols[1L] else NULL

  mv_cols <- grep("^MV", names(df), value = TRUE, ignore.case = TRUE)
  mv_col <- if (length(mv_cols)) mv_cols[1L] else NULL

  # Count non-NA calls across numeric PSI-like columns (exclude dPSI/MV)
  numeric_cols <- names(df)[vapply(df, is.numeric, logical(1))]
  psi_cols <- setdiff(numeric_cols, c(dpsi_col, mv_col))

  if (length(psi_cols)) {
    psi_mat <- as.matrix(df[, psi_cols, drop = FALSE])
    non_na_calls <- rowSums(!is.na(psi_mat))
  } else {
    non_na_calls <- rep(NA_integer_, n)
  }

  keep_calls <- is.na(non_na_calls) | (non_na_calls >= min_valid_calls)

  # Expression filter (ALL required KO groups)
  keep_expr <- rep(TRUE, n)
  if (isTRUE(enable_expr_all_groups)) {
    if (is.null(genes_all_groups) || !length(genes_all_groups)) {
      stop("Expression filter enabled but genes_all_groups is empty.")
    }
    if (!gene_col %in% names(df)) {
      stop("Column '", gene_col, "' not found in diff table.")
    }
    keep_expr <- df[[gene_col]] %in% genes_all_groups
  }

  # MV/ΔPSI filters (only when enabled)
  keep_dpsi <- rep(TRUE, n)
  keep_mv   <- rep(TRUE, n)

  if (isTRUE(enable_mv_dpsi)) {
    if (!is.null(dpsi_col)) {
      vals <- df[[dpsi_col]]
      keep_dpsi <- !is.na(vals) & (abs(vals) >= dpsi_threshold)
    }
    if (!is.null(mv_col)) {
      vals <- df[[mv_col]]
      keep_mv <- !is.na(vals) & (vals >= mv_threshold)
    }
  }

  keep <- keep_expr & keep_calls & keep_dpsi & keep_mv
  df[keep, , drop = FALSE]
}

