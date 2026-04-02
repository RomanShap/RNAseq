## 11_pca_svd_motif_maps.R
## Top motif contributors to the first N PCA / SVD components; biplot-style maps
## with ISMARA GO-based label colors. Loads objects from step 02 RDS files.

if (!exists("cfg", envir = .GlobalEnv)) stop("'cfg' not found.")
if (!exists("cfg_shared", envir = .GlobalEnv)) stop("'cfg_shared' not found.")
if (!exists("output_dir", envir = .GlobalEnv)) stop("'output_dir' not found.")

message("Step 11: PCA/SVD motif contribution maps")

`%||%` <- function(a, b) if (!is.null(a)) a else b

write_tsv_utf8 <- function(df, path) {
  utils::write.table(
    df,
    file = path,
    sep = "\t",
    row.names = FALSE,
    quote = FALSE,
    fileEncoding = "UTF-8"
  )
}

## ----------------------------------------------------------------------
## Config (under cfg = cfg_shared$ismara)
## ----------------------------------------------------------------------

mm_cfg <- if (!is.null(cfg$motif_maps)) cfg$motif_maps else list()
mm_enabled <- if (!is.null(mm_cfg$enabled)) isTRUE(mm_cfg$enabled) else TRUE
if (!mm_enabled) {
  message("Step 11 skipped (cfg$motif_maps$enabled is FALSE).")
} else {
  top_n <- if (!is.null(mm_cfg$top_n) && is.finite(mm_cfg$top_n) && mm_cfg$top_n > 0L) {
    as.integer(mm_cfg$top_n)
  } else {
    15L
  }
  plot_w <- if (!is.null(mm_cfg$plot_width) && is.finite(mm_cfg$plot_width) && mm_cfg$plot_width > 0) {
    as.numeric(mm_cfg$plot_width)
  } else {
    11
  }
  plot_h <- if (!is.null(mm_cfg$plot_height) && is.finite(mm_cfg$plot_height) && mm_cfg$plot_height > 0) {
    as.numeric(mm_cfg$plot_height)
  } else {
    6.5
  }
  motif_label_size <- if (!is.null(mm_cfg$motif_label_size) &&
    is.finite(mm_cfg$motif_label_size) &&
    mm_cfg$motif_label_size > 0) {
    as.numeric(mm_cfg$motif_label_size)
  } else {
    4
  }
  n_comp <- if (!is.null(mm_cfg$n_components) && is.finite(mm_cfg$n_components) &&
    mm_cfg$n_components > 0L) {
    as.integer(mm_cfg$n_components)
  } else {
    3L
  }
  out_subdir <- if (!is.null(mm_cfg$out_subdir) && nzchar(mm_cfg$out_subdir)) {
    mm_cfg$out_subdir
  } else {
    "motif_maps"
  }
  go_tsv_override <- mm_cfg$go_tsv
  go_max_terms <- if (!is.null(mm_cfg$go_max_legend_terms) &&
    is.finite(mm_cfg$go_max_legend_terms) &&
    mm_cfg$go_max_legend_terms > 0L) {
    as.integer(mm_cfg$go_max_legend_terms)
  } else {
    10L
  }

  step02_dir <- file.path(output_dir, "02_pca_svd_qc")
  pca_rds <- file.path(step02_dir, "pca_ismara_activity.rds")
  svd_rds <- file.path(step02_dir, "svd_ismara_activity.rds")

  if (!file.exists(pca_rds) && !file.exists(svd_rds)) {
    message("Step 11: No PCA/SVD RDS in ", step02_dir, " — run step 02 first. Skipping.")
  } else {
    out_maps <- ensure_dir(step02_dir, out_subdir)

    ## ------------------------------------------------------------------
    ## Helpers
    ## ------------------------------------------------------------------

    shorten_desc <- function(x, max_len = 50L) {
      x <- as.character(x)
      ifelse(
        nchar(x) > max_len,
        paste0(substr(x, 1L, max_len - 3L), "..."),
        x
      )
    }

    biplot_scale_vars_to_scores <- function(coord_sample, coord_var_raw) {
      coord_sample <- as.matrix(coord_sample)
      coord_var_raw <- as.matrix(coord_var_raw)
      if (!nrow(coord_var_raw)) {
        return(coord_var_raw)
      }
      span_s <- c(
        diff(range(coord_sample[, 1L], na.rm = TRUE, finite = TRUE)),
        diff(range(coord_sample[, 2L], na.rm = TRUE, finite = TRUE))
      )
      span_v <- c(
        diff(range(coord_var_raw[, 1L], na.rm = TRUE, finite = TRUE)),
        diff(range(coord_var_raw[, 2L], na.rm = TRUE, finite = TRUE))
      )
      span_s[!is.finite(span_s) | span_s < 1e-12] <- 1e-12
      span_v[!is.finite(span_v) | span_v < 1e-12] <- 1e-12
      f <- 0.85 * min(span_s[1L] / span_v[1L], span_s[2L] / span_v[2L])
      if (!is.finite(f)) f <- 1
      coord_var_raw * f
    }

    parse_go_for_motifs <- function(path, ontology_cfg) {
      if (is.null(path) || !nzchar(path) || !file.exists(path)) {
        return(NULL)
      }
      go <- read.delim(path, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
      req <- c("motif", "category", "description", "total_log_likelihood")
      if (!all(req %in% names(go))) {
        message("Step 11: GO TSV missing required columns — motif colors disabled.")
        return(NULL)
      }
      ont <- toupper(as.character(ontology_cfg %||% "BP"))
      if (identical(ont, "ALL")) {
        go <- go[go$category == "biological_process", , drop = FALSE]
      } else if (ont %in% c("BP", "MF", "CC")) {
        cat_map <- c(
          BP = "biological_process",
          MF = "molecular_function",
          CC = "cellular_component"
        )
        go <- go[go$category == cat_map[[ont]], , drop = FALSE]
      }
      if (!nrow(go)) {
        message("Step 11: GO table empty after ontology filter — motif colors disabled.")
        return(NULL)
      }
      go <- go[order(go$motif, -go$total_log_likelihood, go$description), , drop = FALSE]
      go_dup <- go[!duplicated(go$motif), , drop = FALSE]
      go_dup$description_short <- shorten_desc(go_dup$description)
      go_dup
    }

    build_legend_palette <- function(motif_ids, go_best_df, max_terms) {
      gray_other <- "#808080"
      if (is.null(go_best_df) || !nrow(go_best_df)) {
        return(list(
          motif_to_term = stats::setNames(rep("Unknown", length(motif_ids)), motif_ids),
          term_to_color = c("Unknown" = gray_other),
          default_gray = gray_other
        ))
      }
      sub <- go_best_df[go_best_df$motif %in% motif_ids, , drop = FALSE]
      if (!nrow(sub)) {
        return(list(
          motif_to_term = stats::setNames(rep("Unknown", length(motif_ids)), motif_ids),
          term_to_color = c("Unknown" = gray_other),
          default_gray = gray_other
        ))
      }
      tab <- sort(table(sub$description_short), decreasing = TRUE)
      n_keep <- min(max_terms, max(1L, length(tab)))
      top_terms <- names(tab)[seq_len(n_keep)]
      map <- stats::setNames(as.character(sub$description_short), sub$motif)
      map_clean <- ifelse(map %in% top_terms, map, "Other GO")
      names(map_clean) <- sub$motif
      motif_to_term <- stats::setNames(rep("Unknown", length(motif_ids)), motif_ids)
      motif_to_term[names(map_clean)] <- map_clean
      qual <- grDevices::hcl.colors(
        max(length(top_terms) + 1L, 3L),
        "Dark 3",
        alpha = NULL
      )
      term_to_color <- stats::setNames(qual[seq_along(top_terms)], top_terms)
      term_to_color <- c(term_to_color, c("Other GO" = "#BDBDBD", "Unknown" = gray_other))
      list(
        motif_to_term = motif_to_term,
        term_to_color = term_to_color,
        default_gray = gray_other
      )
    }

    add_motif_labels <- function(p, lab_df, leg, use_go_color, label_size = motif_label_size) {
      if (requireNamespace("ggrepel", quietly = TRUE)) {
        if (use_go_color) {
          p + ggrepel::geom_text_repel(
            ggplot2::aes(Dim1, Dim2, label = motif, color = GO_term),
            data = lab_df,
            size = label_size,
            max.overlaps = Inf,
            segment.color = NA,
            show.legend = TRUE,
            inherit.aes = FALSE
          ) +
            ggplot2::scale_color_manual(
              values = leg$term_to_color,
              name = "GO (ISMARA)",
              na.value = leg$default_gray
            )
        } else {
          p + ggrepel::geom_text_repel(
            ggplot2::aes(Dim1, Dim2, label = motif),
            data = lab_df,
            color = "#222222",
            size = label_size,
            max.overlaps = Inf,
            segment.color = NA,
            show.legend = FALSE,
            inherit.aes = FALSE
          )
        }
      } else if (use_go_color) {
        p + ggplot2::geom_text(
          ggplot2::aes(Dim1, Dim2, label = motif, color = GO_term),
          data = lab_df,
          size = label_size,
          inherit.aes = FALSE
        ) +
          ggplot2::scale_color_manual(
            values = leg$term_to_color,
            name = "GO (ISMARA)",
            na.value = leg$default_gray
          )
      } else {
        p + ggplot2::geom_text(
          ggplot2::aes(Dim1, Dim2, label = motif),
          data = lab_df,
          color = "#222222",
          size = label_size,
          inherit.aes = FALSE
        )
      }
    }

    go_path <- go_tsv_override
    if (is.null(go_path) || !nzchar(go_path)) {
      go_path <- if (!is.null(cfg$go) && !is.null(cfg$go$ismara_tsv)) cfg$go$ismara_tsv else NULL
    }
    ont_for_go <- if (!is.null(cfg$go) && !is.null(cfg$go$ontology)) cfg$go$ontology else "BP"
    go_best <- parse_go_for_motifs(go_path, ont_for_go)

    use_newscale <- requireNamespace("ggnewscale", quietly = TRUE)

    ## ========================= PCA ===================================

    if (file.exists(pca_rds)) {
      do_pca_mm <- if (!is.null(cfg$pca$enabled)) isTRUE(cfg$pca$enabled) else TRUE
      if (!do_pca_mm) {
        message("Step 11: PCA motif maps skipped (pca$enabled is FALSE).")
      } else {
        pca_res <- readRDS(pca_rds)
        pca <- pca_res$pca
        rot <- pca$rotation
        n_pc_av <- ncol(rot)
        n_comp_use <- min(n_comp, n_pc_av)
        if (n_comp_use < 1L) {
          message("Step 11: PCA has no usable components.")
        } else {
          var_expl <- pca_res$var_expl
          top_n_pc1pc2 <- 20L
          rank_pca_pc <- function(k) {
            v <- abs(pca$sdev[k] * rot[, k])
            o <- order(-v)
            sel_n <- if (k %in% c(1L, 2L)) {
              min(top_n_pc1pc2, length(o))
            } else {
              min(top_n, length(o))
            }
            sel <- o[seq_len(sel_n)]
            data.frame(
              motif = names(v)[sel],
              rank = seq_along(sel),
              loading_scaled = v[sel],
              pc = k,
              variance_explained_pc = var_expl[k],
              stringsAsFactors = FALSE
            )
          }
          ranks_pca <- lapply(seq_len(n_comp_use), rank_pca_pc)
          for (df in ranks_pca) {
            fn <- file.path(
              out_maps,
              sprintf("PCA_top%d_PC%d.tsv", top_n, df$pc[1L])
            )
            write_tsv_utf8(df, fn)
          }

          top_union <- unique(unlist(lapply(seq_len(min(2L, length(ranks_pca))), function(i) ranks_pca[[i]]$motif)))
          coord_sample <- as.data.frame(pca$x[, 1L:2L, drop = FALSE])
          names(coord_sample) <- c("Dim1", "Dim2")
          coord_sample$sample <- rownames(coord_sample)
          sc_pca <- pca_res$scores
          mi_pca <- match(coord_sample$sample, sc_pca$sample)
          if (any(is.na(mi_pca))) {
            stop(
              "Step 11 PCA biplot: prcomp rownames do not match pca_res$scores$sample"
            )
          }
          coord_sample$group <- factor(
            as.character(sc_pca$group[mi_pca]),
            levels = levels(sc_pca$group)
          )
          coord_sample$short_lab <- sub("^SHSY5Y_", "", coord_sample$sample)
          used_pca_groups <- levels(droplevels(coord_sample$group))
          pca_sample_colors <- unlist(cfg_shared$colors)[used_pca_groups]

          coord_var_raw <- sweep(
            rot[, 1L:2L, drop = FALSE],
            2L,
            pca$sdev[1L:2L],
            `*`
          )
          coord_var <- biplot_scale_vars_to_scores(coord_sample[, 1L:2L], coord_var_raw)
          rownames(coord_var) <- rownames(coord_var_raw)

          lab_df <- data.frame(
            motif = top_union,
            Dim1 = coord_var[top_union, 1L],
            Dim2 = coord_var[top_union, 2L],
            stringsAsFactors = FALSE
          )
          lab_df <- lab_df[is.finite(lab_df$Dim1) & is.finite(lab_df$Dim2), , drop = FALSE]

          leg <- build_legend_palette(lab_df$motif, go_best, go_max_terms)
          lab_df$GO_term <- leg$motif_to_term[lab_df$motif]
          lab_df$GO_term[is.na(lab_df$GO_term)] <- "Unknown"

          pc1_lab <- paste0("PC1 (", scales::percent(var_expl[1L]), ")")
          pc2_lab <- paste0("PC2 (", scales::percent(var_expl[2L]), ")")

          ## ------------------------------------------------------------------
          ## Motif spatial clusters + "best contributing sample" assignment
          ## ------------------------------------------------------------------
          ## Spatial clusters are based on motif coordinates in the PCA plane.
          ## They are NOT inferred from GO; GO is used only for biological theme.
          set.seed(1L)
          k_spatial <- min(4L, nrow(lab_df))
          if (k_spatial >= 2L) {
            km <- stats::kmeans(as.matrix(lab_df[, c("Dim1", "Dim2")]), centers = k_spatial)
            lab_df$spatial_cluster <- factor(km$cluster, levels = sort(unique(km$cluster)))
          } else {
            lab_df$spatial_cluster <- factor(1L, levels = 1L)
          }

          ## Assign each motif to the sample (condition) whose PC1/PC2 direction
          ## best matches the motif direction (cosine similarity).
          sample_xy <- as.matrix(coord_sample[, c("Dim1", "Dim2"), drop = FALSE])
          motif_xy  <- as.matrix(lab_df[, c("Dim1", "Dim2"), drop = FALSE])
          sample_norm <- sqrt(rowSums(sample_xy^2))
          motif_norm  <- sqrt(rowSums(motif_xy^2))
          sample_norm[!is.finite(sample_norm) | sample_norm < 1e-12] <- 1e-12
          motif_norm[!is.finite(motif_norm) | motif_norm < 1e-12] <- 1e-12
          cos_mat <- (motif_xy %*% t(sample_xy)) / (motif_norm %o% sample_norm)
          best_idx <- max.col(cos_mat, ties.method = "first")
          lab_df$best_sample <- coord_sample$sample[best_idx]
          lab_df$best_group <- factor(coord_sample$group[best_idx], levels = levels(coord_sample$group))

          ## Use raw GO term (top GO term per motif) for biological theme plots.
          if (!is.null(go_best) && is.data.frame(go_best) && "description_short" %in% names(go_best)) {
            meta <- go_best[match(lab_df$motif, go_best$motif), , drop = FALSE]
            lab_df$GO_term_raw <- meta$description_short
          } else {
            lab_df$GO_term_raw <- lab_df$GO_term
          }
          lab_df$GO_term_raw[is.na(lab_df$GO_term_raw)] <- "Unknown"

          ## Write motif metadata for interpretation
          meta_out <- file.path(out_maps, "PCA_PC1_PC2_motif_spatial_clusters.tsv")
          utils::write.table(
            lab_df[, c("motif", "Dim1", "Dim2", "spatial_cluster", "GO_term_raw", "best_group", "best_sample")],
            file = meta_out,
            sep = "\t",
            row.names = FALSE,
            quote = FALSE
          )

          plot_pca_biplot <- function(with_samples) {
            p <- ggplot2::ggplot()
            if (with_samples) {
              p <- p +
                ggplot2::geom_point(
                  ggplot2::aes(Dim1, Dim2, color = group),
                  data = coord_sample,
                  size = 8
                ) +
                ggplot2::scale_color_manual(
                  values = pca_sample_colors,
                  breaks = used_pca_groups,
                  name = "Group"
                )
              if (requireNamespace("ggrepel", quietly = TRUE)) {
                p <- p +
                  ggrepel::geom_text_repel(
                    ggplot2::aes(Dim1, Dim2, label = short_lab),
                    data = coord_sample,
                    inherit.aes = FALSE,
                    size = 2.8,
                    color = "#222222",
                    max.overlaps = Inf,
                    min.segment.length = 0,
                    box.padding = 0.35,
                    point.padding = 0.2,
                    show.legend = FALSE
                  )
              }
              go_on_text <- use_newscale
              if (use_newscale) {
                p <- p + ggnewscale::new_scale_color()
              }
              p <- add_motif_labels(p, lab_df, leg, use_go_color = go_on_text)
            } else {
              p <- add_motif_labels(p, lab_df, leg, use_go_color = TRUE)
            }
            st <- if (with_samples && !use_newscale) {
              "Motif labels black; install ggnewscale for GO colors with sample points."
            } else {
              NULL
            }
            p + ggplot2::labs(
              title = "PCA ISMARA activity (motifs driving PC1-PC2) — top 20 PC1 + top 20 PC2 motifs",
              subtitle = st,
              x = pc1_lab,
              y = pc2_lab
            ) +
              ggplot2::theme_bw() +
              ggplot2::coord_cartesian(clip = "off") +
              ggplot2::theme(plot.margin = ggplot2::margin(5.5, 40, 5.5, 5.5))
          }

          ## GO-clustered motifs-only plot (motifs colored by the GO term they are enriched for)
          plot_go_cluster_motifs_only <- function() {
            p <- ggplot2::ggplot(
              lab_df,
              ggplot2::aes(x = Dim1, y = Dim2, color = GO_term)
            ) +
              ggplot2::geom_point(size = 2.8) +
              ggplot2::scale_color_manual(
                values = leg$term_to_color,
                na.value = leg$default_gray,
                name = "GO term (enriched)"
              ) +
              ggplot2::labs(
                title = "PCA ISMARA activity (motifs driving PC1-PC2) — top 20 PC1 + top 20 PC2 motifs",
                subtitle = "Motifs clustered by enriched GO term",
                x = pc1_lab,
                y = pc2_lab
              ) +
              ggplot2::theme_bw() +
              ggplot2::coord_cartesian(clip = "off")

            if (requireNamespace("ggrepel", quietly = TRUE)) {
              p <- p + ggrepel::geom_text_repel(
                ggplot2::aes(label = motif),
                size = 3,
                max.overlaps = Inf,
                box.padding = 0.35,
                point.padding = 0.2,
                color = "#222222",
                segment.color = "gray70",
                segment.size = 0.25
              )
            } else {
              p <- p + ggplot2::geom_text(ggplot2::aes(label = motif), size = 3)
            }
            p
          }

          ## 1) Motifs colored by which sample/condition they align to most in PC1/PC2.
          plot_motifs_by_sample_contrib <- function() {
            group_cols <- unlist(cfg_shared$colors)
            used_groups <- levels(droplevels(lab_df$best_group))
            used_groups_all <- union(
              used_groups,
              levels(droplevels(coord_sample$group))
            )
            p <- ggplot2::ggplot() +
              ggplot2::geom_point(
                ggplot2::aes(x = Dim1, y = Dim2, color = group),
                data = coord_sample,
                size = 4
              ) +
              ggplot2::geom_point(
                ggplot2::aes(x = Dim1, y = Dim2, color = best_group),
                data = lab_df,
                size = 2.8,
                shape = 17
              ) +
              ggplot2::scale_color_manual(
                values = group_cols[used_groups_all],
                breaks = used_groups_all,
                name = "Best-matching sample group"
              ) +
              ggplot2::labs(
                title = "PCA ISMARA activity (motifs driving PC1-PC2) — top 20 PC1 + top 20 PC2 motifs",
                subtitle = "Motifs colored by the condition they align to most (PC1/PC2 direction)",
                x = pc1_lab,
                y = pc2_lab
              ) +
              ggplot2::theme_bw() +
              ggplot2::coord_cartesian(clip = "off")

            if (requireNamespace("ggrepel", quietly = TRUE)) {
              p <- p + ggrepel::geom_text_repel(
                ggplot2::aes(x = Dim1, y = Dim2, label = short_lab, color = group),
                data = coord_sample,
                inherit.aes = FALSE,
                size = 3,
                max.overlaps = Inf,
                box.padding = 0.25,
                point.padding = 0.2,
                show.legend = FALSE
              )
            }

            if (requireNamespace("ggrepel", quietly = TRUE)) {
              p <- p + ggrepel::geom_text_repel(
                ggplot2::aes(x = Dim1, y = Dim2, label = motif),
                data = lab_df,
                inherit.aes = FALSE,
                size = 3,
                max.overlaps = Inf,
                box.padding = 0.35,
                point.padding = 0.2,
                color = "#222222",
                segment.color = "gray70",
                segment.size = 0.25
              )
            } else {
              p <- p + ggplot2::geom_text(
                ggplot2::aes(x = Dim1, y = Dim2, label = motif),
                data = lab_df,
                inherit.aes = FALSE,
                size = 3
              )
            }
            p
          }

          ## 2) Biological theme per spatial motif cluster:
          ##    For each spatial cluster, show the most common GO_term_raw.
          plot_spatial_cluster_theme_top1 <- function() {
            tab <- as.data.frame(table(lab_df$spatial_cluster, lab_df$GO_term_raw))
            names(tab) <- c("spatial_cluster", "GO_term_raw", "n_motifs")
            tab$n_motifs <- as.integer(tab$n_motifs)
            tab <- tab[order(tab$spatial_cluster, -tab$n_motifs), , drop = FALSE]

            top1 <- do.call(rbind, lapply(split(tab, tab$spatial_cluster), function(df) {
              df[seq_len(1L), , drop = FALSE]
            }))

            utils::write.table(
              top1,
              file = file.path(out_maps, "PCA_PC1_PC2_motif_cluster_theme_top1.tsv"),
              sep = "\t",
              row.names = FALSE,
              quote = FALSE
            )

            ggplot2::ggplot(
              top1,
              ggplot2::aes(x = spatial_cluster, y = n_motifs, label = GO_term_raw)
            ) +
              ggplot2::geom_col(fill = "#4C78A8") +
              ggplot2::geom_text(vjust = -0.2, size = 3.5) +
              ggplot2::labs(
                title = "Biological theme of PCA motif clusters (by dominant GO term)",
                subtitle = "Spatial clusters from motif coordinates; GO theme from motifs' top GO term",
                x = "Spatial motif cluster (k=4 on PC1-PC2)",
                y = "Motifs supporting the dominant GO term"
              ) +
              ggplot2::theme_bw()
          }

          ggplot2::ggsave(
            file.path(out_maps, "PCA_biplot_PC1_PC2_with_samples.png"),
            plot_pca_biplot(TRUE),
            width = plot_w,
            height = plot_h,
            dpi = 300
          )
          ggplot2::ggsave(
            file.path(out_maps, "PCA_biplot_PC1_PC2_with_samples.pdf"),
            plot_pca_biplot(TRUE),
            width = plot_w,
            height = plot_h
          )
          ggplot2::ggsave(
            file.path(out_maps, "PCA_biplot_PC1_PC2_motifs_only.png"),
            plot_pca_biplot(FALSE),
            width = plot_w,
            height = plot_h,
            dpi = 300
          )
          ggplot2::ggsave(
            file.path(out_maps, "PCA_biplot_PC1_PC2_motifs_only.pdf"),
            plot_pca_biplot(FALSE),
            width = plot_w,
            height = plot_h
          )

          ggplot2::ggsave(
            file.path(out_maps, "PCA_biplot_PC1_PC2_motifs_GO_clusters.pdf"),
            plot_go_cluster_motifs_only(),
            width = plot_w,
            height = plot_h
          )
          ggplot2::ggsave(
            file.path(out_maps, "PCA_biplot_PC1_PC2_motifs_GO_clusters.png"),
            plot_go_cluster_motifs_only(),
            width = plot_w,
            height = plot_h,
            dpi = 300
          )

          ggplot2::ggsave(
            file.path(out_maps, "PCA_biplot_PC1_PC2_motifs_by_sample_contrib.png"),
            plot_motifs_by_sample_contrib(),
            width = plot_w,
            height = plot_h,
            dpi = 300
          )
          ggplot2::ggsave(
            file.path(out_maps, "PCA_biplot_PC1_PC2_motifs_by_sample_contrib.pdf"),
            plot_motifs_by_sample_contrib(),
            width = plot_w,
            height = plot_h
          )

          ggplot2::ggsave(
            file.path(out_maps, "PCA_motif_spatial_cluster_theme_top1.png"),
            plot_spatial_cluster_theme_top1(),
            width = plot_w,
            height = 4.8,
            dpi = 300
          )
          ggplot2::ggsave(
            file.path(out_maps, "PCA_motif_spatial_cluster_theme_top1.pdf"),
            plot_spatial_cluster_theme_top1(),
            width = plot_w,
            height = 4.8
          )
        }
      }
    } else {
      message("Step 11: ", pca_rds, " not found — PCA motif maps skipped.")
    }

    ## ========================= SVD ===================================

    if (file.exists(svd_rds)) {
      do_svd_mm <- if (!is.null(cfg$svd$enabled)) isTRUE(cfg$svd$enabled) else TRUE
      if (!do_svd_mm) {
        message("Step 11: SVD motif maps skipped (svd$enabled is FALSE).")
      } else {
        svd_res <- readRDS(svd_rds)
        subtract_pc1 <- if (!is.null(cfg$svd$subtract_pc1)) {
          isTRUE(cfg$svd$subtract_pc1)
        } else {
          FALSE
        }
        svd_to_use <- if (subtract_pc1) svd_res$svd_residual else svd_res$svd_full
        gene_proj <- svd_res$gene_projections
        if (is.null(svd_to_use) || is.null(gene_proj)) {
          message("Step 11: SVD object incomplete — skipping SVD maps.")
        } else {
          n_pc_av <- ncol(gene_proj)
          n_comp_use <- min(n_comp, n_pc_av)
          var_df <- if (subtract_pc1) {
            svd_res$variance_residual
          } else {
            svd_res$variance_full
          }

          rank_svd_pc <- function(k) {
            v <- abs(gene_proj[, k])
            o <- order(-v)
            sel <- o[seq_len(min(top_n, length(o)))]
            ve <- if (!is.null(var_df) && k <= nrow(var_df)) {
              var_df$ExplainedVariance[k]
            } else {
              NA_real_
            }
            data.frame(
              motif = names(v)[sel],
              rank = seq_along(sel),
              gene_projection_abs = v[sel],
              pc = k,
              variance_explained_pc = ve,
              stringsAsFactors = FALSE
            )
          }

          motif_xy_raw <- gene_proj[, 1L:2L, drop = FALSE]

          rn_s <- as.character(svd_res$sample_scores$Sample)
          sample_xy <- data.frame(
            Dim1 = svd_res$sample_scores[rn_s, "PC1"],
            Dim2 = svd_res$sample_scores[rn_s, "PC2"],
            sample = rn_s,
            stringsAsFactors = FALSE
          )
          sc_svd <- svd_res$sample_scores
          mi_svd <- match(sample_xy$sample, sc_svd$Sample)
          if (any(is.na(mi_svd))) {
            stop(
              "Step 11 SVD biplot: V rownames do not match sample_scores$Sample"
            )
          }
          sample_xy$group <- factor(
            as.character(sc_svd$Condition[mi_svd]),
            levels = levels(sc_svd$Condition)
          )
          sample_xy$short_lab <- sub("^SHSY5Y_", "", sample_xy$sample)
          used_svd_groups <- levels(droplevels(sample_xy$group))
          svd_sample_colors <- unlist(cfg_shared$colors)[used_svd_groups]

          motif_xy <- biplot_scale_vars_to_scores(sample_xy[, 1L:2L], motif_xy_raw)

          v1 <- if (!is.null(var_df)) var_df$ExplainedVariance[1L] else NA_real_
          v2 <- if (!is.null(var_df)) var_df$ExplainedVariance[2L] else NA_real_
          ax1 <- paste0("SVD axis 1 (", scales::percent(v1), " var.)")
          ax2 <- paste0("SVD axis 2 (", scales::percent(v2), " var.)")

          plot_svd_means_with_motifs <- function(pc_idx, top_n_motifs = top_n) {
            pc_idx <- as.integer(pc_idx)
            comp_name <- paste0("PC", pc_idx)
            scores <- svd_res$sample_scores
            if (!comp_name %in% names(scores)) return(invisible(NULL))

            # Base "means" plot (exact style) + variance label
            ve <- if (!is.null(var_df) && pc_idx <= nrow(var_df)) var_df$ExplainedVariance[pc_idx] else NA_real_
            p_base <- plot_svd_component_means(
              svd_result = svd_res,
              component  = pc_idx,
              palette    = unlist(cfg_shared$colors),
              title      = paste0("SVD ", comp_name, " means – ISMARA activity (full)"),
              variance_explained = ve
            )

            # Top motifs for this PC (from gene projections)
            gp <- svd_res$gene_projections
            if (is.null(gp) || pc_idx > ncol(gp)) return(p_base)
            v <- gp[, pc_idx]
            v <- v[is.finite(v)]
            if (!length(v)) return(p_base)
            o <- order(abs(v), decreasing = TRUE)
            sel <- o[seq_len(min(top_n_motifs, length(o)))]
            mot <- names(v)[sel]
            mot_raw <- v[sel]

            # Scale motif coordinates into the same y-range as sample PC values (V)
            y_s <- scores[[comp_name]]
            y_s <- y_s[is.finite(y_s)]
            span_s <- diff(range(y_s))
            span_m <- diff(range(mot_raw))
            span_s <- ifelse(is.finite(span_s) && span_s > 1e-12, span_s, 1e-12)
            span_m <- ifelse(is.finite(span_m) && span_m > 1e-12, span_m, 1e-12)
            f <- 0.85 * (span_s / span_m)
            if (!is.finite(f)) f <- 1
            mot_y <- mot_raw * f

            # Put motif labels on a continuous x scale centered in the panel
            cond_levels <- levels(scores$Condition)
            x_mid <- (length(cond_levels) + 1) / 2
            mot_df <- data.frame(
              x = x_mid,
              y = mot_y,
              label = mot,
              stringsAsFactors = FALSE
            )

            # Add motifs on top; convert x to numeric axis but keep the same look
            p_out <- p_base +
              ggplot2::scale_x_discrete(drop = FALSE) +
              ggplot2::coord_cartesian(clip = "off")

            if (requireNamespace("ggrepel", quietly = TRUE)) {
              p_out <- p_out +
                ggrepel::geom_text_repel(
                  ggplot2::aes(x = x, y = y, label = label),
                  data = mot_df,
                  inherit.aes = FALSE,
                  size = 4,
                  color = "#222222",
                  max.overlaps = Inf,
                  box.padding = 0.35,
                  point.padding = 0.25,
                  segment.color = "gray70",
                  segment.size = 0.3
                )
            } else {
              p_out <- p_out +
                ggplot2::geom_text(
                  ggplot2::aes(x = x, y = y, label = label),
                  data = mot_df,
                  inherit.aes = FALSE,
                  size = 4,
                  color = "#222222"
                )
            }
            p_out
          }

          for (k in seq_len(n_comp_use)) {
            dfk <- rank_svd_pc(k)
            write_tsv_utf8(
              dfk,
              file.path(out_maps, sprintf("SVD_top%d_PC%d.tsv", top_n, k))
            )
            lab_motifs <- dfk$motif
            lab_df <- data.frame(
              motif = lab_motifs,
              Dim1 = motif_xy[lab_motifs, 1L],
              Dim2 = motif_xy[lab_motifs, 2L],
              stringsAsFactors = FALSE
            )
            lab_df <- lab_df[is.finite(lab_df$Dim1) & is.finite(lab_df$Dim2), , drop = FALSE]
            leg <- build_legend_palette(lab_df$motif, go_best, go_max_terms)
            lab_df$GO_term <- leg$motif_to_term[lab_df$motif]
            lab_df$GO_term[is.na(lab_df$GO_term)] <- "Unknown"

            plot_svd_biplot <- function(with_samples) {
              subt <- if (subtract_pc1) "residual SVD" else "full SVD"
              p <- ggplot2::ggplot()
              if (with_samples) {
                p <- p +
                  ggplot2::geom_point(
                    ggplot2::aes(Dim1, Dim2, color = group),
                    data = sample_xy,
                    size = 8
                  ) +
                  ggplot2::scale_color_manual(
                    values = svd_sample_colors,
                    breaks = used_svd_groups,
                    name = "Group"
                  )
                if (requireNamespace("ggrepel", quietly = TRUE)) {
                  p <- p +
                    ggrepel::geom_text_repel(
                      ggplot2::aes(Dim1, Dim2, label = short_lab),
                      data = sample_xy,
                      inherit.aes = FALSE,
                      size = 2.8,
                      color = "#222222",
                      max.overlaps = Inf,
                      min.segment.length = 0,
                      box.padding = 0.35,
                      point.padding = 0.2,
                      show.legend = FALSE
                    )
                }
                go_on_text <- use_newscale
                if (use_newscale) {
                  p <- p + ggnewscale::new_scale_color()
                }
                p <- add_motif_labels(p, lab_df, leg, use_go_color = go_on_text)
              } else {
                p <- add_motif_labels(p, lab_df, leg, use_go_color = TRUE)
              }
              st <- if (with_samples && !use_newscale) {
                "Motif labels black; install ggnewscale for GO colors with sample points."
              } else {
                NULL
              }
              p + ggplot2::labs(
                title = sprintf("SVD biplot — top motifs for PC%d (%s)", k, subt),
                subtitle = st,
                x = ax1,
                y = ax2
              ) +
                ggplot2::theme_bw() +
                ggplot2::coord_cartesian(clip = "off") +
                ggplot2::theme(plot.margin = ggplot2::margin(5.5, 40, 5.5, 5.5))
            }

            ggplot2::ggsave(
              file.path(
                out_maps,
                sprintf("SVD_focalPC%d_biplot_PC1_PC2_with_samples.png", k)
              ),
              plot_svd_biplot(TRUE),
              width = plot_w,
              height = plot_h,
              dpi = 300
            )
            ggplot2::ggsave(
              file.path(
                out_maps,
                sprintf("SVD_focalPC%d_biplot_PC1_PC2_with_samples.pdf", k)
              ),
              plot_svd_biplot(TRUE),
              width = plot_w,
              height = plot_h
            )
            ggplot2::ggsave(
              file.path(
                out_maps,
                sprintf("SVD_focalPC%d_biplot_PC1_PC2_motifs_only.png", k)
              ),
              plot_svd_biplot(FALSE),
              width = plot_w,
              height = plot_h,
              dpi = 300
            )
            ggplot2::ggsave(
              file.path(
                out_maps,
                sprintf("SVD_focalPC%d_biplot_PC1_PC2_motifs_only.pdf", k)
              ),
              plot_svd_biplot(FALSE),
              width = plot_w,
              height = plot_h
            )

            # 1D means plot with motifs overlaid (matches SVD_PC*_means style)
            p_1d <- plot_svd_means_with_motifs(k, top_n_motifs = top_n)
            if (!is.null(p_1d)) {
              ggplot2::ggsave(
                file.path(out_maps, sprintf("SVD_PC%d_means_with_motifs.png", k)),
                p_1d,
                width = 10,
                height = 6,
                dpi = 150
              )
              ggplot2::ggsave(
                file.path(out_maps, sprintf("SVD_PC%d_means_with_motifs.pdf", k)),
                p_1d,
                width = 10,
                height = 6
              )
            }
          }
        }
      }
    } else {
      message("Step 11: ", svd_rds, " not found — SVD motif maps skipped.")
    }

    message("Step 11 completed: motif maps written to: ", out_maps)
  }
}
