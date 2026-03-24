## scripts/02.5_piecharts_per_condition.R
## Pie charts of up- vs downregulated genes per condition,
## plus a combined plot with pie radii proportional to total DE genes.

if (!exists("DE_RESULTS")) stop("'DE_RESULTS' not found.")
if (!exists("DE_LFC"))     stop("'DE_LFC' not found.")
if (!exists("DE_PADJ"))    stop("'DE_PADJ' not found.")
if (!exists("COLOR_KO"))   stop("'COLOR_KO' not found.")
if (!exists("output_dir")) stop("'output_dir' not found.")

out_dir_pie <- ensure_dir(output_dir, "02.5_piecharts")

conds <- names(DE_RESULTS)
if (exists("cfg_shared") && !is.null(cfg_shared$conditions$order)) {
  cond_order <- cfg_shared$conditions$order
  conds <- conds[order(match(conds, cond_order, nomatch = length(cond_order) + 1L))]
}
if (length(conds) == 0L) {
  warning("No conditions found in DE_RESULTS; skipping pie charts.")
} else if (exists("ggplot2", mode = "namespace") || requireNamespace("ggplot2", quietly = TRUE)) {
  ## --------------------------------------------------------------------
  ## 1) Collect counts per condition (up / down) and max total
  ## --------------------------------------------------------------------
  pie_data  <- list()
  max_total <- 0

  ## Predefine fill keys so the combined legend can show:
  ##  - one color per KO condition for upregulated DEGs
  ##  - one shared color for downregulated DEGs
  ko_levels   <- conds
  up_keys     <- paste0("Up_", ko_levels)
  down_key    <- "Downregulated"

  fill_values <- c()
  fill_labels <- c()

  ## Upregulated colors (condition-specific)
  for (k in seq_along(ko_levels)) {
    cond_name <- ko_levels[[k]]
    key_name  <- up_keys[[k]]
    col_up <- if (cond_name %in% names(COLOR_KO)) COLOR_KO[[cond_name]] else "#d53031"
    fill_values[key_name] <- col_up
    fill_labels[key_name] <- paste0("Upregulated (", cond_name, ")")
  }
  ## Downregulated color (shared)
  fill_values[down_key] <- "grey30"
  fill_labels[down_key] <- "Downregulated"

  for (cond in conds) {
    res_df <- DE_RESULTS[[cond]]
    if (is.null(res_df) || nrow(res_df) == 0L) {
      warning("No DE results for condition: ", cond)
      next
    }

    idx_up <- which(res_df$padj < DE_PADJ & res_df$log2FoldChange  >  DE_LFC)
    idx_dn <- which(res_df$padj < DE_PADJ & res_df$log2FoldChange  < -DE_LFC)

    n_up  <- length(idx_up)
    n_dn  <- length(idx_dn)
    n_tot <- n_up + n_dn

    if (n_tot == 0L) {
      warning("No up/down DE genes for condition ", cond,
              " at padj <", DE_PADJ, " and |log2FC| >", DE_LFC,
              "; skipping pie chart.")
      next
    }

    df_pie <- data.frame(
      condition = cond,
      direction = factor(
        c("Upregulated", "Downregulated"),
        levels = c("Upregulated", "Downregulated")
      ),
      count     = c(n_up, n_dn),
      stringsAsFactors = FALSE
    )

    pie_data[[cond]] <- df_pie
    max_total <- max(max_total, n_tot)
  }

  if (length(pie_data) == 0L || max_total == 0L) {
    warning("No DE pie data to plot.")
  } else {
    ## ------------------------------------------------------------------
    ## 2) Create individual pies with radius scaled to total DE genes
    ##     (style adapted from 3UTR Pie_combined)
    ## ------------------------------------------------------------------
    base_size <- 6.0
    pie_plots <- list()

    for (cond in names(pie_data)) {
      cond_data <- pie_data[[cond]]

      ## Add zero-count Up rows for the *other* KO conditions so that
      ## all upregulated colors (EWSR1, FUS, TAF15, ...) appear in the legend,
      ## even if they are not present in this particular pie (as in 3UTR pies).
      other_kos <- setdiff(ko_levels, cond)
      if (length(other_kos) > 0) {
        for (other in other_kos) {
          cond_data <- rbind(
            cond_data,
            data.frame(
              condition = cond,
              direction = factor(
                c("Upregulated"),
                levels = c("Upregulated", "Downregulated")
              ),
              count = 0,
              stringsAsFactors = FALSE
            )
          )
        }
      }

      total_count  <- sum(cond_data$count)
      radius_scale <- total_count / max_total  # 0..1, 1 = largest pie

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

      # Store for label positioning
      cond_data$radius_scale <- radius_scale

      # Pie with radius proportional to total count (same trick as 3UTR pipe)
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
          subtitle = paste0("Total: ", total_count, " DE genes"),
          x = NULL,
          y = NULL,
          fill = NULL
        ) +
        ggplot2::theme_void(base_size = 12) +
        ggplot2::theme(
          legend.position  = "right",
          plot.title       = ggplot2::element_text(hjust = 0.5, face = "bold"),
          plot.subtitle    = ggplot2::element_text(hjust = 0.5, size = 10)
        )

      # Add numeric labels on slices (like 3UTR pies)
      if (total_count > 0) {
        label_data <- cond_data[cond_data$count > 0, , drop = FALSE]
        if (nrow(label_data) > 0) {
          label_data$ypos  <- cumsum(label_data$count) - label_data$count / 2
          label_data$x_pos <- radius_scale + 0.08
          p <- p + ggplot2::geom_text(
            data = label_data,
            ggplot2::aes(x = x_pos, y = ypos, label = count),
            size = 4,
            fontface = "bold"
          )
        }
      }

      pie_plots[[cond]] <- p

      # Save individual pies
      pdf_path <- file.path(out_dir_pie, paste0("Pie_DEGs_up_down_", cond, ".pdf"))
      png_path <- file.path(out_dir_pie, paste0("Pie_DEGs_up_down_", cond, ".png"))
      ggplot2::ggsave(pdf_path, p, width = base_size, height = base_size, device = "pdf")
      ggplot2::ggsave(png_path, p, width = base_size, height = base_size, dpi = 300)

      message("Saved DE pie charts for condition: ", cond)
    }

    ## ------------------------------------------------------------------
    ## 3) Combined plot using patchwork/gridExtra (like 3UTR Pie_combined)
    ## ------------------------------------------------------------------
    if (length(pie_plots) > 0L) {
      combined_plot <- NULL

      if (requireNamespace("patchwork", quietly = TRUE)) {
        pie_plots_with_legend <- pie_plots
        # Keep legend only in the first plot
        i <- 1L
        pie_plots_with_legend[[i]] <- pie_plots_with_legend[[i]] +
          ggplot2::theme(legend.position = "right")
        if (length(pie_plots_with_legend) > 1L) {
          for (j in 2:length(pie_plots_with_legend)) {
            pie_plots_with_legend[[j]] <- pie_plots_with_legend[[j]] +
              ggplot2::theme(legend.position = "none")
          }
        }

        combined_plot <- Reduce(`+`, pie_plots_with_legend) +
          patchwork::plot_layout(
            ncol   = length(pie_plots_with_legend),
            guides = "collect"
          ) +
          patchwork::plot_annotation(
            title = "Differential expression: up vs down",
            subtitle = "Pie diameter proportional to total number of DE genes",
            theme = ggplot2::theme(
              plot.title    = ggplot2::element_text(hjust = 0.5, face = "bold", size = 14),
              plot.subtitle = ggplot2::element_text(hjust = 0.5, size = 11)
            )
          )

      } else if (requireNamespace("gridExtra", quietly = TRUE)) {
        # Fallback using gridExtra::arrangeGrob
        pie_plots_no_legend <- lapply(
          pie_plots,
          function(p) p + ggplot2::theme(legend.position = "none")
        )

        # Extract legend from first plot
        legend_plot <- pie_plots[[1]] + ggplot2::theme(legend.position = "right")
        legend_grob <- ggplot2::ggplotGrob(legend_plot)
        legend_grob <- legend_grob$grobs[[which(legend_grob$layout$name == "guide-box")]]

        combined_plot <- gridExtra::arrangeGrob(
          grobs  = c(pie_plots_no_legend, list(legend_grob)),
          ncol   = length(pie_plots_no_legend) + 1,
          widths = c(rep(1, length(pie_plots_no_legend)), 0.3),
          top    = grid::textGrob(
            paste0(
              "Differential expression: up vs down\n",
              "Pie diameter proportional to total number of DE genes"
            ),
            gp = grid::gpar(fontsize = 14, fontface = "bold")
          )
        )
      } else {
        warning("Neither patchwork nor gridExtra available. Skipping combined DE pie plot.")
      }

      if (!is.null(combined_plot)) {
        combined_png <- file.path(out_dir_pie, "Pie_DEGs_up_down_all_conditions.png")
        combined_pdf <- file.path(out_dir_pie, "Pie_DEGs_up_down_all_conditions.pdf")

        # Width scaled by number of pies, similar to 3UTR implementation
        if (requireNamespace("patchwork", quietly = TRUE)) {
          ggplot2::ggsave(
            filename = combined_png,
            plot     = combined_plot,
            width    = base_size * length(pie_plots) + 3,
            height   = base_size,
            dpi      = 300
          )
          ggplot2::ggsave(
            filename = combined_pdf,
            plot     = combined_plot,
            width    = base_size * length(pie_plots) + 3,
            height   = base_size
          )
        } else if (requireNamespace("gridExtra", quietly = TRUE)) {
          ggplot2::ggsave(
            filename = combined_png,
            plot     = combined_plot,
            width    = base_size * length(pie_plots) + 2,
            height   = base_size,
            dpi      = 300
          )
          ggplot2::ggsave(
            filename = combined_pdf,
            plot     = combined_plot,
            width    = base_size * length(pie_plots) + 2,
            height   = base_size
          )
        }

        message("Saved combined DE pie chart for all conditions (Pie_DEGs_up_down_all_conditions.*).")
      }
    }
  }
} else {
  warning("ggplot2 not available, skipping DE pie chart generation.")
}
message("02.5_piecharts_per_condition.R completed.")