# 04_overlap_tables_upset.R
#
# Step 4: Build overlap tables and UpSet plots for proximal/distal shifts,
#         plus top/bottom gene summaries and Venn diagrams.

message("Step 04: Overlap tables and UpSet plots")

if (!exists("SHIFT_SETS", envir = .GlobalEnv)) {
  stop("SHIFT_SETS not found; run step 02 first.")
}

if (!exists("SHIFT_RESULTS", envir = .GlobalEnv)) {
  stop("SHIFT_RESULTS not found; run step 02 first.")
}

shift_sets <- get("SHIFT_SETS", envir = .GlobalEnv)
shift_results <- get("SHIFT_RESULTS", envir = .GlobalEnv)

cond_order <- cfg$conditions$order
if (is.null(cond_order) || !length(cond_order)) {
  cond_order <- names(cfg$conditions$sets)
}
ref_cond <- cfg$shift$reference_condition
ko_conditions <- setdiff(cond_order, ref_cond)

## Reorder ko_conditions to match canonical order (FUS, EWS, TAF)
if (!is.null(cfg_shared$conditions$order) && !is.null(cfg_shared$conditions$mapping)) {
  canon <- normalize_condition_names(ko_conditions, cfg_shared$conditions)
  ord_idx <- order(match(canon, cfg_shared$conditions$order,
                         nomatch = length(cfg_shared$conditions$order) + 1L))
  ko_conditions <- ko_conditions[ord_idx]
}

# Organize outputs by metric
current_metric <- if (exists("CURRENT_METRIC", envir = .GlobalEnv)) {
  get("CURRENT_METRIC", envir = .GlobalEnv)
} else {
  if (!is.null(cfg$shift$usage_metric)) cfg$shift$usage_metric else "RUD"
}
out_dir <- ensure_dir(PROJECT_ROOT, "output", "04_overlap", current_metric)

overlap_results <- list()

# How many top/bottom genes to export (per KO and shared across KOs)
top_n_default <- 50L
top_n <- tryCatch({
  if (!is.null(cfg$shift$top_n_genes)) {
    as.integer(cfg$shift$top_n_genes)
  } else {
    top_n_default
  }
}, error = function(e) top_n_default)
if (is.na(top_n) || top_n <= 0L) {
  top_n <- top_n_default
}

for (dataset_name in names(shift_sets)) {
  ds_dir <- ensure_dir(out_dir, dataset_name)
  overlap_results[[dataset_name]] <- list()

  ## ----------------------------------------------------------------------
  ## Top / bottom genes per KO and shared across KOs (by usage_diff)
  ## ----------------------------------------------------------------------
  if (!is.null(shift_results[[dataset_name]])) {
    all_rows <- list()

    for (cond in ko_conditions) {
      res_cond <- shift_results[[dataset_name]][[cond]]
      if (is.null(res_cond) || !nrow(res_cond)) {
        next
      }

      if (!"usage_diff" %in% names(res_cond)) {
        next
      }

      res_ok <- res_cond[!is.na(res_cond$usage_diff), , drop = FALSE]
      if (!nrow(res_ok)) next

      # Top/bottom by signed usage_diff for this KO
      res_desc <- res_ok[order(-res_ok$usage_diff), , drop = FALSE]
      res_asc  <- res_ok[order(res_ok$usage_diff),  , drop = FALSE]

      top_all    <- utils::head(res_desc, top_n)
      bottom_all <- utils::head(res_asc,  top_n)

      if (nrow(top_all)) {
        top_all$rank_type <- "top"
      }
      if (nrow(bottom_all)) {
        bottom_all$rank_type <- "bottom"
      }

      tb_all <- rbind(top_all, bottom_all)
      if (nrow(tb_all)) {
        tb_all$condition <- cond
        all_rows[[cond]] <- tb_all
      }
    }

    if (length(all_rows)) {
      tb_all_df <- dplyr::bind_rows(all_rows)
      readr::write_csv(
        tb_all_df,
        file.path(ds_dir, paste0("top_bottom_genes_", current_metric, "_by_condition.csv"))
      )
    }
  }

  for (dirn in c("Proximal_shift", "Distal_shift", "Mixed_shift")) {
    gene_sets <- list()
    for (cond in ko_conditions) {
      genes_dirn <- shift_sets[[dataset_name]][[cond]][[dirn]]
      if (is.null(genes_dirn)) {
        gene_sets[[cond]] <- character(0)
      } else {
        gene_sets[[cond]] <- genes_dirn
      }
    }

    # Skip if there are no genes at all for this direction (e.g. Mixed_shift absent)
    if (all(vapply(gene_sets, length, integer(1)) == 0L)) {
      next
    }

    bm <- build_binary_matrix_from_sets(gene_sets)

    # Save membership matrix
    mat_csv <- file.path(ds_dir, paste0("membership_", dirn, ".csv"))
    readr::write_csv(bm, mat_csv)

    # Venn diagram for this shift direction across KO conditions
    if (exists("save_venn", mode = "function")) {
      venn_sets <- gene_sets[ko_conditions]
      venn_sets <- venn_sets[vapply(venn_sets, length, integer(1)) > 0L]
      if (length(venn_sets) >= 2L && length(venn_sets) <= 4L) {
        venn_png <- file.path(ds_dir, paste0("Venn_", dirn, ".png"))
        venn_fills <- NULL
        if (!is.null(cfg$colors)) {
          venn_fills <- cfg$colors[names(venn_sets)]
          # Filter out NULL values and ensure all are valid colors
          venn_fills <- venn_fills[!vapply(venn_fills, is.null, logical(1))]
          if (length(venn_fills) != length(venn_sets)) {
            # If some colors are missing, use default
            venn_fills <- NULL
          } else {
            # Convert to character vector (in case it's a list)
            venn_fills <- unlist(venn_fills, use.names = FALSE)
          }
        }
        save_venn(
          sets    = venn_sets,
          outfile = venn_png,
          fills   = venn_fills
        )
      }
    }

    # UpSet plots
    plot_title <- paste0("3'UTR ", dirn, " overlap - ", dataset_name)
    plot_png <- file.path(ds_dir, paste0("UpSet_", dirn, ".png"))
    plot_pdf <- sub("\\.png$", ".pdf", plot_png)

    plot_upset_complex(
      bm         = bm[, ko_conditions, drop = FALSE],
      outfile    = plot_png,
      title      = plot_title,
      set_colors = cfg$colors
    )
    plot_upset_complex(
      bm         = bm[, ko_conditions, drop = FALSE],
      outfile    = plot_pdf,
      title      = plot_title,
      set_colors = cfg$colors
    )

    # Exact membership groups
    groups <- build_exact_membership_groups(bm[, ko_conditions, drop = FALSE])
    if (length(groups)) {
      groups_df <- dplyr::bind_rows(lapply(names(groups), function(g) {
        data.frame(group = g, gene_symbol = groups[[g]], stringsAsFactors = FALSE)
      }))
      readr::write_csv(
        groups_df,
        file.path(ds_dir, paste0("shared_groups_", dirn, ".csv"))
      )
    }

    overlap_results[[dataset_name]][[dirn]] <- list(
      membership = bm,
      groups = groups
    )
  }

  ## Pie charts for each condition showing proximal/distal shifts
  ## with diameter proportional to total number of significant events
  ## ----------------------------------------------------------------------
  if (exists("ggplot2", mode = "namespace") || requireNamespace("ggplot2", quietly = TRUE)) {
    # Collect counts for each condition
    pie_data <- list()
    max_total <- 0
    
    for (cond in ko_conditions) {
      prox_count <- length(shift_sets[[dataset_name]][[cond]]$Proximal_shift)
      dist_count <- length(shift_sets[[dataset_name]][[cond]]$Distal_shift)
      total_count <- prox_count + dist_count
      
      if (total_count > 0) {
        pie_data[[cond]] <- data.frame(
          condition = cond,
          shift_type = c("Proximal_shift", "Distal_shift"),
          count = c(prox_count, dist_count),
          stringsAsFactors = FALSE
        )
        max_total <- max(max_total, total_count)
      }
    }
    
    if (length(pie_data) > 0 && max_total > 0) {
      # Predefine fill keys so the combined legend can show:
      #  - one color for all distal shifts
      #  - one proximal color per KO condition (EWSR1KO, FUSKO, TAF15KO, ...)
      # This avoids the current behaviour where the legend only shows
      # the proximal color of the first condition.
      ko_levels <- ko_conditions
      proximal_keys <- paste0("Proximal_shift_", ko_levels)
      distal_key <- "Distal_shift"

      # Build a named vector of fill colors for all keys
      fill_values <- c()
      # Distal (shared color)
      fill_values[distal_key] <- "#3498DB"
      # Proximal (condition‑specific colors)
      for (k in seq_along(ko_levels)) {
        cond_name <- ko_levels[[k]]
        key_name <- proximal_keys[[k]]
        if (!is.null(cfg$colors) && !is.null(cfg$colors[[cond_name]])) {
          fill_values[key_name] <- cfg$colors[[cond_name]]
        } else {
          fill_values[key_name] <- "#E74C3C"
        }
      }

      # Human‑readable legend labels
      fill_labels <- c()
      fill_labels[distal_key] <- "Distal shift"
      for (k in seq_along(ko_levels)) {
        cond_name <- ko_levels[[k]]
        key_name <- proximal_keys[[k]]
        fill_labels[key_name] <- paste0("Proximal shift (", cond_name, ")")
      }

      # Base plot size (fixed for all pies)
      base_size <- 6.0
      # Base radius for the largest pie (will be scaled down for others)
      base_radius <- 1.5
      
      # Store individual plots for combined plot
      pie_plots <- list()
      
      for (cond in names(pie_data)) {
        cond_data <- pie_data[[cond]]

        # Add zero‑count proximal rows for the *other* KO conditions so that
        # all proximal colors (EWSR1, FUS, TAF, ...) appear in the legend,
        # even if they are not present in this particular pie. This avoids
        # the situation where the combined legend only shows the proximal
        # color of the first KO.
        other_kos <- setdiff(ko_levels, cond)
        if (length(other_kos) > 0) {
          for (other in other_kos) {
            cond_data <- rbind(
              cond_data,
              data.frame(
                condition  = cond,
                shift_type = "Proximal_shift",
                count      = 0,
                stringsAsFactors = FALSE
              )
            )
          }
        }

        total_count <- sum(cond_data$count)
        
        # Radius proportional to total: use shared y limit so each pie's radius
        # is (total_count / max_total) of the full circle.
        radius_scale <- total_count / max_total  # 0..1, 1 = largest pie
        
        # Create a fill key that distinguishes each KO for proximal
        # shifts, while keeping a single key for all distal shifts.
        # Track which KO each proximal slice represents (including the
        # zero‑count dummy rows added above), so we can map to a unique
        # proximal color per KO in the legend.
        cond_data$prox_cond <- ifelse(
          cond_data$shift_type == "Proximal_shift",
          # For real data rows this is the current condition; for the
          # dummy rows we will override below.
          cond,
          NA_character_
        )

        if (length(other_kos) > 0) {
          # Assign the correct KO name for the zero‑count dummy rows
          # so that each gets its own proximal color in the legend.
          zero_idx <- with(
            cond_data,
            shift_type == "Proximal_shift" & count == 0
          )
          # Repeat other_kos to match the number of zero rows, in case
          # of any mismatch (defensive programming).
          cond_data$prox_cond[zero_idx] <- rep(
            other_kos,
            length.out = sum(zero_idx)
          )
        }

        cond_data$fill_key <- ifelse(
          cond_data$shift_type == "Distal_shift",
          distal_key,
          paste0("Proximal_shift_", cond_data$prox_cond)
        )
        # Store radius scale in data for geom_col width and label position
        cond_data$radius_scale <- radius_scale

        # Create pie chart: radius proportional to total (x and width set pie size)
        # Bar spans [0, radius_scale] so pie radius = radius_scale; shared x limit [0, 1.2]
        p <- ggplot2::ggplot(cond_data, ggplot2::aes(x = radius_scale / 2, y = count, fill = fill_key)) +
          ggplot2::geom_col(width = radius_scale, color = "white", linewidth = 0.5) +
          ggplot2::scale_x_continuous(limits = c(0, 1.2)) +
          ggplot2::coord_polar(theta = "y", start = 0) +
          ggplot2::labs(
            title = paste0(cond, " - ", dataset_name),
            subtitle = paste0("Total: ", total_count, " events"),
            x = NULL,
            y = NULL,
            fill = "Shift type"
          ) +
          ggplot2::theme_void(base_size = 12) +
          ggplot2::theme(
            legend.position = "right",
            plot.title = ggplot2::element_text(hjust = 0.5, face = "bold"),
            plot.subtitle = ggplot2::element_text(hjust = 0.5, size = 10)
          ) +
          ggplot2::scale_fill_manual(
            values = fill_values,
            breaks = names(fill_labels),
            labels = fill_labels
          )
        
        # Add count labels on slices
        if (total_count > 0) {
          label_data <- cond_data[cond_data$count > 0, , drop = FALSE]
          if (nrow(label_data) > 0) {
            label_data$ypos <- cumsum(label_data$count) - label_data$count / 2
            # Position labels just outside each pie (radius_scale + offset)
            label_data$x_pos <- radius_scale + 0.08
            p <- p + ggplot2::geom_text(
              data = label_data,
              ggplot2::aes(x = x_pos, y = ypos, label = count),
              size = 4,
              fontface = "bold"
            )
          }
        }
        
        # Store plot for combined version
        pie_plots[[cond]] <- p
        
        # Save individual pie chart
        pie_png <- file.path(ds_dir, paste0("Pie_", cond, ".png"))
        pie_pdf <- file.path(ds_dir, paste0("Pie_", cond, ".pdf"))
        
        ggplot2::ggsave(
          filename = pie_png,
          plot = p,
          width = base_size,
          height = base_size,
          dpi = 300
        )
        ggplot2::ggsave(
          filename = pie_pdf,
          plot = p,
          width = base_size,
          height = base_size
        )
      }
      
      # Create combined plot with all pies
      if (length(pie_plots) > 0) {
        # Try to use patchwork if available, otherwise use gridExtra
        if (requireNamespace("patchwork", quietly = TRUE)) {
          # Keep legend in one plot for collection
          pie_plots_with_legend <- pie_plots
          pie_plots_with_legend[[1]] <- pie_plots_with_legend[[1]] + ggplot2::theme(legend.position = "right")
          for (i in 2:length(pie_plots_with_legend)) {
            pie_plots_with_legend[[i]] <- pie_plots_with_legend[[i]] + ggplot2::theme(legend.position = "none")
          }
          
          combined_plot <- Reduce(`+`, pie_plots_with_legend) + 
            patchwork::plot_layout(ncol = length(pie_plots_with_legend), guides = "collect") +
            patchwork::plot_annotation(
              title = paste0("3'UTR Shift Distribution - ", dataset_name),
              subtitle = "Pie diameter proportional to total number of significant events",
              theme = ggplot2::theme(
                plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = 14),
                plot.subtitle = ggplot2::element_text(hjust = 0.5, size = 11)
              )
            )
          
        } else if (requireNamespace("gridExtra", quietly = TRUE)) {
          # Use grid.arrange as fallback
          # Extract legend from first plot
          legend_plot <- pie_plots[[1]] + ggplot2::theme(legend.position = "right")
          legend_grob <- ggplot2::ggplotGrob(legend_plot)
          legend_grob <- legend_grob$grobs[[which(legend_grob$layout$name == "guide-box")]]
          
          combined_plot <- gridExtra::arrangeGrob(
            grobs = c(pie_plots_no_legend, list(legend_grob)),
            ncol = length(pie_plots_no_legend) + 1,
            widths = c(rep(1, length(pie_plots_no_legend)), 0.3),
            top = grid::textGrob(
              paste0("3'UTR Shift Distribution - ", dataset_name, "\n",
                     "Pie diameter proportional to total number of significant events"),
              gp = grid::gpar(fontsize = 14, fontface = "bold")
            )
          )
        } else {
          # If neither is available, warn
          warning("Neither patchwork nor gridExtra available. Skipping combined plot.")
          combined_plot <- NULL
        }
        
        if (!is.null(combined_plot)) {
          # Save combined plot
          combined_png <- file.path(ds_dir, "Pie_combined.png")
          combined_pdf <- file.path(ds_dir, "Pie_combined.pdf")
          
          if (requireNamespace("patchwork", quietly = TRUE)) {
            ggplot2::ggsave(
              filename = combined_png,
              plot = combined_plot,
              width = base_size * length(pie_plots) + 3,  # Extra space for legend
              height = base_size,
              dpi = 300
            )
            ggplot2::ggsave(
              filename = combined_pdf,
              plot = combined_plot,
              width = base_size * length(pie_plots) + 3,
              height = base_size
            )
          } else if (requireNamespace("gridExtra", quietly = TRUE)) {
            ggplot2::ggsave(
              filename = combined_png,
              plot = combined_plot,
              width = base_size * length(pie_plots) + 2,
              height = base_size,
              dpi = 300
            )
            ggplot2::ggsave(
              filename = combined_pdf,
              plot = combined_plot,
              width = base_size * length(pie_plots) + 2,
              height = base_size
            )
          }
        }
      }
    }
  } else {
    warning("ggplot2 not available, skipping pie chart generation")
  }

  ## Create shared top/bottom genes file (merged across conditions)
  ## ----------------------------------------------------------------------
  if (!is.null(shift_results[[dataset_name]])) {
    # Read shared groups to identify genes that appear in multiple KOs
    shared_genes_prox <- character(0)
    shared_genes_dist <- character(0)
    
    prox_groups_file <- file.path(ds_dir, "shared_groups_Proximal_shift.csv")
    dist_groups_file <- file.path(ds_dir, "shared_groups_Distal_shift.csv")
    
    if (file.exists(prox_groups_file)) {
      prox_groups <- tryCatch({
        readr::read_csv(prox_groups_file, show_col_types = FALSE)
      }, error = function(e) NULL)
      if (!is.null(prox_groups) && nrow(prox_groups)) {
        # Get genes from groups that involve multiple conditions (not single condition)
        multi_cond_groups <- prox_groups$group[grepl("&", prox_groups$group, fixed = TRUE)]
        if (length(multi_cond_groups)) {
          shared_genes_prox <- unique(prox_groups$gene_symbol[prox_groups$group %in% multi_cond_groups])
        }
      }
    }
    
    if (file.exists(dist_groups_file)) {
      dist_groups <- tryCatch({
        readr::read_csv(dist_groups_file, show_col_types = FALSE)
      }, error = function(e) NULL)
      if (!is.null(dist_groups) && nrow(dist_groups)) {
        multi_cond_groups <- dist_groups$group[grepl("&", dist_groups$group, fixed = TRUE)]
        if (length(multi_cond_groups)) {
          shared_genes_dist <- unique(dist_groups$gene_symbol[dist_groups$group %in% multi_cond_groups])
        }
      }
    }
    
    shared_genes_all <- unique(c(shared_genes_prox, shared_genes_dist))
    
    if (length(shared_genes_all) > 0) {
      # Recreate top/bottom genes from all conditions
      all_rows_shared <- list()
      for (cond in ko_conditions) {
        res_cond <- shift_results[[dataset_name]][[cond]]
        if (is.null(res_cond) || !nrow(res_cond)) {
          next
        }
        if (!"usage_diff" %in% names(res_cond)) {
          next
        }
        res_ok <- res_cond[!is.na(res_cond$usage_diff), , drop = FALSE]
        if (!nrow(res_ok)) next
        
        res_desc <- res_ok[order(-res_ok$usage_diff), , drop = FALSE]
        res_asc  <- res_ok[order(res_ok$usage_diff),  , drop = FALSE]
        
        top_all    <- utils::head(res_desc, top_n)
        bottom_all <- utils::head(res_asc,  top_n)
        
        if (nrow(top_all)) {
          top_all$rank_type <- "top"
        }
        if (nrow(bottom_all)) {
          bottom_all$rank_type <- "bottom"
        }
        
        tb_all <- rbind(top_all, bottom_all)
        if (nrow(tb_all)) {
          tb_all$condition <- cond
          all_rows_shared[[cond]] <- tb_all
        }
      }
      
      if (length(all_rows_shared) > 0) {
        # Collect all top/bottom genes from all conditions
        tb_all_df <- dplyr::bind_rows(all_rows_shared)
      
      # Filter to only shared genes
      tb_shared_filtered <- tb_all_df[tb_all_df$gene_symbol %in% shared_genes_all, , drop = FALSE]
      
      if (nrow(tb_shared_filtered) > 0) {
        # Create a unique key for each gene/isoform pair and shift direction
        tb_shared_filtered$key <- paste(
          tb_shared_filtered$gene_symbol,
          tb_shared_filtered$proximal_id,
          tb_shared_filtered$distal_id,
          tb_shared_filtered$shift_direction,
          sep = "|||"
        )
        
        # Merge rows by key, filling in RUD values from all conditions
        merged_list <- list()
        for (key in unique(tb_shared_filtered$key)) {
          key_rows <- tb_shared_filtered[tb_shared_filtered$key == key, , drop = FALSE]
          
          # Start with the first row as template
          merged_row <- key_rows[1, , drop = FALSE]
          
          # Fill in RUD values from all conditions
          for (cond in ko_conditions) {
            cond_rows <- key_rows[key_rows$condition == cond, , drop = FALSE]
            if (nrow(cond_rows) > 0) {
              # Get RUD column name for this condition
              rud_col <- paste0("RUD_", cond)
              pval_col <- paste0("adjusted_fisher_pvalue_", cond, "_WT")
              
              if (rud_col %in% names(cond_rows) && !is.na(cond_rows[[rud_col]][1])) {
                merged_row[[rud_col]] <- cond_rows[[rud_col]][1]
              }
              if (pval_col %in% names(cond_rows) && !is.na(cond_rows[[pval_col]][1])) {
                merged_row[[pval_col]] <- cond_rows[[pval_col]][1]
              }
              
              # Update usage_diff to the maximum absolute value across conditions
              if ("usage_diff" %in% names(cond_rows) && !is.na(cond_rows$usage_diff[1])) {
                current_diff <- if ("usage_diff" %in% names(merged_row)) merged_row$usage_diff[1] else 0
                if (is.na(current_diff) || abs(cond_rows$usage_diff[1]) > abs(current_diff)) {
                  merged_row$usage_diff <- cond_rows$usage_diff[1]
                }
              }
            }
          }
          
          # Determine which conditions this gene appears in
          conditions_present <- unique(key_rows$condition)
          if (length(conditions_present) > 1) {
            # Only include if it appears in multiple conditions
            merged_row$condition <- paste(conditions_present, collapse = "&")
            merged_list[[key]] <- merged_row
          }
        }
        
        if (length(merged_list) > 0) {
          tb_shared_merged <- dplyr::bind_rows(merged_list)
          # Remove the temporary key column
          tb_shared_merged$key <- NULL
          
          # Sort by absolute usage_diff (descending)
          tb_shared_merged <- tb_shared_merged[order(-abs(tb_shared_merged$usage_diff)), , drop = FALSE]
          
          readr::write_csv(
            tb_shared_merged,
            file.path(ds_dir, paste0("top_bottom_genes_", current_metric, "_shared_across_KOs.csv"))
          )
        }
      }
      }
    }
  }

  # Genes with both proximal and distal shifts (across conditions)
  prox_any <- unique(unlist(lapply(ko_conditions, function(cn) {
    shift_sets[[dataset_name]][[cn]]$Proximal_shift
  })))
  dist_any <- unique(unlist(lapply(ko_conditions, function(cn) {
    shift_sets[[dataset_name]][[cn]]$Distal_shift
  })))

  both_genes <- intersect(prox_any, dist_any)
  if (length(both_genes)) {
    both_df <- data.frame(
      gene_symbol = both_genes,
      prox_conditions = vapply(both_genes, function(g) {
        paste(ko_conditions[vapply(ko_conditions, function(cn) {
          g %in% shift_sets[[dataset_name]][[cn]]$Proximal_shift
        }, logical(1))], collapse = ";")
      }, character(1)),
      dist_conditions = vapply(both_genes, function(g) {
        paste(ko_conditions[vapply(ko_conditions, function(cn) {
          g %in% shift_sets[[dataset_name]][[cn]]$Distal_shift
        }, logical(1))], collapse = ";")
      }, character(1)),
      stringsAsFactors = FALSE
    )
    readr::write_csv(
      both_df,
      file.path(ds_dir, "genes_both_prox_and_dist.csv")
    )
  }
}

assign("OVERLAP_RESULTS", overlap_results, envir = .GlobalEnv)

message("Step 04 completed")