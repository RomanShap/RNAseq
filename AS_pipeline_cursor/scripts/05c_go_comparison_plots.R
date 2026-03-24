# Step 5c: GO enrichment comparison plots.
#
# This script creates comparison visualizations for GO enrichment results
# across conditions, including heatmaps and enrichment score comparisons.

message("Step 5c: Creating GO enrichment comparison plots")

## Check prerequisites ---------------------------------------------------------
if (!exists("GO_RESULTS", envir = .GlobalEnv)) {
  stop("GO_RESULTS object is missing; please run step 05 first")
}
go_results <- get("GO_RESULTS", envir = .GlobalEnv)

## Create output directory -----------------------------------------------------
step_output <- ensure_dir(PROJECT_ROOT, "output", "05_go_fgsea")
comparison_dir <- ensure_dir(step_output, "comparison_plots")

## Determine event types and directions ----------------------------------------
conditions <- names(go_results)
event_types <- unique(unlist(lapply(go_results, names)))
directions <- c("all", "pos", "neg")

## Helper: extract top GO terms across conditions ------------------------------
extract_top_go_terms <- function(go_results, etype, dirn, top_n = 10) {
  all_terms <- character()
  
  for (cond in conditions) {
    go_res <- go_results[[cond]][[etype]][[dirn]]
    if (!is.null(go_res) && nrow(go_res) > 0) {
      df <- as.data.frame(go_res)
      all_terms <- c(all_terms, df$Description)
    }
  }
  
  # Get most frequent terms
  term_counts <- table(all_terms)
  top_terms <- names(sort(term_counts, decreasing = TRUE)[1:min(top_n, length(term_counts))])
  top_terms
}

## Create comparison plots for each event type and direction -------------------
for (etype in event_types) {
  for (dirn in directions) {
    # Extract top terms
    top_terms <- extract_top_go_terms(go_results, etype, dirn, top_n = 15)
    if (length(top_terms) == 0) next
    
    # Build comparison matrix
    comparison_data <- list()
    for (cond in conditions) {
      go_res <- go_results[[cond]][[etype]][[dirn]]
      if (!is.null(go_res) && nrow(go_res) > 0) {
        df <- as.data.frame(go_res)
        for (term in top_terms) {
          idx <- which(df$Description == term)
          if (length(idx) > 0) {
            comparison_data[[length(comparison_data) + 1]] <- data.frame(
              Condition = cond,
              Term = term,
              neglog10_padj = -log10(pmax(df$p.adjust[idx[1]], .Machine$double.xmin)),
              Count = df$Count[idx[1]]
            )
          } else {
            comparison_data[[length(comparison_data) + 1]] <- data.frame(
              Condition = cond,
              Term = term,
              neglog10_padj = 0,
              Count = 0
            )
          }
        }
      }
    }
    
    if (length(comparison_data) == 0) next
    
    comp_df <- dplyr::bind_rows(comparison_data)
    
    # Create heatmap
    p_heatmap <- ggplot(comp_df, aes(x = Condition, y = Term, fill = neglog10_padj)) +
      geom_tile(color = "white", linewidth = 0.5) +
      scale_fill_gradient2(
        low = "white",
        mid = "yellow",
        high = "red",
        midpoint = 2,
        name = "-log10(p.adj)"
      ) +
      labs(
        title = sprintf("GO enrichment heatmap (%s, %s)", etype, dirn),
        x = "Condition",
        y = "GO term"
      ) +
      theme_minimal() +
      theme(
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
        axis.text.x = element_text(size = 10, angle = 45, hjust = 1),
        axis.text.y = element_text(size = 8),
        axis.title = element_text(size = 12),
        legend.position = "right"
      )
    
    heatmap_path <- file.path(comparison_dir, sprintf("GO_heatmap_%s_%s", etype, dirn))
    save_plot_png_pdf(p_heatmap, heatmap_path, width = 10, height = 8)
    
    # Create barplot comparison for top terms
    top_5_terms <- head(top_terms, 5)
    comp_sub <- comp_df[comp_df$Term %in% top_5_terms, ]
    
    if (nrow(comp_sub) > 0) {
      comp_sub$Term <- factor(comp_sub$Term, levels = rev(top_5_terms))
      
      p_bar <- ggplot(comp_sub, aes(x = Term, y = neglog10_padj, fill = Condition)) +
        geom_col(position = "dodge") +
        scale_fill_manual(values = cfg$colors[names(cfg$colors) %in% conditions]) +
        coord_flip() +
        labs(
          title = sprintf("Top 5 GO terms enrichment comparison (%s, %s)", etype, dirn),
          x = "GO term",
          y = "-log10(adjusted p-value)"
        ) +
        theme_minimal() +
        theme(
          plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
          axis.text = element_text(size = 10),
          axis.title = element_text(size = 12),
          legend.position = "right"
        )
      
      bar_path <- file.path(comparison_dir, sprintf("GO_comparison_%s_%s", etype, dirn))
      save_plot_png_pdf(p_bar, bar_path, width = 10, height = 6)
    }
  }
}

message("Step 5c completed")


