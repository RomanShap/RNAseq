## scripts/02.4_volcano_plots.R
## Create volcano plots for each contrast

if (!exists("DE_RESULTS")) stop("'DE_RESULTS' not found.")
if (!exists("DE_LFC"))     stop("'DE_LFC' not found.")
if (!exists("DE_PADJ"))    stop("'DE_PADJ' not found.")
if (!exists("COLOR_KO"))   stop("'COLOR_KO' not found.")
if (!exists("output_dir")) stop("'output_dir' not found.")
if (!exists("cfg"))        stop("'cfg' not found.")

out_dir_volcano <- ensure_dir(output_dir, "02.4_volcano")

# Get reference condition
ref_level <- if (!is.null(cfg$de$reference)) {
  cfg$de$reference
} else if ("WT" %in% names(DE_RESULTS)) {
  "WT"
} else {
  names(DE_RESULTS)[1]
}

conds <- names(DE_RESULTS)

for (cond in conds) {
  res_df <- DE_RESULTS[[cond]]
  
  if (is.null(res_df) || nrow(res_df) == 0) {
    warning("No results for condition: ", cond)
    next
  }
  
  # Prepare data
  res_df$log10_padj <- -log10(res_df$padj)
  res_df$log10_padj[!is.finite(res_df$log10_padj)] <- 0
  res_df$log2FoldChange[!is.finite(res_df$log2FoldChange)] <- 0
  
  # Classify genes
  res_df$Significance <- "Not significant"
  res_df$Significance[res_df$padj < DE_PADJ & abs(res_df$log2FoldChange) >= DE_LFC] <- "Significant"
  res_df$Significance[res_df$padj < DE_PADJ & res_df$log2FoldChange >= DE_LFC] <- "Up"
  res_df$Significance[res_df$padj < DE_PADJ & res_df$log2FoldChange <= -DE_LFC] <- "Down"
  
  # Set colors
  sig_colors <- c(
    "Not significant" = "grey70",
    "Significant" = "black",
    "Up" = if (cond %in% names(COLOR_KO)) COLOR_KO[[cond]] else "red",
    "Down" = "blue"
  )
  
  # Create volcano plot
  padj_cut_y <- -log10(DE_PADJ)
  lfc_lab    <- format(DE_LFC, trim = TRUE, scientific = FALSE)
  padj_lab   <- format(DE_PADJ, trim = TRUE, scientific = FALSE)
  
  p <- ggplot2::ggplot(res_df, ggplot2::aes(x = log2FoldChange, y = log10_padj, color = Significance)) +
    ggplot2::geom_point(alpha = 0.6, size = 0.8) +
    ggplot2::scale_color_manual(values = sig_colors) +
    ggplot2::geom_hline(yintercept = padj_cut_y, linetype = "dashed", color = "black", alpha = 0.5) +
    ggplot2::geom_vline(xintercept = c(-DE_LFC, DE_LFC), linetype = "dashed", color = "black", alpha = 0.5) +
    # Threshold labels (placed at plot edges so they read like axis labels)
    ggplot2::annotate("text", x = -DE_LFC, y = -Inf, label = paste0("-", lfc_lab), vjust = -0.6, size = 3) +
    ggplot2::annotate("text", x =  DE_LFC, y = -Inf, label = lfc_lab,            vjust = -0.6, size = 3) +
    ggplot2::annotate("text", x = -Inf,    y = padj_cut_y, label = padj_lab,     hjust = -0.2, vjust = -0.4, size = 3) +
    ggplot2::labs(
      title = sprintf("Volcano Plot: %s vs %s", cond, ref_level),
      x = "log2 Fold Change",
      y = "-log10(adjusted p-value)",
      color = "Significance"
    ) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::theme_minimal() +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 14, face = "bold", hjust = 0.5),
      plot.margin = ggplot2::margin(5.5, 20, 20, 20),
      legend.position = "right"
    )
  
  # Add gene labels for top genes (optional - can be slow)
  # Uncomment if you want labels for top significant genes
  # top_genes <- res_df %>%
  #   dplyr::filter(Significance %in% c("Up", "Down")) %>%
  #   dplyr::arrange(padj) %>%
  #   head(20)
  # 
  # if (nrow(top_genes) > 0) {
  #   p <- p + ggrepel::geom_text_repel(
  #     data = top_genes,
  #     ggplot2::aes(label = symbol),
  #     max.overlaps = 20,
  #     size = 3
  #   )
  # }
  
  # Save as PDF
  pdf_path <- file.path(out_dir_volcano, sprintf("Volcano_%s_vs_%s.pdf", cond, ref_level))
  ggplot2::ggsave(pdf_path, p, width = 10, height = 8, device = "pdf")
  message("Saved volcano plot: ", basename(pdf_path))
  
  # Also save as PNG for quick viewing
  png_path <- file.path(out_dir_volcano, sprintf("Volcano_%s_vs_%s.png", cond, ref_level))
  ggplot2::ggsave(png_path, p, width = 10, height = 8, dpi = 300)
}

message("Volcano plots completed")


