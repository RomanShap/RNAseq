# Step 10b: Detailed RBP analysis with up/down regulation tables and GO enrichment.
#
# This script extends step 10 by:
# - Creating tables showing up/down regulation counts for RBPs
# - Listing which RBPs are in each category
# - Creating heatmaps showing up/down regulation patterns
# - Running GO enrichment on RBP subsets

message("Step 10b: Detailed RBP analysis with GO enrichment")

## Check prerequisites ---------------------------------------------------------
if (!exists("FILTERED_EVENTS", envir = .GlobalEnv)) {
  stop("FILTERED_EVENTS object is missing; please run step 01 first")
}
filtered_tables <- get("FILTERED_EVENTS", envir = .GlobalEnv)

## Create output directory -----------------------------------------------------
step_output <- ensure_dir(PROJECT_ROOT, "output", "10_rbp_intersection")
detailed_dir <- ensure_dir(step_output, "detailed_analysis")
go_dir <- ensure_dir(detailed_dir, "go_enrichment")
tables_dir <- ensure_dir(detailed_dir, "tables")

## Load RBP intersection results if available ----------------------------------
intersection_rds <- file.path(step_output, "rbp_intersection_results.rds")
if (file.exists(intersection_rds)) {
  intersection_results <- readRDS(intersection_rds)
} else {
  stop("RBP intersection results not found. Please run step 10 first.")
}

## Load RBP gene list ----------------------------------------------------------
rbp_file <- "/hdd/home/roman/FETseq/Resourses/RNA_binding_proteins.csv"
if (!file.exists(rbp_file)) {
  stop("RBP file not found: ", rbp_file)
}
rbp_df <- readr::read_csv(rbp_file, show_col_types = FALSE)
rbp_genes <- unique(rbp_df[[1]])
rbp_genes <- rbp_genes[!is.na(rbp_genes) & nzchar(rbp_genes)]

## Load DE data if available ---------------------------------------------------
de_genes_by_cond <- list()
de_data_by_cond <- list()

if (exists("cfg", envir = .GlobalEnv) && 
    !is.null(cfg$de_as_overlap) && 
    isTRUE(cfg$de_as_overlap$enabled)) {
  
  de_rds <- cfg$de_as_overlap$de_results_rds
  if (file.exists(de_rds)) {
    de_obj <- readRDS(de_rds)
    
    get_de_genes <- function(df, padj_max = 0.05, abs_lfc_min = 0) {
      if (!is.data.frame(df)) return(character(0))
      padj_col <- intersect(c("padj", "FDR", "adj.P.Val"), names(df))
      lfc_col  <- intersect(c("log2FoldChange", "logFC"), names(df))
      gene_col <- intersect(c("symbol", "SYMBOL", "gene", "Gene", "gene_name"), names(df))
      
      if (length(gene_col) == 0) {
        gene_col <- rownames(df)
      } else {
        gene_col <- df[[gene_col[1]]]
      }
      
      keep <- rep(TRUE, nrow(df))
      if (length(padj_col)) {
        keep <- keep & !is.na(df[[padj_col[1]]]) & (df[[padj_col[1]]] <= padj_max)
      }
      if (length(lfc_col) && is.finite(abs_lfc_min) && abs_lfc_min > 0) {
        keep <- keep & !is.na(df[[lfc_col[1]]]) & (abs(df[[lfc_col[1]]]) >= abs_lfc_min)
      }
      unique(gene_col[keep])
    }
    
    if (is.data.frame(de_obj)) {
      de_genes <- get_de_genes(de_obj, 
                               padj_max = if (!is.null(cfg$de_as_overlap$de_padj_max)) cfg$de_as_overlap$de_padj_max else 0.05,
                               abs_lfc_min = if (!is.null(cfg$de_as_overlap$de_abs_lfc_min)) cfg$de_as_overlap$de_abs_lfc_min else 0)
      de_genes_by_cond[["all"]] <- de_genes
      de_data_by_cond[["all"]] <- de_obj
    } else if (is.list(de_obj)) {
      for (cond in names(de_obj)) {
        if (is.data.frame(de_obj[[cond]])) {
          de_genes <- get_de_genes(de_obj[[cond]],
                                   padj_max = if (!is.null(cfg$de_as_overlap$de_padj_max)) cfg$de_as_overlap$de_padj_max else 0.05,
                                   abs_lfc_min = if (!is.null(cfg$de_as_overlap$de_abs_lfc_min)) cfg$de_as_overlap$de_abs_lfc_min else 0)
          de_genes_by_cond[[cond]] <- de_genes
          de_data_by_cond[[cond]] <- de_obj[[cond]]
        }
      }
    }
  }
}

## Helper: Convert gene symbols to Entrez IDs ----------------------------------
symbol_to_entrez <- function(symbols) {
  unique_symbols <- unique(symbols)
  if (length(unique_symbols) == 0) return(character(0))
  entrez <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = unique_symbols,
                                  keytype = "SYMBOL", column = "ENTREZID",
                                  multiVals = "first")
  entrez <- entrez[!is.na(entrez)]
  return(entrez)
}

## Helper: Run GO enrichment ----------------------------------------------------
run_go_enrichment <- function(gene_symbols, cond_name, category_name) {
  if (length(gene_symbols) == 0) return(NULL)
  
  entrez <- symbol_to_entrez(gene_symbols)
  if (length(entrez) == 0) return(NULL)
  
  res <- tryCatch({
    clusterProfiler::enrichGO(
      gene = entrez,
      OrgDb = org.Hs.eg.db,
      ont = if (!is.null(cfg$go$ontology)) cfg$go$ontology else "ALL",
      keyType = "ENTREZID",
      pAdjustMethod = "BH",
      pvalueCutoff = 0.05,
      qvalueCutoff = 0.2
    )
  }, error = function(e) {
    warning(sprintf("enrichGO failed for %s %s: %s", cond_name, category_name, e$message))
    NULL
  })
  
  if (!is.null(res) && nrow(res) > 0) {
    res <- clusterProfiler::simplify(res, cutoff = if (!is.null(cfg$go$simplify_cutoff)) cfg$go$simplify_cutoff else 0.7)
    res <- res[res$Count >= (if (!is.null(cfg$go$count_min)) cfg$go$count_min else 5) & 
               res$Count <= (if (!is.null(cfg$go$count_max)) cfg$go$count_max else 500), ]
  }
  return(res)
}

## Process each condition -------------------------------------------------------
for (cond in names(intersection_results)) {
  res <- intersection_results[[cond]]
  
  # Build detailed data for all RBP genes
  detailed_data <- list()
  
  for (gene in unique(c(res$rbp_as_genes, res$rbp_de_genes, res$rbp_as_de_genes))) {
    row_data <- list(
      Gene = gene,
      Condition = cond,
      In_AS = gene %in% res$rbp_as_genes,
      In_DE = gene %in% res$rbp_de_genes,
      In_AS_DE = gene %in% res$rbp_as_de_genes
    )
    
    # Get dPSI from AS data
    df_as <- filtered_tables[[cond]]
    gene_col <- intersect(c("GeneName", "GENEID", "GENE"), names(df_as))
    dpsi_col <- intersect(c("E.dPsi.", "E[dPsi]", "dPsi", "DeltaPSI"), names(df_as))
    
    if (length(gene_col) > 0 && length(dpsi_col) > 0) {
      gene_idx <- which(df_as[[gene_col[1]]] == gene)
      if (length(gene_idx) > 0) {
        dpsi_vals <- df_as[[dpsi_col[1]]][gene_idx]
        dpsi_vals <- dpsi_vals[!is.na(dpsi_vals)]
        if (length(dpsi_vals) > 0) {
          row_data$dPSI <- mean(dpsi_vals)
          row_data$AS_direction <- ifelse(mean(dpsi_vals) > 0, "Up", ifelse(mean(dpsi_vals) < 0, "Down", "None"))
        } else {
          row_data$dPSI <- 0
          row_data$AS_direction <- "None"
        }
      } else {
        row_data$dPSI <- 0
        row_data$AS_direction <- "None"
      }
    } else {
      row_data$dPSI <- 0
      row_data$AS_direction <- "None"
    }
    
    # Get log2FoldChange from DE data
    de_df <- NULL
    if (cond %in% names(de_data_by_cond)) {
      de_df <- de_data_by_cond[[cond]]
    } else if ("all" %in% names(de_data_by_cond)) {
      de_df <- de_data_by_cond[["all"]]
    }
    
    if (!is.null(de_df)) {
      lfc_col <- intersect(c("log2FoldChange", "logFC"), names(de_df))
      gene_col_de <- intersect(c("symbol", "SYMBOL", "gene", "Gene", "gene_name"), names(de_df))
      
      if (length(gene_col_de) == 0) {
        gene_idx_de <- which(rownames(de_df) == gene)
      } else {
        gene_idx_de <- which(de_df[[gene_col_de[1]]] == gene)
      }
      
      if (length(gene_idx_de) > 0 && length(lfc_col) > 0) {
        row_data$log2FoldChange <- de_df[[lfc_col[1]]][gene_idx_de[1]]
        row_data$DE_direction <- ifelse(de_df[[lfc_col[1]]][gene_idx_de[1]] > 0, "Up", 
                                        ifelse(de_df[[lfc_col[1]]][gene_idx_de[1]] < 0, "Down", "None"))
      } else {
        row_data$log2FoldChange <- 0
        row_data$DE_direction <- "None"
      }
    } else {
      row_data$log2FoldChange <- 0
      row_data$DE_direction <- "None"
    }
    
    detailed_data[[length(detailed_data) + 1]] <- row_data
  }
  
  detailed_df <- dplyr::bind_rows(detailed_data)
  
  # Create up/down regulation summary table
  summary_table <- data.frame(
    Category = c("RBP∩AS", "RBP∩DE", "RBP∩AS∩DE"),
    AS_Up = c(
      sum(detailed_df$In_AS & !detailed_df$In_AS_DE & detailed_df$AS_direction == "Up", na.rm = TRUE),
      0,
      sum(detailed_df$In_AS_DE & detailed_df$AS_direction == "Up", na.rm = TRUE)
    ),
    AS_Down = c(
      sum(detailed_df$In_AS & !detailed_df$In_AS_DE & detailed_df$AS_direction == "Down", na.rm = TRUE),
      0,
      sum(detailed_df$In_AS_DE & detailed_df$AS_direction == "Down", na.rm = TRUE)
    ),
    DE_Up = c(
      0,
      sum(detailed_df$In_DE & !detailed_df$In_AS_DE & detailed_df$DE_direction == "Up", na.rm = TRUE),
      sum(detailed_df$In_AS_DE & detailed_df$DE_direction == "Up", na.rm = TRUE)
    ),
    DE_Down = c(
      0,
      sum(detailed_df$In_DE & !detailed_df$In_AS_DE & detailed_df$DE_direction == "Down", na.rm = TRUE),
      sum(detailed_df$In_AS_DE & detailed_df$DE_direction == "Down", na.rm = TRUE)
    ),
    stringsAsFactors = FALSE
  )
  
  summary_tsv <- file.path(tables_dir, sprintf("rbp_up_down_summary_%s.tsv", cond))
  readr::write_tsv(summary_table, summary_tsv)
  
  # Create detailed gene lists
  gene_lists <- list()
  
  # RBP∩AS genes
  rbp_as_genes <- detailed_df$Gene[detailed_df$In_AS & !detailed_df$In_AS_DE]
  if (length(rbp_as_genes) > 0) {
    gene_lists[["RBP_AS_only"]] <- detailed_df[detailed_df$Gene %in% rbp_as_genes, 
                                                c("Gene", "dPSI", "AS_direction", "log2FoldChange", "DE_direction")]
  }
  
  # RBP∩DE genes
  rbp_de_genes <- detailed_df$Gene[detailed_df$In_DE & !detailed_df$In_AS_DE]
  if (length(rbp_de_genes) > 0) {
    gene_lists[["RBP_DE_only"]] <- detailed_df[detailed_df$Gene %in% rbp_de_genes,
                                                c("Gene", "dPSI", "AS_direction", "log2FoldChange", "DE_direction")]
  }
  
  # RBP∩AS∩DE genes
  rbp_as_de_genes <- detailed_df$Gene[detailed_df$In_AS_DE]
  if (length(rbp_as_de_genes) > 0) {
    gene_lists[["RBP_AS_DE"]] <- detailed_df[detailed_df$Gene %in% rbp_as_de_genes,
                                             c("Gene", "dPSI", "AS_direction", "log2FoldChange", "DE_direction")]
  }
  
  # Save gene lists
  for (list_name in names(gene_lists)) {
    list_tsv <- file.path(tables_dir, sprintf("rbp_genes_%s_%s.tsv", list_name, cond))
    readr::write_tsv(gene_lists[[list_name]], list_tsv)
  }
  
  # Create heatmap showing up/down regulation
  heatmap_df <- detailed_df[, c("Gene", "dPSI", "log2FoldChange", "AS_direction", "DE_direction")]
  heatmap_df$AS_binary <- ifelse(heatmap_df$AS_direction == "Up", 1, 
                                 ifelse(heatmap_df$AS_direction == "Down", -1, 0))
  heatmap_df$DE_binary <- ifelse(heatmap_df$DE_direction == "Up", 1,
                                 ifelse(heatmap_df$DE_direction == "Down", -1, 0))
  
  # Limit to top genes if too many
  if (nrow(heatmap_df) > 150) {
    heatmap_df$max_abs <- pmax(abs(heatmap_df$dPSI), abs(heatmap_df$log2FoldChange))
    heatmap_df <- heatmap_df[order(heatmap_df$max_abs, decreasing = TRUE), ]
    heatmap_df <- head(heatmap_df, 150)
    heatmap_df$max_abs <- NULL
  }
  
  # Prepare matrix for heatmap
  heatmap_matrix <- as.matrix(heatmap_df[, c("dPSI", "log2FoldChange")])
  rownames(heatmap_matrix) <- heatmap_df$Gene
  colnames(heatmap_matrix) <- c("ΔPSI", "log2FC")
  
  # Filter out rows with all NA values or insufficient data for clustering
  rows_to_keep <- apply(heatmap_matrix, 1, function(x) {
    non_na_count <- sum(!is.na(x) & is.finite(x))
    non_na_count >= 2  # Need at least 2 non-NA values for distance calculation
  })
  
  if (sum(rows_to_keep) == 0) {
    message(sprintf("All rows filtered out for direction heatmap %s; skipping", cond))
  } else {
    heatmap_matrix <- heatmap_matrix[rows_to_keep, , drop = FALSE]
    heatmap_df <- heatmap_df[rows_to_keep, , drop = FALSE]
  }
  
  # Create direction annotation
  direction_df <- data.frame(
    AS_dir = heatmap_df$AS_direction,
    DE_dir = heatmap_df$DE_direction,
    row.names = heatmap_df$Gene
  )
  
  if (requireNamespace("ComplexHeatmap", quietly = TRUE) && nrow(heatmap_matrix) > 0) {
    # Create annotations
    ha_row <- ComplexHeatmap::rowAnnotation(
      AS = direction_df$AS_dir,
      DE = direction_df$DE_dir,
      col = list(
        AS = c("Up" = "#E31A1C", "Down" = "#1F78B4", "None" = "grey90"),
        DE = c("Up" = "#E31A1C", "Down" = "#1F78B4", "None" = "grey90")
      ),
      annotation_legend_param = list(
        AS = list(title = "AS direction"),
        DE = list(title = "DE direction")
      )
    )
    
    # Create color mapping (yellow-to-blue, colorblind-friendly)
    mat_range <- range(heatmap_matrix, na.rm = TRUE)
    
    # Check if range is valid
    if (!is.finite(mat_range[1]) || !is.finite(mat_range[2])) {
      # If range is invalid, use a default range
      mat_range <- c(-1, 1)
    } else if (mat_range[1] == mat_range[2]) {
      # If all values are the same, create a small range around it
      mat_range <- c(mat_range[1] - 0.1, mat_range[2] + 0.1)
    }
    
    # Ensure 0 is in the range for the three-color scale
    if (mat_range[1] > 0) {
      mat_range[1] <- 0
    } else if (mat_range[2] < 0) {
      mat_range[2] <- 0
    }
    
    col_fun <- circlize::colorRamp2(
      breaks = c(mat_range[1], 0, mat_range[2]),
      colors = c("blue", "white", "yellow")
    )
    
    ht <- ComplexHeatmap::Heatmap(
      heatmap_matrix,
      name = "Value",
      col = col_fun,
      right_annotation = ha_row,
      cluster_rows = nrow(heatmap_matrix) > 1,  # Only cluster if more than 1 row
      cluster_columns = FALSE,
      show_row_names = TRUE,
      row_names_gp = grid::gpar(fontsize = 7),
      column_names_gp = grid::gpar(fontsize = 12),
      heatmap_legend_param = list(title = "Value")
    )
    
    png_path <- file.path(detailed_dir, sprintf("RBP_direction_heatmap_%s.png", cond))
    pdf_path <- file.path(detailed_dir, sprintf("RBP_direction_heatmap_%s.pdf", cond))
    
    png(png_path, width = 10, height = max(8, nrow(heatmap_matrix) * 0.12), units = "in", res = 300)
    ComplexHeatmap::draw(ht)
    dev.off()
    
    pdf(pdf_path, width = 10, height = max(8, nrow(heatmap_matrix) * 0.12))
    ComplexHeatmap::draw(ht)
    dev.off()
    
    message(sprintf("Saved direction heatmap for %s", cond))
  } else {
    # Fallback to ggplot2
    heatmap_long <- tidyr::pivot_longer(
      heatmap_df,
      cols = c(dPSI, log2FoldChange),
      names_to = "Metric",
      values_to = "Value"
    )
    
    heatmap_long$Gene <- factor(heatmap_long$Gene, levels = rev(unique(heatmap_long$Gene)))
    heatmap_long$Metric <- factor(heatmap_long$Metric,
                                   levels = c("dPSI", "log2FoldChange"),
                                   labels = c("ΔPSI", "log2FC"))
    
    p <- ggplot2::ggplot(heatmap_long, ggplot2::aes(x = Metric, y = Gene, fill = Value)) +
      ggplot2::geom_tile(color = "white", linewidth = 0.1) +
      ggplot2::scale_fill_gradient2(
        low = "blue",
        mid = "white",
        high = "yellow",
        midpoint = 0,
        name = "Value"
      ) +
      ggplot2::labs(
        title = sprintf("RBP genes: ΔPSI and log2FC (%s)", cond),
        x = "Metric",
        y = "Gene"
      ) +
      ggplot2::theme_minimal() +
      ggplot2::theme(
        plot.title = ggplot2::element_text(size = 14, face = "bold", hjust = 0.5),
        axis.text.x = ggplot2::element_text(size = 10),
        axis.text.y = ggplot2::element_text(size = 6),
        axis.title = ggplot2::element_text(size = 12),
        legend.position = "right"
      )
    
    png_path <- file.path(detailed_dir, sprintf("RBP_direction_heatmap_%s.png", cond))
    pdf_path <- file.path(detailed_dir, sprintf("RBP_direction_heatmap_%s.pdf", cond))
    
    ggplot2::ggsave(png_path, p, width = 8, height = max(8, nrow(heatmap_df) * 0.1), dpi = 300)
    ggplot2::ggsave(pdf_path, p, width = 8, height = max(8, nrow(heatmap_df) * 0.1))
  }
  
  # Run GO enrichment for each category
  go_results_list <- list()
  
  # GO for RBP∩AS
  if (length(rbp_as_genes) > 0) {
    go_as <- run_go_enrichment(rbp_as_genes, cond, "RBP∩AS")
    if (!is.null(go_as) && nrow(go_as) > 0) {
      go_results_list[["RBP_AS"]] <- go_as
      go_tsv <- file.path(go_dir, sprintf("GO_RBP_AS_%s.tsv", cond))
      readr::write_tsv(as.data.frame(go_as), go_tsv)
      
      # Plot GO results
      go_df <- as.data.frame(go_as)
      go_df <- go_df[order(go_df$p.adjust), ]
      top_n <- min(10, nrow(go_df))
      go_df <- go_df[1:top_n, ]
      go_df$neglog10 <- -log10(pmax(go_df$p.adjust, .Machine$double.xmin))
      go_df$Description <- factor(go_df$Description, levels = rev(go_df$Description))
      
      p <- ggplot2::ggplot(go_df, ggplot2::aes(x = neglog10, y = Description)) +
        ggplot2::geom_col(fill = "#1F78B4") +
        ggplot2::labs(
          title = sprintf("GO enrichment: RBP∩AS (%s)", cond),
          x = expression(-log[10]("adjusted p")),
          y = "GO term"
        ) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
          plot.title = ggplot2::element_text(size = 14, face = "bold", hjust = 0.5),
          axis.text = ggplot2::element_text(size = 10),
          axis.title = ggplot2::element_text(size = 12)
        )
      
      go_path <- file.path(go_dir, sprintf("GO_RBP_AS_%s", cond))
      save_plot_png_pdf(p, go_path, width = 12, height = 6)
    }
  }
  
  # GO for RBP∩DE
  if (length(rbp_de_genes) > 0) {
    go_de <- run_go_enrichment(rbp_de_genes, cond, "RBP∩DE")
    if (!is.null(go_de) && nrow(go_de) > 0) {
      go_results_list[["RBP_DE"]] <- go_de
      go_tsv <- file.path(go_dir, sprintf("GO_RBP_DE_%s.tsv", cond))
      readr::write_tsv(as.data.frame(go_de), go_tsv)
      
      # Plot GO results
      go_df <- as.data.frame(go_de)
      go_df <- go_df[order(go_df$p.adjust), ]
      top_n <- min(10, nrow(go_df))
      go_df <- go_df[1:top_n, ]
      go_df$neglog10 <- -log10(pmax(go_df$p.adjust, .Machine$double.xmin))
      go_df$Description <- factor(go_df$Description, levels = rev(go_df$Description))
      
      p <- ggplot2::ggplot(go_df, ggplot2::aes(x = neglog10, y = Description)) +
        ggplot2::geom_col(fill = "#33A02C") +
        ggplot2::labs(
          title = sprintf("GO enrichment: RBP∩DE (%s)", cond),
          x = expression(-log[10]("adjusted p")),
          y = "GO term"
        ) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
          plot.title = ggplot2::element_text(size = 14, face = "bold", hjust = 0.5),
          axis.text = ggplot2::element_text(size = 10),
          axis.title = ggplot2::element_text(size = 12)
        )
      
      go_path <- file.path(go_dir, sprintf("GO_RBP_DE_%s", cond))
      save_plot_png_pdf(p, go_path, width = 12, height = 6)
    }
  }
  
  # GO for RBP∩AS∩DE
  if (length(rbp_as_de_genes) > 0) {
    go_as_de <- run_go_enrichment(rbp_as_de_genes, cond, "RBP∩AS∩DE")
    if (!is.null(go_as_de) && nrow(go_as_de) > 0) {
      go_results_list[["RBP_AS_DE"]] <- go_as_de
      go_tsv <- file.path(go_dir, sprintf("GO_RBP_AS_DE_%s.tsv", cond))
      readr::write_tsv(as.data.frame(go_as_de), go_tsv)
      
      # Plot GO results
      go_df <- as.data.frame(go_as_de)
      go_df <- go_df[order(go_df$p.adjust), ]
      top_n <- min(10, nrow(go_df))
      go_df <- go_df[1:top_n, ]
      go_df$neglog10 <- -log10(pmax(go_df$p.adjust, .Machine$double.xmin))
      go_df$Description <- factor(go_df$Description, levels = rev(go_df$Description))
      
      p <- ggplot2::ggplot(go_df, ggplot2::aes(x = neglog10, y = Description)) +
        ggplot2::geom_col(fill = "#E31A1C") +
        ggplot2::labs(
          title = sprintf("GO enrichment: RBP∩AS∩DE (%s)", cond),
          x = expression(-log[10]("adjusted p")),
          y = "GO term"
        ) +
        ggplot2::theme_minimal() +
        ggplot2::theme(
          plot.title = ggplot2::element_text(size = 14, face = "bold", hjust = 0.5),
          axis.text = ggplot2::element_text(size = 10),
          axis.title = ggplot2::element_text(size = 12)
        )
      
      go_path <- file.path(go_dir, sprintf("GO_RBP_AS_DE_%s", cond))
      save_plot_png_pdf(p, go_path, width = 12, height = 6)
    }
  }
}

## Create comparison heatmaps across conditions for each category ------------
message("\nCreating comparison heatmaps across conditions...")

comparison_dir <- ensure_dir(detailed_dir, "comparison_heatmaps")
upset_dir <- ensure_dir(detailed_dir, "upset_plots")

# Categories to compare
categories <- c("RBP_DE_only", "RBP_AS_only", "RBP_AS_DE")

for (category in categories) {
  # Collect genes for this category across all conditions
  category_genes_by_cond <- list()
  category_data_list <- list()
  
  for (cond in names(intersection_results)) {
    res <- intersection_results[[cond]]
    
    if (category == "RBP_DE_only") {
      genes <- setdiff(res$rbp_de_genes, res$rbp_as_de_genes)
    } else if (category == "RBP_AS_only") {
      genes <- setdiff(res$rbp_as_genes, res$rbp_as_de_genes)
    } else if (category == "RBP_AS_DE") {
      genes <- res$rbp_as_de_genes
    } else {
      next
    }
    
    if (length(genes) == 0) next
    
    category_genes_by_cond[[cond]] <- genes
    
    # Get data for these genes
    for (gene in genes) {
      row_data <- list(Gene = gene, Condition = cond)
      
      # Get dPSI
      df_as <- filtered_tables[[cond]]
      gene_col <- intersect(c("GeneName", "GENEID", "GENE"), names(df_as))
      dpsi_col <- intersect(c("E.dPsi.", "E[dPsi]", "dPsi", "DeltaPSI"), names(df_as))
      
      if (length(gene_col) > 0 && length(dpsi_col) > 0) {
        gene_idx <- which(df_as[[gene_col[1]]] == gene)
        if (length(gene_idx) > 0) {
          dpsi_vals <- df_as[[dpsi_col[1]]][gene_idx]
          dpsi_vals <- dpsi_vals[!is.na(dpsi_vals)]
          row_data$dPSI <- if (length(dpsi_vals) > 0) mean(dpsi_vals) else 0
        } else {
          row_data$dPSI <- 0
        }
      } else {
        row_data$dPSI <- 0
      }
      
      # Get log2FC
      de_df <- NULL
      if (cond %in% names(de_data_by_cond)) {
        de_df <- de_data_by_cond[[cond]]
      } else if ("all" %in% names(de_data_by_cond)) {
        de_df <- de_data_by_cond[["all"]]
      }
      
      if (!is.null(de_df)) {
        lfc_col <- intersect(c("log2FoldChange", "logFC"), names(de_df))
        gene_col_de <- intersect(c("symbol", "SYMBOL", "gene", "Gene", "gene_name"), names(de_df))
        
        if (length(gene_col_de) == 0) {
          gene_idx_de <- which(rownames(de_df) == gene)
        } else {
          gene_idx_de <- which(de_df[[gene_col_de[1]]] == gene)
        }
        
        if (length(gene_idx_de) > 0 && length(lfc_col) > 0) {
          row_data$log2FC <- de_df[[lfc_col[1]]][gene_idx_de[1]]
        } else {
          row_data$log2FC <- 0
        }
      } else {
        row_data$log2FC <- 0
      }
      
      category_data_list[[length(category_data_list) + 1]] <- row_data
    }
  }
  
  if (length(category_data_list) == 0) {
    message(sprintf("No genes found for category %s; skipping", category))
    next
  }
  
  category_df <- dplyr::bind_rows(category_data_list)
  
  # Get all unique genes across conditions
  all_genes <- unique(category_df$Gene)
  
  # Build matrix: genes x conditions
  if (category == "RBP_DE_only") {
    metric_col <- "log2FC"
    metric_name <- "log2FC"
  } else if (category == "RBP_AS_only") {
    metric_col <- "dPSI"
    metric_name <- "ΔPSI"
  } else {
    # For DE∩AS, show both
    metric_col <- "log2FC"  # Default to log2FC, can create separate plots
    metric_name <- "log2FC"
  }
  
  # Create matrix for heatmap, filling with NA for missing values
  conditions <- names(category_genes_by_cond)
  heatmap_matrix <- matrix(NA_real_, nrow = length(all_genes), ncol = length(conditions))
  rownames(heatmap_matrix) <- all_genes
  colnames(heatmap_matrix) <- conditions
  
  for (cond in conditions) {
    cond_data <- category_df[category_df$Condition == cond, ]
    for (gene in all_genes) {
      gene_data <- cond_data[cond_data$Gene == gene, ]
      if (nrow(gene_data) > 0) {
        heatmap_matrix[gene, cond] <- gene_data[[metric_col]][1]
      }
    }
  }
  
  # Limit to top genes if too many
  if (nrow(heatmap_matrix) > 200) {
    max_abs <- apply(abs(heatmap_matrix), 1, max, na.rm = TRUE)
    top_idx <- order(max_abs, decreasing = TRUE)[1:200]
    heatmap_matrix <- heatmap_matrix[top_idx, , drop = FALSE]
  }
  
  # Filter out rows with all NA values or insufficient data for clustering
  rows_to_keep <- apply(heatmap_matrix, 1, function(x) {
    non_na_count <- sum(!is.na(x) & is.finite(x))
    non_na_count >= 2  # Need at least 2 non-NA values for distance calculation
  })
  
  if (sum(rows_to_keep) == 0) {
    message(sprintf("All rows filtered out for comparison heatmap %s; skipping", category))
    next
  } else {
    heatmap_matrix <- heatmap_matrix[rows_to_keep, , drop = FALSE]
  }
  
  # Create heatmap
  if (requireNamespace("ComplexHeatmap", quietly = TRUE)) {
    # Create color mapping (yellow-to-blue, colorblind-friendly)
    mat_range <- range(heatmap_matrix, na.rm = TRUE)
    
    # Check if range is valid
    if (!is.finite(mat_range[1]) || !is.finite(mat_range[2])) {
      # If range is invalid, use a default range
      mat_range <- c(-1, 1)
    } else if (mat_range[1] == mat_range[2]) {
      # If all values are the same, create a small range around it
      mat_range <- c(mat_range[1] - 0.1, mat_range[2] + 0.1)
    }
    
    # Ensure 0 is in the range for the three-color scale
    if (mat_range[1] > 0) {
      mat_range[1] <- 0
    } else if (mat_range[2] < 0) {
      mat_range[2] <- 0
    }
    
    col_fun <- circlize::colorRamp2(
      breaks = c(mat_range[1], 0, mat_range[2]),
      colors = c("blue", "white", "yellow")
    )
    
    ht <- ComplexHeatmap::Heatmap(
      heatmap_matrix,
      name = metric_name,
      col = col_fun,
      na_col = "lightgrey",
      cluster_rows = nrow(heatmap_matrix) > 1,  # Only cluster if more than 1 row
      cluster_columns = FALSE,
      show_row_names = TRUE,
      row_names_gp = grid::gpar(fontsize = 7),
      column_names_gp = grid::gpar(fontsize = 12),
      heatmap_legend_param = list(title = metric_name)
    )
    
    # Clean category name for filename
    category_clean <- sub("^RBP_", "", category)
    png_path <- file.path(comparison_dir, sprintf("RBP_%s_comparison_heatmap.png", category_clean))
    pdf_path <- file.path(comparison_dir, sprintf("RBP_%s_comparison_heatmap.pdf", category_clean))
    
    png(png_path, width = 8, height = max(8, nrow(heatmap_matrix) * 0.1), units = "in", res = 300)
    ComplexHeatmap::draw(ht)
    dev.off()
    
    pdf(pdf_path, width = 8, height = max(8, nrow(heatmap_matrix) * 0.1))
    ComplexHeatmap::draw(ht)
    dev.off()
    
    message(sprintf("Saved comparison heatmap for %s", category))
  }
  
  # Create UpSet plot for this category
  if (length(category_genes_by_cond) > 1) {
    # Build membership matrix
    membership_mat <- build_event_membership_matrix(category_genes_by_cond)
    
    # Keep only membership columns
    bm <- membership_mat[, -1, drop = FALSE]
    
    # Clean category name for filename
    category_clean <- sub("^RBP_", "", category)
    plot_title <- sprintf("RBP overlaps: %s", category)
    plot_path <- file.path(upset_dir, sprintf("RBP_%s_upset.png", category_clean))
    
    plot_upset_complex(
      bm = bm,
      outfile = plot_path,
      title = plot_title,
      set_colors = cfg$colors
    )
    
    # Also save as PDF
    plot_path_pdf <- sub("\\.png$", ".pdf", plot_path)
    plot_upset_complex(
      bm = bm,
      outfile = plot_path_pdf,
      title = plot_title,
      set_colors = cfg$colors
    )
    
    message(sprintf("Saved UpSet plot for %s", category))
  }
  
  # For DE∩AS category, also create separate heatmaps for dPSI and log2FC
  if (category == "RBP_AS_DE") {
    # dPSI heatmap
    heatmap_matrix_dpsi <- matrix(NA_real_, nrow = length(all_genes), ncol = length(conditions))
    rownames(heatmap_matrix_dpsi) <- all_genes
    colnames(heatmap_matrix_dpsi) <- conditions
    
    for (cond in conditions) {
      cond_data <- category_df[category_df$Condition == cond, ]
      for (gene in all_genes) {
        gene_data <- cond_data[cond_data$Gene == gene, ]
        if (nrow(gene_data) > 0) {
          heatmap_matrix_dpsi[gene, cond] <- gene_data$dPSI[1]
        }
      }
    }
    
    if (nrow(heatmap_matrix_dpsi) > 200) {
      max_abs <- apply(abs(heatmap_matrix_dpsi), 1, max, na.rm = TRUE)
      top_idx <- order(max_abs, decreasing = TRUE)[1:200]
      heatmap_matrix_dpsi <- heatmap_matrix_dpsi[top_idx, , drop = FALSE]
    }
    
    # Filter out rows with all NA values or insufficient data for clustering
    rows_to_keep_dpsi <- apply(heatmap_matrix_dpsi, 1, function(x) {
      non_na_count <- sum(!is.na(x) & is.finite(x))
      non_na_count >= 2  # Need at least 2 non-NA values for distance calculation
    })
    
    if (sum(rows_to_keep_dpsi) == 0) {
      message("All rows filtered out for RBP_AS_DE dPSI heatmap; skipping")
    } else {
      heatmap_matrix_dpsi <- heatmap_matrix_dpsi[rows_to_keep_dpsi, , drop = FALSE]
    }
    
    if (requireNamespace("ComplexHeatmap", quietly = TRUE) && nrow(heatmap_matrix_dpsi) > 0) {
      # Create color mapping (yellow-to-blue, colorblind-friendly)
      dpsi_range <- range(heatmap_matrix_dpsi, na.rm = TRUE)
      
      # Check if range is valid
      if (!is.finite(dpsi_range[1]) || !is.finite(dpsi_range[2])) {
        # If range is invalid, use a default range
        dpsi_range <- c(-1, 1)
      } else if (dpsi_range[1] == dpsi_range[2]) {
        # If all values are the same, create a small range around it
        dpsi_range <- c(dpsi_range[1] - 0.1, dpsi_range[2] + 0.1)
      }
      
      # Ensure 0 is in the range for the three-color scale
      if (dpsi_range[1] > 0) {
        dpsi_range[1] <- 0
      } else if (dpsi_range[2] < 0) {
        dpsi_range[2] <- 0
      }
      
      col_fun_dpsi <- circlize::colorRamp2(
        breaks = c(dpsi_range[1], 0, dpsi_range[2]),
        colors = c("blue", "white", "yellow")
      )
      
      ht_dpsi <- ComplexHeatmap::Heatmap(
        heatmap_matrix_dpsi,
        name = "ΔPSI",
        col = col_fun_dpsi,
        na_col = "lightgrey",
        cluster_rows = nrow(heatmap_matrix_dpsi) > 1,  # Only cluster if more than 1 row
        cluster_columns = FALSE,
        show_row_names = TRUE,
        row_names_gp = grid::gpar(fontsize = 7),
        column_names_gp = grid::gpar(fontsize = 12),
        heatmap_legend_param = list(title = "ΔPSI")
      )
      
      png_path <- file.path(comparison_dir, "RBP_AS_DE_comparison_heatmap_dPSI.png")
      pdf_path <- file.path(comparison_dir, "RBP_AS_DE_comparison_heatmap_dPSI.pdf")
      
      png(png_path, width = 8, height = max(8, nrow(heatmap_matrix_dpsi) * 0.1), units = "in", res = 300)
      ComplexHeatmap::draw(ht_dpsi)
      dev.off()
      
      pdf(pdf_path, width = 8, height = max(8, nrow(heatmap_matrix_dpsi) * 0.1))
      ComplexHeatmap::draw(ht_dpsi)
      dev.off()
    }
    
    # log2FC heatmap
    heatmap_matrix_lfc <- matrix(NA_real_, nrow = length(all_genes), ncol = length(conditions))
    rownames(heatmap_matrix_lfc) <- all_genes
    colnames(heatmap_matrix_lfc) <- conditions
    
    for (cond in conditions) {
      cond_data <- category_df[category_df$Condition == cond, ]
      for (gene in all_genes) {
        gene_data <- cond_data[cond_data$Gene == gene, ]
        if (nrow(gene_data) > 0) {
          heatmap_matrix_lfc[gene, cond] <- gene_data$log2FC[1]
        }
      }
    }
    
    if (nrow(heatmap_matrix_lfc) > 200) {
      max_abs <- apply(abs(heatmap_matrix_lfc), 1, max, na.rm = TRUE)
      top_idx <- order(max_abs, decreasing = TRUE)[1:200]
      heatmap_matrix_lfc <- heatmap_matrix_lfc[top_idx, , drop = FALSE]
    }
    
    # Filter out rows with all NA values or insufficient data for clustering
    rows_to_keep_lfc <- apply(heatmap_matrix_lfc, 1, function(x) {
      non_na_count <- sum(!is.na(x) & is.finite(x))
      non_na_count >= 2  # Need at least 2 non-NA values for distance calculation
    })
    
    if (sum(rows_to_keep_lfc) == 0) {
      message("All rows filtered out for RBP_AS_DE log2FC heatmap; skipping")
    } else {
      heatmap_matrix_lfc <- heatmap_matrix_lfc[rows_to_keep_lfc, , drop = FALSE]
    }
    
    if (requireNamespace("ComplexHeatmap", quietly = TRUE) && nrow(heatmap_matrix_lfc) > 0) {
      # Create color mapping (yellow-to-blue, colorblind-friendly)
      lfc_range <- range(heatmap_matrix_lfc, na.rm = TRUE)
      
      # Check if range is valid
      if (!is.finite(lfc_range[1]) || !is.finite(lfc_range[2])) {
        # If range is invalid, use a default range
        lfc_range <- c(-1, 1)
      } else if (lfc_range[1] == lfc_range[2]) {
        # If all values are the same, create a small range around it
        lfc_range <- c(lfc_range[1] - 0.1, lfc_range[2] + 0.1)
      }
      
      # Ensure 0 is in the range for the three-color scale
      if (lfc_range[1] > 0) {
        lfc_range[1] <- 0
      } else if (lfc_range[2] < 0) {
        lfc_range[2] <- 0
      }
      
      col_fun_lfc <- circlize::colorRamp2(
        breaks = c(lfc_range[1], 0, lfc_range[2]),
        colors = c("blue", "white", "yellow")
      )
      
      ht_lfc <- ComplexHeatmap::Heatmap(
        heatmap_matrix_lfc,
        name = "log2FC",
        col = col_fun_lfc,
        na_col = "lightgrey",
        cluster_rows = nrow(heatmap_matrix_lfc) > 1,  # Only cluster if more than 1 row
        cluster_columns = FALSE,
        show_row_names = TRUE,
        row_names_gp = grid::gpar(fontsize = 7),
        column_names_gp = grid::gpar(fontsize = 12),
        heatmap_legend_param = list(title = "log2FC")
      )
      
      png_path <- file.path(comparison_dir, "RBP_AS_DE_comparison_heatmap_log2FC.png")
      pdf_path <- file.path(comparison_dir, "RBP_AS_DE_comparison_heatmap_log2FC.pdf")
      
      png(png_path, width = 8, height = max(8, nrow(heatmap_matrix_lfc) * 0.1), units = "in", res = 300)
      ComplexHeatmap::draw(ht_lfc)
      dev.off()
      
      pdf(pdf_path, width = 8, height = max(8, nrow(heatmap_matrix_lfc) * 0.1))
      ComplexHeatmap::draw(ht_lfc)
      dev.off()
    }
  }
}

message("Step 10b completed")

