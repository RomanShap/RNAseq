# 04b_psi_analysis.R
#
# Step 04b: Additional PSI-based analysis and visualizations
#
# This script performs comprehensive analysis of PSI values and ΔPSI:
# - PSI heatmaps for top variable events per event type
# - Sample correlation analysis based on PSI values
# - ΔPSI comparison scatter plots between conditions
# - Top events summary tables and plots
# - Event-gene relationship analysis
# - Condition-specific vs shared events analysis
# - PSI distribution plots by condition

message("Step 04b: PSI-based analysis and visualizations")

## Check prerequisites ---------------------------------------------------------
if (!exists("PSI_MATRIX", envir = .GlobalEnv)) {
  psi_rds_path <- file.path(PROJECT_ROOT, "output", "01_filter", "filtered_psi_matrix.rds")
  if (!file.exists(psi_rds_path)) {
    stop("PSI_MATRIX not found in .GlobalEnv and RDS is missing: ", psi_rds_path)
  }
  psi_mat <- readRDS(psi_rds_path)
  assign("PSI_MATRIX", psi_mat, envir = .GlobalEnv)
} else {
  psi_mat <- get("PSI_MATRIX", envir = .GlobalEnv)
}

if (!exists("FILTERED_EVENTS", envir = .GlobalEnv)) {
  stop("FILTERED_EVENTS object is missing; please run step 01 first")
}
filtered_tables <- get("FILTERED_EVENTS", envir = .GlobalEnv)

psi_mat <- as.matrix(psi_mat)
storage.mode(psi_mat) <- "double"

## Create output directory -----------------------------------------------------
step_output <- ensure_dir(PROJECT_ROOT, "output", "04b_psi_analysis")

## Build sample_info from cfg$sets --------------------------------------------
if (is.null(cfg$sets) || !is.list(cfg$sets) || !length(cfg$sets)) {
  stop("cfg$sets must be a non-empty list: condition -> vector of sample IDs.")
}

sample_info <- do.call(
  rbind,
  lapply(names(cfg$sets), function(cond) {
    sids <- cfg$sets[[cond]]
    if (is.null(sids) || !length(sids)) return(NULL)
    data.frame(
      sample    = as.character(sids),
      condition = as.character(cond),
      stringsAsFactors = FALSE
    )
  })
)

sample_info$replicate <- sub(".*[_-](\\d+)$", "\\1", sample_info$sample)
no_match <- sample_info$replicate == sample_info$sample
if (any(no_match)) {
  sample_info$replicate[no_match] <- ave(
    sample_info$sample[no_match],
    sample_info$condition[no_match],
    FUN = function(x) as.character(seq_along(x))
  )
}
rownames(sample_info) <- sample_info$sample

# Keep only samples present in PSI matrix
common_samples <- intersect(colnames(psi_mat), rownames(sample_info))
if (!length(common_samples)) {
  stop("No overlap between PSI matrix columns and samples defined in cfg$sets.")
}

ordered_samples <- unlist(cfg$sets, use.names = FALSE)
ordered_samples <- ordered_samples[ordered_samples %in% common_samples]
psi_mat <- psi_mat[, ordered_samples, drop = FALSE]
sample_info <- sample_info[ordered_samples, , drop = FALSE]

## Event types and helper functions --------------------------------------------
event_types <- c("EX", "INT", "ALTA", "ALTD")

# Helper: Extract event type from VAST event ID
get_event_type <- function(event_ids) {
  etype <- rep("OTHER", length(event_ids))
  for (et in event_types) {
    idx <- grepl(paste0("^Hsa", et), event_ids)
    etype[idx] <- et
  }
  etype
}

# Helper: Get top variable events (by variance across samples)
get_top_variable_events <- function(mat, n = 100) {
  if (nrow(mat) == 0) return(integer(0))
  rv <- apply(mat, 1, function(x) {
    x_finite <- x[is.finite(x)]
    if (length(x_finite) < 2) return(0)
    stats::var(x_finite)
  })
  top_n <- min(n, length(rv))
  order(rv, decreasing = TRUE)[seq_len(top_n)]
}

## 1. PSI Heatmaps for Top Variable Events -------------------------------------
message("1. Creating PSI heatmaps for top variable events...")

for (etype in event_types) {
  idx <- grepl(paste0("^Hsa", etype), rownames(psi_mat))
  mat_subset <- psi_mat[idx, , drop = FALSE]
  
  if (nrow(mat_subset) < 2) {
    message(sprintf("  Skipping %s: too few events (%d)", etype, nrow(mat_subset)))
    next
  }
  
  # Remove events with all NA or infinite values
  keep_rows <- rowSums(is.finite(mat_subset)) >= 2
  mat_subset <- mat_subset[keep_rows, , drop = FALSE]
  
  if (nrow(mat_subset) < 2) {
    message(sprintf("  Skipping %s: too few valid events", etype))
    next
  }
  
  # Get top 100 most variable events
  top_idx <- get_top_variable_events(mat_subset, n = 100)
  if (length(top_idx) == 0) next
  
  mat_top <- mat_subset[top_idx, , drop = FALSE]
  
  # Prepare annotation
  ha <- ComplexHeatmap::HeatmapAnnotation(
    Condition = sample_info$condition,
    col = list(Condition = unlist(cfg$colors))
  )
  
  # Create heatmap
  ht <- ComplexHeatmap::Heatmap(
    mat_top,
    name = "PSI",
    top_annotation = ha,
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    show_row_names = FALSE,
    show_column_names = TRUE,
    column_names_gp = grid::gpar(fontsize = 8),
    col = circlize::colorRamp2(c(0, 50, 100), c("blue", "white", "red")),
    na_col = "grey90",
    column_title = sprintf("Top variable PSI values (%s, n=%d)", etype, nrow(mat_top))
  )
  
  png_path <- file.path(step_output, sprintf("PSI_heatmap_top100_%s.png", etype))
  png(png_path, width = 2000, height = 1600, res = 200)
  ComplexHeatmap::draw(ht)
  dev.off()
  
  message(sprintf("  Saved: %s", basename(png_path)))
}

## 2. Sample Correlation Analysis ----------------------------------------------
message("2. Computing sample correlation analysis...")

cor_results <- list()

for (etype in event_types) {
  idx <- grepl(paste0("^Hsa", etype), rownames(psi_mat))
  mat_subset <- psi_mat[idx, , drop = FALSE]
  
  # Remove events with insufficient data
  keep_rows <- rowSums(is.finite(mat_subset)) >= ncol(mat_subset) * 0.5
  mat_subset <- mat_subset[keep_rows, , drop = FALSE]
  
  if (nrow(mat_subset) < 2) {
    message(sprintf("  Skipping %s: too few valid events", etype))
    next
  }
  
  # Compute correlation matrix
  cor_mat <- stats::cor(mat_subset, use = "pairwise.complete.obs", method = "pearson")
  cor_results[[etype]] <- cor_mat
  
  # Create heatmap
  ha <- ComplexHeatmap::HeatmapAnnotation(
    Condition = sample_info$condition,
    col = list(Condition = unlist(cfg$colors))
  )
  
  ht <- ComplexHeatmap::Heatmap(
    cor_mat,
    name = "Correlation",
    top_annotation = ha,
    left_annotation = ha,
    cluster_rows = TRUE,
    cluster_columns = TRUE,
    show_row_names = TRUE,
    show_column_names = TRUE,
    col = circlize::colorRamp2(c(0, 0.5, 1), c("blue", "white", "red")),
    column_title = sprintf("Sample correlation based on PSI (%s)", etype)
  )
  
  png_path <- file.path(step_output, sprintf("Sample_correlation_%s.png", etype))
  png(png_path, width = 1600, height = 1400, res = 200)
  ComplexHeatmap::draw(ht)
  dev.off()
  
  message(sprintf("  Saved: %s", basename(png_path)))
}

saveRDS(cor_results, file.path(step_output, "sample_correlation_matrices.rds"))

## 3. ΔPSI Comparison Scatter Plots --------------------------------------------
message("3. Creating ΔPSI comparison scatter plots...")

conditions <- names(filtered_tables)
if (length(conditions) >= 2) {
  # Get all pairwise comparisons
  for (i in seq_len(length(conditions) - 1)) {
    for (j in (i + 1):length(conditions)) {
      cond1 <- conditions[i]
      cond2 <- conditions[j]
      
      df1 <- filtered_tables[[cond1]]
      df2 <- filtered_tables[[cond2]]
      
      if (is.null(df1) || nrow(df1) == 0 || is.null(df2) || nrow(df2) == 0) next
      
      # Find dPSI columns
      dpsi_col <- intersect(c("E[dPsi]", "E.dPsi.", "E.dPsi", "dPsi"), names(df1))
      if (!length(dpsi_col)) next
      dpsi_col <- dpsi_col[1]
      
      # Merge on EVENT
      merged <- merge(
        df1[, c("EVENT", dpsi_col), drop = FALSE],
        df2[, c("EVENT", dpsi_col), drop = FALSE],
        by = "EVENT",
        suffixes = c("_1", "_2"),
        all = FALSE
      )
      
      if (nrow(merged) == 0) next
      
      # Convert to numeric
      merged[[paste0(dpsi_col, "_1")]] <- as.numeric(merged[[paste0(dpsi_col, "_1")]])
      merged[[paste0(dpsi_col, "_2")]] <- as.numeric(merged[[paste0(dpsi_col, "_2")]])
      
      # Remove NA
      merged <- merged[complete.cases(merged), ]
      
      if (nrow(merged) < 10) next
      
      # Create scatter plot
      p <- ggplot2::ggplot(merged, ggplot2::aes_string(x = paste0(dpsi_col, "_1"), y = paste0(dpsi_col, "_2"))) +
        ggplot2::geom_point(alpha = 0.5, size = 1) +
        ggplot2::geom_abline(slope = 1, intercept = 0, linetype = "dashed", color = "red") +
        ggplot2::geom_hline(yintercept = 0, linetype = "dotted") +
        ggplot2::geom_vline(xintercept = 0, linetype = "dotted") +
        ggplot2::labs(
          title = sprintf("ΔPSI comparison: %s vs %s", cond1, cond2),
          x = sprintf("%s ΔPSI", cond1),
          y = sprintf("%s ΔPSI", cond2)
        ) +
        ggplot2::theme_minimal() +
        ggplot2::coord_fixed()
      
      png_path <- file.path(step_output, sprintf("dPSI_scatter_%s_vs_%s.png", cond1, cond2))
      ggplot2::ggsave(png_path, p, width = 8, height = 8, dpi = 300)
      message(sprintf("  Saved: %s", basename(png_path)))
    }
  }
}

## 4. Top Events Summary Tables and Plots --------------------------------------
message("4. Creating top events summary...")

top_events_dir <- ensure_dir(step_output, "top_events")

for (cond in conditions) {
  df <- filtered_tables[[cond]]
  if (is.null(df) || nrow(df) == 0) next
  
  # Find dPSI column
  dpsi_col <- intersect(c("E[dPsi]", "E.dPsi.", "E.dPsi", "dPsi"), names(df))
  if (!length(dpsi_col)) next
  dpsi_col <- dpsi_col[1]
  
  df$abs_dpsi <- abs(as.numeric(df[[dpsi_col]]))
  df$abs_dpsi[!is.finite(df$abs_dpsi)] <- NA
  
  # Get top 50 events by absolute ΔPSI
  df_sorted <- df[order(df$abs_dpsi, decreasing = TRUE, na.last = TRUE), ]
  top50 <- head(df_sorted, 50)
  
  # Save table
  top50_file <- file.path(top_events_dir, sprintf("top50_events_%s.tsv", cond))
  readr::write_tsv(top50, top50_file)
  
  # Create barplot
  top20 <- head(top50, 20)
  top20$EVENT_short <- substr(top20$EVENT, 1, 30)
  top20$direction <- ifelse(as.numeric(top20[[dpsi_col]]) > 0, "Increased", "Decreased")
  
  p <- ggplot2::ggplot(top20, ggplot2::aes_string(x = "reorder(EVENT_short, abs_dpsi)", y = dpsi_col, fill = "direction")) +
    ggplot2::geom_bar(stat = "identity") +
    ggplot2::coord_flip() +
    ggplot2::labs(
      title = sprintf("Top 20 events by |ΔPSI| (%s)", cond),
      x = "Event",
      y = "ΔPSI",
      fill = "Direction"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::theme(axis.text.y = ggplot2::element_text(size = 8))
  
  png_path <- file.path(top_events_dir, sprintf("top20_events_%s.png", cond))
  ggplot2::ggsave(png_path, p, width = 10, height = 8, dpi = 300)
  
  message(sprintf("  Saved top events for %s", cond))
}

## 5. Event-Gene Relationship Analysis -----------------------------------------
message("5. Analyzing event-gene relationships...")

# Combine all filtered events
all_events_list <- list()
for (cond in conditions) {
  df <- filtered_tables[[cond]]
  if (!is.null(df) && nrow(df) > 0) {
    gene_col <- intersect(c("GeneName", "GENEID", "GENE"), names(df))
    if (length(gene_col)) {
      all_events_list[[cond]] <- df[, c("EVENT", gene_col[1])]
    }
  }
}

if (length(all_events_list) > 0) {
  all_events <- do.call(rbind, all_events_list)
  gene_col <- intersect(c("GeneName", "GENEID", "GENE"), names(all_events))
  
  if (length(gene_col)) {
    # Count events per gene
    events_per_gene <- table(all_events[[gene_col[1]]])
    
    # Summary statistics
    summary_stats <- data.frame(
      Statistic = c("Mean", "Median", "Max", "Genes_with_1_event", "Genes_with_>5_events"),
      Value = c(
        mean(events_per_gene),
        median(events_per_gene),
        max(events_per_gene),
        sum(events_per_gene == 1),
        sum(events_per_gene > 5)
      )
    )
    
    readr::write_tsv(summary_stats, file.path(step_output, "events_per_gene_summary.tsv"))
    
    # Distribution plot
    p <- ggplot2::ggplot(data.frame(Count = as.numeric(events_per_gene)), 
                         ggplot2::aes(x = Count)) +
      ggplot2::geom_histogram(bins = 50, fill = "steelblue", alpha = 0.7) +
      ggplot2::labs(
        title = "Distribution of events per gene",
        x = "Number of events per gene",
        y = "Number of genes"
      ) +
      ggplot2::theme_minimal() +
      ggplot2::scale_x_log10()
    
    png_path <- file.path(step_output, "events_per_gene_distribution.png")
    ggplot2::ggsave(png_path, p, width = 10, height = 6, dpi = 300)
    
    # Top genes with most events
    top_genes <- head(sort(events_per_gene, decreasing = TRUE), 50)
    top_genes_df <- data.frame(
      Gene = names(top_genes),
      Event_Count = as.numeric(top_genes)
    )
    readr::write_tsv(top_genes_df, file.path(step_output, "top50_genes_by_event_count.tsv"))
    
    message("  Saved event-gene relationship analysis")
  }
}

## 6. Condition-Specific vs Shared Events Analysis -----------------------------
message("6. Analyzing condition-specific vs shared events...")

# Use EVENT_MEMBERSHIP if available, otherwise use EVENT_SPLITS
if (exists("EVENT_MEMBERSHIP", envir = .GlobalEnv)) {
  event_membership <- get("EVENT_MEMBERSHIP", envir = .GlobalEnv)
} else if (exists("EVENT_SPLITS", envir = .GlobalEnv)) {
  # Build membership from EVENT_SPLITS
  event_splits <- get("EVENT_SPLITS", envir = .GlobalEnv)
  event_membership <- list()
  for (etype in event_types) {
    event_membership[[etype]] <- list()
    for (dirn in c("all", "pos", "neg")) {
      event_sets <- lapply(conditions, function(cond) {
        if (!is.null(event_splits[[cond]][[etype]][[dirn]])) {
          df <- event_splits[[cond]][[etype]][[dirn]]
          if (!is.null(df) && nrow(df) > 0 && "EVENT" %in% names(df)) {
            return(df$EVENT)
          }
        }
        return(character(0))
      })
      names(event_sets) <- conditions
      event_membership[[etype]][[dirn]] <- event_sets
    }
  }
} else {
  # Fallback: build from filtered tables
  event_membership <- list()
  for (etype in event_types) {
    event_membership[[etype]] <- list()
    for (dirn in c("all", "pos", "neg")) {
      event_sets <- lapply(conditions, function(cond) {
        df <- filtered_tables[[cond]]
        if (is.null(df) || nrow(df) == 0) return(character(0))
        idx <- grepl(paste0("^Hsa", etype), df$EVENT)
        events <- df$EVENT[idx]
        if (dirn == "pos") {
          dpsi_col <- intersect(c("E[dPsi]", "E.dPsi.", "E.dPsi", "dPsi"), names(df))
          if (length(dpsi_col)) {
            dpsi_vals <- as.numeric(df[[dpsi_col[1]]])
            events <- events[dpsi_vals[which(idx)] > 0]
          }
        } else if (dirn == "neg") {
          dpsi_col <- intersect(c("E[dPsi]", "E.dPsi.", "E.dPsi", "dPsi"), names(df))
          if (length(dpsi_col)) {
            dpsi_vals <- as.numeric(df[[dpsi_col[1]]])
            events <- events[dpsi_vals[which(idx)] < 0]
          }
        }
        events
      })
      names(event_sets) <- conditions
      event_membership[[etype]][[dirn]] <- event_sets
    }
  }
}

shared_analysis <- list()

for (etype in names(event_membership)) {
  shared_analysis[[etype]] <- list()
  for (dirn in names(event_membership[[etype]])) {
    event_sets <- event_membership[[etype]][[dirn]]
    
    # Count unique vs shared
    all_events <- unique(unlist(event_sets))
    n_total <- length(all_events)
    
    # Count events present in 1, 2, 3, or all conditions
    membership_counts <- vapply(all_events, function(ev) {
      sum(vapply(event_sets, function(s) ev %in% s, logical(1)))
    }, integer(1))
    
    summary_df <- data.frame(
      N_conditions = 1:length(conditions),
      Event_count = as.numeric(table(factor(membership_counts, levels = 1:length(conditions)))),
      Percentage = 100 * as.numeric(table(factor(membership_counts, levels = 1:length(conditions)))) / n_total
    )
    
    shared_analysis[[etype]][[dirn]] <- summary_df
    
    # Create barplot
    p <- ggplot2::ggplot(summary_df, ggplot2::aes(x = factor(N_conditions), y = Event_count)) +
      ggplot2::geom_bar(stat = "identity", fill = "steelblue", alpha = 0.7) +
      ggplot2::labs(
        title = sprintf("Event sharing across conditions (%s, %s)", etype, dirn),
        x = "Number of conditions",
        y = "Number of events"
      ) +
      ggplot2::theme_minimal()
    
    png_path <- file.path(step_output, sprintf("event_sharing_%s_%s.png", etype, dirn))
    ggplot2::ggsave(png_path, p, width = 8, height = 6, dpi = 300)
    
    # Save table
    table_path <- file.path(step_output, sprintf("event_sharing_summary_%s_%s.tsv", etype, dirn))
    readr::write_tsv(summary_df, table_path)
  }
}

saveRDS(shared_analysis, file.path(step_output, "event_sharing_analysis.rds"))
message("  Saved condition-specific vs shared events analysis")

## 7. PSI Distribution Plots by Condition --------------------------------------
message("7. Creating PSI distribution plots...")

for (etype in event_types) {
  idx <- grepl(paste0("^Hsa", etype), rownames(psi_mat))
  mat_subset <- psi_mat[idx, , drop = FALSE]
  
  if (nrow(mat_subset) == 0) next
  
  # Reshape for plotting
  psi_long <- data.frame(
    PSI = as.numeric(mat_subset),
    Sample = rep(colnames(mat_subset), each = nrow(mat_subset)),
    Condition = rep(sample_info$condition, each = nrow(mat_subset)),
    stringsAsFactors = FALSE
  )
  psi_long <- psi_long[is.finite(psi_long$PSI), ]
  
  if (nrow(psi_long) == 0) next
  
  # Density plot
  p <- ggplot2::ggplot(psi_long, ggplot2::aes(x = PSI, fill = Condition)) +
    ggplot2::geom_density(alpha = 0.5) +
    ggplot2::labs(
      title = sprintf("PSI distribution by condition (%s)", etype),
      x = "PSI",
      y = "Density",
      fill = "Condition"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::scale_fill_manual(values = unlist(cfg$colors))
  
  png_path <- file.path(step_output, sprintf("PSI_distribution_density_%s.png", etype))
  ggplot2::ggsave(png_path, p, width = 10, height = 6, dpi = 300)
  
  # Violin plot
  p2 <- ggplot2::ggplot(psi_long, ggplot2::aes(x = Condition, y = PSI, fill = Condition)) +
    ggplot2::geom_violin(alpha = 0.7) +
    ggplot2::geom_boxplot(width = 0.1, fill = "white", outlier.size = 0.5) +
    ggplot2::labs(
      title = sprintf("PSI distribution by condition (%s)", etype),
      x = "Condition",
      y = "PSI",
      fill = "Condition"
    ) +
    ggplot2::theme_minimal() +
    ggplot2::scale_fill_manual(values = unlist(cfg$colors)) +
    ggplot2::theme(legend.position = "none")
  
  png_path2 <- file.path(step_output, sprintf("PSI_distribution_violin_%s.png", etype))
  ggplot2::ggsave(png_path2, p2, width = 10, height = 6, dpi = 300)
  
  message(sprintf("  Saved PSI distributions for %s", etype))
}

message("Step 04b completed")

