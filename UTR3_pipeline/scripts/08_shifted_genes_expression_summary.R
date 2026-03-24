## 08_shifted_genes_expression_summary.R
##
## Take genes with statistically significant 3'UTR shift (distal or proximal)
## and check their differential expression.
##
## Outputs:
##   - shifted_and_DE_{EWSR1,FUS,TAF}_{PUD|RUD|DUD}.xlsx: shift+DE genes per condition (includes metric)
##   - shifted_and_DE_combined_{PUD|RUD|DUD}.xlsx: united table, all FET on same sheet (like DE_combined_filtered)
##   - Heatmap: shift type + log2FC (AS_RBPs_dPSI style)
##
## Requires:
##   - SHIFT_SETS, OVERLAP_RESULTS from 3UTR steps 02, 04
##   - DE_results_list.rds from DE pipeline

message("Step 08: Shifted 3'UTR genes - DE overlap and heatmaps")

if (!exists("cfg", envir = .GlobalEnv)) {
  stop("cfg not found in global environment; run the 3'UTR config/initialisation script first.")
}
if (!exists("PROJECT_ROOT", envir = .GlobalEnv)) {
  stop("PROJECT_ROOT not found in global environment; run the 3'UTR config/initialisation script first.")
}
if (!exists("SHIFT_SETS", envir = .GlobalEnv)) {
  stop("SHIFT_SETS not found; run step 02 first.")
}
if (!exists("OVERLAP_RESULTS", envir = .GlobalEnv)) {
  stop("OVERLAP_RESULTS not found; run step 04 first.")
}

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(ComplexHeatmap)
  library(circlize)
  library(openxlsx)
  library(stringr)
})

# Map 3UTR condition names to canonical display names using shared config
mapping <- cfg_shared$conditions$mapping
utr_to_de_cond <- character(0)
if (!is.null(mapping)) {
  for (raw in names(mapping)) {
    canon <- mapping[[raw]]
    if (canon != "WT" && !(raw %in% utr_to_de_cond)) {
      utr_to_de_cond[raw] <- canon
    }
  }
}
de_to_utr_cond <- setNames(names(utr_to_de_cond), utr_to_de_cond)

shift_sets <- get("SHIFT_SETS", envir = .GlobalEnv)
overlap_results <- get("OVERLAP_RESULTS", envir = .GlobalEnv)

cond_order <- cfg$conditions$order
if (is.null(cond_order) || !length(cond_order)) {
  cond_order <- names(cfg$conditions$sets)
}
ref_cond <- cfg$shift$reference_condition
ko_conditions_utr <- setdiff(cond_order, ref_cond)

# DE condition names (used in DE_results_list)
ko_conditions_de <- unname(utr_to_de_cond[ko_conditions_utr])
ko_conditions_de <- ko_conditions_de[!is.na(ko_conditions_de)]

current_metric <- if (exists("CURRENT_METRIC", envir = .GlobalEnv)) {
  get("CURRENT_METRIC", envir = .GlobalEnv)
} else {
  if (!is.null(cfg$shift$usage_metric)) cfg$shift$usage_metric else "RUD"
}

expr_out_dir <- ensure_dir(PROJECT_ROOT, "output", "08_shifted_expression", current_metric)
tables_dir <- ensure_dir(expr_out_dir, "tables")
heatmap_dir <- ensure_dir(expr_out_dir, "heatmaps")

# -------------------------------------------------------------------
# 1. Build shifted gene table (gene_symbol, direction, condition)
# -------------------------------------------------------------------

build_shifted_genes_table <- function() {
  all_rows <- list()
  for (ds_name in names(overlap_results)) {
    ds_overlap <- overlap_results[[ds_name]]
    if (is.null(ds_overlap)) next
    for (dirn in c("Proximal_shift", "Distal_shift")) {
      if (is.null(ds_overlap[[dirn]]$groups)) next
      for (grp_name in names(ds_overlap[[dirn]]$groups)) {
        genes <- unique(na.omit(ds_overlap[[dirn]]$groups[[grp_name]]))
        if (!length(genes)) next
        # Parse which KOs this group belongs to
        parts <- unlist(strsplit(grp_name, "&", fixed = TRUE))
        parts <- intersect(parts, ko_conditions_utr)
        for (cond in parts) {
          for (g in genes) {
            all_rows[[length(all_rows) + 1L]] <- tibble::tibble(
              dataset = ds_name,
              gene_symbol = g,
              direction = dirn,
              condition_utr = cond
            )
          }
        }
      }
    }
  }
  if (!length(all_rows)) return(NULL)
  dplyr::bind_rows(all_rows) %>% dplyr::distinct()
}

shifted_genes <- build_shifted_genes_table()
if (is.null(shifted_genes) || nrow(shifted_genes) == 0) {
  stop("No shifted genes found; check OVERLAP_RESULTS.")
}

all_shifted_genes <- unique(shifted_genes$gene_symbol)
message(sprintf("Found %d genes with statistically significant shift (distal or proximal)", length(all_shifted_genes)))

# -------------------------------------------------------------------
# 2. Load DE results
# -------------------------------------------------------------------

de_rds_path <- "/hdd/home/roman/FETseq/DE_output_cursor/output/02_deseq/DE_results_list.rds"
if (!file.exists(de_rds_path)) {
  stop("DE results RDS not found at: ", de_rds_path)
}

de_list <- readRDS(de_rds_path)
# Remap DE list names to canonical display names (e.g. EWSR1 -> EWS)
if (!is.null(mapping)) {
  names(de_list) <- sapply(names(de_list), function(x) {
    if (x %in% names(mapping)) mapping[[x]] else x
  })
}
de_conds <- intersect(names(de_list), cfg_shared$conditions$order)
if (length(de_conds) == 0) {
  de_conds <- names(de_list)
}
message(sprintf("Loaded DE results for conditions: %s", paste(de_conds, collapse = ", ")))

# padj cutoff for "DE"
padj_cutoff <- 0.05

# -------------------------------------------------------------------
# 3. Build per-condition Excel: only shift AND DE genes (with metric)
# -------------------------------------------------------------------

for (cond in de_conds) {
  de_df <- de_list[[cond]]
  if (!is.data.frame(de_df)) next

  gene_col <- "symbol"
  if (!gene_col %in% colnames(de_df)) {
    gene_col <- intersect(c("gene", "SYMBOL", "gene_name"), colnames(de_df))[1]
  }
  if (is.na(gene_col)) {
    de_df$gene_symbol <- rownames(de_df)
  } else {
    de_df$gene_symbol <- de_df[[gene_col]]
  }

  # Genes with shift in this condition (map DE cond back to UTR cond if needed)
  cond_utr <- de_to_utr_cond[cond]
  if (is.na(cond_utr)) cond_utr <- cond
  shifted_in_cond <- shifted_genes %>%
    dplyr::filter(condition_utr == cond_utr) %>%
    dplyr::pull(gene_symbol) %>%
    unique()

  # DE genes (padj < cutoff)
  de_genes <- de_df %>%
    dplyr::filter(!is.na(padj), padj < padj_cutoff) %>%
    dplyr::pull(gene_symbol) %>%
    unique()

  both <- intersect(shifted_in_cond, de_genes)
  if (length(both) == 0) {
    message(sprintf("  No genes with both shift and DE for %s; skipping Excel", cond))
    next
  }

  out_df <- de_df %>%
    dplyr::filter(gene_symbol %in% both) %>%
    dplyr::left_join(
      shifted_genes %>%
        dplyr::filter(condition_utr == cond_utr, gene_symbol %in% both) %>%
        dplyr::select(gene_symbol, direction) %>%
        dplyr::distinct(),
      by = "gene_symbol"
    ) %>%
    dplyr::mutate(metric = current_metric) %>%
    dplyr::select(gene_symbol, metric, direction, log2FoldChange, padj, baseMean, lfcSE, pvalue) %>%
    dplyr::arrange(direction, padj)

  fname <- file.path(tables_dir, sprintf("shifted_and_DE_%s_%s.xlsx", cond, current_metric))
  openxlsx::write.xlsx(out_df, fname, rowNames = FALSE)
  message(sprintf("Written: %s (%d genes with shift + DE)", basename(fname), nrow(out_df)))
}

# -------------------------------------------------------------------
# 4. United combined table: all FET conditions on same sheet (like DE_combined_filtered)
# -------------------------------------------------------------------

# Build wide table: gene_symbol, metric, then per condition: direction, log2FC, padj
shift_de_pieces <- list()
for (cond in de_conds) {
  de_df <- de_list[[cond]]
  if (!is.data.frame(de_df)) next
  gene_col <- intersect(c("symbol", "gene_symbol", "gene"), colnames(de_df))[1]
  if (is.na(gene_col)) de_df$gene_symbol <- rownames(de_df)
  else de_df$gene_symbol <- as.character(de_df[[gene_col]])
  cond_utr <- de_to_utr_cond[cond]
  if (is.na(cond_utr)) cond_utr <- cond
  shifted_in_cond <- shifted_genes %>%
    dplyr::filter(condition_utr == cond_utr) %>%
    dplyr::select(gene_symbol, direction) %>%
    dplyr::distinct()
  de_sig <- de_df %>%
    dplyr::filter(!is.na(padj), padj < padj_cutoff)
  both <- de_sig %>%
    dplyr::inner_join(shifted_in_cond, by = "gene_symbol") %>%
    dplyr::transmute(
      gene_symbol,
      !!paste0("direction_", cond) := direction,
      !!paste0("log2FC_", cond) := log2FoldChange,
      !!paste0("padj_", cond) := padj
    )
  shift_de_pieces[[cond]] <- both
}

# Full join on gene_symbol (like DE_combined_filtered layout)
if (length(shift_de_pieces) == 0) {
  combined_wide <- tibble::tibble(gene_symbol = character(), metric = character())
} else {
  combined_wide <- shift_de_pieces[[1]]
  for (i in seq_along(shift_de_pieces)[-1]) {
    combined_wide <- combined_wide %>%
      dplyr::full_join(shift_de_pieces[[i]], by = "gene_symbol")
  }
}

combined_wide <- combined_wide %>%
  dplyr::mutate(metric = current_metric) %>%
  dplyr::relocate(gene_symbol, metric, .before = 1) %>%
  dplyr::arrange(gene_symbol)

fname_combined <- file.path(tables_dir, sprintf("shifted_and_DE_combined_%s.xlsx", current_metric))
openxlsx::write.xlsx(combined_wide, fname_combined, rowNames = FALSE)
message(sprintf("Written: %s (%d genes)", basename(fname_combined), nrow(combined_wide)))

# -------------------------------------------------------------------
# 5. Heatmap: shift type + log2FC (AS_RBPs_dPSI style)
# -------------------------------------------------------------------

# Collect genes that have shift in at least one condition and DE data
# Build matrix: genes x conditions with log2FC
# Row annotation: shift type (Proximal_shift, Distal_shift, Both)

shift_type_per_gene <- shifted_genes %>%
  dplyr::group_by(gene_symbol) %>%
  dplyr::summarise(
    directions = paste(sort(unique(direction)), collapse = "+"),
    .groups = "drop"
  ) %>%
  dplyr::mutate(
    shift_type = dplyr::case_when(
      directions == "Distal_shift" ~ "Distal",
      directions == "Proximal_shift" ~ "Proximal",
      TRUE ~ "Both"
    )
  )

# For each condition, get genes that have shift in that condition
# Build wide table: gene x (cond1_lfc, cond2_lfc, ...) - only fill where gene has shift
genes_with_shift_by_cond <- shifted_genes %>%
  dplyr::mutate(condition_de = dplyr::recode(condition_utr, !!!utr_to_de_cond)) %>%
  dplyr::filter(condition_de %in% de_conds) %>%
  dplyr::select(gene_symbol, condition_de) %>%
  dplyr::distinct()

# All genes to show (have shift in at least one condition)
genes_for_heatmap <- unique(genes_with_shift_by_cond$gene_symbol)

if (length(genes_for_heatmap) == 0) {
  message("No genes for heatmap; skipping.")
} else {
  # Build log2FC matrix
  mat <- matrix(NA_real_, nrow = length(genes_for_heatmap), ncol = length(de_conds))
  rownames(mat) <- genes_for_heatmap
  colnames(mat) <- de_conds

  for (g in genes_for_heatmap) {
    for (cond in de_conds) {
      # Only fill if gene has shift in this condition
      has_shift <- any(genes_with_shift_by_cond$gene_symbol == g & genes_with_shift_by_cond$condition_de == cond)
      if (!has_shift) next
      de_df <- de_list[[cond]]
      gcol <- intersect(c("symbol", "gene_symbol", "gene", "gene_name"), colnames(de_df))[1]
      idx <- if (!is.na(gcol)) which(de_df[[gcol]] == g)[1] else NA
      if (!is.na(idx)) {
        mat[g, cond] <- de_df$log2FoldChange[idx]
      }
    }
  }

  # Filter: keep rows with at least 1 non-NA
  rows_ok <- rowSums(!is.na(mat) & is.finite(mat)) >= 1
  mat <- mat[rows_ok, , drop = FALSE]

  if (nrow(mat) > 0) {
    mat[is.infinite(mat)] <- NA_real_
    mat[is.nan(mat)] <- NA_real_

    # Shift type annotation (match row order)
    shift_anno <- shift_type_per_gene %>%
      dplyr::filter(gene_symbol %in% rownames(mat)) %>%
      dplyr::slice(match(rownames(mat), gene_symbol))
    shift_type_colors <- c(
      Proximal = "#F8766D",
      Distal   = "#00BFC4",
      Both     = "#7CAE00"
    )

    mat_range <- range(mat, na.rm = TRUE)
    if (!is.finite(mat_range[1]) || !is.finite(mat_range[2]) || mat_range[1] == mat_range[2]) {
      mat_range <- c(-1, 1)
    } else {
      mat_range <- c(mat_range[1] - 0.05 * diff(mat_range), mat_range[2] + 0.05 * diff(mat_range))
    }

    col_fun <- circlize::colorRamp2(
      breaks = c(mat_range[1], 0, mat_range[2]),
      colors = c("#1E88E5", "white", "#FFC107")
    )

    ## Build named character vector of condition colors from shared config
    ha_colors <- unlist(cfg_shared$colors[de_conds])
    names(ha_colors) <- de_conds

    ha_col <- ComplexHeatmap::HeatmapAnnotation(
      Condition = de_conds,
      col = list(Condition = ha_colors),
      annotation_legend_param = list(title = "Condition")
    )

    row_anno <- NULL
    shift_vec <- shift_type_per_gene$shift_type[match(rownames(mat), shift_type_per_gene$gene_symbol)]
    if (!all(is.na(shift_vec))) {
      shift_vec[is.na(shift_vec)] <- "Unknown"
      shift_type_colors["Unknown"] <- "grey70"
      row_anno <- ComplexHeatmap::rowAnnotation(
        Shift_type = shift_vec,
        col = list(Shift_type = shift_type_colors),
        annotation_legend_param = list(Shift_type = list(title = "Shift type"))
      )
    }

    # Sparse matrix (many NAs) can cause hclust NA/NaN/Inf errors; disable row clustering
    ht <- ComplexHeatmap::Heatmap(
      mat,
      name = "log2FC",
      col = col_fun,
      na_col = "#D3D3D3",
      top_annotation = ha_col,
      right_annotation = row_anno,
      cluster_rows = FALSE,
      cluster_columns = FALSE,
      show_row_names = TRUE,
      row_names_gp = grid::gpar(fontsize = 8),
      column_names_gp = grid::gpar(fontsize = 10),
      heatmap_legend_param = list(title = "log2FC")
    )

    pdf_path <- file.path(heatmap_dir, sprintf("shifted_genes_log2FC_all_%s.pdf", current_metric))
    png_path <- file.path(heatmap_dir, sprintf("shifted_genes_log2FC_all_%s.png", current_metric))

    pdf(pdf_path, width = 10, height = max(6, nrow(mat) * 0.15))
    ComplexHeatmap::draw(ht)
    dev.off()

    h_png <- min(max(1200, nrow(mat) * 30), 32767)
    png(png_path, width = 2000, height = h_png, res = 300, type = "cairo")
    ComplexHeatmap::draw(ht)
    dev.off()

    message(sprintf("Saved heatmap: %s (%d genes)", basename(pdf_path), nrow(mat)))

    # Save table
    tbl <- as.data.frame(mat)
    tbl$gene_symbol <- rownames(mat)
    tbl <- tbl %>%
      dplyr::left_join(shift_type_per_gene %>% dplyr::select(gene_symbol, shift_type), by = "gene_symbol") %>%
      dplyr::mutate(metric = current_metric) %>%
      dplyr::relocate(gene_symbol, metric, shift_type)
    readr::write_tsv(tbl, file.path(tables_dir, sprintf("shifted_genes_log2FC_heatmap_%s.tsv", current_metric)))
    openxlsx::write.xlsx(tbl, file.path(tables_dir, sprintf("shifted_genes_log2FC_heatmap_%s.xlsx", current_metric)), rowNames = FALSE)
  }
}

message("Step 08 completed.")
