## scripts/02.2b_rbp_heatmap.R
## RBP-only DE heatmaps: log2FC and 3-color (yellow = up, blue = down, grey = none).

if (!exists("DE_RESULTS")) stop("'DE_RESULTS' not found.")
if (!exists("DE_LFC"))     stop("'DE_LFC' not found.")
if (!exists("DE_PADJ"))   stop("'DE_PADJ' not found.")
if (!exists("COLOR_KO"))  stop("'COLOR_KO' not found.")
if (!exists("output_dir")) stop("'output_dir' not found.")

rbp_file <- if (exists("cfg_shared", envir = .GlobalEnv) && !is.null(get("cfg_shared", envir = .GlobalEnv)$rbp_file)) {
  get("cfg_shared", envir = .GlobalEnv)$rbp_file
} else {
  "/hdd/home/roman/FETseq/Resourses/RNA_binding_proteins.csv"
}

if (!file.exists(rbp_file)) {
  message("RBP file not found: ", rbp_file, " — skipping RBP heatmaps.")
  quit(save = "no", status = 0)
}

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
})

rbp_df <- readr::read_csv(rbp_file, show_col_types = FALSE)
rbp_genes <- unique(rbp_df[[1L]])
rbp_genes <- rbp_genes[!is.na(rbp_genes) & nzchar(rbp_genes)]
if (length(rbp_genes) == 0L) {
  message("No RBP genes in ", rbp_file, " — skipping RBP heatmaps.")
  quit(save = "no", status = 0)
}

out_dir_hm <- ensure_dir(output_dir, "02.2_heatmap")
THRESH_LFC <- DE_LFC
ROW_CLUSTER_CUTOFF <- 800L

conds <- names(DE_RESULTS)
if (length(conds) < 1L) stop("DE_RESULTS has no contrasts.")

sel_cols <- c("ensembl_id", "symbol", "log2FoldChange", "padj")
res_named <- lapply(conds, function(cn) {
  df <- DE_RESULTS[[cn]]
  df <- df[, sel_cols]
  names(df)[names(df) == "log2FoldChange"] <- paste0("lfc_", cn)
  names(df)[names(df) == "padj"]           <- paste0("padj_", cn)
  df
})

res_all <- Reduce(
  function(x, y) dplyr::full_join(x, y, by = "ensembl_id"),
  res_named
)

sym_col <- names(res_all)[grepl("^symbol", names(res_all))][1L]
if (is.na(sym_col)) sym_col <- "ensembl_id"
res_all$sym <- res_all[[sym_col]]
if (is.null(res_all$sym)) res_all$sym <- res_all$ensembl_id
rbp_match <- (res_all$sym %in% rbp_genes) | (res_all$ensembl_id %in% rbp_genes)
res_rbp <- res_all[rbp_match, ]

if (nrow(res_rbp) == 0L) {
  message("No DE genes match RBP list — skipping RBP heatmaps.")
  quit(save = "no", status = 0)
}

lfc_cols  <- paste0("lfc_",  conds)
padj_cols <- paste0("padj_", conds)
lfc_mat   <- as.matrix(res_rbp[, lfc_cols,  drop = FALSE])
padj_mat  <- as.matrix(res_rbp[, padj_cols, drop = FALSE])

pass_mat <- (padj_mat < DE_PADJ) & (abs(lfc_mat) >= THRESH_LFC)
keep     <- rowSums(pass_mat, na.rm = TRUE) > 0
res_filt <- res_rbp[keep, ]

if (nrow(res_filt) == 0L) {
  message("No RBP genes pass significance in any contrast — skipping RBP heatmaps.")
  quit(save = "no", status = 0)
}

gene_label <- make.unique(paste0(
  ifelse(is.na(res_filt$sym) | res_filt$sym == "", res_filt$ensembl_id, res_filt$sym),
  "|", res_filt$ensembl_id
))

lfc_mat <- res_filt[, lfc_cols, drop = FALSE]
rownames(lfc_mat) <- gene_label
lfc_mat <- as.matrix(lfc_mat)

padj_mat <- res_filt[, padj_cols, drop = FALSE]
rownames(padj_mat) <- gene_label
padj_mat <- as.matrix(padj_mat)

lfc_for_clust <- as.matrix(lfc_mat)
lfc_for_clust[!is.finite(lfc_for_clust)] <- 0
many_rows <- nrow(lfc_for_clust) > ROW_CLUSTER_CUTOFF
row_clust <- if (!many_rows) stats::hclust(stats::dist(lfc_for_clust)) else FALSE

lim <- max(2, stats::quantile(abs(lfc_mat), 0.95, na.rm = TRUE))
col_fun <- circlize::colorRamp2(c(-lim, 0, lim), c("#1E88E5", "white", "#FFC107"))

cond_colors <- vapply(conds, function(cn) {
  val <- COLOR_KO[[cn]]
  if (length(val) != 1L) stop("COLOR_KO entry for ", cn, " must be a single color.")
  val
}, FUN.VALUE = character(1L))
names(cond_colors) <- conds

ko_ann <- ComplexHeatmap::HeatmapAnnotation(
  Condition = conds,
  col = list(Condition = cond_colors),
  annotation_legend_param = list(title = "Condition")
)

ht <- ComplexHeatmap::Heatmap(
  lfc_mat,
  name = "log2FC",
  col = col_fun,
  na_col = "#D3D3D3",
  cluster_rows = row_clust,
  cluster_columns = TRUE,
  top_annotation = ko_ann,
  show_row_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 8),
  border = FALSE,
  use_raster = nrow(lfc_mat) > 100,
  heatmap_legend_param = list(title = "log2FC"),
  cell_fun = function(j, i, x, y, width, height, fill) {
    padj_val <- padj_mat[i, j]
    lfc_val  <- lfc_mat[i, j]
    if (!is.na(padj_val) && padj_val >= DE_PADJ) {
      grid::grid.rect(x = x, y = y, width = width, height = height, gp = grid::gpar(fill = "#D3D3D3", col = NA))
    }
    if (!is.na(lfc_val) && nrow(lfc_mat) <= 50) {
      grid::grid.text(label = sprintf("%.2f", lfc_val), x = x, y = y, gp = grid::gpar(fontsize = 10))
    }
  }
)

ht_rowcol <- ComplexHeatmap::Heatmap(
  lfc_mat,
  name = "log2FC",
  col = col_fun,
  na_col = "#D3D3D3",
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  top_annotation = ko_ann,
  show_row_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 8),
  border = FALSE,
  use_raster = nrow(lfc_mat) > 100,
  heatmap_legend_param = list(title = "log2FC"),
  cell_fun = function(j, i, x, y, width, height, fill) {
    padj_val <- padj_mat[i, j]
    lfc_val  <- lfc_mat[i, j]
    if (!is.na(padj_val) && padj_val >= DE_PADJ) {
      grid::grid.rect(x = x, y = y, width = width, height = height, gp = grid::gpar(fill = "#D3D3D3", col = NA))
    }
    if (!is.na(lfc_val) && nrow(lfc_mat) <= 50) {
      grid::grid.text(label = sprintf("%.2f", lfc_val), x = x, y = y, gp = grid::gpar(fontsize = 10))
    }
  }
)

pdf(file.path(out_dir_hm, "DE_RBP_heatmap.pdf"), width = 10, height = max(6, nrow(lfc_mat) * 0.15))
ComplexHeatmap::draw(ht)
grDevices::dev.off()
png(file.path(out_dir_hm, "DE_RBP_heatmap.png"), width = 2000, height = max(1200, nrow(lfc_mat) * 30), res = 300)
ComplexHeatmap::draw(ht)
grDevices::dev.off()

pdf(file.path(out_dir_hm, "DE_RBP_heatmap_rowcol.pdf"), width = 10, height = max(6, nrow(lfc_mat) * 0.15))
ComplexHeatmap::draw(ht_rowcol)
grDevices::dev.off()
png(file.path(out_dir_hm, "DE_RBP_heatmap_rowcol.png"), width = 2000, height = max(1200, nrow(lfc_mat) * 30), res = 300)
ComplexHeatmap::draw(ht_rowcol)
grDevices::dev.off()

## 3-colored RBP heatmap: yellow = up, blue = down, grey = none
dir_mat <- matrix(0, nrow = nrow(lfc_mat), ncol = ncol(lfc_mat))
rownames(dir_mat) <- rownames(lfc_mat)
colnames(dir_mat) <- colnames(lfc_mat)
sig_up <- !is.na(padj_mat) & (padj_mat < DE_PADJ) & !is.na(lfc_mat) & (lfc_mat >= THRESH_LFC)
sig_dn <- !is.na(padj_mat) & (padj_mat < DE_PADJ) & !is.na(lfc_mat) & (lfc_mat <= -THRESH_LFC)
dir_mat[sig_up] <- 1
dir_mat[sig_dn] <- -1

col_fun_3col <- circlize::colorRamp2(c(-1, 0, 1), c("#1E88E5", "#D3D3D3", "#FFC107"))

ht_3col <- ComplexHeatmap::Heatmap(
  dir_mat,
  name = "Direction",
  col = col_fun_3col,
  na_col = "#D3D3D3",
  cluster_rows = row_clust,
  cluster_columns = TRUE,
  top_annotation = ko_ann,
  show_row_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 8),
  border = FALSE,
  use_raster = nrow(dir_mat) > 100,
  heatmap_legend_param = list(title = "Direction", at = c(-1, 0, 1), labels = c("Down", "None", "Up"))
)

ht_rowcol_3col <- ComplexHeatmap::Heatmap(
  dir_mat,
  name = "Direction",
  col = col_fun_3col,
  na_col = "#D3D3D3",
  cluster_rows = TRUE,
  cluster_columns = TRUE,
  top_annotation = ko_ann,
  show_row_names = TRUE,
  row_names_gp = grid::gpar(fontsize = 8),
  border = FALSE,
  use_raster = nrow(dir_mat) > 100,
  heatmap_legend_param = list(title = "Direction", at = c(-1, 0, 1), labels = c("Down", "None", "Up"))
)

pdf(file.path(out_dir_hm, "DE_RBP_heatmap_3col.pdf"), width = 10, height = max(6, nrow(dir_mat) * 0.15))
ComplexHeatmap::draw(ht_3col)
grDevices::dev.off()
png(file.path(out_dir_hm, "DE_RBP_heatmap_3col.png"), width = 2000, height = max(1200, nrow(dir_mat) * 30), res = 300)
ComplexHeatmap::draw(ht_3col)
grDevices::dev.off()

pdf(file.path(out_dir_hm, "DE_RBP_heatmap_rowcol_3col.pdf"), width = 10, height = max(6, nrow(dir_mat) * 0.15))
ComplexHeatmap::draw(ht_rowcol_3col)
grDevices::dev.off()
png(file.path(out_dir_hm, "DE_RBP_heatmap_rowcol_3col.png"), width = 2000, height = max(1200, nrow(dir_mat) * 30), res = 300)
ComplexHeatmap::draw(ht_rowcol_3col)
grDevices::dev.off()

message("RBP heatmaps saved to ", out_dir_hm, " (DE_RBP_heatmap*.pdf/png, DE_RBP_heatmap*_3col.pdf/png)")
