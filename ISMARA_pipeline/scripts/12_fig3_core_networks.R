## 12_fig3_core_networks.R
## Create Figure 3E/H-like "core regulatory network" plots on this dataset.
##
## Based on Mukhtar et al. (2022) Figure 3E/H:
## - core regulatory network uses strongest motif-motif interactions extracted
##   from ISMARA motif->target predictions
## - motif coloring: sample that best matches the motif in PCA PC1/PC2 (cosine;
##   same best_sample as step 11 PCA_PC1_PC2_motif_spatial_clusters.tsv when listed)
## - GO themes are derived by mapping each motif to top GO biological process
##   category enriched among its predicted targets
##
## Output:
## - PCA/SVD QC motif_maps/fig3_core_networks/
##   - fig3E/H_core_network_like.pdf/png (full panel + profile strip)
##   - fig3_core_network_edges.tsv, fig3_core_network_nodes.tsv
##   - fig3E/H_core_interactions_loglik_ge_<k>[_Zge1].{pdf,png,edges.tsv,nodes.tsv}
##     (paper cutoffs first; min_core_edges targets ≥20 motif–motif edges and may
##     relax log-lik; motif–motif mapping uses all activity-matrix motifs)
##   - fig3E/H_core_motifs_top_GO_BP_<tag>.{tsv,png,pdf} (top BP GO per core motif)
## Core node TSVs include best_sample (PCA PC1/2 cosine) and best_group (that sample's condition).

if (!exists("cfg_shared", envir = .GlobalEnv)) stop("'cfg_shared' not found.")
if (!exists("cfg", envir = .GlobalEnv)) stop("'cfg' not found.")
if (!exists("output_dir", envir = .GlobalEnv)) stop("'output_dir' not found.")

suppressPackageStartupMessages({
  library(ggplot2)
  library(igraph)
  library(ggraph)
  library(png)
  library(cowplot)
  library(readxl)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

ko_palette_from_config <- function(cfg_shared) {
  if (is.null(cfg_shared) || is.null(cfg_shared$colors)) {
    stop("cfg_shared$colors is required for EWS/FUS/TAF motif border colors in Fig3 networks.")
  }
  need <- c("EWS", "FUS", "TAF")
  out <- vapply(need, function(nm) {
    v <- cfg_shared$colors[[nm]]
    if (is.null(v)) return(NA_character_)
    as.character(v)
  }, character(1L))
  bad <- is.na(out) | !nzchar(out)
  if (any(bad)) {
    stop(
      "cfg_shared$colors must define non-empty hex colors for: ",
      paste(need[bad], collapse = ", ")
    )
  }
  stats::setNames(out, need)
}

message("Step 12: Figure 3E/H-like core motif network plots")

tf_targets_dir <- "/hdd/home/roman/FETseq/ISMARA/TF_targets/targets_0.0"
ismara_profiles_dir <- "/hdd/home/roman/FETseq/ISMARA/report/ismara_report/profiles"
go_parsed_tsv  <- file.path("/hdd/home/roman/FETseq/ISMARA/report", "GO_ISMARA_parsed.tsv")
if (!file.exists(go_parsed_tsv)) {
  go_parsed_tsv <- file.path("/hdd/home/roman/FETseq/ISMARA/report", "GO_ISMARA_parsed_with_genes.tsv")
}
if (!file.exists(go_parsed_tsv)) {
  stop("GO parsed TSV not found: ", go_parsed_tsv)
}

step02_dir <- file.path(output_dir, "02_pca_svd_qc")
pca_rds    <- file.path(step02_dir, "pca_ismara_activity.rds")
svd_rds    <- file.path(step02_dir, "svd_ismara_activity.rds")

activity_rds <- file.path(output_dir, "01_input", "ISMARA_activity_matrix.rds")
sampleinfo_rds <- file.path(output_dir, "01_input", "ISMARA_sample_info.rds")
zscore_tsv <- file.path(output_dir, "03_diff_TF", "ISMARA_TF_z_scores_all_conditions.tsv")

zscore_ews_xlsx <- file.path(output_dir, "03_diff_TF", "ISMARA_TF_z_scores_EWS.xlsx")
zscore_fus_xlsx <- file.path(output_dir, "03_diff_TF", "ISMARA_TF_z_scores_FUS.xlsx")
zscore_taf_xlsx <- file.path(output_dir, "03_diff_TF", "ISMARA_TF_z_scores_TAF.xlsx")

if (!file.exists(pca_rds)) stop("Missing PCA rds: ", pca_rds)
if (!file.exists(activity_rds)) stop("Missing activity matrix rds: ", activity_rds)
if (!file.exists(sampleinfo_rds)) stop("Missing sample_info rds: ", sampleinfo_rds)
if (!file.exists(zscore_tsv)) stop("Missing z-score TSV: ", zscore_tsv)
if (!file.exists(zscore_ews_xlsx)) stop("Missing z-score XLSX: ", zscore_ews_xlsx)
if (!file.exists(zscore_fus_xlsx)) stop("Missing z-score XLSX: ", zscore_fus_xlsx)
if (!file.exists(zscore_taf_xlsx)) stop("Missing z-score XLSX: ", zscore_taf_xlsx)

out_dir <- ensure_dir(step02_dir, "motif_maps", "fig3_core_networks")

## ---------------------------------------------------------------------------
## Load PCA + activities
## ---------------------------------------------------------------------------
pca_obj <- readRDS(pca_rds)
pca     <- pca_obj$pca
rot     <- pca$rotation
sdev    <- pca$sdev
var_expl <- pca_obj$var_expl %||% (sdev^2 / sum(sdev^2))

ACT_MAT <- readRDS(activity_rds)           # samples x motifs
SAMPLE_INFO <- readRDS(sampleinfo_rds)    # samples x {condition,...}
if (!all(rownames(SAMPLE_INFO) %in% rownames(ACT_MAT))) {
  # Align to activity matrix row order
  SAMPLE_INFO <- SAMPLE_INFO[rownames(ACT_MAT), , drop = FALSE]
}

## Keep only the conditions already used upstream
if (!("condition" %in% colnames(SAMPLE_INFO))) {
  stop("sample_info must have 'condition' column.")
}

## ---------------------------------------------------------------------------
## Pick "top 20 PC1" + "top 20 PC2" motifs (like our PCA panels)
## ---------------------------------------------------------------------------
top_k_pc1pc2 <- 20L
v1 <- abs(sdev[1L] * rot[, 1L])
v2 <- abs(sdev[2L] * rot[, 2L])
motifs_pc1 <- names(sort(v1, decreasing = TRUE))[seq_len(min(top_k_pc1pc2, length(v1)))]
motifs_pc2 <- names(sort(v2, decreasing = TRUE))[seq_len(min(top_k_pc1pc2, length(v2)))]
motifs_target <- unique(c(motifs_pc1, motifs_pc2))

motif_activity_cols <- colnames(ACT_MAT)
motifs_target <- motifs_target[motifs_target %in% motif_activity_cols]
if (length(motifs_target) < 2L) {
  stop("Too few top motifs present in activity matrix for network construction.")
}

## ---------------------------------------------------------------------------
## Z-scores: used for node size + for panel H motif filtering
## ---------------------------------------------------------------------------
zdf <- read.delim(zscore_tsv, sep = "\t", stringsAsFactors = FALSE)
colnames(zdf) <- sub("\\s+$", "", colnames(zdf))
req_cols <- c("TF", "z", "condition")
if (!all(req_cols %in% colnames(zdf))) {
  stop("zscore TSV missing columns. Found: ", paste(colnames(zdf), collapse = ", "))
}
zdf$TF <- as.character(zdf$TF)

max_abs_z <- tapply(zdf$z, zdf$TF, function(x) max(abs(as.numeric(x)), na.rm = TRUE))
best_z_cond <- tapply(zdf$z, zdf$TF, function(x) {
  ix <- which.max(abs(as.numeric(x)))
  as.character(x[ix])
})
# best_z_cond above isn't used for labels; keep for completeness.

## ---------------------------------------------------------------------------
## Utilities used by BOTH "top-20 edges" and "core interactions" networks
## ---------------------------------------------------------------------------
strip_digits <- function(x) sub("[0-9]+$", "", x)

## Build a motif universe that we can safely draw (needs activities for sign;
## z-scores for size; and PCA loadings for PC-based coloring).
motif_universe <- intersect(colnames(ACT_MAT), rownames(rot))
if (!length(motif_universe)) {
  stop("No overlap between activity matrix motifs and PCA rotation rownames.")
}

## Map motif base -> best node (prefer the variant with highest |z|).
motif_universe_bases <- strip_digits(motif_universe)
base_to_best_node_all <- tapply(motif_universe, motif_universe_bases, function(ms) {
  mz <- max_abs_z[ms]
  ms[which.max(ifelse(is.na(mz), -Inf, mz))]
})

pick_best_node_from_gene <- function(gene_symbol) {
  base <- strip_digits(gene_symbol)
  node <- base_to_best_node_all[base]
  if (is.na(node)) return(NA_character_)
  node
}

pick_best_node_from_motif_id <- function(motif_id) {
  base <- strip_digits(motif_id)
  node <- base_to_best_node_all[base]
  if (is.na(node)) return(NA_character_)
  node
}

## Sample scores on PC1/PC2 (for best-sample cosine; must match SAMPLE_INFO rownames).
sample_xy <- as.matrix(pca$x[, 1L:2L, drop = FALSE])
if (!all(rownames(sample_xy) %in% rownames(SAMPLE_INFO))) {
  stop("PCA sample names must match SAMPLE_INFO rownames for sample-based motif colors.")
}

## Match step 11 biplot: scale loadings so motif arrows are comparable to sample scores.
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

coord_var_raw_all <- sweep(rot[, 1L:2L, drop = FALSE], 2L, sdev[1L:2L], `*`)
coord_var_all <- biplot_scale_vars_to_scores(sample_xy, coord_var_raw_all)
rownames(coord_var_all) <- rownames(rot)

## Restrict to motifs used as nodes
z_nodes <- max_abs_z[motifs_target]
z_nodes[is.na(z_nodes)] <- 0

## ---------------------------------------------------------------------------
## Best contributing condition (match PCA motifs_by_sample_contrib plot)
## ---------------------------------------------------------------------------
cond <- as.character(SAMPLE_INFO$condition)
cond <- as.factor(cond)
conditions <- levels(cond)

motif_contrib_tsv <- file.path(step02_dir, "motif_maps", "PCA_PC1_PC2_motif_spatial_clusters.tsv")
if (!file.exists(motif_contrib_tsv)) {
  stop("Missing motif contrib TSV (from step 11): ", motif_contrib_tsv)
}
motif_contrib <- read.delim(motif_contrib_tsv, sep = "\t", stringsAsFactors = FALSE)
if (!all(c("motif", "best_group", "best_sample") %in% colnames(motif_contrib))) {
  stop("Motif contrib TSV missing motif, best_group, and/or best_sample: ", motif_contrib_tsv)
}
motif_contrib$motif <- as.character(motif_contrib$motif)
motif_contrib$best_group <- as.character(motif_contrib$best_group)
motif_contrib$best_sample <- as.character(motif_contrib$best_sample)

## Sample with largest cosine(motif PC1/2 direction, sample PC1/2 score) after biplot scaling.
motif_best_sample_for_core_nodes <- function(motifs) {
  motifs <- unique(as.character(motifs))
  out <- setNames(rep(NA_character_, length(motifs)), motifs)
  hit <- motifs %in% motif_contrib$motif
  if (any(hit)) {
    mm <- match(motifs[hit], motif_contrib$motif)
    out[motifs[hit]] <- motif_contrib$best_sample[mm]
  }
  miss <- names(out)[is.na(out) | !nzchar(out)]
  miss <- miss[miss %in% rownames(coord_var_all)]
  if (length(miss)) {
    motif_xy <- as.matrix(coord_var_all[miss, , drop = FALSE])
    sample_xy_mat <- as.matrix(sample_xy)
    snorm <- sqrt(rowSums(sample_xy_mat^2))
    snorm[!is.finite(snorm) | snorm < 1e-12] <- 1e-12
    mnorm <- sqrt(rowSums(motif_xy^2))
    mnorm[!is.finite(mnorm) | mnorm < 1e-12] <- 1e-12
    cos_mat <- (motif_xy %*% t(sample_xy_mat)) / (mnorm %o% snorm)
    best_idx <- max.col(cos_mat, ties.method = "first")
    out[miss] <- rownames(sample_xy_mat)[best_idx]
  }
  still <- names(out)[is.na(out) | !nzchar(out)]
  if (length(still)) {
    out[still] <- rownames(sample_xy)[1L]
  }
  out
}

build_sample_color_palette <- function(sample_ids, SAMPLE_INFO, cfg_shared) {
  ## `conditions$order` may omit controls (e.g. WT); `display` lists all canonical names.
  ord <- cfg_shared$conditions$display %||% cfg_shared$conditions$order
  cond_order <- unique(c(ord, cfg_shared$conditions$order, as.character(SAMPLE_INFO$condition)))
  cols <- unlist(cfg_shared$colors)
  out <- setNames(rep("#999999", length(sample_ids)), sample_ids)
  si <- SAMPLE_INFO[sample_ids, , drop = FALSE]
  cond_chr <- as.character(si$condition)
  for (cc in cond_order) {
    w <- which(cond_chr == cc)
    if (!length(w)) next
    smp <- sort(sample_ids[w])
    base <- as.character(cols[[cc]])
    if (!nzchar(base) || is.na(base)) base <- "#888888"
    if (length(smp) == 1L) {
      out[smp] <- base
    } else {
      ramp <- grDevices::colorRampPalette(c(base, "#FFFFFF"))(length(smp) + 1L)[seq_len(length(smp))]
      out[smp] <- ramp
    }
  }
  out
}

best_group <- motif_contrib$best_group[match(motifs_target, motif_contrib$motif)]
best_group[is.na(best_group)] <- as.character(conditions[1L])
best_group <- factor(best_group, levels = unique(c(conditions, sort(unique(best_group)))))
names(best_group) <- motifs_target

group_cols <- unlist(cfg_shared$colors)
group_cols <- group_cols[levels(best_group)]
if (any(is.na(group_cols))) {
  # fallback: grey if missing
  group_cols[is.na(group_cols)] <- "#999999"
}

## All activity motifs for **core** motif–motif projection (wider than PCA ∩ activity).
motif_universe_mm <- colnames(ACT_MAT)
base_to_best_node_mm <- tapply(motif_universe_mm, strip_digits(motif_universe_mm), function(ms) {
  mz <- max_abs_z[ms]
  ms[which.max(ifelse(is.na(mz), -Inf, mz))]
})

pick_best_mm_src <- function(motif_id) {
  base <- strip_digits(motif_id)
  node <- base_to_best_node_mm[base]
  if (length(node) != 1L || is.na(node)) return(NA_character_)
  as.character(node)
}

pick_best_mm_gene <- function(gene_symbol) {
  base <- strip_digits(gene_symbol)
  node <- base_to_best_node_mm[base]
  if (length(node) != 1L || is.na(node)) return(NA_character_)
  as.character(node)
}

sample_palette <- build_sample_color_palette(rownames(sample_xy), SAMPLE_INFO, cfg_shared)

## ---------------------------------------------------------------------------
## Node coloring by max |Z| vs WT across KO groups (EWS/FUS/TAF)
## - use the 3 dedicated XLSX files produced in step 03_diff_TF
## - pick, for each motif/TF, which KO has the largest absolute Z
## - map to exactly 3 colors (no shades) + legend
## ---------------------------------------------------------------------------
read_z_xlsx <- function(path) {
  df <- as.data.frame(readxl::read_excel(path))
  if (!all(c("TF", "z", "condition") %in% colnames(df))) {
    stop("Unexpected z-score xlsx schema in ", path, ". Found: ", paste(colnames(df), collapse = ", "))
  }
  df$TF <- as.character(df$TF)
  df$condition <- as.character(df$condition)
  df$z <- suppressWarnings(as.numeric(df$z))
  df <- df[is.finite(df$z) & !is.na(df$TF) & nzchar(df$TF), , drop = FALSE]
  df
}

z_ews <- read_z_xlsx(zscore_ews_xlsx)
z_fus <- read_z_xlsx(zscore_fus_xlsx)
z_taf <- read_z_xlsx(zscore_taf_xlsx)
z3 <- rbind(z_ews, z_fus, z_taf)
z3$condition <- toupper(z3$condition)
z3$condition[z3$condition %in% c("EWSR1", "EWSR1KO", "EWSR1_KO")] <- "EWS"
z3$condition[z3$condition %in% c("TAF15", "TAF15KO", "TAF15_KO")] <- "TAF"
z3$condition <- ifelse(z3$condition %in% c("EWS", "FUS", "TAF"), z3$condition, NA_character_)
z3 <- z3[!is.na(z3$condition), , drop = FALSE]

pick_max_abs_z_group <- function(df) {
  # df: TF, z, condition (EWS/FUS/TAF)
  df$absz <- abs(df$z)
  df <- df[order(df$TF, -df$absz), , drop = FALSE]
  parts <- split(df, df$TF)
  out <- lapply(parts, function(d) d[1L, c("condition", "z", "absz"), drop = FALSE])
  out <- do.call(rbind, out)
  out$TF <- rownames(out)
  rownames(out) <- NULL
  out
}

z_best <- pick_max_abs_z_group(z3)
z_best_group <- setNames(as.character(z_best$condition), z_best$TF)
z_best_absz  <- setNames(as.numeric(z_best$absz), z_best$TF)

ko_palette <- ko_palette_from_config(cfg_shared)

color_by_ko <- function(motif_ids) {
  grp <- z_best_group[motif_ids]
  grp[is.na(grp) | !nzchar(grp)] <- NA_character_
  cols <- ko_palette[grp]
  cols[is.na(cols)] <- "#999999"
  list(group = grp, color = cols)
}

## ---------------------------------------------------------------------------
## Motif loading coordinates for panel H gradient (cyan <-> magenta)
## In Mukhtar: cyan = mainly varying over time, magenta = mainly varying over cell type.
## In our PCA, we treat PC1 as "cell-type axis" and PC2 as "time axis".
## ---------------------------------------------------------------------------
t_pc2 <- vapply(motifs_target, function(m) {
  a1 <- abs(sdev[1L] * rot[m, 1L])
  a2 <- abs(sdev[2L] * rot[m, 2L])
  if (!is.finite(a1) || !is.finite(a2) || (a1 + a2) < 1e-12) return(0.5)
  a2 / (a1 + a2)
}, numeric(1L))

# Map t_pc2 in [0,1] to a fixed palette by index.
pal <- grDevices::colorRampPalette(c("#00BCD4", "#E91E63"))(100L) # cyan -> magenta
t_pc2_clip <- pmax(0, pmin(1, as.numeric(t_pc2)))
idx <- pmax(1L, pmin(length(pal), as.integer(round(t_pc2_clip * (length(pal) - 1L))) + 1L))
panelH_cols <- pal[idx]
names(panelH_cols) <- motifs_target

## ---------------------------------------------------------------------------
## Parse GO terms for node labels (top BP term per motif)
## ---------------------------------------------------------------------------
go <- read.delim(go_parsed_tsv, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
need_go <- c("motif", "category", "description", "total_log_likelihood")
if (!all(need_go %in% colnames(go))) {
  stop("GO parsed TSV missing required columns. Found: ", paste(colnames(go), collapse = ", "))
}

go$motif <- as.character(go$motif)
go$category <- as.character(go$category)
go_bp <- go[go$category %in% c("biological_process", "biological_process ", "BP"), , drop = FALSE]
if (!nrow(go_bp)) go_bp <- go
go_bp$description <- as.character(go_bp$description)
go_bp <- go_bp[!is.na(go_bp$description) & nzchar(go_bp$description), , drop = FALSE]
go_bp <- go_bp[order(go_bp$motif, -as.numeric(go_bp$total_log_likelihood)), , drop = FALSE]
go_top <- do.call(rbind, lapply(split(go_bp, go_bp$motif), function(df) {
  df1 <- df[1L, , drop = FALSE]
  df1$GO_term_short <- substr(as.character(df1$description), 1L, 45L)
  df1[, c("motif", "GO_term_short")]
}))
go_top <- as.data.frame(go_top)
go_top <- go_top[!duplicated(go_top$motif), , drop = FALSE]
row.names(go_top) <- NULL

node_labels <- setNames(motifs_target, motifs_target)

## Top GO BP rows per motif (ISMARA target-based enrichment) for core-network summaries.
collect_core_go_top <- function(motif_ids, go_bp_in, top_n = 3L) {
  motif_ids <- unique(as.character(motif_ids))
  gb <- go_bp_in[go_bp_in$motif %in% motif_ids, , drop = FALSE]
  if (!nrow(gb)) return(NULL)
  gb$total_log_likelihood <- suppressWarnings(as.numeric(gb$total_log_likelihood))
  gb <- gb[is.finite(gb$total_log_likelihood), , drop = FALSE]
  if (!nrow(gb)) return(NULL)
  gb <- gb[order(gb$motif, -gb$total_log_likelihood), , drop = FALSE]
  parts <- split(gb, gb$motif)
  chunks <- lapply(names(parts), function(nm) {
    d <- head(parts[[nm]], top_n)
    d$go_rank <- seq_len(nrow(d))
    d
  })
  out <- do.call(rbind, chunks)
  rownames(out) <- NULL
  out$GO_label <- substr(gsub("\\s+", " ", trimws(as.character(out$description))), 1L, 72L)
  out
}

## ---------------------------------------------------------------------------
## Build motif-motif edges from TF_targets predictions
## Edge rule:
## - source motif A in motifs_target
## - in A's TF_targets file, any target gene that maps to a motif in motifs_target -> edge A->B
## - edge weight = maximum log-likelihood over promoters for that gene
## ---------------------------------------------------------------------------
## Map gene base -> best motif variant among PCA-selected motifs only.
## This enforces: interactions are only between PCA-selected motifs.
motifs_target_bases <- strip_digits(motifs_target)
base_to_best_node <- tapply(motifs_target, motifs_target_bases, function(ms) {
  mz <- max_abs_z[ms]
  ms[which.max(ifelse(is.na(mz), -Inf, mz))]
})

pick_target_node <- function(gene_symbol) {
  base <- strip_digits(gene_symbol)
  node <- base_to_best_node[base]
  if (is.na(node)) return(NA_character_)
  node
}

edge_list <- list()
edge_ll_max <- list()

## Determine how to find TF_targets file for a given motif node:
resolve_targets_file <- function(motif_id) {
  f1 <- file.path(tf_targets_dir, paste0(motif_id, ".txt"))
  if (file.exists(f1)) return(f1)
  base <- strip_digits(motif_id)
  f2 <- file.path(tf_targets_dir, paste0(base, ".txt"))
  if (file.exists(f2)) return(f2)
  NA_character_
}

for (src in motifs_target) {
  f <- resolve_targets_file(src)
  if (is.na(f)) next
  src_base <- strip_digits(src)

  tab <- tryCatch(
    read.delim(
      f,
      sep = "\t",
      header = FALSE,
      stringsAsFactors = FALSE,
      fill = TRUE,
      quote = "",
      comment.char = ""
    ),
    error = function(e) NULL
  )
  if (is.null(tab) || nrow(tab) < 1L) next
  if (ncol(tab) < 4L) next

  # columns:
  # 1 promoter_id, 2 loglik, 3 motif_id, 4+ transcript entries containing ENST|GENE|ENSG|...
  ll_vec <- as.numeric(tab[, 2L])

  # Extract gene symbols per row from transcript fields
  for (i in seq_len(nrow(tab))) {
    ll <- ll_vec[i]
    if (!is.finite(ll)) next
    entries <- as.character(tab[i, 4:ncol(tab), drop = TRUE])
    entries <- entries[!is.na(entries) & nzchar(entries)]
    if (!length(entries)) next
    genes <- character(0)
    for (ent in entries) {
      fields <- strsplit(ent, "\\|", fixed = FALSE)[[1L]]
      if (length(fields) >= 2L) genes <- c(genes, fields[2L])
    }
    genes <- unique(genes)
    if (!length(genes)) next

    for (g in genes) {
      tgt_node <- pick_target_node(g)
      if (is.na(tgt_node)) next
      if (!tgt_node %in% motifs_target) next
      key <- paste0(src, "->", tgt_node)
      if (is.null(edge_ll_max[[key]]) || ll > edge_ll_max[[key]]) {
        edge_ll_max[[key]] <- ll
      }
    }
  }
}

if (!length(edge_ll_max)) {
  stop("No motif-motif edges could be constructed. Check TF_targets availability for your selected motifs.")
}

edges_df <- do.call(rbind, lapply(names(edge_ll_max), function(k) {
  parts <- strsplit(k, "->", fixed = TRUE)[[1L]]
  data.frame(from = parts[1L], to = parts[2L], loglik = as.numeric(edge_ll_max[[k]]), stringsAsFactors = FALSE)
}))
edges_df <- edges_df[edges_df$from %in% motifs_target & edges_df$to %in% motifs_target, , drop = FALSE]

## Compute edge sign from correlation between motif activities across samples.
## Sign convention:
## - positive corr -> activation (green)
## - negative corr -> repression (red)
get_edge_sign <- function(a, b) {
  va <- ACT_MAT[, a]
  vb <- ACT_MAT[, b]
  if (sd(va, na.rm = TRUE) < 1e-12 || sd(vb, na.rm = TRUE) < 1e-12) return(0)
  c <- suppressWarnings(cor(va, vb, use = "pairwise.complete.obs"))
  if (!is.finite(c)) return(0)
  if (c >= 0) 1 else -1
}

edges_df$sign <- vapply(
  seq_len(nrow(edges_df)),
  function(i) get_edge_sign(edges_df$from[i], edges_df$to[i]),
  numeric(1L)
)
edges_df$sign <- as.integer(edges_df$sign)

## Helper: shorten edge endpoint so arrows / T-bars sit outside node discs (used
## by plot_core_mm_network and by Fig3E/H ggplot assembly below).
shorten_edge_ends <- function(df, gap = 0.05) {
  if (!nrow(df)) {
    # ggplot2 still evaluates aes(); empty rows must include draw columns
    df$xend_draw <- numeric(0)
    df$yend_draw <- numeric(0)
    return(df)
  }
  dx <- df$xend - df$x
  dy <- df$yend - df$y
  L <- sqrt(dx^2 + dy^2)
  L[L < 1e-9] <- 1
  ux <- dx / L
  uy <- dy / L
  g <- pmin(gap, L * 0.45)
  df$xend_draw <- df$xend - ux * g
  df$yend_draw <- df$yend - uy * g
  df
}

add_tbars <- function(df, tlen = 0.05) {
  if (!nrow(df)) {
    df$tx1 <- df$ty1 <- df$tx2 <- df$ty2 <- numeric(0)
    return(df)
  }
  xend <- if ("xend_draw" %in% names(df)) df$xend_draw else df$xend
  yend <- if ("yend_draw" %in% names(df)) df$yend_draw else df$yend
  dx <- xend - df$x
  dy <- yend - df$y
  L <- sqrt(dx^2 + dy^2)
  L[L < 1e-9] <- 1
  px <- -dy / L
  py <- dx / L
  df$tx1 <- xend - px * tlen
  df$ty1 <- yend - py * tlen
  df$tx2 <- xend + px * tlen
  df$ty2 <- yend + py * tlen
  df
}

## ---------------------------------------------------------------------------
## Paper-style "core interactions" networks (additional outputs)
## - Fig 3E core: loglik >= 28
## - Fig 3H core: loglik >= 15 AND Z >= 1 motif filter
## Notes:
## - We still project to motif->motif edges by mapping target gene symbols to
##   TF motif nodes (same abstraction as our current pipeline).
## ---------------------------------------------------------------------------
resolve_targets_file_any <- function(motif_id) {
  f1 <- file.path(tf_targets_dir, paste0(motif_id, ".txt"))
  if (file.exists(f1)) return(f1)
  base <- strip_digits(motif_id)
  f2 <- file.path(tf_targets_dir, paste0(base, ".txt"))
  if (file.exists(f2)) return(f2)
  NA_character_
}

build_core_edges_mm <- function(loglik_cutoff, motifs_keep = NULL) {
  loglik_cutoff <- as.numeric(loglik_cutoff)
  if (!is.finite(loglik_cutoff)) stop("loglik_cutoff must be finite.")

  motifs_keep_set <- NULL
  if (!is.null(motifs_keep)) {
    motifs_keep_set <- unique(as.character(motifs_keep))
  }

  files <- list.files(tf_targets_dir, pattern = "\\.txt$", full.names = TRUE)
  if (!length(files)) stop("No TF_targets files found in: ", tf_targets_dir)

  edge_ll_max <- list()

  for (f in files) {
    src_raw <- sub("\\.txt$", "", basename(f))
    src <- pick_best_mm_src(src_raw)
    if (is.na(src)) next
    if (!is.null(motifs_keep_set) && !(src %in% motifs_keep_set)) next
    if (!(src %in% motif_universe_mm)) next

    tab <- tryCatch(
      read.delim(
        f,
        sep = "\t",
        header = FALSE,
        stringsAsFactors = FALSE,
        fill = TRUE,
        quote = "",
        comment.char = ""
      ),
      error = function(e) NULL
    )
    if (is.null(tab) || nrow(tab) < 1L) next
    if (ncol(tab) < 4L) next

    ll_vec <- suppressWarnings(as.numeric(tab[, 2L]))
    if (!length(ll_vec)) next

    # Keep only rows above cutoff to reduce work
    keep_rows <- which(is.finite(ll_vec) & ll_vec >= loglik_cutoff)
    if (!length(keep_rows)) next

    for (i in keep_rows) {
      ll <- ll_vec[i]
      entries <- as.character(tab[i, 4:ncol(tab), drop = TRUE])
      entries <- entries[!is.na(entries) & nzchar(entries)]
      if (!length(entries)) next

      genes <- character(0)
      for (ent in entries) {
        fields <- strsplit(ent, "\\|", fixed = FALSE)[[1L]]
        if (length(fields) >= 2L) genes <- c(genes, fields[2L])
      }
      genes <- unique(genes)
      if (!length(genes)) next

      for (g in genes) {
        tgt <- pick_best_mm_gene(g)
        if (is.na(tgt)) next
        if (!(tgt %in% motif_universe_mm)) next
        if (!is.null(motifs_keep_set) && !(tgt %in% motifs_keep_set)) next
        if (identical(src, tgt)) next
        key <- paste0(src, "->", tgt)
        if (is.null(edge_ll_max[[key]]) || ll > edge_ll_max[[key]]) {
          edge_ll_max[[key]] <- ll
        }
      }
    }
  }

  if (!length(edge_ll_max)) {
    return(data.frame(from = character(0), to = character(0), loglik = numeric(0), stringsAsFactors = FALSE))
  }

  out <- do.call(rbind, lapply(names(edge_ll_max), function(k) {
    parts <- strsplit(k, "->", fixed = TRUE)[[1L]]
    data.frame(from = parts[1L], to = parts[2L], loglik = as.numeric(edge_ll_max[[k]]), stringsAsFactors = FALSE)
  }))
  out <- out[is.finite(out$loglik), , drop = FALSE]
  out
}

plot_core_mm_network <- function(edges_mm, nodes, node_color, node_group, node_size_z, title, subtitle,
                                 group_palette = NULL, go_edges = NULL, go_nodes = NULL) {
  nodes <- unique(as.character(nodes))
  nodes <- nodes[nodes %in% colnames(ACT_MAT)]
  node_color <- node_color[nodes]
  node_group <- node_group[nodes]
  node_size_z <- node_size_z[nodes]
  node_color[is.na(node_color) | !nzchar(node_color)] <- "#999999"
  node_size_z[is.na(node_size_z)] <- 0

  edges_mm2 <- edges_mm[, c("from", "to", "loglik"), drop = FALSE]
  edges_mm2$kind <- "mm"
  edges_mm2$sign <- 0L
  if (!is.null(go_edges) && nrow(go_edges)) {
    ge <- go_edges[, c("from", "to"), drop = FALSE]
    ge$loglik <- NA_real_
    ge$kind <- "go"
    ge$sign <- 0L
    edges_all <- rbind(edges_mm2, ge)
  } else {
    edges_all <- edges_mm2
  }

  if (is.null(go_nodes)) go_nodes <- character(0)
  go_nodes <- unique(as.character(go_nodes))
  go_nodes <- go_nodes[!is.na(go_nodes) & nzchar(go_nodes)]
  verts <- data.frame(
    name = c(nodes, go_nodes),
    node_type = c(rep("motif", length(nodes)), rep("go", length(go_nodes))),
    stringsAsFactors = FALSE
  )

  g <- igraph::graph_from_data_frame(edges_all[, c("from", "to")], directed = TRUE, vertices = verts)

  # Edge sign from activity correlation for motif-motif edges only.
  if (igraph::ecount(g)) {
    edf <- igraph::as_data_frame(g, what = "edges")
    edf$kind <- edges_all$kind
    edf$sign <- 0L
    mm_ix <- which(edf$kind == "mm")
    if (length(mm_ix)) {
      edf$sign[mm_ix] <- vapply(mm_ix, function(i) get_edge_sign(edf$from[i], edf$to[i]), numeric(1L))
    }
    g <- igraph::set_edge_attr(g, "kind", value = as.character(edf$kind))
    g <- igraph::set_edge_attr(g, "sign", value = as.integer(edf$sign))
  } else {
    g <- igraph::set_edge_attr(g, "kind", value = character(0))
    g <- igraph::set_edge_attr(g, "sign", value = integer(0))
  }

  # Vertex aesthetics
  V(g)$node_type <- verts$node_type[match(V(g)$name, verts$name)]
  V(g)$color <- "#4D4D4D"
  V(g)$group <- NA_character_
  V(g)$label <- V(g)$name
  V(g)$size <- 2.5

  motif_ix <- which(V(g)$node_type == "motif")
  if (length(motif_ix)) {
    nm <- V(g)$name[motif_ix]
    V(g)$color[motif_ix] <- as.character(node_color[nm])
    V(g)$group[motif_ix] <- as.character(node_group[nm])
    V(g)$label[motif_ix] <- nm
    V(g)$size[motif_ix] <- pmax(2, sqrt(as.numeric(node_size_z[nm])))
  }

  lay <- ggraph::create_layout(g, layout = "fr")
  lay$group <- as.character(V(g)$group)[match(lay$name, V(g)$name)]
  lay$node_type <- as.character(V(g)$node_type)[match(lay$name, V(g)$name)]
  lay$label <- as.character(V(g)$label)[match(lay$name, V(g)$name)]
  lay$color <- as.character(V(g)$color)[match(lay$name, V(g)$name)]

  e_df <- igraph::as_data_frame(g, what = "edges")
  if (nrow(e_df)) {
    e_df$kind <- as.character(igraph::edge_attr(g, "kind"))
    e_df$sign <- as.integer(igraph::edge_attr(g, "sign"))
    e_df$x <- lay$x[match(e_df$from, lay$name)]
    e_df$y <- lay$y[match(e_df$from, lay$name)]
    e_df$xend <- lay$x[match(e_df$to, lay$name)]
    e_df$yend <- lay$y[match(e_df$to, lay$name)]
    e_df <- e_df[is.finite(e_df$x) & is.finite(e_df$y) & is.finite(e_df$xend) & is.finite(e_df$yend), , drop = FALSE]
  }

  e_go  <- if (nrow(e_df)) e_df[e_df$kind == "go", , drop = FALSE] else e_df
  e_mm  <- if (nrow(e_df)) e_df[e_df$kind == "mm", , drop = FALSE] else e_df
  e_act <- if (nrow(e_mm)) e_mm[e_mm$sign >= 0, , drop = FALSE] else e_mm
  e_rep <- if (nrow(e_mm)) e_mm[e_mm$sign < 0, , drop = FALSE] else e_mm

  ## -------------------------------------------------------------------------
  ## Replace motif circles with ISMARA profile thumbnails (profile_small.png)
  ## Frame color matches the old node outline color (lay$color).
  ## If a motif profile is missing/unreadable, fall back to the old circle+label.
  ## -------------------------------------------------------------------------
  xr <- range(lay$x, finite = TRUE)
  yr <- range(lay$y, finite = TRUE)
  dx <- diff(xr)
  dy <- diff(yr)
  # Tuned for 32x20 inch output; avoids extreme overlap while remaining readable.
  w <- dx * 0.030
  h <- dy * 0.030
  if (!is.finite(w) || w <= 0) w <- 0.05
  if (!is.finite(h) || h <= 0) h <- 0.05

  # Re-shorten edge endpoints to stop outside thumbnail frames.
  # Use the max of the old heuristic and the thumbnail half-size in data coords.
  edge_gap <- max(0.018 * dx, 1.15 * max(w, h))
  e_act <- shorten_edge_ends(e_act, gap = edge_gap)
  e_rep <- shorten_edge_ends(e_rep, gap = edge_gap)
  e_rep <- add_tbars(e_rep, tlen = 0.010 * dx)
  e_go  <- shorten_edge_ends(e_go, gap = edge_gap * 0.85)

  p <- ggplot() +
    # Dotted arrows for motif -> GO theme association
    geom_segment(
      data = e_go,
      aes(x = x, y = y, xend = xend_draw, yend = yend_draw),
      color = "#000000",
      linewidth = 0.6,
      linetype = "dotted",
      alpha = 0.55,
      arrow = grid::arrow(length = grid::unit(2.8, "mm"), type = "closed")
    ) +
    geom_segment(
      data = e_act,
      aes(x = x, y = y, xend = xend_draw, yend = yend_draw),
      color = "#000000",
      linewidth = 0.7,
      alpha = 0.98,
      arrow = grid::arrow(length = grid::unit(3.2, "mm"), type = "closed")
    ) +
    geom_segment(
      data = e_rep,
      aes(x = x, y = y, xend = xend_draw, yend = yend_draw),
      color = "#000000",
      linewidth = 0.7,
      alpha = 0.98
    ) +
    geom_segment(
      data = e_rep,
      aes(x = tx1, y = ty1, xend = tx2, yend = ty2),
      color = "#000000",
      linewidth = 0.9,
      alpha = 1
    )

  lay$profile_path <- NA_character_
  for (i in seq_len(nrow(lay))) {
    motif <- lay$name[i]
    if (!identical(lay$node_type[i], "motif")) next
    f1 <- file.path(ismara_profiles_dir, motif, "profile_small.png")
    if (!file.exists(f1)) {
      f1 <- file.path(ismara_profiles_dir, motif, "profile.png")
    }
    if (file.exists(f1)) {
      lay$profile_path[i] <- f1
    }
  }
  lay$is_profile <- !is.na(lay$profile_path) & nzchar(lay$profile_path)

  # Draw thumbnails for motifs that have a profile image.
  if (is.null(group_palette)) {
    group_palette <- ko_palette_from_config(get("cfg_shared", envir = .GlobalEnv))
  }

  if (any(lay$is_profile)) {
    box_df <- lay[lay$is_profile, c("x", "y", "group", "name", "profile_path"), drop = FALSE]
    box_df$xmin <- box_df$x - w
    box_df$xmax <- box_df$x + w
    box_df$ymin <- box_df$y - h
    box_df$ymax <- box_df$y + h
    box_df$group <- factor(as.character(box_df$group), levels = c("EWS", "FUS", "TAF"))

    for (i in seq_len(nrow(box_df))) {
      img <- tryCatch(png::readPNG(box_df$profile_path[i]), error = function(e) NULL)
      if (is.null(img)) next
      grob <- grid::rasterGrob(img, interpolate = FALSE)
      p <- p + ggplot2::annotation_custom(
        grob = grob,
        xmin = box_df$xmin[i], xmax = box_df$xmax[i],
        ymin = box_df$ymin[i], ymax = box_df$ymax[i]
      )
    }

    p <- p +
      ggplot2::geom_rect(
        data = box_df,
        aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, color = group),
        inherit.aes = FALSE,
        fill = NA,
        linewidth = 1.35
      ) +
      ggplot2::scale_color_manual(
        name = "Max |Z| vs WT",
        values = group_palette,
        na.value = "#999999",
        drop = FALSE
      )
  }

  # Fallback: motifs without an image still get the old circle + label.
  lay_fallback <- lay[!lay$is_profile, , drop = FALSE]
  lay_fallback$group <- factor(as.character(lay_fallback$group), levels = c("EWS", "FUS", "TAF"))
  if (nrow(lay_fallback)) {
    p <- p +
      ggraph::geom_node_point(
        data = lay_fallback,
        ggplot2::aes(x = x, y = y, colour = group),
        fill = "white",
        shape = 21,
        size = 5.2,
        stroke = 1.4,
        show.legend = TRUE
      )
  }

  p +
    ggraph::geom_node_label(
      data = lay[lay$node_type == "go", , drop = FALSE],
      aes(x = x, y = y, label = label),
      size = 3.1,
      fill = "white",
      color = "#3F3F3F",
      label.size = 0.25,
      label.r = grid::unit(0.12, "lines"),
      show.legend = FALSE
    ) +
    ggplot2::geom_text(
      data = lay[lay$node_type == "motif", , drop = FALSE],
      aes(x = x, y = y + (h * 1.35), label = label),
      size = 3.5,
      fontface = "bold",
      color = "#101010",
      vjust = 0,
      show.legend = FALSE
    ) +
    coord_equal() +
    theme_void() +
    ggplot2::theme(legend.position = "right") +
    ggplot2::ggtitle(title, subtitle = subtitle)
}

## Build + write "core interactions" networks (log-likelihood threshold on TF_targets).
## Mukhtar et al. used loglik ≥ 28 (Fig 3E) and ≥ 15 (Fig 3H). Those cutoffs assume
## their ISMARA scale; many datasets never reach 28. We try the paper values first,
## then fall back until we reach min_core_edges projected motif→motif links (if possible).
min_core_edges <- 20L
core_try_cutoffs_E <- c(28, 24, 20, 15, 12, 10, 8, 6, 5, 4, 3, 2, 1, 0)
core_try_cutoffs_H <- c(15, 12, 10, 8, 6, 5, 4, 3, 2, 1, 0)
motifsH_core_keep <- names(max_abs_z)[is.finite(max_abs_z) & (max_abs_z >= 1)]
motifsH_core_keep <- intersect(motifsH_core_keep, motif_universe_mm)

pick_core_edges <- function(cutoffs, motifs_keep, min_edges = min_core_edges) {
  paper_cut <- cutoffs[1L]
  best <- NULL
  best_n <- -1L
  for (cut in cutoffs) {
    e <- build_core_edges_mm(cut, motifs_keep = motifs_keep)
    n <- nrow(e)
    if (n >= min_edges) {
      return(list(
        edges = e,
        cutoff = cut,
        paper_cut = paper_cut,
        used_fallback = cut != paper_cut,
        met_min_edges = TRUE
      ))
    }
    if (n > best_n) {
      best_n <- n
      best <- list(
        edges = e,
        cutoff = cut,
        paper_cut = paper_cut,
        used_fallback = cut != paper_cut,
        met_min_edges = FALSE
      )
    }
  }
  if (!is.null(best)) {
    return(best)
  }
  list(
    edges = data.frame(from = character(0), to = character(0), loglik = numeric(0), stringsAsFactors = FALSE),
    cutoff = NA_real_,
    paper_cut = paper_cut,
    used_fallback = NA,
    met_min_edges = FALSE
  )
}

coreE_pick <- pick_core_edges(core_try_cutoffs_E, NULL, min_edges = min_core_edges)
edges_coreE <- coreE_pick$edges
coreE_cutoff <- coreE_pick$cutoff

coreH_pick <- pick_core_edges(core_try_cutoffs_H, motifsH_core_keep, min_edges = min_core_edges)
edges_coreH <- coreH_pick$edges
coreH_cutoff <- coreH_pick$cutoff

if (!nrow(edges_coreE)) {
  message(
    "Step 12: No core-interaction (E) edges after trying cutoffs ",
    paste(core_try_cutoffs_E, collapse = ", "),
    ". TF_targets may lack high log-likelihood rows after motif projection."
  )
} else {
  if (isTRUE(coreE_pick$used_fallback)) {
    message(
      "Step 12: Paper Fig3E cutoff (", coreE_pick$paper_cut,
      ") below target edge count; using loglik≥", coreE_cutoff,
      " for core-interaction E (min edges=", min_core_edges, ")."
    )
  }
  if (isFALSE(coreE_pick$met_min_edges %||% FALSE) && nrow(edges_coreE)) {
    message(
      "Step 12: Core E has ", nrow(edges_coreE), " edge(s); min ", min_core_edges, " not reached."
    )
  }
}

if (!nrow(edges_coreH)) {
  message(
    "Step 12: No core-interaction (H) edges (Z≥1 motifs) after cutoffs ",
    paste(core_try_cutoffs_H, collapse = ", "), "."
  )
} else {
  if (isTRUE(coreH_pick$used_fallback)) {
    message(
      "Step 12: Paper Fig3H cutoff (", coreH_pick$paper_cut,
      ") below target edge count; using loglik≥", coreH_cutoff,
      " with Z≥1 motifs (min edges=", min_core_edges, ")."
    )
  }
  if (isFALSE(coreH_pick$met_min_edges %||% FALSE) && nrow(edges_coreH)) {
    message(
      "Step 12: Core H has ", nrow(edges_coreH), " edge(s); min ", min_core_edges, " not reached."
    )
  }
}

nodes_coreE <- sort(unique(c(edges_coreE$from, edges_coreE$to)))
nodes_coreH <- sort(unique(c(edges_coreH$from, edges_coreH$to)))

## ---------------------------------------------------------------------------
## GO-theme module nodes/edges for core-interactions plots
## NOTE: must be defined BEFORE first use (coreE/coreH below).
## ---------------------------------------------------------------------------
gsub_ws <- function(x) gsub("\\s+", " ", trimws(x))
go_bp$GO_term_short <- gsub_ws(substr(as.character(go_bp$description), 1L, 55L))

infer_modules <- function(edges_mm) {
  if (is.null(edges_mm) || !nrow(edges_mm)) return(setNames(character(0), character(0)))
  g <- igraph::graph_from_data_frame(edges_mm[, c("from", "to")], directed = FALSE)
  if (igraph::vcount(g) < 2) return(setNames(rep("M1", igraph::vcount(g)), igraph::V(g)$name))
  cl <- igraph::cluster_louvain(g)
  m <- igraph::membership(cl)
  labs <- paste0("M", as.integer(m))
  names(labs) <- names(m)
  labs
}

module_go_theme <- function(motif_nodes, module_map) {
  # Returns df(module, go_label)
  if (!length(motif_nodes)) return(data.frame(module = character(0), go_label = character(0)))
  mod <- module_map[motif_nodes]
  mod[is.na(mod)] <- "M?"
  df <- data.frame(motif = motif_nodes, module = as.character(mod), stringsAsFactors = FALSE)
  gb <- go_bp[go_bp$motif %in% motif_nodes, , drop = FALSE]
  if (!nrow(gb)) {
    return(unique(data.frame(module = unique(df$module), go_label = "GO: none", stringsAsFactors = FALSE)))
  }
  gb$motif <- as.character(gb$motif)
  gb$GO_term_short <- as.character(gb$GO_term_short)
  gb$total_log_likelihood <- suppressWarnings(as.numeric(gb$total_log_likelihood))
  gb <- gb[is.finite(gb$total_log_likelihood), , drop = FALSE]
  gb$module <- df$module[match(gb$motif, df$motif)]
  gb <- gb[!is.na(gb$module), , drop = FALSE]
  # Theme = GO term with maximum summed total_log_likelihood within module
  agg <- stats::aggregate(gb$total_log_likelihood, by = list(module = gb$module, go = gb$GO_term_short), FUN = sum)
  agg <- agg[order(agg$module, -agg$x), , drop = FALSE]
  top <- do.call(rbind, lapply(split(agg, agg$module), function(x) x[1L, , drop = FALSE]))
  data.frame(module = as.character(top$module), go_label = paste0("GO: ", as.character(top$go)), stringsAsFactors = FALSE)
}

build_go_module_nodes_edges <- function(motif_nodes, edges_mm) {
  module_map <- infer_modules(edges_mm)
  theme_df <- module_go_theme(motif_nodes, module_map)
  if (!nrow(theme_df)) return(list(nodes = character(0), edges = data.frame(), module_map = module_map))
  go_nodes <- unique(theme_df$go_label)
  motif_to_go <- data.frame(
    motif = motif_nodes,
    module = as.character(module_map[motif_nodes]),
    stringsAsFactors = FALSE
  )
  motif_to_go$module[is.na(motif_to_go$module)] <- "M?"
  motif_to_go$go_label <- theme_df$go_label[match(motif_to_go$module, theme_df$module)]
  motif_to_go <- motif_to_go[!is.na(motif_to_go$go_label), , drop = FALSE]

  # Reduce clutter: connect only 1 representative motif per module to the GO label.
  if (!is.null(edges_mm) && nrow(edges_mm)) {
    out_strength <- tapply(edges_mm$loglik, edges_mm$from, sum)
    motif_to_go$out_strength <- out_strength[motif_to_go$motif]
    motif_to_go$out_strength[is.na(motif_to_go$out_strength)] <- 0
  } else {
    motif_to_go$out_strength <- 0
  }
  motif_to_go <- motif_to_go[order(motif_to_go$module, -motif_to_go$out_strength), , drop = FALSE]
  motif_to_go <- do.call(rbind, lapply(split(motif_to_go, motif_to_go$module), function(d) d[1L, , drop = FALSE]))

  go_edges <- data.frame(
    from = motif_to_go$motif,
    to = motif_to_go$go_label,
    kind = "go",
    loglik = NA_real_,
    sign = 0L,
    stringsAsFactors = FALSE
  )
  list(nodes = go_nodes, edges = go_edges, module_map = module_map)
}

go_coreE <- build_go_module_nodes_edges(nodes_coreE, edges_coreE)
go_coreH <- build_go_module_nodes_edges(nodes_coreH, edges_coreH)

koE <- color_by_ko(nodes_coreE)
koH <- color_by_ko(nodes_coreH)
col_coreE <- koE$color
names(col_coreE) <- nodes_coreE
col_coreH <- koH$color
names(col_coreH) <- nodes_coreH
bg_coreE <- as.character(koE$group)
bg_coreH <- as.character(koH$group)
names(bg_coreE) <- nodes_coreE
names(bg_coreH) <- nodes_coreH
bg_coreE[is.na(bg_coreE) | !nzchar(bg_coreE)] <- "NA"
bg_coreH[is.na(bg_coreH) | !nzchar(bg_coreH)] <- "NA"

z_coreE <- max_abs_z[nodes_coreE]
z_coreE[is.na(z_coreE)] <- 0
z_coreH <- max_abs_z[nodes_coreH]
z_coreH[is.na(z_coreH)] <- 0

coreE_tag <- sprintf("loglik_ge_%.2g", coreE_cutoff)
coreH_tag <- sprintf("loglik_ge_%.2g_Zge1", coreH_cutoff)

if (nrow(edges_coreE) && length(nodes_coreE) >= 2L) {
  subE <- paste0(
    "Edges: motif→motif (TF_targets); max loglik per pair; loglik≥", coreE_cutoff,
    " (target ≥", min_core_edges, " edges when possible; paper E used 28). ",
    "Node frame color = KO group (EWS/FUS/TAF) where motif has the largest absolute Z vs WT."
  )
  pCoreE <- plot_core_mm_network(
    edges_mm = edges_coreE,
    nodes = nodes_coreE,
    node_color = col_coreE,
    node_group = bg_coreE,
    node_size_z = z_coreE,
    title = "Core motif network (log-lik threshold on TF_targets)",
    subtitle = subE,
    group_palette = ko_palette,
    go_edges = go_coreE$edges,
    go_nodes = go_coreE$nodes
  )
  ggplot2::ggsave(file.path(out_dir, paste0("fig3E_core_interactions_", coreE_tag, ".png")),
                  pCoreE, width = 32, height = 20, dpi = 250)
  ggplot2::ggsave(file.path(out_dir, paste0("fig3E_core_interactions_", coreE_tag, ".pdf")),
                  pCoreE, width = 32, height = 20)
}

if (nrow(edges_coreH) && length(nodes_coreH) >= 2L) {
  subH <- paste0(
    "Edges: motif→motif; loglik≥", coreH_cutoff,
    " AND endpoints in motifs with Z≥1 (paper H used 15). ",
    ifelse(isTRUE(coreH_pick$used_fallback), "Fallback cutoff applied. ", ""),
    "Node frame color = KO group (EWS/FUS/TAF) where motif has the largest absolute Z vs WT."
  )
  pCoreH <- plot_core_mm_network(
    edges_mm = edges_coreH,
    nodes = nodes_coreH,
    node_color = col_coreH,
    node_group = bg_coreH,
    node_size_z = z_coreH,
    title = "Core motif network (log-lik threshold; |Z|≥1 motifs)",
    subtitle = subH,
    group_palette = ko_palette,
    go_edges = go_coreH$edges,
    go_nodes = go_coreH$nodes
  )
  ggplot2::ggsave(file.path(out_dir, paste0("fig3H_core_interactions_", coreH_tag, ".png")),
                  pCoreH, width = 32, height = 20, dpi = 250)
  ggplot2::ggsave(file.path(out_dir, paste0("fig3H_core_interactions_", coreH_tag, ".pdf")),
                  pCoreH, width = 32, height = 20)
}

## TSVs for core networks
if (nrow(edges_coreE)) {
  edges_coreE_out <- edges_coreE
  edges_coreE_out$panel <- "E_core"
  edges_coreE_out$loglik_cutoff <- coreE_cutoff
  edges_coreE_out$paper_cutoff_target <- coreE_pick$paper_cut
  write.table(edges_coreE_out, file = file.path(out_dir, paste0("fig3E_core_interactions_", coreE_tag, "_edges.tsv")),
              sep = "\t", row.names = FALSE, quote = FALSE)
  nodes_coreE_out <- data.frame(
    panel = "E_core",
    node = nodes_coreE,
    best_sample = NA_character_,
    best_group = as.character(bg_coreE[nodes_coreE]),
    z_abs = as.numeric(z_coreE),
    color = as.character(col_coreE),
    loglik_cutoff = coreE_cutoff,
    met_min_edges = isTRUE(coreE_pick$met_min_edges %||% FALSE),
    stringsAsFactors = FALSE
  )
  write.table(nodes_coreE_out, file = file.path(out_dir, paste0("fig3E_core_interactions_", coreE_tag, "_nodes.tsv")),
              sep = "\t", row.names = FALSE, quote = FALSE)
}
if (nrow(edges_coreH)) {
  edges_coreH_out <- edges_coreH
  edges_coreH_out$panel <- "H_core"
  edges_coreH_out$loglik_cutoff <- coreH_cutoff
  edges_coreH_out$paper_cutoff_target <- coreH_pick$paper_cut
  write.table(edges_coreH_out, file = file.path(out_dir, paste0("fig3H_core_interactions_", coreH_tag, "_edges.tsv")),
              sep = "\t", row.names = FALSE, quote = FALSE)
  nodes_coreH_out <- data.frame(
    panel = "H_core",
    node = nodes_coreH,
    best_sample = NA_character_,
    best_group = as.character(bg_coreH[nodes_coreH]),
    z_abs = as.numeric(z_coreH),
    color = as.character(col_coreH),
    loglik_cutoff = coreH_cutoff,
    met_min_edges = isTRUE(coreH_pick$met_min_edges %||% FALSE),
    stringsAsFactors = FALSE
  )
  write.table(nodes_coreH_out, file = file.path(out_dir, paste0("fig3H_core_interactions_", coreH_tag, "_nodes.tsv")),
              sep = "\t", row.names = FALSE, quote = FALSE)
}

## GO BP terms (ISMARA enrichment on predicted targets) for core regulatory motifs — Fig 3E-style supplement.
if (nrow(edges_coreE) && length(nodes_coreE)) {
  go_core_E <- collect_core_go_top(nodes_coreE, go_bp, top_n = 3L)
  if (!is.null(go_core_E) && nrow(go_core_E)) {
    write.table(
      go_core_E,
      file = file.path(out_dir, paste0("fig3E_core_motifs_top_GO_BP_", coreE_tag, ".tsv")),
      sep = "\t",
      row.names = FALSE,
      quote = FALSE
    )
    n_facets <- length(unique(go_core_E$motif))
    ncol_g <- min(4L, max(1L, ceiling(sqrt(n_facets))))
    p_go_E <- ggplot2::ggplot(go_core_E, ggplot2::aes(
      x = stats::reorder(GO_label, total_log_likelihood),
      y = total_log_likelihood
    )) +
      ggplot2::geom_col(fill = "#3F5D92", width = 0.85) +
      ggplot2::facet_wrap(~ motif, scales = "free_y", ncol = ncol_g) +
      ggplot2::coord_flip() +
      ggplot2::theme_bw() +
      ggplot2::labs(
        title = "Top GO biological process (ISMARA) per core-regulatory motif",
        subtitle = paste0(
          "Core motifs from fig3E_core_interactions (loglik≥", coreE_cutoff,
          "). Bars = ISMARA total_log_likelihood for each term."
        ),
        x = NULL,
        y = "total_log_likelihood"
      ) +
      ggplot2::theme(
        axis.text.y = ggplot2::element_text(size = 7),
        strip.text = ggplot2::element_text(face = "bold", size = 9)
      )
    ggplot2::ggsave(
      file.path(out_dir, paste0("fig3E_core_motifs_top_GO_BP_", coreE_tag, ".png")),
      p_go_E,
      width = 12,
      height = max(6, 1.4 * ceiling(n_facets / ncol_g)),
      dpi = 250,
      limitsize = FALSE
    )
    ggplot2::ggsave(
      file.path(out_dir, paste0("fig3E_core_motifs_top_GO_BP_", coreE_tag, ".pdf")),
      p_go_E,
      width = 12,
      height = max(6, 1.4 * ceiling(n_facets / ncol_g)),
      limitsize = FALSE
    )
  }
}
if (nrow(edges_coreH) && length(nodes_coreH)) {
  go_core_H <- collect_core_go_top(nodes_coreH, go_bp, top_n = 3L)
  if (!is.null(go_core_H) && nrow(go_core_H)) {
    write.table(
      go_core_H,
      file = file.path(out_dir, paste0("fig3H_core_motifs_top_GO_BP_", coreH_tag, ".tsv")),
      sep = "\t",
      row.names = FALSE,
      quote = FALSE
    )
    n_facets_h <- length(unique(go_core_H$motif))
    ncol_h <- min(4L, max(1L, ceiling(sqrt(n_facets_h))))
    p_go_H <- ggplot2::ggplot(go_core_H, ggplot2::aes(
      x = stats::reorder(GO_label, total_log_likelihood),
      y = total_log_likelihood
    )) +
      ggplot2::geom_col(fill = "#8B3D6B", width = 0.85) +
      ggplot2::facet_wrap(~ motif, scales = "free_y", ncol = ncol_h) +
      ggplot2::coord_flip() +
      ggplot2::theme_bw() +
      ggplot2::labs(
        title = "Top GO biological process (ISMARA) per core-regulatory motif (Z≥1 filter)",
        subtitle = paste0(
          "Core motifs from fig3H_core_interactions (loglik≥", coreH_cutoff, ")."
        ),
        x = NULL,
        y = "total_log_likelihood"
      ) +
      ggplot2::theme(
        axis.text.y = ggplot2::element_text(size = 7),
        strip.text = ggplot2::element_text(face = "bold", size = 9)
      )
    ggplot2::ggsave(
      file.path(out_dir, paste0("fig3H_core_motifs_top_GO_BP_", coreH_tag, ".png")),
      p_go_H,
      width = 12,
      height = max(6, 1.4 * ceiling(n_facets_h / ncol_h)),
      dpi = 250,
      limitsize = FALSE
    )
    ggplot2::ggsave(
      file.path(out_dir, paste0("fig3H_core_motifs_top_GO_BP_", coreH_tag, ".pdf")),
      p_go_H,
      width = 12,
      height = max(6, 1.4 * ceiling(n_facets_h / ncol_h)),
      limitsize = FALSE
    )
  }
}

## Edge selection for plotting.
## Requirement: nodes = all 40 PCA-selected motifs.
## For edges, use the "top 20 motif–motif interactions" wording literally (like the paper),
## but keep isolated motifs visible as nodes.
edges_df <- edges_df[order(edges_df$loglik, decreasing = TRUE), , drop = FALSE]
top_n_interactions <- 20L
edgesE <- head(edges_df, top_n_interactions)

## Panel H motif filtering: keep only edges where both endpoints have |z|>=1, then top 20.
motifsH <- names(z_nodes)[z_nodes >= 1]
if (length(motifsH) < 2L) motifsH <- motifs_target
edgesH_all <- edges_df[edges_df$from %in% motifsH & edges_df$to %in% motifsH, , drop = FALSE]
edgesH <- head(edgesH_all, top_n_interactions)

## Nodes are ALWAYS the PCA-selected motif set.
nodesE <- motifs_target
nodesH <- motifs_target

edgesE_p <- edgesE
edgesH_p <- edgesH
edgesE_p$kind <- "mm"
edgesH_p$kind <- "mm"

## Attach GO nodes (dotted motif->GO edges) for motifs that have GO enrichment
## GO logic update:
## Instead of assigning each motif its single top GO term, we infer a GO "theme"
## for each motif community/module and connect motifs to the module GO node.
## (Helper functions are defined earlier, before their first use.)

goE <- build_go_module_nodes_edges(nodesE, edgesE_p)
goH <- build_go_module_nodes_edges(nodesH, edgesH_p)

node_meta <- function(nodes) {
  ko <- color_by_ko(nodes)
  bestg <- as.character(ko$group)
  bestg[is.na(bestg) | !nzchar(bestg)] <- "NA"
  zabs <- as.numeric(z_nodes[nodes])
  zabs[is.na(zabs)] <- 0
  pt <- as.numeric(t_pc2[nodes])
  pt[is.na(pt)] <- 0.5
  labs <- node_labels[nodes]
  missing_lab <- is.na(labs) | !nzchar(as.character(labs))
  if (any(missing_lab)) {
    labs[missing_lab] <- nodes[missing_lab]
  }
  colorE <- as.character(ko$color)
  colorE[is.na(colorE) | !nzchar(colorE)] <- "#999999"
  colorH <- as.character(panelH_cols[nodes])
  colorH[is.na(colorH)] <- "#00BCD4"
  labs_plot <- labs
  labs_tsv <- gsub("\n", " | ", as.character(labs_plot), fixed = TRUE)
  data.frame(
    node = nodes,
    node_type = "motif",
    best_sample = NA_character_,
    best_group = bestg,
    z_abs = zabs,
    panelH_t = pt,
    label = labs_tsv,       # TSV-safe label (no newlines)
    label_plot = labs_plot, # Plot label (with newlines)
    colorE = colorE,
    colorH = colorH,
    stringsAsFactors = FALSE
  )
}

nodesE_df <- node_meta(nodesE)
nodesH_df <- node_meta(nodesH)

go_node_meta <- function(go_nodes) {
  if (!length(go_nodes)) {
    return(data.frame(
      node = character(0),
      node_type = character(0),
      best_sample = character(0),
      best_group = character(0),
      z_abs = numeric(0),
      panelH_t = numeric(0),
      label = character(0),
      label_plot = character(0),
      colorE = character(0),
      colorH = character(0),
      stringsAsFactors = FALSE
    ))
  }
  data.frame(
    node = go_nodes,
    node_type = "go",
    best_sample = NA_character_,
    best_group = NA_character_,
    z_abs = 0,
    panelH_t = 0.5,
    label = go_nodes,
    label_plot = go_nodes,
    colorE = "#4D4D4D",
    colorH = "#4D4D4D",
    stringsAsFactors = FALSE
  )
}

nodesE_df_all <- rbind(nodesE_df, go_node_meta(goE$nodes))
nodesH_df_all <- rbind(nodesH_df, go_node_meta(goH$nodes))

edges_plot_df <- function(edges, nodes_df) {
  edges[edges$from %in% nodes_df$node & edges$to %in% nodes_df$node, , drop = FALSE]
}

edgesE_all <- rbind(
  edgesE_p[, c("from", "to", "loglik", "sign", "kind")],
  goE$edges[, c("from", "to", "loglik", "sign", "kind")]
)
edgesH_all <- rbind(
  edgesH_p[, c("from", "to", "loglik", "sign", "kind")],
  goH$edges[, c("from", "to", "loglik", "sign", "kind")]
)

## GO text already embedded in node labels (motif + GO term).

gE <- graph_from_data_frame(edgesE_all, directed = TRUE)
# Ensure ALL PCA-selected motifs are present as vertices (even if isolated)
missing_v_E <- setdiff(nodesE, igraph::V(gE)$name)
if (length(missing_v_E)) {
  gE <- igraph::add_vertices(gE, nv = length(missing_v_E), name = missing_v_E)
}
V(gE)$node_type <- nodesE_df_all$node_type[match(V(gE)$name, nodesE_df_all$node)]
V(gE)$color <- nodesE_df_all$colorE[match(V(gE)$name, nodesE_df_all$node)]
V(gE)$label <- nodesE_df_all$label_plot[match(V(gE)$name, nodesE_df_all$node)]
V(gE)$size  <- ifelse(V(gE)$node_type == "go", 2.5, pmax(2, sqrt(nodesE_df_all$z_abs[match(V(gE)$name, nodesE_df_all$node)])))

e_kind_E <- igraph::edge_attr(gE, "kind")
e_ll_E <- igraph::edge_attr(gE, "loglik")
e_sign_E <- igraph::edge_attr(gE, "sign")
edge_width_E <- ifelse(e_kind_E == "go", 0.5, scales::rescale(as.numeric(e_ll_E), to = c(0.6, 2.8)))
edge_lty_E <- ifelse(e_kind_E == "go", "dotted", "solid")
gE <- igraph::set_edge_attr(gE, "edge_width", value = edge_width_E)
gE <- igraph::set_edge_attr(gE, "edge_lty", value = edge_lty_E)

out_sub <- file.path(out_dir, "")
dir.create(out_sub, showWarnings = FALSE, recursive = TRUE)

pE_layout <- ggraph::create_layout(gE, layout = "fr")
# Build edge coordinates explicitly (avoid ggraph::get_edges differences across versions)
edgesE_df <- edgesE_all
edgesE_df$sign <- as.integer(igraph::edge_attr(gE, "sign"))
edgesE_df$kind <- as.character(igraph::edge_attr(gE, "kind"))
edgesE_df$edge_width <- as.numeric(igraph::edge_attr(gE, "edge_width"))
edgesE_df$edge_lty <- as.character(igraph::edge_attr(gE, "edge_lty"))
edgesE_df$x <- pE_layout$x[match(edgesE_df$from, pE_layout$name)]
edgesE_df$y <- pE_layout$y[match(edgesE_df$from, pE_layout$name)]
edgesE_df$xend <- pE_layout$x[match(edgesE_df$to, pE_layout$name)]
edgesE_df$yend <- pE_layout$y[match(edgesE_df$to, pE_layout$name)]
edgesE_df <- edgesE_df[is.finite(edgesE_df$x) & is.finite(edgesE_df$y) & is.finite(edgesE_df$xend) & is.finite(edgesE_df$yend), , drop = FALSE]

## shorten_edge_ends / add_tbars are defined above (before plot_core_mm_network).

e_mm <- edgesE_df[edgesE_df$kind == "mm", , drop = FALSE]
e_go <- edgesE_df[edgesE_df$kind == "go", , drop = FALSE]
e_act <- e_mm[e_mm$sign >= 0, , drop = FALSE]
e_rep <- e_mm[e_mm$sign < 0, , drop = FALSE]
# Shorten endpoints so arrow/T don't overlap node circles
edge_gap_E <- 0.018 * diff(range(pE_layout$x, na.rm = TRUE))
e_act <- shorten_edge_ends(e_act, gap = edge_gap_E)
e_rep <- shorten_edge_ends(e_rep, gap = edge_gap_E)
# Narrower T-bars
e_rep <- add_tbars(e_rep, tlen = 0.010 * diff(range(pE_layout$x, na.rm = TRUE)))

pE <- ggplot() +
  # GO dotted association edges (black dotted arrows)
  geom_segment(
    data = e_go,
    aes(x = x, y = y, xend = xend, yend = yend),
    color = "#000000",
    linewidth = 0.7,
    linetype = "dotted",
    alpha = 0.9,
    arrow = grid::arrow(length = grid::unit(2.8, "mm"), type = "closed")
  ) +
  # Activating edges: arrow
  geom_segment(
    data = e_act,
    aes(x = x, y = y, xend = xend_draw, yend = yend_draw),
    color = "#000000",
    linewidth = 0.7,
    alpha = 0.98,
    arrow = grid::arrow(length = grid::unit(3.2, "mm"), type = "closed")
  ) +
  # Repressing edges: line + T-bar
  geom_segment(
    data = e_rep,
    aes(x = x, y = y, xend = xend_draw, yend = yend_draw),
    color = "#000000",
    linewidth = 0.7,
    alpha = 0.98
  ) +
  geom_segment(
    data = e_rep,
    aes(x = tx1, y = ty1, xend = tx2, yend = ty2),
    color = "#000000",
    linewidth = 0.9,
    alpha = 1
  ) +
  # Nodes
  ggraph::geom_node_point(
    data = pE_layout,
    aes(x = x, y = y),
    color = "white",
    size = 5.2,
    stroke = 1.4
  ) +
  ggraph::geom_node_point(
    data = pE_layout[pE_layout$node_type == "motif", , drop = FALSE],
    aes(x = x, y = y, colour = I(color)),
    fill = "white",
    shape = 21,
    size = 5.2,
    stroke = 1.4,
    show.legend = FALSE
  ) +
  ggraph::geom_node_text(
    data = pE_layout[pE_layout$node_type == "motif", , drop = FALSE],
    aes(x = x, y = y, label = label),
    size = 3.5,
    fontface = "bold",
    color = "#101010",
    vjust = -1.2,
    show.legend = FALSE
  ) +
  ggraph::geom_node_label(
    data = pE_layout[pE_layout$node_type == "go", , drop = FALSE],
    aes(x = x, y = y, label = label),
    size = 3.2,
    fill = "white",
    color = "#3F3F3F",
    label.size = 0.25,
    label.r = grid::unit(0.12, "lines"),
    show.legend = FALSE
  ) +
  coord_equal() +
  theme_void() +
  ggplot2::ggtitle(
    "Fig 3E-like core motif network (top 20 motif-motif interactions)",
    subtitle = "All edges are black and same width. Activators end with arrowhead; repressors end with a T-bar. Dotted arrows = motif→module GO-theme association. Motif outline = sample with best PCA PC1/PC2 cosine to motif (lighter = different replicate within condition)."
  )

gH <- graph_from_data_frame(edgesH_all, directed = TRUE)
# Ensure ALL PCA-selected motifs are present as vertices (even if isolated)
missing_v_H <- setdiff(nodesH, igraph::V(gH)$name)
if (length(missing_v_H)) {
  gH <- igraph::add_vertices(gH, nv = length(missing_v_H), name = missing_v_H)
}
V(gH)$node_type <- nodesH_df_all$node_type[match(V(gH)$name, nodesH_df_all$node)]
V(gH)$color <- nodesH_df_all$colorH[match(V(gH)$name, nodesH_df_all$node)]
V(gH)$label <- nodesH_df_all$label_plot[match(V(gH)$name, nodesH_df_all$node)]
V(gH)$size  <- ifelse(V(gH)$node_type == "go", 2.5, pmax(2, sqrt(nodesH_df_all$z_abs[match(V(gH)$name, nodesH_df_all$node)])))

e_kind_H <- igraph::edge_attr(gH, "kind")
e_ll_H <- igraph::edge_attr(gH, "loglik")
edge_width_H <- ifelse(e_kind_H == "go", 0.5, scales::rescale(as.numeric(e_ll_H), to = c(0.6, 2.8)))
edge_lty_H <- ifelse(e_kind_H == "go", "dotted", "solid")
gH <- igraph::set_edge_attr(gH, "edge_width", value = edge_width_H)
gH <- igraph::set_edge_attr(gH, "edge_lty", value = edge_lty_H)

pH_layout <- ggraph::create_layout(gH, layout = "fr")
edgesH_df <- edgesH_all
edgesH_df$sign <- as.integer(igraph::edge_attr(gH, "sign"))
edgesH_df$kind <- as.character(igraph::edge_attr(gH, "kind"))
edgesH_df$edge_width <- as.numeric(igraph::edge_attr(gH, "edge_width"))
edgesH_df$edge_lty <- as.character(igraph::edge_attr(gH, "edge_lty"))
edgesH_df$x <- pH_layout$x[match(edgesH_df$from, pH_layout$name)]
edgesH_df$y <- pH_layout$y[match(edgesH_df$from, pH_layout$name)]
edgesH_df$xend <- pH_layout$x[match(edgesH_df$to, pH_layout$name)]
edgesH_df$yend <- pH_layout$y[match(edgesH_df$to, pH_layout$name)]
edgesH_df <- edgesH_df[is.finite(edgesH_df$x) & is.finite(edgesH_df$y) & is.finite(edgesH_df$xend) & is.finite(edgesH_df$yend), , drop = FALSE]

eH_mm <- edgesH_df[edgesH_df$kind == "mm", , drop = FALSE]
eH_go <- edgesH_df[edgesH_df$kind == "go", , drop = FALSE]
eH_act <- eH_mm[eH_mm$sign >= 0, , drop = FALSE]
eH_rep <- eH_mm[eH_mm$sign < 0, , drop = FALSE]
edge_gap_H <- 0.018 * diff(range(pH_layout$x, na.rm = TRUE))
eH_act <- shorten_edge_ends(eH_act, gap = edge_gap_H)
eH_rep <- shorten_edge_ends(eH_rep, gap = edge_gap_H)
eH_rep <- add_tbars(eH_rep, tlen = 0.010 * diff(range(pH_layout$x, na.rm = TRUE)))

pH <- ggplot() +
  geom_segment(
    data = eH_go,
    aes(x = x, y = y, xend = xend, yend = yend),
    color = "#000000",
    linewidth = 0.7,
    linetype = "dotted",
    alpha = 0.9,
    arrow = grid::arrow(length = grid::unit(2.8, "mm"), type = "closed")
  ) +
  geom_segment(
    data = eH_act,
    aes(x = x, y = y, xend = xend_draw, yend = yend_draw),
    color = "#000000",
    linewidth = 0.7,
    alpha = 0.98,
    arrow = grid::arrow(length = grid::unit(3.2, "mm"), type = "closed")
  ) +
  geom_segment(
    data = eH_rep,
    aes(x = x, y = y, xend = xend_draw, yend = yend_draw),
    color = "#000000",
    linewidth = 0.7,
    alpha = 0.98
  ) +
  geom_segment(
    data = eH_rep,
    aes(x = tx1, y = ty1, xend = tx2, yend = ty2),
    color = "#000000",
    linewidth = 0.9,
    alpha = 1
  ) +
  ggraph::geom_node_point(
    data = pH_layout,
    aes(x = x, y = y),
    color = "white",
    size = 5.2,
    stroke = 1.4
  ) +
  ggraph::geom_node_point(
    data = pH_layout[pH_layout$node_type == "motif", , drop = FALSE],
    aes(x = x, y = y, colour = I(color)),
    fill = "white",
    shape = 21,
    size = 5.2,
    stroke = 1.4,
    show.legend = FALSE
  ) +
  ggraph::geom_node_text(
    data = pH_layout[pH_layout$node_type == "motif", , drop = FALSE],
    aes(x = x, y = y, label = label),
    size = 3.5,
    fontface = "bold",
    color = "#101010",
    vjust = -1.2,
    show.legend = FALSE
  ) +
  ggraph::geom_node_label(
    data = pH_layout[pH_layout$node_type == "go", , drop = FALSE],
    aes(x = x, y = y, label = label),
    size = 3.2,
    fill = "white",
    color = "#3F3F3F",
    label.size = 0.25,
    label.r = grid::unit(0.12, "lines"),
    show.legend = FALSE
  ) +
  coord_equal() +
  theme_void() +
  ggplot2::ggtitle(
    "Fig 3H-like core motif network (top 20 motif-motif interactions; |z|>=1 filter)",
    subtitle = "All edges are black and same width. Activators end with arrowhead; repressors end with a T-bar. Dotted arrows = motif→module GO-theme association. Motif outline = best PC1/PC2 cosine sample per motif (see panel E subtitle)."
  )

## ---------------------------------------------------------------------------
## Embed ISMARA profile plots under motif nodes (from ismara_report/profiles/*/profile.png)
## ---------------------------------------------------------------------------
add_profiles_under_nodes <- function(p,
                                     layout_df,
                                     nodes_meta_df,
                                     which_types = "motif",
                                     width_frac = 0.075,
                                     height_frac = 0.050,
                                     y_offset_frac = 0.14,
                                     profile_alpha = 0.75,
                                     border_lwd = 1.35) {
  df <- layout_df
  if (!("node_type" %in% names(df))) return(p)
  df <- df[df$node_type %in% which_types, , drop = FALSE]
  if (!nrow(df)) return(p)

  xr <- range(layout_df$x, finite = TRUE)
  yr <- range(layout_df$y, finite = TRUE)
  w <- diff(xr) * width_frac
  h <- diff(yr) * height_frac
  yoff <- diff(yr) * y_offset_frac
  
  box_df <- data.frame(
    xmin = numeric(0), xmax = numeric(0),
    ymin = numeric(0), ymax = numeric(0),
    border_col = character(0),
    stringsAsFactors = FALSE
  )

  for (i in seq_len(nrow(df))) {
    motif <- df$name[i]
    f1 <- file.path(ismara_profiles_dir, motif, "profile.png")
    if (!file.exists(f1)) next
    img <- tryCatch(png::readPNG(f1), error = function(e) NULL)
    if (is.null(img)) next
    x <- df$x[i]
    y <- df$y[i] - yoff
    
    border_col <- nodes_meta_df$colorE[match(motif, nodes_meta_df$node)]
    if (is.na(border_col) || !nzchar(border_col)) border_col <- "#000000"
    box_df <- rbind(
      box_df,
      data.frame(
        xmin = x - w, xmax = x + w,
        ymin = y - h, ymax = y + h,
        border_col = border_col,
        stringsAsFactors = FALSE
      )
    )
    
    g <- grid::rasterGrob(img, interpolate = TRUE, gp = grid::gpar(alpha = profile_alpha))
    p <- p + ggplot2::annotation_custom(
      grob = g,
      xmin = x - w, xmax = x + w,
      ymin = y - h, ymax = y + h
    )
  }
  
  if (nrow(box_df)) {
    p <- p +
      ggplot2::geom_rect(
        data = box_df,
        aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
        inherit.aes = FALSE,
        fill = NA,
        linewidth = border_lwd,
        color = box_df$border_col
      )
  }
  
  p
}

## ---------------------------------------------------------------------------
## Place profiles OUTSIDE the network (right-side panel)
## ---------------------------------------------------------------------------
compose_with_profile_panel <- function(p_network, layout_df, nodes_meta_df, motifs_for_profiles) {
  # Give profiles more real estate (40 profiles is a lot).
  left_w <- 0.52
  right_x0 <- 0.54
  right_w <- 0.46
  pad <- 0.01

  xr <- range(layout_df$x, finite = TRUE)
  yr <- range(layout_df$y, finite = TRUE)
  nx <- (layout_df$x - xr[1]) / (xr[2] - xr[1] + 1e-9)
  ny <- (layout_df$y - yr[1]) / (yr[2] - yr[1] + 1e-9)
  node_map <- data.frame(
    motif = layout_df$name,
    x = nx * left_w,
    y = ny,
    stringsAsFactors = FALSE
  )

  motifs_for_profiles <- motifs_for_profiles[motifs_for_profiles %in% node_map$motif]
  if (!length(motifs_for_profiles)) return(cowplot::ggdraw(p_network))

  cols <- 3L
  rows <- ceiling(length(motifs_for_profiles) / cols)
  cell_w <- (right_w - 2 * pad) / cols
  cell_h <- (1 - 2 * pad) / rows

  g <- cowplot::ggdraw() +
    cowplot::draw_plot(p_network, x = 0, y = 0, width = left_w, height = 1) +
    cowplot::draw_text(
      "Profile dot order: EWSR1  →  FUS  →  TAF15  →  WT",
      x = right_x0 + right_w / 2,
      y = 0.995,
      size = 10,
      fontface = "bold",
      color = "black"
    )

  for (i in seq_along(motifs_for_profiles)) {
    m <- motifs_for_profiles[i]
    r <- (i - 1L) %/% cols
    c <- (i - 1L) %% cols
    x0 <- right_x0 + pad + c * cell_w
    y0 <- 1 - pad - (r + 1) * cell_h
    yc <- y0 + cell_h * 0.5

    f1 <- file.path(ismara_profiles_dir, m, "profile_small.png")
    if (!file.exists(f1)) {
      f1 <- file.path(ismara_profiles_dir, m, "profile.png")
    }
    if (!file.exists(f1)) next
    img <- tryCatch(png::readPNG(f1), error = function(e) NULL)
    if (is.null(img)) next
    # Keep lines crisp (avoid blur)
    grob <- grid::rasterGrob(img, interpolate = FALSE)

    col_border <- nodes_meta_df$colorE[match(m, nodes_meta_df$node)]
    if (is.na(col_border) || !nzchar(col_border)) col_border <- "#000000"

    nxy <- node_map[match(m, node_map$motif), ]
    if (nrow(nxy) && is.finite(nxy$x) && is.finite(nxy$y)) {
      g <- g + cowplot::draw_line(
        x = c(nxy$x, x0),
        y = c(nxy$y, yc),
        color = "black",
        size = 0.2,
        alpha = 0.12
      )
    }

    g <- g +
      cowplot::draw_text(m, x = x0 + cell_w * 0.5, y = y0 + cell_h + 0.002,
                         size = 8, fontface = "bold", color = "black") +
      cowplot::draw_grob(grob, x = x0, y = y0, width = cell_w, height = cell_h, scale = 1) +
      cowplot::draw_plot(
        ggplot2::ggplot() +
          ggplot2::geom_rect(
            ggplot2::aes(xmin = 0, xmax = 1, ymin = 0, ymax = 1),
            fill = NA,
            color = col_border,
            linewidth = 1.4
          ) +
          ggplot2::coord_cartesian(xlim = c(0, 1), ylim = c(0, 1), expand = FALSE) +
          ggplot2::theme_void(),
        x = x0, y = y0, width = cell_w, height = cell_h
      )
  }

  g
}

# Replace in-network profile overlays with external profile panel.
pE <- compose_with_profile_panel(pE, pE_layout, nodesE_df_all, motifs_target)
pH <- compose_with_profile_panel(pH, pH_layout, nodesH_df_all, motifs_target)

## ---------------------------------------------------------------------------
## Write outputs
## ---------------------------------------------------------------------------
edges_out <- rbind(
  data.frame(panel = "E", edgesE_p),
  data.frame(panel = "H", edgesH_p)
)
write.table(edges_out, file = file.path(out_dir, "fig3_core_network_edges.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

nodes_out <- rbind(
  data.frame(panel = "E", nodesE_df_all),
  data.frame(panel = "H", nodesH_df_all)
)
nodes_out$label_plot <- NULL
write.table(nodes_out, file = file.path(out_dir, "fig3_core_network_nodes.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)

ggplot2::ggsave(file.path(out_dir, "fig3E_core_network_like.png"), pE, width = 32, height = 20, dpi = 250)
ggplot2::ggsave(file.path(out_dir, "fig3E_core_network_like.pdf"), pE, width = 32, height = 20)
ggplot2::ggsave(file.path(out_dir, "fig3H_core_network_like.png"), pH, width = 32, height = 20, dpi = 250)
ggplot2::ggsave(file.path(out_dir, "fig3H_core_network_like.pdf"), pH, width = 32, height = 20)

message("Step 12 complete. Outputs written to: ", out_dir)

