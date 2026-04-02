## 13_fig3_core_networks_shared_GO_terms.R
## Add GO-term nodes to the Fig3E core-interactions network by selecting a
## minimal/shared GO-term set across represented motifs.
##
## User rule implemented:
## - Prefer GO terms that are associated with the largest number of motifs.
## - Each motif must be associated with at least one GO term.
## - A motif may be associated with multiple terms only if those terms are shared
##   with other motifs (i.e. support >= 2 among represented motifs).
## - If a motif has no shared terms with any other motif, it is assigned its own
##   top term (unique fallback) so every motif has >= 1 term.
##
## Inputs (produced by step 12):
## - fig3E_core_interactions_loglik_ge_<k>_{nodes,edges}.tsv
## - GO_ISMARA_parsed*.tsv (ISMARA GO enrichment on predicted targets)
##
## Outputs:
## - fig3E_core_interactions_loglik_ge_<k>_shared_GO_terms.pdf/png
## - fig3E_core_interactions_loglik_ge_<k>_shared_GO_terms_motif_to_GO.tsv
## - fig3E_core_interactions_loglik_ge_<k>_shared_GO_terms_selected_terms.tsv
##
## Requires (pipeline mode):
## - When run via `ISMARA_main.R`, this script uses cfg_shared/cfg/output_dir already
##   present in the global environment.
## Standalone mode:
## - If those objects are missing, we try to load the shared config YAML and utilities
##   in the same way as `ISMARA_main.R` does.

if (!exists("cfg_shared", envir = .GlobalEnv) ||
    !exists("cfg", envir = .GlobalEnv) ||
    !exists("output_dir", envir = .GlobalEnv)) {
  suppressPackageStartupMessages(library(yaml))
  args <- commandArgs(trailingOnly = TRUE)
  script_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NULL)
  if (is.null(script_dir) || !nzchar(script_dir)) {
    # fallback for non --file invocation
    script_dir <- getwd()
  }
  default_cfg <- file.path(script_dir, "..", "shared", "config.yml")
  config_path <- if (length(args) >= 1L) args[1L] else default_cfg
  if (!file.exists(config_path)) {
    stop(
      "Config file not found: ", config_path, "\n",
      "Run as: Rscript 13_fig3_core_networks_shared_GO_terms.R ../shared/config.yml"
    )
  }
  config_path <- normalizePath(config_path, mustWork = TRUE)
  cfg_shared <- yaml::read_yaml(config_path)
  if (is.null(cfg_shared$ismara)) stop("Shared config must contain an 'ismara' section.")
  cfg <- cfg_shared$ismara

  project_root <- cfg_shared$project_roots$ismara
  pipeline_root <- cfg_shared$pipeline_roots$ismara
  if (is.null(project_root) || !nzchar(project_root)) stop("project_roots$ismara missing in config.")
  if (is.null(pipeline_root) || !nzchar(pipeline_root)) stop("pipeline_roots$ismara missing in config.")
  project_root <- normalizePath(project_root, mustWork = FALSE)
  pipeline_root <- normalizePath(pipeline_root, mustWork = FALSE)

  shared_utils_path <- file.path(dirname(pipeline_root), "shared", "99_utils.R")
  if (!file.exists(shared_utils_path)) stop("Could not find shared/99_utils.R at: ", shared_utils_path)
  source(shared_utils_path)

  # Reuse main's output_dir convention
  output_dir <- file.path(project_root, "output", "ISMARA")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

  assign("cfg_shared", cfg_shared, envir = .GlobalEnv)
  assign("cfg", cfg, envir = .GlobalEnv)
  assign("output_dir", output_dir, envir = .GlobalEnv)
}

suppressPackageStartupMessages({
  library(ggplot2)
  library(igraph)
  library(ggraph)
  library(png)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

ko_palette_from_config <- function(cfg_shared) {
  if (is.null(cfg_shared) || is.null(cfg_shared$colors)) {
    stop("cfg_shared$colors is required for EWS/FUS/TAF legend colors in Fig3 GO network plot.")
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

ensure_dir_local <- function(...) {
  p <- file.path(...)
  dir.create(p, showWarnings = FALSE, recursive = TRUE)
  p
}

strip_digits <- function(x) sub("[0-9]+$", "", x)
gsub_ws <- function(x) gsub("\\s+", " ", trimws(as.character(x)))

wrap_words <- function(x, words_per_line = 4L, max_lines = 6L) {
  x <- gsub_ws(x)
  if (is.na(x) || !nzchar(x)) return("")
  w <- strsplit(x, " ", fixed = TRUE)[[1L]]
  w <- w[nzchar(w)]
  if (!length(w)) return("")
  chunks <- split(w, ceiling(seq_along(w) / words_per_line))
  lines <- vapply(chunks, function(z) paste(z, collapse = " "), character(1L))
  if (length(lines) > max_lines) {
    lines <- c(lines[seq_len(max_lines - 1L)], paste0(lines[[max_lines]], "…"))
  }
  paste(lines, collapse = "\n")
}

message("Step 13: shared GO-term selection + re-plot core interactions")

## ---------------------------------------------------------------------------
## Locate step 12 outputs (we default to the same folder step 12 writes into)
## ---------------------------------------------------------------------------
step02_dir <- file.path(output_dir, "02_pca_svd_qc")
out_dir <- ensure_dir_local(step02_dir, "motif_maps", "fig3_core_networks")

core_tag <- cfg$fig3_core_go_tag %||% "loglik_ge_3"
nodes_tsv <- file.path(out_dir, paste0("fig3E_core_interactions_", core_tag, "_nodes.tsv"))
edges_tsv <- file.path(out_dir, paste0("fig3E_core_interactions_", core_tag, "_edges.tsv"))
if (!file.exists(nodes_tsv) || !file.exists(edges_tsv)) {
  stop(
    "Missing core-interactions TSVs for tag ", core_tag, "\n",
    "Expected:\n- ", nodes_tsv, "\n- ", edges_tsv, "\n",
    "Tip: set cfg$fig3_core_go_tag to one of: loglik_ge_2, loglik_ge_3, loglik_ge_4, loglik_ge_6"
  )
}

tf_targets_dir <- "/hdd/home/roman/FETseq/ISMARA/TF_targets/targets_0.0"
ismara_profiles_dir <- "/hdd/home/roman/FETseq/ISMARA/report/ismara_report/profiles"
go_parsed_tsv <- file.path("/hdd/home/roman/FETseq/ISMARA/report", "GO_ISMARA_parsed.tsv")
if (!file.exists(go_parsed_tsv)) {
  go_parsed_tsv <- file.path("/hdd/home/roman/FETseq/ISMARA/report", "GO_ISMARA_parsed_with_genes.tsv")
}
if (!file.exists(go_parsed_tsv)) stop("GO parsed TSV not found: ", go_parsed_tsv)

## We need activities only for edge sign (activation/repression). Keep same inputs as step 12.
activity_rds <- file.path(output_dir, "01_input", "ISMARA_activity_matrix.rds")
if (!file.exists(activity_rds)) stop("Missing activity matrix rds: ", activity_rds)
ACT_MAT <- readRDS(activity_rds)

## ---------------------------------------------------------------------------
## Load nodes/edges for the Fig3E "core interactions" network
## ---------------------------------------------------------------------------
nodes_df <- read.delim(nodes_tsv, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
edges_df <- read.delim(edges_tsv, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
if (!all(c("node", "best_group", "color") %in% colnames(nodes_df))) {
  stop("Unexpected nodes TSV schema: ", nodes_tsv)
}
if (!all(c("from", "to", "loglik") %in% colnames(edges_df))) {
  stop("Unexpected edges TSV schema: ", edges_tsv)
}

motifs <- unique(as.character(nodes_df$node))
motifs <- motifs[!is.na(motifs) & nzchar(motifs)]
if (length(motifs) < 2L) stop("Too few motifs in nodes TSV: ", nodes_tsv)

edges_mm <- edges_df[, c("from", "to", "loglik"), drop = FALSE]
edges_mm$from <- as.character(edges_mm$from)
edges_mm$to <- as.character(edges_mm$to)
edges_mm$loglik <- suppressWarnings(as.numeric(edges_mm$loglik))
edges_mm <- edges_mm[edges_mm$from %in% motifs & edges_mm$to %in% motifs & is.finite(edges_mm$loglik), , drop = FALSE]

node_color <- setNames(as.character(nodes_df$color), as.character(nodes_df$node))
node_group <- setNames(as.character(nodes_df$best_group), as.character(nodes_df$node))
node_zabs  <- setNames(suppressWarnings(as.numeric(nodes_df$z_abs %||% nodes_df$z)), as.character(nodes_df$node))
node_zabs[!is.finite(node_zabs)] <- 0

## ---------------------------------------------------------------------------
## GO enrichment input (ISMARA parsed) -> per motif top terms
## ---------------------------------------------------------------------------
go <- read.delim(go_parsed_tsv, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
need_go <- c("motif", "category", "description", "total_log_likelihood")
if (!all(need_go %in% colnames(go))) {
  stop("GO parsed TSV missing required columns. Found: ", paste(colnames(go), collapse = ", "))
}
go$motif <- as.character(go$motif)
go$category <- as.character(go$category)
go$description <- gsub_ws(go$description)
go$total_log_likelihood <- suppressWarnings(as.numeric(go$total_log_likelihood))

go_bp <- go[go$category %in% c("biological_process", "biological_process ", "BP"), , drop = FALSE]
if (!nrow(go_bp)) go_bp <- go
go_bp <- go_bp[is.finite(go_bp$total_log_likelihood) & !is.na(go_bp$motif) & nzchar(go_bp$motif), , drop = FALSE]

go_bp <- go_bp[go_bp$motif %in% motifs, , drop = FALSE]
if (!nrow(go_bp)) {
  stop("No GO enrichment rows in GO_ISMARA_parsed for motifs in this core network (tag=", core_tag, ").")
}

## One GO term per row: canonical ID + first ISMARA clause only (no 72-char truncation).
first_clause_desc <- function(description) {
  d <- gsub_ws(description)
  m <- regexec("^(.+?)\\(GO:[0-9]+\\)", d)
  parts <- regmatches(d, m)[[1]]
  if (length(parts) >= 2L) return(gsub_ws(parts[2L]))
  gsub_ws(sub("\\s*\\(GO:.*$", "", d))
}

resolve_go_id <- function(term_id_col, description) {
  tid <- if (is.na(term_id_col) || !nzchar(as.character(term_id_col))) {
    NA_character_
  } else {
    gsub_ws(as.character(term_id_col))
  }
  if (!is.na(tid) && grepl("^GO:[0-9]+$", tid)) return(tid)
  rem <- regexpr("GO:[0-9]+", description)
  if (rem[1L] > 0L) return(regmatches(description, rem)[1L])
  NA_character_
}

term_id_vec <- if ("term_id" %in% names(go_bp)) go_bp$term_id else rep(NA_character_, nrow(go_bp))
go_bp$go_id <- vapply(seq_len(nrow(go_bp)), function(i) {
  resolve_go_id(term_id_vec[i], go_bp$description[i])
}, character(1L))
go_bp$term_label <- vapply(go_bp$description, first_clause_desc, character(1L))
go_bp <- go_bp[grepl("^GO:[0-9]+$", go_bp$go_id), , drop = FALSE]
go_bp <- go_bp[!is.na(go_bp$term_label) & nzchar(go_bp$term_label), , drop = FALSE]
if (!nrow(go_bp)) {
  stop("No rows with a resolvable GO:ID after parsing GO_ISMARA_parsed for these motifs.")
}

## At most one row per (motif, go_id): keep best total_log_likelihood.
go_bp <- go_bp[order(go_bp$motif, go_bp$go_id, -go_bp$total_log_likelihood), , drop = FALSE]
go_bp <- go_bp[!duplicated(go_bp[, c("motif", "go_id")]), , drop = FALSE]

## Keep a bounded candidate list per motif for stability and speed.
top_terms_per_motif <- as.integer(cfg$fig3_core_go_top_terms_per_motif %||% 25L)
if (!is.finite(top_terms_per_motif) || top_terms_per_motif < 5L) top_terms_per_motif <- 25L

go_top <- do.call(rbind, lapply(split(go_bp, go_bp$motif), function(d) {
  head(d, top_terms_per_motif)
}))
go_top <- as.data.frame(go_top, stringsAsFactors = FALSE)

## ---------------------------------------------------------------------------
## Shared GO-term selection under user rule (greedy cover + unique fallback)
## ---------------------------------------------------------------------------
select_shared_go_terms <- function(go_top_df, motifs) {
  motifs <- unique(as.character(motifs))
  motifs <- motifs[!is.na(motifs) & nzchar(motifs)]

  # motif -> go_id (candidates)
  m2t <- split(go_top_df$go_id, go_top_df$motif)
  m2t <- lapply(m2t, function(x) unique(as.character(x)))

  # Ensure all motifs have at least one candidate go_id
  missing <- setdiff(motifs, names(m2t))
  if (length(missing)) {
    for (m in missing) m2t[[m]] <- character(0)
  }

  # go_id -> motifs (support) + score (sum of loglik over rows)
  t2m <- split(go_top_df$motif, go_top_df$go_id)
  t2m <- lapply(t2m, function(x) sort(unique(as.character(x))))
  term_score <- tapply(go_top_df$total_log_likelihood, go_top_df$go_id, sum, na.rm = TRUE)

  uncovered <- setNames(rep(TRUE, length(motifs)), motifs)
  selected_terms <- character(0)

  # Greedy: pick go_id that covers the most uncovered motifs; tiebreak by summed loglik.
  while (any(uncovered)) {
    # candidate go_ids that cover >= 2 motifs (shared only)
    shared_terms <- names(t2m)[vapply(t2m, length, integer(1L)) >= 2L]
    if (!length(shared_terms)) break

    best_term <- NA_character_
    best_n <- -1L
    best_s <- -Inf
    for (tt in shared_terms) {
      covered_m <- t2m[[tt]]
      n_new <- sum(uncovered[covered_m], na.rm = TRUE)
      if (n_new <= 0) next
      s <- term_score[[tt]] %||% 0
      if (n_new > best_n || (n_new == best_n && s > best_s)) {
        best_term <- tt
        best_n <- n_new
        best_s <- s
      }
    }

    if (is.na(best_term) || best_n <= 0) break
    selected_terms <- unique(c(selected_terms, best_term))
    uncovered[t2m[[best_term]]] <- FALSE
  }

  # Unique fallback: any motif still uncovered gets its top go_id (may be unique).
  unique_fallback <- setNames(rep(NA_character_, length(motifs)), motifs)
  still <- names(uncovered)[uncovered]
  if (length(still)) {
    for (m in still) {
      cand <- m2t[[m]]
      if (!length(cand)) next
      unique_fallback[[m]] <- cand[1L]
    }
    selected_terms <- unique(c(selected_terms, unique(unique_fallback[still][!is.na(unique_fallback[still])])))
  }

  list(
    selected_terms = selected_terms,
    unique_fallback = unique_fallback
  )
}

sel <- select_shared_go_terms(go_top, motifs)
selected_terms <- sel$selected_terms
unique_fallback <- sel$unique_fallback

## Build motif->GO edges under the rule:
## - motifs connect to all selected terms that appear in their candidate list AND are shared (support>=2),
## - plus (if needed) the motif's unique_fallback term even if unique.
term_support <- tapply(go_top$motif, go_top$go_id, function(x) length(unique(as.character(x))))
term_support <- term_support[selected_terms]
term_support[is.na(term_support)] <- 0L

shared_selected_go_ids <- names(term_support)[term_support >= 2L]

motif_to_terms <- lapply(motifs, function(m) {
  cand <- unique(go_top$go_id[go_top$motif == m])
  keep <- intersect(cand, shared_selected_go_ids)
  # Add fallback (ensures coverage)
  fb <- unique_fallback[[m]]
  if (!is.na(fb) && nzchar(fb) && (fb %in% cand)) {
    keep <- unique(c(keep, fb))
  }
  keep
})
names(motif_to_terms) <- motifs

# Ensure every motif has >= 1 assigned go_id
for (m in motifs) {
  if (length(motif_to_terms[[m]]) >= 1L) next
  d <- go_bp[go_bp$motif == m, , drop = FALSE]
  if (nrow(d)) {
    d <- d[order(-d$total_log_likelihood), , drop = FALSE]
    motif_to_terms[[m]] <- d$go_id[1L]
    selected_terms <- unique(c(selected_terms, motif_to_terms[[m]]))
    term_support[motif_to_terms[[m]]] <- 1L
  }
}

go_term_labels <- tapply(go_top$term_label, go_top$go_id, function(x) as.character(x[1L]))
go_term_labels <- setNames(as.character(go_term_labels), names(go_term_labels))

go_edges <- do.call(rbind, lapply(names(motif_to_terms), function(m) {
  ts <- motif_to_terms[[m]]
  if (!length(ts)) return(NULL)
  data.frame(from = m, to = as.character(ts), stringsAsFactors = FALSE)
}))
if (is.null(go_edges) || !nrow(go_edges)) {
  stop("No motif→GO edges constructed; check GO enrichment availability.")
}

go_nodes <- sort(unique(go_edges$to))

selected_terms_df <- data.frame(
  go_id = selected_terms,
  term_label = unname(go_term_labels[selected_terms]),
  support_motifs_in_toplist = as.integer(term_support[selected_terms] %||% 0L),
  stringsAsFactors = FALSE
)
selected_terms_df$term_label[is.na(selected_terms_df$term_label)] <- ""
selected_terms_df <- selected_terms_df[
  order(-selected_terms_df$support_motifs_in_toplist, selected_terms_df$go_id),
  ,
  drop = FALSE
]

motif_to_go_tsv <- do.call(rbind, lapply(names(motif_to_terms), function(m) {
  ts <- motif_to_terms[[m]]
  if (!length(ts)) ts <- character(0)
  tl <- unname(go_term_labels[ts])
  tl[is.na(tl)] <- ""
  data.frame(
    motif = m,
    go_id = ts,
    term_label = tl,
    term_is_shared = ts %in% shared_selected_go_ids,
    go_node = paste0(tl, " (", ts, ")"),
    stringsAsFactors = FALSE
  )
}))

write.table(
  motif_to_go_tsv,
  file = file.path(out_dir, paste0("fig3E_core_interactions_", core_tag, "_shared_GO_terms_motif_to_GO.tsv")),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)
write.table(
  selected_terms_df,
  file = file.path(out_dir, paste0("fig3E_core_interactions_", core_tag, "_shared_GO_terms_selected_terms.tsv")),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

## ---------------------------------------------------------------------------
## Plot: reuse the same “thumbnail + KO-frame + arrows/T-bars” aesthetic as step 12
## ---------------------------------------------------------------------------
get_edge_sign <- function(a, b) {
  if (!(a %in% colnames(ACT_MAT)) || !(b %in% colnames(ACT_MAT))) return(0L)
  va <- ACT_MAT[, a]
  vb <- ACT_MAT[, b]
  if (sd(va, na.rm = TRUE) < 1e-12 || sd(vb, na.rm = TRUE) < 1e-12) return(0L)
  c <- suppressWarnings(cor(va, vb, use = "pairwise.complete.obs"))
  if (!is.finite(c)) return(0L)
  if (c >= 0) 1L else -1L
}

shorten_edge_ends <- function(df, gap = 0.05) {
  if (!nrow(df)) {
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

plot_core_mm_network <- function(edges_mm, nodes, node_color, node_group, node_size_z,
                                 title, subtitle, go_edges, go_nodes,
                                 go_term_labels = NULL,
                                 group_palette = NULL) {
  if (is.null(group_palette)) {
    group_palette <- ko_palette_from_config(get("cfg_shared", envir = .GlobalEnv))
  }
  nodes <- unique(as.character(nodes))
  node_color <- node_color[nodes]
  node_group <- node_group[nodes]
  node_size_z <- node_size_z[nodes]
  node_color[is.na(node_color) | !nzchar(node_color)] <- "#999999"
  node_size_z[is.na(node_size_z)] <- 0

  edges_mm2 <- edges_mm[, c("from", "to", "loglik"), drop = FALSE]
  edges_mm2$kind <- "mm"
  edges_mm2$sign <- 0L

  ge <- go_edges[, c("from", "to"), drop = FALSE]
  ge$loglik <- NA_real_
  ge$kind <- "go"
  ge$sign <- 0L
  edges_all <- rbind(edges_mm2, ge)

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
      edf$sign[mm_ix] <- vapply(mm_ix, function(i) get_edge_sign(edf$from[i], edf$to[i]), integer(1L))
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

  ## Layout strategy for readability:
  ## - Layout ONLY the motif graph with FR (more stable, more spacing)
  ## - Then place each GO node near the centroid of its linked motifs,
  ##   with small deterministic offsets to reduce overlap.
  motif_nodes <- nodes
  g_m <- igraph::graph_from_data_frame(edges_mm2[, c("from", "to")], directed = TRUE, vertices = data.frame(name = motif_nodes))
  g_m_u <- igraph::as.undirected(g_m, mode = "collapse")
  set.seed(1)
  xy_m <- igraph::layout_with_fr(
    g_m_u,
    niter = 2000
  )
  rownames(xy_m) <- igraph::V(g_m_u)$name
  # Expand to reduce overlap of thumbnails (igraph >=0.8 removed area/repulserad).
  xy_m <- xy_m * 1.55

  # GO node positions
  go_nodes2 <- go_nodes
  go_xy <- matrix(NA_real_, nrow = length(go_nodes2), ncol = 2)
  rownames(go_xy) <- go_nodes2
  if (length(go_nodes2)) {
    ge2 <- ge
    ge2$to <- as.character(ge2$to)
    for (i in seq_along(go_nodes2)) {
      gn <- go_nodes2[i]
      linked <- ge2$from[ge2$to == gn]
      linked <- linked[linked %in% rownames(xy_m)]
      if (!length(linked)) {
        go_xy[i, ] <- colMeans(xy_m, na.rm = TRUE)
      } else {
        ctr <- colMeans(xy_m[linked, , drop = FALSE])
        # deterministic radial offset based on index
        ang <- (i - 1) * (2 * pi / max(6, length(go_nodes2)))
        r <- 0.25 + 0.02 * i
        go_xy[i, ] <- ctr + c(cos(ang), sin(ang)) * r
      }
    }
  }

  lay <- data.frame(
    name = c(rownames(xy_m), rownames(go_xy)),
    x = c(xy_m[, 1], go_xy[, 1]),
    y = c(xy_m[, 2], go_xy[, 2]),
    stringsAsFactors = FALSE
  )
  lay$node_type <- ifelse(lay$name %in% motif_nodes, "motif", "go")
  lay$group <- as.character(V(g)$group)[match(lay$name, V(g)$name)]
  lay$color <- as.character(V(g)$color)[match(lay$name, V(g)$name)]
  lay$label <- as.character(V(g)$label)[match(lay$name, V(g)$name)]
  ## GO nodes: one term + one GO id; wrapped lines (not truncated compound ISMARA strings)
  go_ix <- which(lay$node_type == "go")
  if (length(go_ix) && !is.null(go_term_labels) && length(go_term_labels)) {
    for (j in go_ix) {
      gid <- lay$name[j]
      tl <- unname(go_term_labels[gid])
      if (length(tl) == 0L || is.na(tl) || !nzchar(as.character(tl))) tl <- gid
      lay$label[j] <- paste0(
        wrap_words(as.character(tl), words_per_line = 4L, max_lines = 12L),
        "\n",
        gid
      )
    }
  }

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

  # Thumbnail size in data coords
  xr <- range(lay$x, finite = TRUE)
  yr <- range(lay$y, finite = TRUE)
  dx <- diff(xr)
  dy <- diff(yr)
  w <- dx * 0.030
  h <- dy * 0.030
  if (!is.finite(w) || w <= 0) w <- 0.05
  if (!is.finite(h) || h <= 0) h <- 0.05

  edge_gap <- max(0.018 * dx, 1.15 * max(w, h))
  e_act <- shorten_edge_ends(e_act, gap = edge_gap)
  e_rep <- shorten_edge_ends(e_rep, gap = edge_gap)
  e_rep <- add_tbars(e_rep, tlen = 0.010 * dx)
  e_go  <- shorten_edge_ends(e_go, gap = edge_gap * 0.85)

  p <- ggplot() +
    # Dotted arrows for motif -> GO association
    geom_segment(
      data = e_go,
      aes(x = x, y = y, xend = xend_draw, yend = yend_draw),
      color = "#000000",
      linewidth = 0.6,
      linetype = "dotted",
      alpha = 0.55,
      arrow = grid::arrow(length = grid::unit(2.8, "mm"), type = "closed")
    ) +
    # Activation (arrow)
    geom_segment(
      data = e_act,
      aes(x = x, y = y, xend = xend_draw, yend = yend_draw),
      color = "#000000",
      linewidth = 0.7,
      alpha = 0.98,
      arrow = grid::arrow(length = grid::unit(3.2, "mm"), type = "closed")
    ) +
    # Repression (T-bar)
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

  # Attach ISMARA profile thumbnails for motifs when available
  lay$profile_path <- NA_character_
  for (i in seq_len(nrow(lay))) {
    motif <- lay$name[i]
    if (!identical(lay$node_type[i], "motif")) next
    f1 <- file.path(ismara_profiles_dir, motif, "profile_small.png")
    if (!file.exists(f1)) f1 <- file.path(ismara_profiles_dir, motif, "profile.png")
    if (file.exists(f1)) lay$profile_path[i] <- f1
  }
  lay$is_profile <- !is.na(lay$profile_path) & nzchar(lay$profile_path)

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
      size = 3.4,
      fill = "white",
      color = "#000000",
      label.size = 0.45,
      label.padding = grid::unit(0.35, "lines"),
      lineheight = 0.92,
      label.r = grid::unit(0.08, "lines"),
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

subtitle <- paste0(
  "Dotted arrows = motif→GO-term association (selected to maximize shared coverage across motifs; ",
  "unique fallback applied only when needed so every motif has ≥1 term)."
)

p <- plot_core_mm_network(
  edges_mm = edges_mm,
  nodes = motifs,
  node_color = node_color,
  node_group = node_group,
  node_size_z = node_zabs,
  title = paste0("Core motif network + shared GO terms (", core_tag, ")"),
  subtitle = subtitle,
  go_edges = go_edges,
  go_nodes = go_nodes,
  go_term_labels = go_term_labels
)

ggplot2::ggsave(
  file.path(out_dir, paste0("fig3E_core_interactions_", core_tag, "_shared_GO_terms.png")),
  p, width = 32, height = 20, dpi = 250
)
ggplot2::ggsave(
  file.path(out_dir, paste0("fig3E_core_interactions_", core_tag, "_shared_GO_terms.pdf")),
  p, width = 32, height = 20
)

message("Step 13 complete. Outputs written to: ", out_dir)

