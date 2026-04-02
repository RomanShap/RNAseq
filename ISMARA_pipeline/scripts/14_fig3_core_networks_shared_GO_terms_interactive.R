## 14_fig3_core_networks_shared_GO_terms_interactive.R
## Interactive draggable network for Fig3E core interactions + shared GO terms.
## Runs automatically after step 13 when using ISMARA_main.R (via scripts ^[0-9]{2}_.*\.R$).
##
## Output: an HTML widget you can open and manually move nodes.
## - Drag nodes to improve readability
## - Optional: export node positions (JSON) for later use in static plotting
##
## Inputs:
## - fig3E_core_interactions_<tag>_nodes.tsv (from step 12)
## - fig3E_core_interactions_<tag>_edges.tsv (from step 12)
## - fig3E_core_interactions_<tag>_shared_GO_terms_motif_to_GO.tsv (from step 13)

if (!exists("cfg_shared", envir = .GlobalEnv) ||
    !exists("cfg", envir = .GlobalEnv) ||
    !exists("output_dir", envir = .GlobalEnv)) {
  suppressPackageStartupMessages(library(yaml))
  args <- commandArgs(trailingOnly = TRUE)
  script_dir <- tryCatch(dirname(normalizePath(sys.frame(1)$ofile)), error = function(e) NULL)
  if (is.null(script_dir) || !nzchar(script_dir)) script_dir <- getwd()
  default_cfg <- file.path(script_dir, "..", "shared", "config.yml")
  config_path <- if (length(args) >= 1L) args[1L] else default_cfg
  if (!file.exists(config_path)) {
    stop("Config file not found: ", config_path,
         "\nRun as: Rscript 14_fig3_core_networks_shared_GO_terms_interactive.R ../shared/config.yml")
  }
  cfg_shared <- yaml::read_yaml(normalizePath(config_path, mustWork = TRUE))
  if (is.null(cfg_shared$ismara)) stop("Shared config must contain an 'ismara' section.")
  cfg <- cfg_shared$ismara
  project_root <- cfg_shared$project_roots$ismara
  if (is.null(project_root) || !nzchar(project_root)) stop("project_roots$ismara missing in config.")
  output_dir <- file.path(normalizePath(project_root, mustWork = FALSE), "output", "ISMARA")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  assign("cfg_shared", cfg_shared, envir = .GlobalEnv)
  assign("cfg", cfg, envir = .GlobalEnv)
  assign("output_dir", output_dir, envir = .GlobalEnv)
}

suppressPackageStartupMessages({
  library(htmlwidgets)
  library(visNetwork)
})

`%||%` <- function(a, b) if (!is.null(a)) a else b

ensure_dir_local <- function(...) {
  p <- file.path(...)
  dir.create(p, showWarnings = FALSE, recursive = TRUE)
  p
}
gsub_ws <- function(x) gsub("\\s+", " ", trimws(as.character(x)))

wrap_words <- function(x, words_per_line = 4L, max_lines = 20L) {
  x <- gsub_ws(x)
  if (is.na(x) || !nzchar(x)) return("")
  w <- strsplit(x, " ", fixed = TRUE)[[1L]]
  w <- w[nzchar(w)]
  if (!length(w)) return("")
  chunks <- split(w, ceiling(seq_along(w) / words_per_line))
  lines <- vapply(chunks, function(z) paste(z, collapse = " "), character(1L))
  if (length(lines) > max_lines) {
    lines <- c(lines[seq_len(max_lines - 1L)], paste0(lines[[max_lines]], "\u2026"))
  }
  paste(lines, collapse = "\n")
}

first_clause_desc <- function(description) {
  d <- gsub_ws(description)
  m <- regexec("^(.+?)\\(GO:[0-9]+\\)", d)
  parts <- regmatches(d, m)[[1]]
  if (length(parts) >= 2L) return(gsub_ws(parts[2L]))
  gsub_ws(sub("\\s*\\(GO:.*$", "", d))
}

extract_go_id_str <- function(s) {
  s <- paste(gsub_ws(s), collapse = " ")
  rem <- regexpr("GO:[0-9]+", s)
  if (rem[1L] > 0L) return(regmatches(s, rem)[1L])
  NA_character_
}

vis_go_id <- function(go_id) gsub(":", "_", as.character(go_id), fixed = TRUE)

step02_dir <- file.path(output_dir, "02_pca_svd_qc")
out_dir <- ensure_dir_local(step02_dir, "motif_maps", "fig3_core_networks")

core_tag <- cfg$fig3_core_go_tag %||% "loglik_ge_3"
nodes_tsv <- file.path(out_dir, paste0("fig3E_core_interactions_", core_tag, "_nodes.tsv"))
edges_tsv <- file.path(out_dir, paste0("fig3E_core_interactions_", core_tag, "_edges.tsv"))
motif2go_tsv <- file.path(out_dir, paste0("fig3E_core_interactions_", core_tag, "_shared_GO_terms_motif_to_GO.tsv"))

if (!file.exists(nodes_tsv)) stop("Missing: ", nodes_tsv)
if (!file.exists(edges_tsv)) stop("Missing: ", edges_tsv)
if (!file.exists(motif2go_tsv)) stop("Missing: ", motif2go_tsv, "\nRun step 13 first.")

nodes_df <- read.delim(nodes_tsv, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
edges_df <- read.delim(edges_tsv, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)
m2g <- read.delim(motif2go_tsv, sep = "\t", stringsAsFactors = FALSE, check.names = FALSE)

motifs <- unique(as.character(nodes_df$node))
motifs <- motifs[!is.na(motifs) & nzchar(motifs)]

## ISMARA profile thumbnails (same tree as step 12 static plot)
ismara_profiles_dir <- cfg$ismara_profiles_dir %||%
  "/hdd/home/roman/FETseq/ISMARA/report/ismara_report/profiles"
if (!dir.exists(ismara_profiles_dir)) {
  message("WARNING: ISMARA profile directory not found; motif nodes will be dots: ", ismara_profiles_dir)
}

resolve_profile_src <- function(motif_id) {
  f1 <- file.path(ismara_profiles_dir, motif_id, "profile_small.png")
  if (file.exists(f1)) return(f1)
  f2 <- file.path(ismara_profiles_dir, motif_id, "profile.png")
  if (file.exists(f2)) return(f2)
  NA_character_
}

## Must match htmlwidgets folder name: <html_basename>_files/
html_out <- file.path(out_dir, paste0("fig3E_core_interactions_", core_tag, "_shared_GO_terms_interactive.html"))
widget_files_base <- paste0(tools::file_path_sans_ext(basename(html_out)), "_files")

rel_profile_url <- function(motif_id) {
  paste0(widget_files_base, "/profiles/", motif_id, ".png")
}

## Build nodes table for visNetwork
motif_nodes <- data.frame(
  id = motifs,
  label = motifs,
  title = paste0("ISMARA profile: ", motifs),
  group = as.character(nodes_df$best_group[match(motifs, nodes_df$node)]),
  shape = "dot",
  size = pmax(18, 10 + 3 * sqrt(pmax(0, as.numeric(nodes_df$z_abs[match(motifs, nodes_df$node)] %||% 0)))),
  color = as.character(nodes_df$color[match(motifs, nodes_df$node)]),
  image = NA_character_,
  borderWidth = NA_real_,
  stringsAsFactors = FALSE
)
motif_nodes$group[is.na(motif_nodes$group) | !nzchar(motif_nodes$group)] <- "NA"
motif_nodes$color[is.na(motif_nodes$color) | !nzchar(motif_nodes$color)] <- "#999999"

for (i in seq_len(nrow(motif_nodes))) {
  src <- resolve_profile_src(motif_nodes$id[i])
  if (!is.na(src)) {
    motif_nodes$shape[i] <- "image"
    motif_nodes$image[i] <- rel_profile_url(motif_nodes$id[i])
    motif_nodes$borderWidth[i] <- 4
    motif_nodes$size[i] <- max(as.numeric(motif_nodes$size[i]), 44)
  }
}
motif_nodes$image[is.na(motif_nodes$image)] <- ""
motif_nodes$borderWidth[is.na(motif_nodes$borderWidth)] <- 1

motif_nodes$font <- I(rep(list(list(size = 18, face = "bold", color = "#111111")), nrow(motif_nodes)))

## One GO term per node: prefer go_id + term_label from step 13 TSV; else repair legacy rows.
if (all(c("go_id", "term_label") %in% names(m2g))) {
  m2g$go_id_canon <- gsub_ws(as.character(m2g$go_id))
  m2g$term_label_canon <- gsub_ws(as.character(m2g$term_label))
} else {
  m2g$go_id_canon <- vapply(seq_len(nrow(m2g)), function(i) {
    extract_go_id_str(paste(m2g$go_node[i], m2g$term[i]))
  }, character(1L))
  raw_lab <- vapply(seq_len(nrow(m2g)), function(i) {
    sub("^GO:\\s*", "", gsub_ws(paste(m2g$go_node[i], m2g$term[i], sep = " ")))
  }, character(1L))
  m2g$term_label_canon <- vapply(raw_lab, first_clause_desc, character(1L))
}
m2g <- m2g[grepl("^GO:[0-9]+$", m2g$go_id_canon), , drop = FALSE]
if (!nrow(m2g)) stop("No valid go_id rows in motif→GO TSV; re-run step 13.")

ugo <- sort(unique(m2g$go_id_canon))
tl_map <- sapply(split(m2g$term_label_canon, m2g$go_id_canon), function(z) as.character(z[1L]), simplify = FALSE)

go_key <- data.frame(
  go_id = ugo,
  vis_network_id = vapply(ugo, vis_go_id, character(1L)),
  term_label = vapply(ugo, function(g) as.character(tl_map[[g]]), character(1L)),
  stringsAsFactors = FALSE
)
write.table(
  go_key,
  file = file.path(out_dir, paste0("fig3E_core_interactions_", core_tag, "_shared_GO_terms_interactive_go_id_map.tsv")),
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

go_nodes_df <- data.frame(
  id = go_key$vis_network_id,
  label = vapply(seq_len(nrow(go_key)), function(i) {
    g <- go_key$go_id[i]
    tl <- go_key$term_label[i]
    paste0(wrap_words(tl, words_per_line = 4L, max_lines = 18L), "\n", g)
  }, character(1L)),
  title = paste0(go_key$term_label, " | ", go_key$go_id),
  group = "GO",
  shape = "box",
  size = 30,
  color = "#FFFFFF",
  borderWidth = 2,
  font = I(rep(list(list(size = 22.5, face = "bold", color = "#000000", multi = TRUE, align = "center")), nrow(go_key))),
  image = "",
  stringsAsFactors = FALSE
)

motif_nodes$shadow <- FALSE
motif_nodes$title <- as.character(motif_nodes$title)
go_nodes_df$shadow <- TRUE

vn_col <- c(
  "id", "label", "title", "group", "shape", "size", "color", "borderWidth",
  "font", "image", "shadow"
)
vn_nodes <- rbind(
  motif_nodes[, vn_col],
  go_nodes_df[, vn_col]
)

## Edges: motif-motif (solid) and motif->GO (dotted)
mm_edges <- edges_df[, c("from", "to", "loglik"), drop = FALSE]
mm_edges$from <- as.character(mm_edges$from)
mm_edges$to <- as.character(mm_edges$to)
mm_edges <- mm_edges[mm_edges$from %in% motifs & mm_edges$to %in% motifs, , drop = FALSE]

vn_edges_mm <- data.frame(
  from = mm_edges$from,
  to = mm_edges$to,
  arrows = "to",
  dashes = FALSE,
  color = "#222222",
  width = 1.3,
  title = paste0("loglik=", signif(as.numeric(mm_edges$loglik), 4)),
  stringsAsFactors = FALSE
)

m2g$term_is_shared <- !is.na(m2g$term_is_shared) & (m2g$term_is_shared %in% TRUE)
vn_edges_go <- data.frame(
  from = as.character(m2g$motif),
  to = go_key$vis_network_id[match(m2g$go_id_canon, go_key$go_id)],
  arrows = "to",
  dashes = TRUE,
  color = "#000000",
  width = 1.0,
  title = ifelse(m2g$term_is_shared, "shared", "unique fallback"),
  stringsAsFactors = FALSE
)
vn_edges_go <- vn_edges_go[
  vn_edges_go$from %in% motifs & vn_edges_go$to %in% go_key$vis_network_id,
  ,
  drop = FALSE
]

vn_edges <- rbind(vn_edges_mm, vn_edges_go)

## Interactive widget
## CRITICAL: disabling physics with no x/y leaves vis.js with nothing to draw → white page.
## Prefer igraph FR layout via visIgraphLayout; if igraph cannot load, use forceAtlas2 once,
## then turn physics off so nodes stay where you drag them (no spring-back).
force_atlas2_layout <- function(p) {
  visPhysics(
    p,
    enabled = TRUE,
    solver = "forceAtlas2Based",
    forceAtlas2Based = list(gravitationalConstant = -120, springLength = 200),
    stabilization = list(enabled = TRUE, iterations = 600, fit = TRUE)
  )
}

## After stabilization or any node drag, vis.js can re-enable forces — keep physics off for manual layout.
disable_spring_physics <- function(p) {
  off_js <- "function () { this.setOptions({ physics: false }); }"
  visEvents(p, stabilized = off_js, dragEnd = off_js)
}

add_initial_layout <- function(p) {
  ig_ok <- tryCatch(
    {
      suppressPackageStartupMessages(library(igraph))
      TRUE
    },
    error = function(e) FALSE
  )
  if (isTRUE(ig_ok)) {
    return(
      tryCatch(
        {
          out <- visIgraphLayout(p, layout = "layout_with_fr", randomSeed = 1L, type = "full")
          visPhysics(out, enabled = FALSE)
        },
        error = function(e) {
          message(
            "visIgraphLayout failed (", conditionMessage(e),
            "); using forceAtlas2 physics instead."
          )
          force_atlas2_layout(p)
        }
      )
    )
  }
  message(
    "igraph not available (install system libxml2 if R cannot load igraph); ",
    "using forceAtlas2 physics for initial layout."
  )
  force_atlas2_layout(p)
}

p <- visNetwork(vn_nodes, vn_edges, width = "100%", height = "900px") |>
  visEdges(smooth = FALSE) |>
  visGroups(groupname = "GO", color = list(background = "#FFFFFF", border = "#000000")) |>
  visOptions(
    highlightNearest = TRUE,
    nodesIdSelection = TRUE,
    manipulation = list(enabled = TRUE, initiallyActive = FALSE)
  ) |>
  visInteraction(dragNodes = TRUE, dragView = TRUE, zoomView = TRUE)
p <- add_initial_layout(p)
## GO terms: rounded boxes (not perfect squares); width capped, height follows wrapped text.
p <- visNetwork::visNodes(
  p,
  id = go_key$vis_network_id,
  shape = "box",
  margin = 18,
  shapeProperties = list(borderRadius = 8),
  font = list(size = 22.5, face = "bold", color = "#000000", multi = TRUE, align = "center"),
  borderWidth = 2,
  widthConstraint = list(minimum = 240, maximum = 420),
  color = list(background = "#FFFFFF", border = "#222222", highlight = list(background = "#FFFFFF", border = "#000000"))
)

## Motif profile thumbnails: rectangular image nodes (square frame from PNG aspect), visible border.
motif_img_ids <- motif_nodes$id[motif_nodes$shape == "image"]
if (length(motif_img_ids)) {
  p <- visNetwork::visNodes(
    p,
    id = motif_img_ids,
    shape = "image",
    shapeProperties = list(useBorderWithImage = TRUE),
    borderWidth = 3
  )
}

p <- disable_spring_physics(p)

## Use selfcontained=FALSE to avoid requiring pandoc on minimal systems.
## This will create an accompanying *_files/ directory with dependencies.
saveWidget(p, file = html_out, selfcontained = FALSE)

## Copy profile PNGs next to htmlwidget libs (relative URLs in node$image).
prof_out_dir <- file.path(out_dir, widget_files_base, "profiles")
dir.create(prof_out_dir, recursive = TRUE, showWarnings = FALSE)
n_prof <- 0L
for (i in seq_len(nrow(motif_nodes))) {
  if (is.na(motif_nodes$image[i]) || !nzchar(motif_nodes$image[i])) next
  m <- motif_nodes$id[i]
  src <- resolve_profile_src(m)
  if (is.na(src)) next
  dest <- file.path(prof_out_dir, paste0(m, ".png"))
  if (file.copy(src, dest, overwrite = TRUE)) n_prof <- n_prof + 1L
}

message("Interactive network written: ", html_out)
message("Copied ", n_prof, " ISMARA profile PNG(s) into: ", prof_out_dir)
message(
  "Keep this file next to its dependency folder (same parent directory): ",
  tools::file_path_sans_ext(basename(html_out)), "_files/"
)
message("If the page is blank, the browser blocked local JS or paths are wrong; serve with: python3 -m http.server")

