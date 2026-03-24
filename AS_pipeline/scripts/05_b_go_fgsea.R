# 05_go_fgsea.R
#
# Step 5: GO over‑representation and FGSEA for splicing events.
#
# For each condition, event type and direction (all/pos/neg) this script
# extracts the unique gene set and performs Gene Ontology (GO) enrichment
# analysis using the clusterProfiler package.  It then computes a ranked
# vector of gene statistics based on the absolute mean ΔPSI across events and
# runs FGSEA to identify enriched pathways from the MSigDB C5 collection.
# Results are saved to the output directory `05_go_fgsea/` with separate
# subdirectories for GO and FGSEA.

message("Step 05: Running GO enrichment and FGSEA")

## Check prerequisites ---------------------------------------------------------
if (!exists("EVENT_SPLITS", envir = .GlobalEnv)) {
  stop("EVENT_SPLITS object is missing; please run steps 01–03 first")
}
event_splits <- get("EVENT_SPLITS", envir = .GlobalEnv)

## Create output directories ---------------------------------------------------
step_output <- ensure_dir(PROJECT_ROOT, "output", "05_go_fgsea")
go_dir <- ensure_dir(step_output, "go")
go_plot_dir <- ensure_dir(go_dir, "plots")
fgsea_dir <- ensure_dir(step_output, "fgsea")

## Direction colors (match your examples)
go_dir_colors <- c(
  all = "#4DAF4A",  # green
  pos = "#FDBF00",  # yellow
  neg = "#2C7FB8"   # blue
)

## Helper: robust row bind without requiring dplyr ----------------------------
safe_bind_rows <- function(dfs) {
  dfs <- Filter(Negate(is.null), dfs)
  if (!length(dfs)) return(NULL)

  if (requireNamespace("dplyr", quietly = TRUE)) {
    return(dplyr::bind_rows(dfs))
  }

  all_cols <- unique(unlist(lapply(dfs, names), use.names = FALSE))
  dfs2 <- lapply(dfs, function(d) {
    miss <- setdiff(all_cols, names(d))
    if (length(miss)) d[miss] <- NA
    d[all_cols]
  })
  do.call(rbind, dfs2)
}

## Helper: GO barplot (top N) --------------------------------------------------
plot_go_top_terms <- function(go_res, cond, dirn, n_input, out_png, top_n = 5) {
  if (is.null(go_res)) return(invisible(NULL))
  go_df <- as.data.frame(go_res)
  if (!nrow(go_df)) return(invisible(NULL))

  # Order by adjusted p (smallest first), take top N
  go_df <- go_df[order(go_df$p.adjust), , drop = FALSE]
  top_n <- min(top_n, nrow(go_df))
  go_df <- go_df[seq_len(top_n), , drop = FALSE]

  # Avoid -log10(0)
  go_df$neglog10 <- -log10(pmax(go_df$p.adjust, .Machine$double.xmin))

  # n and r labels (r = % of input genes in term)
  r_pct <- 100 * (go_df$Count / max(1, n_input))
  go_df$label <- sprintf("n=%d  r=%.1f%%", go_df$Count, r_pct)

  # Order terms for plotting
  go_df$Description <- factor(go_df$Description, levels = rev(go_df$Description))

  fill_col <- unname(go_dir_colors[dirn])
  if (is.na(fill_col)) fill_col <- "grey60"

  p <- ggplot2::ggplot(go_df, ggplot2::aes(x = neglog10, y = Description)) +
    ggplot2::geom_col(fill = fill_col) +
    ggplot2::geom_text(
      ggplot2::aes(label = label),
      hjust = -0.05,
      size = 5
    ) +
    ggplot2::scale_x_continuous(
      expand = ggplot2::expansion(mult = c(0, 0.18))
    ) +
    ggplot2::labs(
      title = sprintf("GO over-representation (%s) -\n%s", toupper(dirn), cond),
      x = expression(-log[10]("adjusted p")),
      y = "GO term"
    ) +
    ggplot2::theme_minimal(base_size = 16) +
    ggplot2::theme(
      plot.title = ggplot2::element_text(size = 28, face = "bold", hjust = 0.5),
      axis.title.x = ggplot2::element_text(size = 20),
      axis.title.y = ggplot2::element_text(size = 20),
      axis.text.y  = ggplot2::element_text(size = 14),
      axis.text.x  = ggplot2::element_text(size = 14),
      plot.margin  = ggplot2::margin(10, 40, 10, 10)
    )

  ggplot2::ggsave(out_png, p, width = 16, height = 6, dpi = 150)
  out_pdf <- sub("\\.png$", ".pdf", out_png)
  ggplot2::ggsave(out_pdf, p, width = 16, height = 6)
  invisible(NULL)
}


## Debug logger ---------------------------------------------------------------
fgsea_debug_file <- file.path(fgsea_dir, "fgsea_debug.log")
if (file.exists(fgsea_debug_file)) file.remove(fgsea_debug_file)

log_fgsea <- function(fmt, ...) {
  msg <- sprintf(fmt, ...)
  stamp <- format(Sys.time(), "%Y-%m-%d %H:%M:%S")
  cat(sprintf("[%s] %s\n", stamp, msg), file = fgsea_debug_file, append = TRUE)
  message(msg)
}

log_fgsea("FGSEA debug started")
log_fgsea("fgsea_dir: %s", fgsea_dir)
log_fgsea("cfg$fgsea: nperm=%s padj_max=%s abs_nes_min=%s top_n=%s",
          cfg$fgsea$nperm, cfg$fgsea$padj_max, cfg$fgsea$abs_nes_min, cfg$fgsea$top_n)


## Load required libraries -----------------------------------------------------
# suppressMessages({
#   library(clusterProfiler)
#   library(org.Hs.eg.db)
#   library(fgsea)
#   library(msigdbr)
#   library(AnnotationDbi)
#   library(ggplot2)
# })

## Load MSigDB C5 gene sets for FGSEA ----------------------------------------
## Load MSigDB C5 gene sets for FGSEA ----------------------------------------
msigdb_list <- NULL
msigdb_err <- NULL

msigdb_df <- tryCatch(
  msigdbr::msigdbr(species = "Homo sapiens", category = "C5"),
  error = function(e) { msigdb_err <<- e$message; NULL }
)

if (is.null(msigdb_df) || !nrow(msigdb_df)) {
  log_fgsea("MSigDB load FAILED/EMPTY. Error: %s", ifelse(is.null(msigdb_err), "none captured", msigdb_err))
  warning("Failed to load MSigDB C5 gene sets; FGSEA will be skipped")
} else {
  msigdb_list <- split(msigdb_df$gene_symbol, msigdb_df$gs_name)
  log_fgsea("MSigDB loaded: %d pathways, %d rows", length(msigdb_list), nrow(msigdb_df))
  msig_genes <- unique(msigdb_df$gene_symbol)
  log_fgsea("MSigDB unique genes: %d", length(msig_genes))
}


## Helper function: convert gene symbols to Entrez IDs ------------------------
symbol_to_entrez <- function(symbols) {
  unique_symbols <- unique(symbols)
  if (length(unique_symbols) == 0) {
    return(character(0))
  }
  entrez <- AnnotationDbi::mapIds(org.Hs.eg.db, keys = unique_symbols,
                                  keytype = "SYMBOL", column = "ENTREZID",
                                  multiVals = "first")
  entrez <- entrez[!is.na(entrez)]
  return(entrez)
}

## Helper: prepare ranking vector from signed ΔPSI ----------------------------
prepare_rank_vector <- function(df) {
  nms <- names(df)

  ## Identify dPSI column (handle VAST-tools E[dPsi] and check.names variants)
  dpsi_candidates <- grep("dPsi", nms, ignore.case = TRUE, value = TRUE)
  dpsi_candidates <- dpsi_candidates[!grepl("MV", dpsi_candidates, ignore.case = TRUE)]

  if (!length(dpsi_candidates)) {
    warning("No dPSI column found; cannot compute ranking vector")
    return(NULL)
  }

  dpsi_pref <- c("E[dPsi]", "E.dPsi.", "E.dPsi", "dPsi", "DeltaPSI")
  dpsi_col <- intersect(dpsi_pref, dpsi_candidates)
  dpsi_col <- if (length(dpsi_col)) dpsi_col[1L] else dpsi_candidates[1L]

  ## Identify gene column
  gene_col <- intersect(c("GeneName", "GENEID", "GENE"), nms)
  if (!length(gene_col)) {
    warning("No gene column found; cannot compute ranking vector")
    return(NULL)
  }
  gene_col <- gene_col[1L]

  gene <- as.character(df[[gene_col]])
  dpsi <- suppressWarnings(as.numeric(df[[dpsi_col]]))

  keep <- !is.na(gene) & nzchar(gene) & is.finite(dpsi)
  gene <- gene[keep]
  dpsi <- dpsi[keep]

  if (!length(gene)) return(NULL)

  ## Gene-level statistic: mean signed dPSI (positive -> high rank, negative -> low rank)
  stat <- tapply(dpsi, gene, mean, na.rm = TRUE)
  stat <- stat[is.finite(stat)]

  ## Sort decreasing so it is "most positive -> most negative"
  stat <- sort(stat, decreasing = TRUE)

  ## Expose chosen columns for debugging
  attr(stat, "dpsi_col") <- dpsi_col
  attr(stat, "gene_col") <- gene_col

  stat
}

## Helper: fetch event-type color from config ---------------------------------
get_event_type_color <- function(etype) {
  col <- NULL
  if (!is.null(cfg$go$event_type_colors) && !is.null(cfg$go$event_type_colors[[etype]])) {
    col <- cfg$go$event_type_colors[[etype]]
  }
  if (is.null(col) || !nzchar(col)) col <- "grey60"
  col
}

## Helper: parse input gene count from GeneRatio (e.g. "12/350") --------------
get_input_n_from_gene_ratio <- function(df) {
  if (!("GeneRatio" %in% names(df)) || !nrow(df)) return(NA_integer_)
  gr <- as.character(df$GeneRatio[1])
  if (!nzchar(gr) || !grepl("/", gr, fixed = TRUE)) return(NA_integer_)
  denom <- suppressWarnings(as.integer(sub("^\\d+/(\\d+)$", "\\1", gr)))
  if (is.na(denom)) return(NA_integer_)
  denom
}

## Helper: GO barplots split by ontology (BP/CC/MF) ---------------------------
plot_go_barplots_by_ontology <- function(go_obj, cond, etype, dirn, out_dir, top_n = 5) {
  if (is.null(go_obj)) return(invisible(NULL))

  df <- as.data.frame(go_obj)
  if (!nrow(df)) return(invisible(NULL))

  # If enrichGO was run with ont="ALL", clusterProfiler usually provides ONTOLOGY.
  # If not present, treat everything as one block.
  if (!("ONTOLOGY" %in% names(df))) {
    df$ONTOLOGY <- "ALL"
  }

  # Only plot BP/CC/MF when available; otherwise plot the single block.
  ont_levels <- intersect(c("BP", "CC", "MF"), unique(as.character(df$ONTOLOGY)))
  if (!length(ont_levels)) ont_levels <- unique(as.character(df$ONTOLOGY))

  fill_col <- get_event_type_color(etype)

  for (ont in ont_levels) {
    sub <- df[df$ONTOLOGY == ont, , drop = FALSE]
    if (!nrow(sub)) next

    sub <- sub[order(sub$p.adjust), , drop = FALSE]
    top_k <- min(top_n, nrow(sub))
    sub <- sub[seq_len(top_k), , drop = FALSE]

    sub$neglog10 <- -log10(pmax(sub$p.adjust, .Machine$double.xmin))

    input_n <- get_input_n_from_gene_ratio(sub)
    if (is.na(input_n) || input_n <= 0) {
      sub$label <- sprintf("n=%d", sub$Count)
    } else {
      r_pct <- 100 * (sub$Count / input_n)
      sub$label <- sprintf("n=%d  r=%.1f%%", sub$Count, r_pct)
    }

    sub$Description <- factor(sub$Description, levels = rev(sub$Description))

    p <- ggplot2::ggplot(sub, ggplot2::aes(x = neglog10, y = Description)) +
      ggplot2::geom_col(fill = fill_col) +
      ggplot2::geom_text(ggplot2::aes(label = label), hjust = -0.05, size = 5) +
      ggplot2::scale_x_continuous(expand = ggplot2::expansion(mult = c(0, 0.18))) +
      ggplot2::labs(
        title = sprintf("GO over-representation (%s, %s) -\n%s (%s)", toupper(dirn), ont, cond, etype),
        x = expression(-log[10]("adjusted p")),
        y = "GO term"
      ) +
      ggplot2::theme_minimal(base_size = 16) +
      ggplot2::theme(
        plot.title = ggplot2::element_text(size = 28, face = "bold", hjust = 0.5),
        plot.margin = ggplot2::margin(10, 40, 10, 10)
      )

    out_png <- file.path(out_dir, sprintf("GO_bar_%s_%s_%s_%s.png", cond, etype, dirn, ont))
    ggplot2::ggsave(out_png, p, width = 16, height = 6, dpi = 150)
    out_pdf <- sub("\\.png$", ".pdf", out_png)
    ggplot2::ggsave(out_pdf, p, width = 16, height = 6)
  }

  invisible(NULL)
}



## Iterate through conditions, event types and directions ----------------------
conditions <- names(event_splits)
event_types <- unique(unlist(lapply(event_splits, names)))
directions <- c("all", "pos", "neg")

go_results <- list()
fgsea_results <- list()

for (cond in conditions) {
  go_results[[cond]] <- list()
  fgsea_results[[cond]] <- list()
  for (etype in event_types) {
    go_results[[cond]][[etype]] <- list()
    fgsea_results[[cond]][[etype]] <- list()
    for (dirn in directions) {
      # Access events for this condition/type/direction
      if (is.null(event_splits[[cond]][[etype]][[dirn]])) next
      df <- event_splits[[cond]][[etype]][[dirn]]
      # Extract gene symbols
      gene_col <- intersect(c("GeneName", "GENEID", "GENE"), names(df))
      if (length(gene_col) == 0) {
        warning(sprintf("No gene column found in %s %s %s; skipping", cond, etype, dirn))
        next
      }
      genes <- unique(df[[gene_col[1]]])
      genes <- genes[!is.na(genes) & nzchar(genes)]
      # GO over‑representation
      if (length(genes) == 0) {
        warning(sprintf("No valid genes found for %s %s %s; skipping GO enrichment", cond, etype, dirn))
        go_results[[cond]][[etype]][[dirn]] <- NULL
      } else {
      entrez <- symbol_to_entrez(genes)
      if (length(entrez) > 0) {
        go_res <- tryCatch({
          enrichGO(gene = entrez,
                   OrgDb = org.Hs.eg.db,
                   ont = cfg$go$ontology,
                   keyType = "ENTREZID",
                   pAdjustMethod = "BH",
                   pvalueCutoff = 0.05,
                   qvalueCutoff = 0.2)
        }, error = function(e) {
          warning(sprintf("enrichGO failed for %s %s %s: %s", cond, etype, dirn, e$message))
          NULL
        })
        go_raw <- go_res

        # Always export raw results if any term exists
        if (!is.null(go_raw) && nrow(go_raw) > 0) {
          go_raw_file <- file.path(go_dir, sprintf("GO_raw_%s_%s_%s.tsv", cond, etype, dirn))
          readr::write_tsv(as.data.frame(go_raw), go_raw_file)
        }

        # Apply simplify + size filter for the "filtered" object used downstream
        go_filt <- go_raw
        if (!is.null(go_filt) && nrow(go_filt) > 0) {
          go_filt <- clusterProfiler::simplify(go_filt, cutoff = cfg$go$simplify_cutoff)
          go_filt <- go_filt[go_filt$Count >= cfg$go$count_min & go_filt$Count <= cfg$go$count_max, ]
        }

        go_results[[cond]][[etype]][[dirn]] <- go_filt

        # Export filtered TSV only if something remains
        if (!is.null(go_filt) && nrow(go_filt) > 0) {
          go_file <- file.path(go_dir, sprintf("GO_%s_%s_%s.tsv", cond, etype, dirn))
          readr::write_tsv(as.data.frame(go_filt), go_file)
        }


        # GO barplots (split BP/CC/MF), colored by event type
        plot_dirns <- cfg$go$plot_directions
        if (is.null(plot_dirns) || !length(plot_dirns)) plot_dirns <- "all"

        if (!is.null(go_res) && nrow(as.data.frame(go_res)) > 0 && dirn %in% plot_dirns) {
          plot_go_barplots_by_ontology(
            go_obj  = go_res,
            cond    = cond,
            etype   = etype,
            dirn    = dirn,
            out_dir = go_plot_dir,
            top_n   = cfg$go$top_n
          )
        }

      } else {
        go_results[[cond]][[etype]][[dirn]] <- NULL
        }
      }
      # FGSEA
      if (dirn == "all" && !is.null(msigdb_list)) {
        if (is.null(msigdb_list)) {
          log_fgsea("SKIP FGSEA: msigdb_list is NULL (%s / %s / %s)", cond, etype, dirn)
        } else {
          log_fgsea("FGSEA input: %s / %s / %s | events=%d", cond, etype, dirn, nrow(df))

          ranking <- prepare_rank_vector(df)

          if (is.null(ranking) || !length(ranking)) {
            log_fgsea("SKIP FGSEA: ranking is NULL/empty (%s / %s / %s). cols=%s",
                      cond, etype, dirn, paste(names(df), collapse = ", "))
          } else {
            dpsi_col <- attr(ranking, "dpsi_col")
            gene_col <- attr(ranking, "gene_col")
            log_fgsea("Ranking built: genes=%d dpsi_col=%s gene_col=%s range=[%0.4f, %0.4f]",
                      length(ranking), dpsi_col, gene_col, max(ranking), min(ranking))

            if (exists("msig_genes", inherits = FALSE)) {
              overlap <- sum(names(ranking) %in% msig_genes)
              log_fgsea("Ranking overlap with MSigDB genes: %d / %d", overlap, length(ranking))
            }

            fg_res <- tryCatch(
              fgsea::fgsea(
                pathways = msigdb_list,
                stats    = ranking,
                nperm    = cfg$fgsea$nperm,
                minSize  = 10,
                maxSize  = 500
              ),
              error = function(e) {
                log_fgsea("FGSEA ERROR (%s / %s / %s): %s", cond, etype, dirn, e$message)
                NULL
              }
            )

            if (is.null(fg_res)) {
              fgsea_results[[cond]][[etype]][[dirn]] <- NULL
            } else {
              fg_res <- fg_res[order(fg_res$pval), ]
              log_fgsea("FGSEA raw results: %d pathways", nrow(fg_res))

              ## Always write raw results so the folder is never empty if FGSEA ran
              fg_raw_file <- file.path(fgsea_dir, sprintf("FGSEA_raw_%s_%s_%s.tsv", cond, etype, dirn))
              readr::write_tsv(as.data.frame(fg_res), fg_raw_file)

              ## Apply your filters
              fg_filt <- fg_res[fg_res$padj <= cfg$fgsea$padj_max & abs(fg_res$NES) >= cfg$fgsea$abs_nes_min, ]
              log_fgsea("FGSEA filtered results: %d pathways (padj<=%s & abs(NES)>=%s)",
                        nrow(fg_filt), cfg$fgsea$padj_max, cfg$fgsea$abs_nes_min)

              fgsea_results[[cond]][[etype]][[dirn]] <- fg_filt

              ## Save filtered table (even if 0 rows, file will exist)
              fg_file <- file.path(fgsea_dir, sprintf("FGSEA_%s_%s_%s.tsv", cond, etype, dirn))
              readr::write_tsv(as.data.frame(fg_filt), fg_file)

              ## Plot (only if there is something to plot)
              top_n <- min(cfg$fgsea$top_n, nrow(fg_filt))
              if (top_n > 0) {
                plot_df <- fg_filt[1:top_n, ]
                plot_df$gs_name <- factor(plot_df$pathway, levels = rev(plot_df$pathway))

                plt <- ggplot2::ggplot(plot_df, ggplot2::aes(x = gs_name, y = NES)) +
                  ggplot2::geom_col(ggplot2::aes(fill = NES > 0)) +
                  ggplot2::coord_flip() +
                  ggplot2::labs(
                    title = sprintf("FGSEA Top %d (%s %s %s)", top_n, cond, etype, dirn),
                    x = "Pathway", y = "Normalized Enrichment Score"
                  ) +
                  ggplot2::theme_minimal()

                plot_path <- file.path(fgsea_dir, sprintf("FGSEA_top_%s_%s_%s.png", cond, etype, dirn))
                ggplot2::ggsave(plot_path, plt, width = 7, height = 4 + 0.2 * top_n, dpi = 300)
                plot_path_pdf <- sub("\\.png$", ".pdf", plot_path)
                ggplot2::ggsave(plot_path_pdf, plt, width = 7, height = 4 + 0.2 * top_n)
              }
            }
          }
        }

      }
    }
  }
}

## Save results as RDS ---------------------------------------------------------
go_rds <- file.path(step_output, "go_results.rds")
fgsea_rds <- file.path(step_output, "fgsea_results.rds")
saveRDS(go_results, go_rds)
saveRDS(fgsea_results, fgsea_rds)
message(sprintf("GO and FGSEA results saved to %s and %s", go_rds, fgsea_rds))

## Return results to global environment ---------------------------------------
assign("GO_RESULTS", go_results, envir = .GlobalEnv)
assign("FGSEA_RESULTS", fgsea_results, envir = .GlobalEnv)
message("Step 05 completed")

## ----------------------------------------------------------------------
## Shared GO-terms heatmaps across AS conditions (per event type / direction)
## ----------------------------------------------------------------------

## We build heatmaps from the in-memory GO_RESULTS list, grouping by:
##   - event type (EX / INT / ALTA / ALTD / ...)
##   - direction ('all', 'pos', 'neg')
##   - ontology (BP / CC / MF or single block when ONTOLOGY is missing)
##
## Each heatmap shows GO terms shared across >= 2 conditions.

try({
  if (length(go_results)) {
    # Gather all event types and directions actually present
    conds <- names(go_results)
    all_etypes <- unique(unlist(lapply(go_results, names)))
    all_dirns <- c("all", "pos", "neg")

    for (etype in all_etypes) {
      for (dirn in all_dirns) {
        # Collect GO data.frames per condition for this (etype, dirn)
        per_cond <- list()
        for (cond in conds) {
          if (is.null(go_results[[cond]][[etype]][[dirn]])) next
          ego <- go_results[[cond]][[etype]][[dirn]]
          df  <- as.data.frame(ego)
          if (!nrow(df)) next
          per_cond[[cond]] <- df
        }
        if (!length(per_cond)) next

        # Determine ontologies present; if none, treat as single block
        all_df <- do.call(rbind, lapply(names(per_cond), function(cn) {
          x <- per_cond[[cn]]
          x$..cond <- cn
          x
        }))

        if (!"ONTOLOGY" %in% names(all_df)) {
          all_df$ONTOLOGY <- "ALL"
        }
        ont_levels <- intersect(c("BP", "CC", "MF"), unique(as.character(all_df$ONTOLOGY)))
        if (!length(ont_levels)) {
          ont_levels <- unique(as.character(all_df$ONTOLOGY))
        }

        for (ont in ont_levels) {
          go_list <- list()
          for (cond in conds) {
            df <- per_cond[[cond]]
            if (is.null(df) || !nrow(df)) next
            if ("ONTOLOGY" %in% names(df)) {
              df_sub <- df[df$ONTOLOGY == ont, , drop = FALSE]
            } else {
              df_sub <- df
            }
            if (!nrow(df_sub)) next
            go_list[[cond]] <- df_sub
          }
          if (!length(go_list)) next

          outfile_base <- file.path(
            go_plot_dir,
            sprintf("GO_shared_heatmap_%s_%s_%s", etype, dirn, ont)
          )

          make_go_shared_heatmap(
            go_list          = go_list,
            outfile_basename = outfile_base,
            title            = sprintf(
              "GO Terms Heatmap (AS – %s, %s, %s)",
              etype, toupper(dirn), ont
            ),
            max_terms        = cfg$go$top_n * 10L,
            description_col  = "Description",
            id_col           = "ID",
            score_col        = NULL
          )
        }
      }
    }
  }
}, silent = TRUE)