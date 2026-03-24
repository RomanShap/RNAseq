#!/usr/bin/env Rscript

## 05_ismara_go_de_gene_table.R
## Join DE combined per-gene log2FC values with GO annotations, restricted to
## GO terms that are enriched in the ISMARA GO tables for each condition.
##
## Output (per condition, if data are available):
##   03_diff_TF/GO/GO_ISMARA_<label>_genes_with_log2FC.tsv
## with columns including at least:
##   gene, ensembl_id, go_term_id, go_description, log2FoldChange, condition_de, go_label

if (!exists("cfg", envir = .GlobalEnv)) {
  stop("'cfg' not found – run from ISMARA_main.R so config is loaded.")
}
if (!exists("output_dir", envir = .GlobalEnv)) {
  stop("'output_dir' not found – run from ISMARA_main.R so globals are initialised.")
}

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(openxlsx)
  library(AnnotationDbi)
  library(org.Hs.eg.db)
})

message("Step 05: ISMARA GO gene table with DE log2FC")

## ----------------------------------------------------------------------
## 1) Resolve paths and basic settings
## ----------------------------------------------------------------------

de_combined_path <- tryCatch(
  cfg$de$combined_table,
  error = function(e) NULL
)

if (is.null(de_combined_path) || !nzchar(de_combined_path)) {
  message("05_ismara_go_de_gene_table: cfg$de$combined_table not set – skipping.")
  quit(save = "no")
}

if (!file.exists(de_combined_path)) {
  message("05_ismara_go_de_gene_table: DE combined table not found at: ", de_combined_path)
  message("  (Run the DE pipeline to generate DE_combined_all.xlsx, then rerun ISMARA.)")
  quit(save = "no")
}

tf_root <- ensure_dir(output_dir, "03_diff_TF")
go_dir  <- ensure_dir(tf_root, "GO")

go_files <- list.files(
  go_dir,
  pattern = "^GO_ISMARA_.*_all_terms\\.tsv$",
  full.names = TRUE
)

if (!length(go_files)) {
  message("05_ismara_go_de_gene_table: No GO_ISMARA_*_all_terms.tsv files found in ", go_dir, " – skipping.")
  quit(save = "no")
}

go_labels <- sub("^GO_ISMARA_(.*)_all_terms\\.tsv$", "\\1", basename(go_files))
names(go_files) <- go_labels

## Ontology filter matching cfg$go$ontology (BP/MF/CC/ALL)
go_ontology <- tryCatch(cfg$go$ontology, error = function(e) "BP")
go_ontology <- toupper(as.character(go_ontology %||% "BP"))
ontology_keep <- switch(
  go_ontology,
  "BP"  = "BP",
  "MF"  = "MF",
  "CC"  = "CC",
  "ALL" = c("BP", "MF", "CC"),
  c("BP", "MF", "CC")
)

## Simple infix to avoid redefining elsewhere
`%||%` <- function(a, b) if (!is.null(a)) a else b

## ----------------------------------------------------------------------
## 2) Read DE combined table and reshape to long format
## ----------------------------------------------------------------------

message("05_ismara_go_de_gene_table: Reading DE combined table from ", de_combined_path)

de_df <- openxlsx::read.xlsx(de_combined_path)

if (!all(c("ensembl_id", "gene_symbol") %in% names(de_df))) {
  stop("DE combined table must contain 'ensembl_id' and 'gene_symbol' columns.")
}

lfc_cols <- grep("^log2FoldChange_", names(de_df), value = TRUE)

if (!length(lfc_cols)) {
  stop("No 'log2FoldChange_*' columns found in DE combined table; cannot proceed.")
}

de_long <- de_df %>%
  dplyr::select(ensembl_id, gene_symbol, dplyr::all_of(lfc_cols)) %>%
  tidyr::pivot_longer(
    cols = dplyr::all_of(lfc_cols),
    names_to = "contrast",
    values_to = "log2FoldChange"
  ) %>%
  dplyr::mutate(
    condition_de = sub("^log2FoldChange_", "", contrast)
  ) %>%
  dplyr::filter(!is.na(log2FoldChange))

if (!nrow(de_long)) {
  message("05_ismara_go_de_gene_table: No non-NA log2FoldChange values found; nothing to do.")
  quit(save = "no")
}

all_genes <- unique(de_long$gene_symbol[!is.na(de_long$gene_symbol) & nzchar(de_long$gene_symbol)])

if (!length(all_genes)) {
  message("05_ismara_go_de_gene_table: No valid gene_symbol values in DE table; nothing to do.")
  quit(save = "no")
}

## ----------------------------------------------------------------------
## 3) Get gene -> GO annotation from org.Hs.eg.db
## ----------------------------------------------------------------------

message("05_ismara_go_de_gene_table: Retrieving GO annotations for ", length(all_genes), " genes from org.Hs.eg.db")

anno_raw <- AnnotationDbi::select(
  org.Hs.eg.db,
  keys    = all_genes,
  keytype = "SYMBOL",
  columns = c("GOALL", "ONTOLOGYALL")
)

if (is.null(anno_raw) || !nrow(anno_raw)) {
  message("05_ismara_go_de_gene_table: No GO annotations returned for supplied genes; skipping.")
  quit(save = "no")
}

anno <- anno_raw %>%
  dplyr::rename(
    gene_symbol = SYMBOL,
    go_term_id  = GOALL,
    ontology    = ONTOLOGYALL
  ) %>%
  dplyr::filter(!is.na(go_term_id), !is.na(ontology)) %>%
  dplyr::filter(ontology %in% ontology_keep)

if (!nrow(anno)) {
  message("05_ismara_go_de_gene_table: After ontology filter, no GO annotations remain; skipping.")
  quit(save = "no")
}

## ----------------------------------------------------------------------
## 4) Helper to map DE condition to GO label
## ----------------------------------------------------------------------

map_condition_to_go_label <- function(cond, available_labels) {
  ## Try a series of plausible labels and pick the first that exists
  candidates <- unique(c(
    cond,
    paste0(cond, "KO"),
    sub("KO$", "", cond),
    gsub("R1$", "", cond),
    gsub("15$", "", cond)
  ))
  hit <- candidates[candidates %in% available_labels]
  if (length(hit)) hit[[1]] else NA_character_
}

## ----------------------------------------------------------------------
## 5) Build gene-level GO tables per condition
## ----------------------------------------------------------------------

conditions_de <- sort(unique(de_long$condition_de))

message("05_ismara_go_de_gene_table: Found DE conditions: ",
        paste(conditions_de, collapse = ", "))

written_files <- character(0)

for (cond in conditions_de) {
  go_label <- map_condition_to_go_label(cond, go_labels)
  if (!nzchar(go_label) || is.na(go_label)) {
    message("  - Skipping condition '", cond,
            "': no matching GO_ISMARA_<label>_all_terms.tsv label found.")
    next
  }

  go_file <- go_files[[go_label]]
  if (is.null(go_file) || !file.exists(go_file)) {
    message("  - Skipping condition '", cond,
            "': GO file not found for label '", go_label, "'.")
    next
  }

  message("  - Processing condition '", cond,
          "' using GO label '", go_label, "' from file: ", basename(go_file))

  go_terms <- tryCatch(
    readr::read_tsv(go_file, show_col_types = FALSE),
    error = function(e) {
      warning("    Failed to read GO file ", go_file, ": ", e$message)
      NULL
    }
  )
  if (is.null(go_terms) || !nrow(go_terms) || !"term_id" %in% names(go_terms)) {
    message("    GO file has no rows or missing 'term_id' column; skipping condition '", cond, "'.")
    next
  }

  cond_go_ids <- unique(go_terms$term_id[!is.na(go_terms$term_id)])
  if (!length(cond_go_ids)) {
    message("    No GO term IDs in GO file for '", cond, "'; skipping.")
    next
  }

  de_cond <- de_long %>%
    dplyr::filter(condition_de == cond) %>%
    dplyr::select(ensembl_id, gene_symbol, log2FoldChange, condition_de)

  if (!nrow(de_cond)) {
    message("    No DE rows for condition '", cond, "'; skipping.")
    next
  }

  anno_cond <- anno %>%
    dplyr::filter(
      gene_symbol %in% de_cond$gene_symbol,
      go_term_id %in% cond_go_ids
    )

  if (!nrow(anno_cond)) {
    message("    No overlapping gene–GO annotations for condition '", cond, "'; skipping.")
    next
  }

  joined <- anno_cond %>%
    dplyr::inner_join(de_cond, by = "gene_symbol") %>%
    dplyr::inner_join(
      go_terms %>% dplyr::select(term_id, description),
      by = c("go_term_id" = "term_id")
    )

  if (!nrow(joined)) {
    message("    Join produced 0 rows for condition '", cond, "'; skipping.")
    next
  }

  out_df <- joined %>%
    dplyr::transmute(
      gene          = gene_symbol,
      ensembl_id    = ensembl_id,
      go_term_id    = go_term_id,
      go_description = description,
      log2FoldChange = log2FoldChange,
      condition_de   = condition_de,
      go_label       = go_label
    ) %>%
    dplyr::arrange(gene, go_term_id)

  out_file <- file.path(go_dir, paste0("GO_ISMARA_", go_label, "_genes_with_log2FC.tsv"))

  readr::write_tsv(out_df, out_file)
  message("    Wrote ", nrow(out_df), " gene–GO rows to: ", out_file)

  written_files <- c(written_files, out_file)
}

if (!length(written_files)) {
  message("05_ismara_go_de_gene_table: No gene-level GO tables were written (no matching DE/GO combinations).")
} else {
  message("05_ismara_go_de_gene_table: Finished. Wrote ", length(written_files), " file(s).")
}

