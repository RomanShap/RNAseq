## 02_c_build_AS_events_excel.R
##
## Build wide-format Excel summaries of alternative splicing events
## across EWSR1, FUS, and TAF KOs, including:
##   - chromosome coordinates
##   - dPSI (E[dPsi])
##   - MV[dPsi]_at_0.95
##   - gene symbol
##   - VastTools EVENT ID
##   - per-KO significance flags (filtered version only)
##
## Outputs (to output/02_c_build_as_events_excel/):
##   1. AS_events_EWSR1_FUS_TAF_wide.xlsx     – filtered events only
##   2. AS_events_EWSR1_FUS_TAF_wide_all.xlsx – all events (raw/unfiltered)
##
## Filtered: union of EVENT IDs from *_filtered_events.tsv
## Unfiltered: ALL events from INCLUSION_LEVELS_FULL (raw data combined)

message("Step 02_c: Building AS events Excel summaries (filtered + unfiltered)")

if (!exists("cfg", envir = .GlobalEnv)) {
  stop("cfg not found in global environment; run the AS config/initialisation script first.")
}
if (!exists("PROJECT_ROOT", envir = .GlobalEnv)) {
  stop("PROJECT_ROOT not found in global environment; run the AS config/initialisation script first.")
}

suppressPackageStartupMessages({
  library(readr)
  library(dplyr)
  library(tidyr)
  library(openxlsx)
})

# -------------------------------------------------------------------
# Input paths (use config)
# -------------------------------------------------------------------

as_out_dir <- ensure_dir(PROJECT_ROOT, "output", "02_c_build_as_events_excel")

filter_dir <- file.path(PROJECT_ROOT, "output", "01_filter")

filtered_files <- list(
  EWSR1 = file.path(filter_dir, "EWSR1_filtered_events.tsv"),
  FUS   = file.path(filter_dir, "FUS_filtered_events.tsv"),
  TAF   = file.path(filter_dir, "TAF_filtered_events.tsv")
)

vast_dir <- cfg$vast_tools_dir
if (is.null(vast_dir) || !dir.exists(vast_dir)) {
  stop("vast_tools_dir not set or not found in config: ", vast_dir)
}

diff_files <- list(
  EWSR1 = file.path(vast_dir, "diff_EWSR1KO_vs_WT.tab"),
  FUS   = file.path(vast_dir, "diff_FUSKO_vs_WT.tab"),
  TAF   = file.path(vast_dir, "diff_TAF15KO_vs_WT.tab")
)

incl_levels <- read_vast_inclusion_table(vast_dir)
incl_levels <- incl_levels %>%
  dplyr::rename(gene_symbol = GENE)

# -------------------------------------------------------------------
# Helper: read filtered events and mark significance
# -------------------------------------------------------------------

read_filtered_events <- function(path, ko_name) {
  if (!file.exists(path)) {
    warning("Filtered events file not found for ", ko_name, ": ", path)
    return(NULL)
  }
  df <- readr::read_tsv(path, show_col_types = FALSE, progress = FALSE)
  # Expect at least: GENE, EVENT, E[dPsi], MV[dPsi]_at_0.95
  if (!all(c("GENE", "EVENT") %in% colnames(df))) {
    stop("Filtered events file for ", ko_name, " is missing GENE/EVENT columns.")
  }
  df <- df %>%
    dplyr::rename(
      gene_symbol = GENE
    ) %>%
    dplyr::mutate(
      !!paste0("is_", ko_name, "_filtered") := TRUE
    )
  df
}

filtered_list <- list()
for (ko in names(filtered_files)) {
  filtered_list[[ko]] <- read_filtered_events(filtered_files[[ko]], ko)
}

# -------------------------------------------------------------------
# Helper: read diff tables (for non-filtered/non-significant events)
# -------------------------------------------------------------------

read_diff_table <- function(path, ko_name) {
  if (!file.exists(path)) {
    warning("Diff table not found for ", ko_name, ": ", path)
    return(NULL)
  }
  df <- readr::read_tsv(path, show_col_types = FALSE, progress = FALSE)
  # Expect at least: GENE, EVENT, E[dPsi], MV[dPsi]_at_0.95
  if (!all(c("GENE", "EVENT") %in% colnames(df))) {
    stop("Diff table for ", ko_name, " is missing GENE/EVENT columns.")
  }
  df %>%
    dplyr::rename(
      gene_symbol = GENE
    )
}

diff_list <- list()
for (ko in names(diff_files)) {
  diff_list[[ko]] <- read_diff_table(diff_files[[ko]], ko)
}

# -------------------------------------------------------------------
# Build union of EVENT IDs across all filtered tables
# -------------------------------------------------------------------

all_filtered <- filtered_list[!vapply(filtered_list, is.null, logical(1))]
if (!length(all_filtered)) {
  stop("No filtered_events.tsv files could be read; cannot build AS Excel.")
}

event_union <- unique(unlist(lapply(all_filtered, function(df) df$EVENT)))

events_df <- tibble::tibble(EVENT = event_union)

# -------------------------------------------------------------------
# Join full inclusion-level data from vast_tools for these events
# -------------------------------------------------------------------

events_with_coords <- events_df %>%
  dplyr::left_join(incl_levels, by = "EVENT")

# -------------------------------------------------------------------
# Join per-KO statistics (filtered first, then diff tables)
# -------------------------------------------------------------------

add_ko_columns <- function(events_tbl, ko_name, filtered_df, diff_df) {
  dpsi_col <- paste0("dPSI_", ko_name)
  mv_col   <- paste0("MV_", ko_name)
  flag_col <- paste0("is_", ko_name, "_filtered")

  out <- events_tbl

  # Start by adding empty columns
  out[[dpsi_col]] <- NA_real_
  out[[mv_col]]   <- NA_real_
  out[[flag_col]] <- FALSE

  # 1) Fill from filtered events (significant) — join by EVENT only to avoid .x/.y columns
  if (!is.null(filtered_df)) {
    filtered_subset <- filtered_df %>%
      dplyr::select(
        EVENT,
        `E[dPsi]`,
        `MV[dPsi]_at_0.95`,
        dplyr::all_of(flag_col)
      ) %>%
      dplyr::rename(
        !!dpsi_col := `E[dPsi]`,
        !!mv_col   := `MV[dPsi]_at_0.95`
      )

    out <- out %>%
      dplyr::left_join(filtered_subset, by = "EVENT")
    # Coalesce joined values over existing (filtered wins)
    out[[dpsi_col]] <- dplyr::coalesce(out[[paste0(dpsi_col, ".y")]], out[[paste0(dpsi_col, ".x")]], out[[dpsi_col]])
    out[[mv_col]]   <- dplyr::coalesce(out[[paste0(mv_col, ".y")]], out[[paste0(mv_col, ".x")]], out[[mv_col]])
    out[[flag_col]] <- dplyr::coalesce(out[[paste0(flag_col, ".y")]], out[[paste0(flag_col, ".x")]], out[[flag_col]])
    out <- out %>% dplyr::select(-dplyr::ends_with(".x"), -dplyr::ends_with(".y"))
  }

  # 2) For rows still NA for dPSI/MV, try to fill from diff table — join by EVENT only
  if (!is.null(diff_df)) {
    missing_idx <- is.na(out[[dpsi_col]]) | is.na(out[[mv_col]])
    if (any(missing_idx)) {
      diff_subset <- diff_df %>%
        dplyr::select(EVENT, `E[dPsi]`, `MV[dPsi]_at_0.95`) %>%
        dplyr::rename(
          !!dpsi_col := `E[dPsi]`,
          !!mv_col   := `MV[dPsi]_at_0.95`
        )

      out <- out %>%
        dplyr::left_join(diff_subset, by = "EVENT", suffix = c("", "_diff"))
      dpsi_diff_col <- paste0(dpsi_col, "_diff")
      mv_diff_col   <- paste0(mv_col, "_diff")
      if (dpsi_diff_col %in% names(out)) {
        out[[dpsi_col]] <- dplyr::coalesce(out[[dpsi_col]], out[[dpsi_diff_col]])
        out[[dpsi_diff_col]] <- NULL
      }
      if (mv_diff_col %in% names(out)) {
        out[[mv_col]] <- dplyr::coalesce(out[[mv_col]], out[[mv_diff_col]])
        out[[mv_diff_col]] <- NULL
      }
    }
  }

  out
}

wide_events <- events_with_coords

for (ko in c("EWSR1", "FUS", "TAF")) {
  wide_events <- add_ko_columns(
    events_tbl  = wide_events,
    ko_name     = ko,
    filtered_df = filtered_list[[ko]],
    diff_df     = diff_list[[ko]]
  )
}

# -------------------------------------------------------------------
# Final ordering and Excel export
# -------------------------------------------------------------------

# Drop any leftover .x/.y columns from joins
wide_events <- wide_events %>%
  dplyr::select(-dplyr::ends_with(".x"), -dplyr::ends_with(".y"))

# Drop FullCO, COMPLEX, and sample columns (PSI and -Q for EWSR1KO, FUSKO, TAF15KO, WT)
wide_events <- wide_events %>%
  dplyr::select(
    -dplyr::any_of(c("FullCO", "COMPLEX")),
    -dplyr::starts_with("SHSY5Y_EWSR1KO"),
    -dplyr::starts_with("SHSY5Y_FUSKO"),
    -dplyr::starts_with("SHSY5Y_TAF15KO"),
    -dplyr::starts_with("SHSY5Y_WT_")
  )

wide_events <- wide_events %>%
  dplyr::relocate(
    EVENT,
    gene_symbol,
    COORD,
    dplyr::everything()
  )

# -------------------------------------------------------------------
# Write filtered Excel
# -------------------------------------------------------------------

xlsx_path <- file.path(as_out_dir, "AS_events_EWSR1_FUS_TAF_wide.xlsx")
wb <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb, "AS_events")
openxlsx::writeData(wb, "AS_events", wide_events)
openxlsx::saveWorkbook(wb, xlsx_path, overwrite = TRUE)
message("Written filtered AS events Excel summary to: ", xlsx_path)

# -------------------------------------------------------------------
# Build unfiltered (raw/all) Excel – same style, no filtering
# -------------------------------------------------------------------

message("Building unfiltered AS events Excel (all events from inclusion levels)...")

events_all_df <- tibble::tibble(EVENT = unique(incl_levels$EVENT))
events_all_with_coords <- events_all_df %>%
  dplyr::left_join(incl_levels, by = "EVENT")

# Add per-KO dPSI/MV from diff tables (no filter; is_*_filtered = FALSE)
add_ko_columns_unfiltered <- function(events_tbl, ko_name, diff_df) {
  dpsi_col <- paste0("dPSI_", ko_name)
  mv_col   <- paste0("MV_", ko_name)
  flag_col <- paste0("is_", ko_name, "_filtered")

  out <- events_tbl
  out[[dpsi_col]] <- NA_real_
  out[[mv_col]]   <- NA_real_
  out[[flag_col]] <- FALSE

  if (!is.null(diff_df) && file.exists(diff_files[[ko_name]])) {
    diff_subset <- diff_df %>%
      dplyr::select(EVENT, `E[dPsi]`, `MV[dPsi]_at_0.95`) %>%
      dplyr::rename(
        !!dpsi_col := `E[dPsi]`,
        !!mv_col   := `MV[dPsi]_at_0.95`
      )
    out <- out %>%
      dplyr::left_join(diff_subset, by = "EVENT", suffix = c("", "_diff"))
    dpsi_diff_col <- paste0(dpsi_col, "_diff")
    mv_diff_col   <- paste0(mv_col, "_diff")
    if (dpsi_diff_col %in% names(out)) {
      out[[dpsi_col]] <- dplyr::coalesce(out[[dpsi_col]], out[[dpsi_diff_col]])
      out[[dpsi_diff_col]] <- NULL
    }
    if (mv_diff_col %in% names(out)) {
      out[[mv_col]] <- dplyr::coalesce(out[[mv_col]], out[[mv_diff_col]])
      out[[mv_diff_col]] <- NULL
    }
  }
  out
}

wide_events_all <- events_all_with_coords
for (ko in c("EWSR1", "FUS", "TAF")) {
  wide_events_all <- add_ko_columns_unfiltered(
    events_tbl = wide_events_all,
    ko_name    = ko,
    diff_df    = diff_list[[ko]]
  )
}

wide_events_all <- wide_events_all %>%
  dplyr::select(-dplyr::ends_with(".x"), -dplyr::ends_with(".y")) %>%
  dplyr::select(
    -dplyr::any_of(c("FullCO", "COMPLEX")),
    -dplyr::starts_with("SHSY5Y_EWSR1KO"),
    -dplyr::starts_with("SHSY5Y_FUSKO"),
    -dplyr::starts_with("SHSY5Y_TAF15KO"),
    -dplyr::starts_with("SHSY5Y_WT_")
  ) %>%
  dplyr::relocate(EVENT, gene_symbol, COORD, dplyr::everything())

xlsx_all_path <- file.path(as_out_dir, "AS_events_EWSR1_FUS_TAF_wide_all.xlsx")
wb_all <- openxlsx::createWorkbook()
openxlsx::addWorksheet(wb_all, "AS_events")
openxlsx::writeData(wb_all, "AS_events", wide_events_all)
openxlsx::saveWorkbook(wb_all, xlsx_all_path, overwrite = TRUE)
message("Written unfiltered AS events Excel summary to: ", xlsx_all_path)

