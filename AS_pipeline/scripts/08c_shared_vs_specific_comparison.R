# Step 8c: Comparison of shared vs condition-specific dPSI values.
#
# This script compares the magnitude of dPSI changes between shared events
# and condition-specific events.

message("Step 8c: Creating shared vs specific dPSI comparison")

## Check prerequisites ---------------------------------------------------------
if (!exists("EVENT_MEMBERSHIP", envir = .GlobalEnv)) {
  stop("EVENT_MEMBERSHIP object is missing; please run step 06 first")
}
if (!exists("FILTERED_EVENTS", envir = .GlobalEnv)) {
  stop("FILTERED_EVENTS object is missing; please run step 01 first")
}

event_membership <- get("EVENT_MEMBERSHIP", envir = .GlobalEnv)
filtered_tables <- get("FILTERED_EVENTS", envir = .GlobalEnv)

## Create output directory -----------------------------------------------------
step_output <- ensure_dir(PROJECT_ROOT, "output", "08_go_shared_events")

## Helper: classify events as shared or specific -------------------------------
classify_events <- function(membership_matrix) {
  if (is.null(membership_matrix) || nrow(membership_matrix) == 0) {
    return(list(shared = character(0), specific = character(0)))
  }
  
  membership_cols <- membership_matrix[, -1, drop = FALSE]
  n_conditions <- ncol(membership_cols)
  
  # Shared: present in all conditions
  shared <- membership_matrix$EVENT[rowSums(membership_cols) == n_conditions]
  
  # Specific: present in only one condition
  specific <- membership_matrix$EVENT[rowSums(membership_cols) == 1]
  
  list(shared = shared, specific = specific)
}

## Create comparison plots for each event type and direction -------------------
for (etype in names(event_membership)) {
  for (dirn in names(event_membership[[etype]])) {
    mat <- event_membership[[etype]][[dirn]]
    if (is.null(mat) || nrow(mat) == 0) next
    
    event_classes <- classify_events(mat)
    if (length(event_classes$shared) == 0 && length(event_classes$specific) == 0) next
    
    # Collect dPSI values
    comparison_data <- list()
    
    for (cond in names(filtered_tables)) {
      df <- filtered_tables[[cond]]
      dpsi_col <- intersect(
        c("E.dPsi.", "E[dPsi]", "dPsi", "DeltaPSI"),
        names(df)
      )
      
      if (length(dpsi_col) == 0) next
      
      # Shared events
      shared_idx <- match(event_classes$shared, df$EVENT)
      shared_idx <- shared_idx[!is.na(shared_idx)]
      if (length(shared_idx) > 0) {
        comparison_data[[length(comparison_data) + 1]] <- data.frame(
          Condition = cond,
          Category = "Shared",
          abs_dPSI = abs(df[[dpsi_col[1]]][shared_idx])
        )
      }
      
      # Specific events (only for this condition)
      cond_specific <- mat$EVENT[mat[[cond]] == 1 & rowSums(mat[, -1, drop = FALSE]) == 1]
      specific_idx <- match(cond_specific, df$EVENT)
      specific_idx <- specific_idx[!is.na(specific_idx)]
      if (length(specific_idx) > 0) {
        comparison_data[[length(comparison_data) + 1]] <- data.frame(
          Condition = cond,
          Category = "Condition-specific",
          abs_dPSI = abs(df[[dpsi_col[1]]][specific_idx])
        )
      }
    }
    
    if (length(comparison_data) == 0) next
    
    comp_df <- dplyr::bind_rows(comparison_data)
    comp_df <- comp_df[!is.na(comp_df$abs_dPSI), ]
    
    if (nrow(comp_df) == 0) next
    
    # Create comparison plot
    p_comp <- ggplot(comp_df, aes(x = Category, y = abs_dPSI, fill = Category)) +
      geom_violin(alpha = 0.7, trim = FALSE) +
      geom_boxplot(width = 0.2, alpha = 0.8, outlier.size = 0.5) +
      facet_wrap(~ Condition, ncol = length(unique(comp_df$Condition))) +
      scale_fill_manual(values = c("Shared" = "#4CAF50", "Condition-specific" = "#FF9800")) +
      labs(
        title = sprintf("|ΔPSI| comparison: Shared vs Condition-specific (%s, %s)", etype, dirn),
        x = "Category",
        y = "|ΔPSI|"
      ) +
      theme_minimal() +
      theme(
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
        axis.text = element_text(size = 10),
        axis.title = element_text(size = 12),
        legend.position = "none",
        strip.text = element_text(face = "bold")
      )
    
    comp_path <- file.path(step_output, sprintf("shared_vs_specific_comparison_%s_%s", etype, dirn))
    save_plot_png_pdf(p_comp, comp_path, width = 12, height = 6)
  }
}

message("Step 8c completed")


