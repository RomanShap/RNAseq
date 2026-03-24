# Step 6b: Shared events heatmap visualization.
#
# This script creates a heatmap showing dPSI values for events shared across
# conditions, providing a visual comparison of splicing changes.

message("Step 6b: Creating shared events heatmap")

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
step_output <- ensure_dir(PROJECT_ROOT, "output", "06_event_overlap")

## Helper: get shared events across all conditions -----------------------------
get_shared_events <- function(membership_matrix) {
  if (is.null(membership_matrix) || nrow(membership_matrix) == 0) return(character(0))
  
  # Remove EVENT column
  membership_cols <- membership_matrix[, -1, drop = FALSE]
  
  # Find events present in all conditions
  shared <- membership_matrix$EVENT[rowSums(membership_cols) == ncol(membership_cols)]
  shared
}

## Create heatmap for each event type and direction ----------------------------
for (etype in names(event_membership)) {
  for (dirn in names(event_membership[[etype]])) {
    mat <- event_membership[[etype]][[dirn]]
    if (is.null(mat) || nrow(mat) == 0) next
    
    # Get shared events
    shared_events <- get_shared_events(mat)
    if (length(shared_events) == 0) next
    
    # Limit to top 100 shared events for visualization
    if (length(shared_events) > 100) {
      shared_events <- head(shared_events, 100)
    }
    
    # Build dPSI matrix for shared events
    conditions <- names(filtered_tables)
    dpsi_matrix <- matrix(NA, nrow = length(shared_events), ncol = length(conditions))
    rownames(dpsi_matrix) <- shared_events
    colnames(dpsi_matrix) <- conditions
    
    for (cond in conditions) {
      df <- filtered_tables[[cond]]
      dpsi_col <- intersect(
        c("E.dPsi.", "E[dPsi]", "dPsi", "DeltaPSI"),
        names(df)
      )
      
      if (length(dpsi_col) > 0) {
        idx <- match(shared_events, df$EVENT)
        valid_idx <- !is.na(idx)
        dpsi_matrix[valid_idx, cond] <- df[[dpsi_col[1]]][idx[valid_idx]]
      }
    }
    
    # Remove rows with all NA
    dpsi_matrix <- dpsi_matrix[rowSums(!is.na(dpsi_matrix)) > 0, , drop = FALSE]
    if (nrow(dpsi_matrix) == 0) next
    
    # Convert to long format for ggplot
    if (requireNamespace("reshape2", quietly = TRUE)) {
      dpsi_long <- reshape2::melt(dpsi_matrix, varnames = c("Event", "Condition"), value.name = "dPSI")
    } else {
      # Manual conversion if reshape2 not available
      dpsi_long <- data.frame(
        Event = rep(rownames(dpsi_matrix), ncol(dpsi_matrix)),
        Condition = rep(colnames(dpsi_matrix), each = nrow(dpsi_matrix)),
        dPSI = as.vector(dpsi_matrix)
      )
    }
    
    # Create heatmap
    p_heatmap <- ggplot(dpsi_long, aes(x = Condition, y = Event, fill = dPSI)) +
      geom_tile(color = "white", linewidth = 0.1) +
      scale_fill_gradient2(
        low = "blue",
        mid = "white",
        high = "yellow",
        midpoint = 0,
        na.value = "grey90",
        name = "ΔPSI"
      ) +
      labs(
        title = sprintf("Shared events dPSI heatmap (%s, %s)", etype, dirn),
        x = "Condition",
        y = "Event"
      ) +
      theme_minimal() +
      theme(
        plot.title = element_text(size = 14, face = "bold", hjust = 0.5),
        axis.text.x = element_text(size = 10),
        axis.text.y = element_text(size = 6),
        axis.title = element_text(size = 12),
        legend.position = "right"
      )
    
    heatmap_path <- file.path(step_output, sprintf("shared_events_heatmap_%s_%s", etype, dirn))
    save_plot_png_pdf(p_heatmap, heatmap_path, width = 8, height = max(6, length(shared_events) * 0.1))
  }
}

message("Step 6b completed")

