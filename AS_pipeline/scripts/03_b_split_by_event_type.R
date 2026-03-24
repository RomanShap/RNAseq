# 03_split_by_event_type.R
#
# Step 3: Split filtered splicing events by event type (EX, INT, ALTA, ALTD)
# and direction (all/pos/neg).
#
# This script uses the list of filtered splicing tables from step 01 to
# classify events by their type prefix and ΔPSI sign.  The output is a
# nested list structure `EVENT_SPLITS` where the top level keys are
# conditions, the second level keys are event types, and the third level keys
# are directions (all/pos/neg).  It also summarises the number of events
# belonging to each category and optionally plots the distribution of event
# types for each condition.

message("Step 03: Splitting events by type and direction")

## Create output directory -----------------------------------------------------
step_output <- ensure_dir(PROJECT_ROOT, "output", "03_event_types")

if (!exists("FILTERED_EVENTS", envir = .GlobalEnv)) {
  stop("FILTERED_EVENTS object is missing; please run step 01 first")
}
filtered_tables <- get("FILTERED_EVENTS", envir = .GlobalEnv)

## Split events ---------------------------------------------------------------
event_splits <- list()
summary_list <- list()
for (cond in names(filtered_tables)) {
  df <- filtered_tables[[cond]]
  type_list <- split_event_types(df)
  cond_split <- list()
  cond_summary <- data.frame()
  for (etype in names(type_list)) {
    sub_df <- type_list[[etype]]
    dir_list <- split_by_direction(sub_df)
    cond_split[[etype]] <- dir_list
    # Summarise counts
    counts <- sapply(dir_list, nrow)
    cond_summary <- rbind(cond_summary, data.frame(
      condition = cond,
      event_type = etype,
      all = counts["all"],
      pos = counts["pos"],
      neg = counts["neg"]
    ))
  }
  event_splits[[cond]] <- cond_split
  summary_list[[cond]] <- cond_summary
}

summary_df <- dplyr::bind_rows(summary_list)

# ## ----------------------------------------------------------------------
# ## Pie charts: event type counts per condition (direction = "all")
# ## ----------------------------------------------------------------------

# pie_df <- summary_df %>%
#   dplyr::select(condition, event_type, all) %>%
#   dplyr::rename(count = all) %>%
#   # Keep only the four main VAST event types
#   dplyr::filter(event_type %in% c("EX", "INT", "ALTA", "ALTD")) %>%
#   # Display-only recode if you use "TAF" internally but want "TAF15" on plots
#   dplyr::mutate(
#     condition = dplyr::recode(condition, TAF = "TAF15"),
#     event_type = factor(event_type, levels = c("EX", "INT", "ALTA", "ALTD"))
#   )

# # Order conditions if present
# cond_levels <- c("FUS", "EWSR1", "TAF15")
# cond_levels <- cond_levels[cond_levels %in% unique(pie_df$condition)]
# pie_df$condition <- factor(pie_df$condition, levels = cond_levels)

# event_type_colors <- c(
#   EX   = "#F8766D",
#   INT  = "#7CAE00",
#   ALTA = "#00BFC4",
#   ALTD = "#C77CFF"
# )

# p_pie <- ggplot(pie_df, aes(x = "", y = count, fill = event_type)) +
#   geom_col(width = 1, color = "white") +
#   coord_polar(theta = "y") +
#   facet_wrap(~ condition, nrow = 1) +
#   geom_text(
#     aes(label = count),
#     position = position_stack(vjust = 0.5),
#     size = 4
#   ) +
#   scale_fill_manual(values = event_type_colors, name = "Event type") +
#   labs(title = "AS event counts") +
#   theme_void() +
#   theme(
#     plot.title = element_text(hjust = 0.5, face = "bold", size = 18),
#     strip.text = element_text(face = "bold", size = 12),
#     legend.position = "right"
#   )

# pie_out <- file.path(step_output, "AS_event_counts_pie.png")
# ggsave(pie_out, p_pie, width = 10, height = 4, dpi = 300)
# message("Saved event count pie charts to: ", pie_out)

## ----------------------------------------------------------------------
## Pie charts: full pies with radius proportional to total event count
##   - Full circle per condition via free_y
##   - Radius scaled as sqrt(total/max_total) so pie area ∝ total
## ----------------------------------------------------------------------

library(ggplot2)

pie_df <- summary_df %>%
  dplyr::select(condition, event_type, count = all) %>%
  dplyr::filter(event_type %in% c("EX", "INT", "ALTA", "ALTD")) %>%
  dplyr::mutate(
    # Optional display rename (keep if you want "TAF15" on plots)
    condition  = dplyr::recode(condition, TAF = "TAF15"),
    event_type = factor(event_type, levels = c("EX", "INT", "ALTA", "ALTD"))
  ) %>%
  dplyr::group_by(condition) %>%
  dplyr::arrange(event_type, .by_group = TRUE) %>%
  dplyr::mutate(
    total = sum(count, na.rm = TRUE),
    ymax  = cumsum(count),
    ymin  = dplyr::lag(ymax, default = 0)
  ) %>%
  dplyr::ungroup()

max_total <- max(pie_df$total, na.rm = TRUE)
pie_df <- dplyr::mutate(pie_df, radius = sqrt(total / max_total))

event_type_colors <- if (!is.null(cfg$go$event_type_colors)) {
  unlist(cfg$go$event_type_colors)
} else {
  c(EX = "#F8766D", INT = "#7CAE00", ALTA = "#00BFC4", ALTD = "#C77CFF")
}

p_pie_scaled <- ggplot(pie_df) +
  geom_rect(
    aes(xmin = 0, xmax = radius, ymin = ymin, ymax = ymax, fill = event_type),
    color = "white",
    linewidth = 0.7
  ) +
  geom_text(
    aes(x = radius * 0.6, y = (ymin + ymax) / 2, label = count),
    size = 4
  ) +
  facet_wrap(
    ~ condition,
    nrow = 1,
    scales = "free_y",
    labeller = ggplot2::labeller(condition = function(x) paste0(x, ": Event type counts"))
  ) +
  coord_polar(theta = "y", start = 0) +
  scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
  scale_fill_manual(values = event_type_colors, name = "Event type") +
  labs(title = "AS event counts") +
  theme_void() +
  theme(
    aspect.ratio = 1,
    plot.title   = element_text(hjust = 0.5, face = "bold", size = 18),
    strip.text   = element_text(face = "bold", size = 12),
    legend.position = "right"
  )

pie_path <- file.path(step_output, "AS_event_counts_scaled_radius.png")
ggsave(pie_path, p_pie_scaled, width = 12, height = 4.5, dpi = 300)
pie_path_pdf <- sub("\\.png$", ".pdf", pie_path)
ggsave(pie_path_pdf, p_pie_scaled, width = 12, height = 4.5)
message("Saved scaled pie charts to: ", pie_path, " and ", pie_path_pdf)

## ----------------------------------------------------------------------
## Pie charts: Positive events only
## ----------------------------------------------------------------------

pie_df_pos <- summary_df %>%
  dplyr::select(condition, event_type, count = pos) %>%
  dplyr::filter(event_type %in% c("EX", "INT", "ALTA", "ALTD")) %>%
  dplyr::mutate(
    condition  = dplyr::recode(condition, TAF = "TAF15"),
    event_type = factor(event_type, levels = c("EX", "INT", "ALTA", "ALTD"))
  ) %>%
  dplyr::group_by(condition) %>%
  dplyr::arrange(event_type, .by_group = TRUE) %>%
  dplyr::mutate(
    total = sum(count, na.rm = TRUE),
    ymax  = cumsum(count),
    ymin  = dplyr::lag(ymax, default = 0)
  ) %>%
  dplyr::ungroup()

max_total_pos <- max(pie_df_pos$total, na.rm = TRUE)
if (max_total_pos > 0) {
  pie_df_pos <- dplyr::mutate(pie_df_pos, radius = sqrt(total / max_total_pos))
  
  p_pie_scaled_pos <- ggplot(pie_df_pos) +
    geom_rect(
      aes(xmin = 0, xmax = radius, ymin = ymin, ymax = ymax, fill = event_type),
      color = "white",
      linewidth = 0.7
    ) +
    geom_text(
      aes(x = radius * 0.6, y = (ymin + ymax) / 2, label = count),
      size = 4
    ) +
    facet_wrap(
      ~ condition,
      nrow = 1,
      scales = "free_y",
      labeller = ggplot2::labeller(condition = function(x) paste0(x, ": Positive event type counts"))
    ) +
    coord_polar(theta = "y", start = 0) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_fill_manual(values = event_type_colors, name = "Event type") +
    labs(title = "AS event counts (Positive events only)") +
    theme_void() +
    theme(
      aspect.ratio = 1,
      plot.title   = element_text(hjust = 0.5, face = "bold", size = 18),
      strip.text   = element_text(face = "bold", size = 12),
      legend.position = "right"
    )
  
  pie_path_pos <- file.path(step_output, "AS_event_counts_scaled_radius_pos.png")
  ggsave(pie_path_pos, p_pie_scaled_pos, width = 12, height = 4.5, dpi = 300)
  pie_path_pos_pdf <- sub("\\.png$", ".pdf", pie_path_pos)
  ggsave(pie_path_pos_pdf, p_pie_scaled_pos, width = 12, height = 4.5)
  message("Saved scaled pie charts (positive) to: ", pie_path_pos, " and ", pie_path_pos_pdf)
}

## ----------------------------------------------------------------------
## Pie charts: Negative events only
## ----------------------------------------------------------------------

pie_df_neg <- summary_df %>%
  dplyr::select(condition, event_type, count = neg) %>%
  dplyr::filter(event_type %in% c("EX", "INT", "ALTA", "ALTD")) %>%
  dplyr::mutate(
    condition  = dplyr::recode(condition, TAF = "TAF15"),
    event_type = factor(event_type, levels = c("EX", "INT", "ALTA", "ALTD"))
  ) %>%
  dplyr::group_by(condition) %>%
  dplyr::arrange(event_type, .by_group = TRUE) %>%
  dplyr::mutate(
    total = sum(count, na.rm = TRUE),
    ymax  = cumsum(count),
    ymin  = dplyr::lag(ymax, default = 0)
  ) %>%
  dplyr::ungroup()

max_total_neg <- max(pie_df_neg$total, na.rm = TRUE)
if (max_total_neg > 0) {
  pie_df_neg <- dplyr::mutate(pie_df_neg, radius = sqrt(total / max_total_neg))
  
  p_pie_scaled_neg <- ggplot(pie_df_neg) +
    geom_rect(
      aes(xmin = 0, xmax = radius, ymin = ymin, ymax = ymax, fill = event_type),
      color = "white",
      linewidth = 0.7
    ) +
    geom_text(
      aes(x = radius * 0.6, y = (ymin + ymax) / 2, label = count),
      size = 4
    ) +
    facet_wrap(
      ~ condition,
      nrow = 1,
      scales = "free_y",
      labeller = ggplot2::labeller(condition = function(x) paste0(x, ": Negative event type counts"))
    ) +
    coord_polar(theta = "y", start = 0) +
    scale_x_continuous(limits = c(0, 1), expand = c(0, 0)) +
    scale_fill_manual(values = event_type_colors, name = "Event type") +
    labs(title = "AS event counts (Negative events only)") +
    theme_void() +
    theme(
      aspect.ratio = 1,
      plot.title   = element_text(hjust = 0.5, face = "bold", size = 18),
      strip.text   = element_text(face = "bold", size = 12),
      legend.position = "right"
    )
  
  pie_path_neg <- file.path(step_output, "AS_event_counts_scaled_radius_neg.png")
  ggsave(pie_path_neg, p_pie_scaled_neg, width = 12, height = 4.5, dpi = 300)
  pie_path_neg_pdf <- sub("\\.png$", ".pdf", pie_path_neg)
  ggsave(pie_path_neg_pdf, p_pie_scaled_neg, width = 12, height = 4.5)
  message("Saved scaled pie charts (negative) to: ", pie_path_neg, " and ", pie_path_neg_pdf)
}

## Save split tables ----------------------------------------------------------
plot_path <- file.path(step_output, "event_type_distribution.png")
# library(ggplot2)

dist_data <- summary_df %>%
  tidyr::pivot_longer(
    cols      = c(all, pos, neg),
    names_to  = "direction",
    values_to = "count"
  ) %>%
  dplyr::mutate(
    condition = factor(condition, levels = intersect(
      get("cfg_shared", envir = .GlobalEnv)$conditions$order,
      unique(condition)
    )),
    # explicit order of directions as columns: all | pos | neg
    direction = factor(direction, levels = c("all", "pos", "neg"))
  )

p <- ggplot(dist_data, aes(x = event_type, y = count, fill = direction)) +
  geom_col() +
  facet_grid(condition ~ direction) +  # rows = KO, columns = all/pos/neg
  labs(
    title = "Distribution of splicing event types by direction",
    x = "Event type",
    y = "Number of events"
  ) +
  scale_fill_manual(
    values = c(
      all = "#4CAF50",   # all  = green
      pos = "#FFC107",   # pos  = yellow
      neg = "#1E88E5"    # neg  = blue
    ),
    name = "direction"
  ) +
  theme_minimal() +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    strip.text  = element_text(face = "bold")
  )

ggsave(plot_path, p, width = 10, height = 6, dpi = 300)
plot_path_pdf <- sub("\\.png$", ".pdf", plot_path)
ggsave(plot_path_pdf, p, width = 10, height = 6)

## Return splits to global environment ----------------------------------------
assign("EVENT_SPLITS", event_splits, envir = .GlobalEnv)
# print(head(event_splits))
message("Step 03 completed")
# stop("03_split_by_event_type.R execution finished")