# Step 10c: Statistical analysis of RBP proportions across conditions
#
# This script addresses whether differences in RBP counts are statistically
# significant after accounting for differences in total splicing events.
# It performs:
# - Chi-square tests for overall differences
# - Fisher's exact tests for pairwise comparisons
# - Proportion tests
# - Poisson regression to compare rates per event
# - Creates plots and tables showing statistical significance

message("Step 10c: Statistical analysis of RBP proportions")

## Check prerequisites ---------------------------------------------------------
if (!exists("PROJECT_ROOT", envir = .GlobalEnv)) {
  stop("PROJECT_ROOT not found. Please run from AS_main.R")
}

if (!exists("cfg", envir = .GlobalEnv)) {
  stop("'cfg' not found (configuration list).")
}

## Create output directories -----------------------------------------------------
step_output <- ensure_dir(PROJECT_ROOT, "output", "10_rbp_intersection")
stats_dir <- ensure_dir(step_output, "statistical_analysis")

## Load required libraries -----------------------------------------------------
suppressPackageStartupMessages({
  library(dplyr)
  library(readr)
  library(tidyr)
  library(ggplot2)
  library(gridExtra)
  library(MASS)
})

## Load RBP gene list ----------------------------------------------------------
rbp_file <- "/hdd/home/roman/FETseq/Resourses/RNA_binding_proteins.csv"
if (!file.exists(rbp_file)) {
  stop("RBP file not found: ", rbp_file)
}

rbp_df <- readr::read_csv(rbp_file, show_col_types = FALSE)
rbp_genes <- unique(rbp_df[[1]])  # First column contains gene names
rbp_genes <- rbp_genes[!is.na(rbp_genes) & nzchar(rbp_genes)]
message(sprintf("Loaded %d unique RBP genes from %s", length(rbp_genes), basename(rbp_file)))

## Load data files -------------------------------------------------------------
# Read AS RBP data
as_rbp_file <- file.path(step_output, "tables", "AS_RBPs_dPSI_all.tsv")
if (!file.exists(as_rbp_file)) {
  stop("AS RBP file not found: ", as_rbp_file, "\nPlease run step 10 first")
}

as_rbp <- read_tsv(as_rbp_file, show_col_types = FALSE)
message(sprintf("Loaded AS RBP data: %d RBPs", nrow(as_rbp)))

# Read summary metrics
summary_metrics_file <- file.path(PROJECT_ROOT, "output", "02_metrics", "summary_metrics.tsv")
if (!file.exists(summary_metrics_file)) {
  stop("Summary metrics file not found: ", summary_metrics_file)
}

summary_metrics <- read_tsv(summary_metrics_file, show_col_types = FALSE)
message(sprintf("Loaded summary metrics for %d conditions", nrow(summary_metrics)))

# Read AS event gene stats (for unique gene counts)
as_gene_stats_file <- file.path(PROJECT_ROOT, "output", "03_c_de_as_overlap", "AS_event_gene_stats.tsv")
if (file.exists(as_gene_stats_file)) {
  as_gene_stats <- read_tsv(as_gene_stats_file, show_col_types = FALSE)
  # Calculate unique genes per condition
  unique_genes_per_cond <- as_gene_stats %>%
    group_by(condition) %>%
    summarise(n_genes = max(n_genes), .groups = "drop")
  message("Loaded AS gene statistics")
} else {
  unique_genes_per_cond <- NULL
  warning("AS gene stats file not found, will use total events as denominator")
}

# Read DE_AS overlap stats to get total AS genes per condition
de_as_overlap_file <- file.path(PROJECT_ROOT, "output", "03_c_de_as_overlap", "DE_AS_overlap_stats.tsv")
if (file.exists(de_as_overlap_file)) {
  de_as_overlap <- read_tsv(de_as_overlap_file, show_col_types = FALSE)
  message("Loaded DE-AS overlap statistics")
} else {
  de_as_overlap <- NULL
  warning("DE-AS overlap stats file not found, enrichment analysis will be limited")
}

## Count RBPs per condition ----------------------------------------------------
# Count non-NA values for each condition
rbp_counts <- data.frame(
  condition = c("EWSR1", "FUS", "TAF"),
  n_rbp = c(
    sum(!is.na(as_rbp$dPSI_EWSR1)),
    sum(!is.na(as_rbp$dPSI_FUS)),
    sum(!is.na(as_rbp$dPSI_TAF))
  ),
  stringsAsFactors = FALSE
)

# Merge with summary metrics
rbp_counts <- rbp_counts %>%
  left_join(summary_metrics %>% 
              dplyr::select(condition, total_events), 
            by = "condition")

# Add unique gene counts if available
if (!is.null(unique_genes_per_cond)) {
  rbp_counts <- rbp_counts %>%
    left_join(unique_genes_per_cond, by = "condition")
} else {
  rbp_counts$n_genes <- rbp_counts$total_events  # Fallback
}

# Total background RBPs (all genes in the file)
total_background_rbps <- nrow(as_rbp)

# Calculate proportions
rbp_counts <- rbp_counts %>%
  mutate(
    rbp_per_event = n_rbp / total_events,
    rbp_per_100_events = (n_rbp / total_events) * 100,
    rbp_per_gene = n_rbp / n_genes,
    rbp_per_100_genes = (n_rbp / n_genes) * 100,
    proportion_of_background = n_rbp / total_background_rbps
  )

message("\n=== RBP Counts and Proportions ===")
print(rbp_counts)

## Enrichment Analysis: Are RBPs over-represented in AS genes? ----------------
# This tests if RBPs are more likely to be in AS genes than expected by chance

if (!is.null(de_as_overlap)) {
  message("\n=== RBP Enrichment in AS Genes ===")
  
  # Get AS genes per condition
  enrichment_results <- data.frame(
    condition = character(),
    n_rbp_in_as = integer(),
    n_as_genes = integer(),
    n_rbp_total = integer(),
    n_genes_total = integer(),
    expected_rbp = numeric(),
    enrichment_ratio = numeric(),
    p_value = numeric(),
    stringsAsFactors = FALSE
  )
  
  # We need to estimate total genes in background
  # Use a reasonable estimate (human genome has ~20,000 protein-coding genes)
  # Or we can use the maximum from DE results if available
  # For now, use a conservative estimate based on common gene sets
  total_genes_background <- 20000  # Approximate human protein-coding genes
  
  for (cond in c("EWSR1", "FUS", "TAF")) {
    # Number of RBPs with AS in this condition
    n_rbp_in_as <- rbp_counts$n_rbp[rbp_counts$condition == cond]
    
    # Number of AS genes in this condition
    n_as_genes <- de_as_overlap$as_genes[de_as_overlap$condition == cond]
    
    # Total RBPs in background
    n_rbp_total <- length(rbp_genes)
    
    # Hypergeometric test: Are RBPs enriched in AS genes?
    # H0: RBPs are not enriched (proportion in AS = proportion in background)
    # H1: RBPs are enriched (proportion in AS > proportion in background)
    
    # Hypergeometric test parameters:
    # - Total genes: total_genes_background
    # - RBPs in total: n_rbp_total
    # - AS genes: n_as_genes
    # - RBPs in AS: n_rbp_in_as
    
    # Expected number of RBPs in AS genes under null hypothesis
    expected_rbp <- (n_rbp_total / total_genes_background) * n_as_genes
    
    # Enrichment ratio (observed / expected)
    enrichment_ratio <- n_rbp_in_as / expected_rbp
    
    # Hypergeometric test (one-sided, testing for enrichment)
    # phyper(q, m, n, k) where:
    # q = number of successes (RBPs in AS) - 1 (for upper tail)
    # m = number of RBPs in total
    # n = number of non-RBPs in total
    # k = number of AS genes
    p_value_enrichment <- phyper(
      q = n_rbp_in_as - 1,
      m = n_rbp_total,
      n = total_genes_background - n_rbp_total,
      k = n_as_genes,
      lower.tail = FALSE
    )
    
    enrichment_results <- rbind(enrichment_results, data.frame(
      condition = cond,
      n_rbp_in_as = n_rbp_in_as,
      n_as_genes = n_as_genes,
      n_rbp_total = n_rbp_total,
      n_genes_total = total_genes_background,
      expected_rbp = expected_rbp,
      enrichment_ratio = enrichment_ratio,
      p_value = p_value_enrichment,
      stringsAsFactors = FALSE
    ))
  }
  
  enrichment_results <- enrichment_results %>%
    mutate(
      significant = p_value < 0.05,
      p_value_formatted = ifelse(p_value < 0.001,
                                 sprintf("%.2e", p_value),
                                 sprintf("%.4f", p_value))
    )
  
  message("\nEnrichment test results:")
  print(enrichment_results)
  
  # Save enrichment results
  write_tsv(enrichment_results, file.path(stats_dir, "rbp_enrichment_in_as_genes.tsv"))
  message(sprintf("\nEnrichment results saved to: %s", 
                  file.path(stats_dir, "rbp_enrichment_in_as_genes.tsv")))
  
} else {
  warning("Cannot perform enrichment analysis: DE-AS overlap stats not available")
  enrichment_results <- NULL
}

## Statistical Tests -----------------------------------------------------------

### 1. Chi-square test for independence
contingency_table <- matrix(
  c(
    rbp_counts$n_rbp[rbp_counts$condition == "EWSR1"],
    rbp_counts$n_rbp[rbp_counts$condition == "FUS"],
    rbp_counts$n_rbp[rbp_counts$condition == "TAF"],
    total_background_rbps - rbp_counts$n_rbp[rbp_counts$condition == "EWSR1"],
    total_background_rbps - rbp_counts$n_rbp[rbp_counts$condition == "FUS"],
    total_background_rbps - rbp_counts$n_rbp[rbp_counts$condition == "TAF"]
  ),
  nrow = 3,
  ncol = 2,
  byrow = FALSE,
  dimnames = list(
    Condition = c("EWSR1", "FUS", "TAF"),
    Status = c("AS_RBP", "Not_AS_RBP")
  )
)

chi_sq_test <- chisq.test(contingency_table)
message("\n=== Chi-square Test ===")
message(sprintf("Chi-square statistic: %.4f", chi_sq_test$statistic))
message(sprintf("p-value: %.4e", chi_sq_test$p.value))
message(sprintf("Degrees of freedom: %d", chi_sq_test$parameter))

### 2. Pairwise Fisher's exact tests
fisher_results <- list()

# EWSR1 vs FUS
fisher_ews_fus <- fisher.test(
  matrix(
    c(
      rbp_counts$n_rbp[rbp_counts$condition == "EWSR1"],
      rbp_counts$n_rbp[rbp_counts$condition == "FUS"],
      total_background_rbps - rbp_counts$n_rbp[rbp_counts$condition == "EWSR1"],
      total_background_rbps - rbp_counts$n_rbp[rbp_counts$condition == "FUS"]
    ),
    nrow = 2
  )
)
fisher_results[["EWSR1_vs_FUS"]] <- fisher_ews_fus

# EWSR1 vs TAF
fisher_ews_taf <- fisher.test(
  matrix(
    c(
      rbp_counts$n_rbp[rbp_counts$condition == "EWSR1"],
      rbp_counts$n_rbp[rbp_counts$condition == "TAF"],
      total_background_rbps - rbp_counts$n_rbp[rbp_counts$condition == "EWSR1"],
      total_background_rbps - rbp_counts$n_rbp[rbp_counts$condition == "TAF"]
    ),
    nrow = 2
  )
)
fisher_results[["EWSR1_vs_TAF"]] <- fisher_ews_taf

# FUS vs TAF
fisher_fus_taf <- fisher.test(
  matrix(
    c(
      rbp_counts$n_rbp[rbp_counts$condition == "FUS"],
      rbp_counts$n_rbp[rbp_counts$condition == "TAF"],
      total_background_rbps - rbp_counts$n_rbp[rbp_counts$condition == "FUS"],
      total_background_rbps - rbp_counts$n_rbp[rbp_counts$condition == "TAF"]
    ),
    nrow = 2
  )
)
fisher_results[["FUS_vs_TAF"]] <- fisher_fus_taf

message("\n=== Pairwise Fisher's Exact Tests ===")
for (comp in names(fisher_results)) {
  ft <- fisher_results[[comp]]
  message(sprintf("%s: OR=%.4f, p=%.4e, CI=[%.4f, %.4f]",
                  comp, ft$estimate, ft$p.value, ft$conf.int[1], ft$conf.int[2]))
}

### 3. Proportion test (normal approximation)
prop_test_all <- prop.test(
  x = rbp_counts$n_rbp,
  n = rep(total_background_rbps, 3),
  alternative = "two.sided"
)
message("\n=== Proportion Test (Overall) ===")
message(sprintf("Chi-square statistic: %.4f", prop_test_all$statistic))
message(sprintf("p-value: %.4e", prop_test_all$p.value))
message(sprintf("Degrees of freedom: %d", prop_test_all$parameter))

### 4. Poisson regression to test if RBP rate per event differs
# This addresses the key question: are differences just due to more events?
rate_data <- data.frame(
  condition = factor(rbp_counts$condition, levels = c("EWSR1", "FUS", "TAF")),
  n_rbp = rbp_counts$n_rbp,
  total_events = rbp_counts$total_events
)

# Poisson regression with offset
poisson_model <- glm(n_rbp ~ condition + offset(log(total_events)), 
                     data = rate_data, 
                     family = poisson)

# Null model (no condition effect)
poisson_null <- glm(n_rbp ~ 1 + offset(log(total_events)), 
                    data = rate_data, 
                    family = poisson)

# Likelihood ratio test
lr_test <- anova(poisson_null, poisson_model, test = "LRT")

message("\n=== Poisson Regression (RBP rate per event) ===")
message("Model summary:")
print(summary(poisson_model))
message("\nLikelihood Ratio Test:")
print(lr_test)

# Extract coefficients and calculate rate ratios
coef_summary <- summary(poisson_model)
coef_values <- coef(poisson_model)
coef_se <- coef_summary$coefficients[, "Std. Error"]
vcov_matrix <- vcov(poisson_model)

# Calculate FUS vs TAF comparison
# FUS coefficient is coef_values[2], TAF coefficient is coef_values[3]
# FUS vs TAF = FUS - TAF = coef_FUS - coef_TAF
fus_vs_taf_coef <- coef_values[2] - coef_values[3]
# Variance of difference: Var(FUS - TAF) = Var(FUS) + Var(TAF) - 2*Cov(FUS, TAF)
fus_vs_taf_var <- vcov_matrix[2, 2] + vcov_matrix[3, 3] - 2 * vcov_matrix[2, 3]
fus_vs_taf_se <- sqrt(fus_vs_taf_var)
fus_vs_taf_z <- fus_vs_taf_coef / fus_vs_taf_se
fus_vs_taf_p <- 2 * (1 - pnorm(abs(fus_vs_taf_z)))
fus_vs_taf_rate_ratio <- exp(fus_vs_taf_coef)

coef_df <- data.frame(
  condition = c("EWSR1 (reference)", "FUS", "TAF", "FUS vs TAF"),
  coefficient = c(0, coef_values[-1], fus_vs_taf_coef),
  rate_ratio = c(1, exp(coef_values[-1]), fus_vs_taf_rate_ratio),
  p_value = c(NA, coef_summary$coefficients[-1, "Pr(>|z|)"], fus_vs_taf_p),
  stringsAsFactors = FALSE
)

message("\nRate ratios (relative to EWSR1, except FUS vs TAF):")
print(coef_df)

## Create summary table of all tests -------------------------------------------
test_summary <- data.frame(
  test = c(
    "Chi-square (overall)",
    "Fisher's exact: EWSR1 vs FUS",
    "Fisher's exact: EWSR1 vs TAF",
    "Fisher's exact: FUS vs TAF",
    "Proportion test (overall)",
    "Poisson regression: FUS vs EWSR1",
    "Poisson regression: TAF vs EWSR1",
    "Poisson regression: FUS vs TAF"
  ),
  statistic = c(
    chi_sq_test$statistic,
    fisher_results[["EWSR1_vs_FUS"]]$estimate,
    fisher_results[["EWSR1_vs_TAF"]]$estimate,
    fisher_results[["FUS_vs_TAF"]]$estimate,
    prop_test_all$statistic,
    coef_df$rate_ratio[coef_df$condition == "FUS"],
    coef_df$rate_ratio[coef_df$condition == "TAF"],
    coef_df$rate_ratio[coef_df$condition == "FUS vs TAF"]
  ),
  p_value = c(
    chi_sq_test$p.value,
    fisher_results[["EWSR1_vs_FUS"]]$p.value,
    fisher_results[["EWSR1_vs_TAF"]]$p.value,
    fisher_results[["FUS_vs_TAF"]]$p.value,
    prop_test_all$p.value,
    coef_df$p_value[coef_df$condition == "FUS"],
    coef_df$p_value[coef_df$condition == "TAF"],
    coef_df$p_value[coef_df$condition == "FUS vs TAF"]
  ),
  significant = c(
    chi_sq_test$p.value < 0.05,
    fisher_results[["EWSR1_vs_FUS"]]$p.value < 0.05,
    fisher_results[["EWSR1_vs_TAF"]]$p.value < 0.05,
    fisher_results[["FUS_vs_TAF"]]$p.value < 0.05,
    prop_test_all$p.value < 0.05,
    coef_df$p_value[coef_df$condition == "FUS"] < 0.05,
    coef_df$p_value[coef_df$condition == "TAF"] < 0.05,
    coef_df$p_value[coef_df$condition == "FUS vs TAF"] < 0.05
  ),
  interpretation = c(
    "Overall difference in RBP proportions",
    "Pairwise comparison: EWSR1 vs FUS",
    "Pairwise comparison: EWSR1 vs TAF",
    "Pairwise comparison: FUS vs TAF",
    "Overall difference in proportions",
    "Rate ratio: FUS/EWSR1 (accounts for event count)",
    "Rate ratio: TAF/EWSR1 (accounts for event count)",
    "Rate ratio: FUS/TAF (accounts for event count)"
  ),
  stringsAsFactors = FALSE
)

# Format p-values
test_summary <- test_summary %>%
  mutate(
    p_value_formatted = ifelse(p_value < 0.001, 
                               sprintf("%.2e", p_value),
                               sprintf("%.4f", p_value)),
    significant_label = ifelse(significant, "Yes", "No")
  )

## Save results ----------------------------------------------------------------
# Save detailed results
write_tsv(rbp_counts, file.path(stats_dir, "rbp_counts_and_proportions.tsv"))
write_tsv(test_summary, file.path(stats_dir, "statistical_test_results.tsv"))
write_tsv(coef_df, file.path(stats_dir, "poisson_regression_coefficients.tsv"))

# Save contingency table
write_tsv(as.data.frame(contingency_table) %>% 
            tibble::rownames_to_column("Condition"),
          file.path(stats_dir, "contingency_table.tsv"))

message("\n=== Results saved ===")
message(sprintf("  - %s", file.path(stats_dir, "rbp_counts_and_proportions.tsv")))
message(sprintf("  - %s", file.path(stats_dir, "statistical_test_results.tsv")))
message(sprintf("  - %s", file.path(stats_dir, "poisson_regression_coefficients.tsv")))

## Create visualizations -------------------------------------------------------

### Plot 1: RBP counts and proportions
p1 <- ggplot(rbp_counts, aes(x = condition, y = n_rbp, fill = condition)) +
  geom_bar(stat = "identity", alpha = 0.8) +
  geom_text(aes(label = n_rbp), vjust = -0.5, size = 4) +
  scale_fill_manual(values = c("EWSR1" = "#d53031", "FUS" = "#009E73", "TAF" = "#0072B2")) +
  labs(title = "Number of Spliced RBPs by Condition",
       x = "Condition",
       y = "Number of RBPs with AS",
       fill = "Condition") +
  theme_minimal() +
  theme(legend.position = "none",
        plot.title = element_text(size = 14, face = "bold"),
        axis.text = element_text(size = 11))

p2 <- ggplot(rbp_counts, aes(x = condition, y = rbp_per_100_events, fill = condition)) +
  geom_bar(stat = "identity", alpha = 0.8) +
  geom_text(aes(label = sprintf("%.2f", rbp_per_100_events)), vjust = -0.5, size = 4) +
  scale_fill_manual(values = c("EWSR1" = "#d53031", "FUS" = "#009E73", "TAF" = "#0072B2")) +
  labs(title = "RBP Rate per 100 Splicing Events",
       subtitle = "Normalized by total events (addresses 'more events = more RBPs' concern)",
       x = "Condition",
       y = "RBPs per 100 Events",
       fill = "Condition") +
  theme_minimal() +
  theme(legend.position = "none",
        plot.title = element_text(size = 14, face = "bold"),
        plot.subtitle = element_text(size = 10, color = "gray50"),
        axis.text = element_text(size = 11))

### Plot 2: Statistical test results
test_summary_plot <- test_summary %>%
  filter(grepl("Poisson.*vs", test)) %>%  # Only pairwise Poisson comparisons
  mutate(
    test_short = case_when(
      grepl("FUS vs EWSR1", test) ~ "FUS vs EWSR1",
      grepl("TAF vs EWSR1", test) ~ "TAF vs EWSR1",
      grepl("FUS vs TAF", test) ~ "FUS vs TAF",
      TRUE ~ test
    )
  )

p3 <- ggplot(test_summary_plot, aes(x = test_short, y = -log10(p_value), fill = significant)) +
  geom_bar(stat = "identity", alpha = 0.8) +
  geom_hline(yintercept = -log10(0.05), linetype = "dashed", color = "red", alpha = 0.7) +
  geom_text(aes(label = p_value_formatted), vjust = -0.5, size = 3.5) +
  scale_fill_manual(values = c("TRUE" = "#d53031", "FALSE" = "gray70"),
                    labels = c("TRUE" = "Significant", "FALSE" = "Not significant"),
                    name = "p < 0.05") +
  labs(title = "Statistical Significance: Pairwise Comparisons",
       subtitle = "Poisson regression tests (accounting for event counts)",
       x = "Comparison",
       y = "-log10(p-value)") +
  theme_minimal() +
  theme(plot.title = element_text(size = 14, face = "bold"),
        plot.subtitle = element_text(size = 10, color = "gray50"),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text = element_text(size = 11))

### Plot 3: Rate ratios with confidence intervals
# Calculate confidence intervals for rate ratios
poisson_ci <- confint(poisson_model)

# Calculate CI for FUS vs TAF
fus_vs_taf_ci_lower <- exp(fus_vs_taf_coef - 1.96 * fus_vs_taf_se)
fus_vs_taf_ci_upper <- exp(fus_vs_taf_coef + 1.96 * fus_vs_taf_se)

# Create data frame with all comparisons
rate_ratio_df <- data.frame(
  comparison = c("FUS vs EWSR1", "TAF vs EWSR1", "FUS vs TAF"),
  rate_ratio = c(
    exp(coef_values[2]),
    exp(coef_values[3]),
    fus_vs_taf_rate_ratio
  ),
  ci_lower = c(
    exp(poisson_ci[2, 1]),
    exp(poisson_ci[3, 1]),
    fus_vs_taf_ci_lower
  ),
  ci_upper = c(
    exp(poisson_ci[2, 2]),
    exp(poisson_ci[3, 2]),
    fus_vs_taf_ci_upper
  ),
  p_value = c(
    coef_summary$coefficients[2, "Pr(>|z|)"],
    coef_summary$coefficients[3, "Pr(>|z|)"],
    fus_vs_taf_p
  ),
  stringsAsFactors = FALSE
)

p4 <- ggplot(rate_ratio_df, aes(x = comparison, y = rate_ratio, fill = comparison)) +
  geom_bar(stat = "identity", alpha = 0.8) +
  geom_errorbar(aes(ymin = ci_lower, ymax = ci_upper), width = 0.2, color = "black") +
  geom_hline(yintercept = 1, linetype = "dashed", color = "red", alpha = 0.7) +
  geom_text(aes(label = sprintf("%.3f\n(p=%.3f)", rate_ratio, p_value)), 
            vjust = -0.5, size = 3.5) +
  scale_fill_manual(values = c("FUS vs EWSR1" = "#009E73", 
                                "TAF vs EWSR1" = "#0072B2",
                                "FUS vs TAF" = "#E69F00")) +
  labs(title = "RBP Rate Ratios with Confidence Intervals",
       subtitle = "Rate ratio = 1 means no difference\nError bars show 95% confidence intervals",
       x = "Comparison",
       y = "Rate Ratio",
       fill = "Comparison") +
  theme_minimal() +
  theme(legend.position = "none",
        plot.title = element_text(size = 14, face = "bold"),
        plot.subtitle = element_text(size = 10, color = "gray50"),
        axis.text.x = element_text(angle = 45, hjust = 1, size = 10),
        axis.text = element_text(size = 11))

### Plot 5: RBP Enrichment in AS Genes (if available)
if (!is.null(enrichment_results) && nrow(enrichment_results) > 0) {
  p5 <- ggplot(enrichment_results, aes(x = condition, y = enrichment_ratio, fill = significant)) +
    geom_bar(stat = "identity", alpha = 0.8) +
    geom_hline(yintercept = 1, linetype = "dashed", color = "red", alpha = 0.7) +
    geom_text(aes(label = sprintf("%.2fx\n(p=%.3f)", enrichment_ratio, p_value)), 
              vjust = -0.5, size = 3.5) +
    scale_fill_manual(values = c("TRUE" = "#d53031", "FALSE" = "gray70"),
                      labels = c("TRUE" = "Significant", "FALSE" = "Not significant"),
                      name = "p < 0.05") +
    labs(title = "RBP Enrichment in AS Genes",
         subtitle = "Enrichment ratio = Observed RBPs / Expected RBPs\nRatio > 1 means RBPs are over-represented",
         x = "Condition",
         y = "Enrichment Ratio",
         fill = "Significant") +
    theme_minimal() +
    theme(plot.title = element_text(size = 14, face = "bold"),
          plot.subtitle = element_text(size = 10, color = "gray50"),
          axis.text = element_text(size = 11))
  
  # Combine plots (5 plots now, arrange in 2x3 or 3x2)
  combined_plot <- grid.arrange(
    p1, p2, p3, p4, p5,
    ncol = 2,
    nrow = 3
  )
} else {
  # Original 4-plot layout if no enrichment data
  combined_plot <- grid.arrange(
    p1, p2, p3, p4,
    ncol = 2,
    nrow = 2
  )
}

ggsave(file.path(stats_dir, "rbp_statistical_analysis_combined.pdf"),
       combined_plot, width = 14, height = 10)
ggsave(file.path(stats_dir, "rbp_statistical_analysis_combined.png"),
       combined_plot, width = 14, height = 10, dpi = 300)

message(sprintf("\n=== Plots saved ==="))
message(sprintf("  - %s", file.path(stats_dir, "rbp_statistical_analysis_combined.pdf")))
message(sprintf("  - %s", file.path(stats_dir, "rbp_statistical_analysis_combined.png")))

### Create a summary table plot
# Create a formatted table for display
summary_table_display <- rbp_counts %>%
  dplyr::select(condition, n_rbp, total_events, rbp_per_100_events, proportion_of_background) %>%
  mutate(
    rbp_per_100_events = round(rbp_per_100_events, 2),
    proportion_of_background = round(proportion_of_background, 3)
  ) %>%
  rename(
    Condition = condition,
    `N RBPs` = n_rbp,
    `Total Events` = total_events,
    `RBPs/100 Events` = rbp_per_100_events,
    `Prop of Background` = proportion_of_background
  )

# Save formatted summary
write_tsv(summary_table_display, file.path(stats_dir, "summary_table_formatted.tsv"))

message("\n=== Analysis Complete ===")
message("\nKey Findings:")
message(sprintf("  - EWSR1: %d RBPs (%.2f per 100 events)", 
                rbp_counts$n_rbp[rbp_counts$condition == "EWSR1"],
                rbp_counts$rbp_per_100_events[rbp_counts$condition == "EWSR1"]))
message(sprintf("  - FUS: %d RBPs (%.2f per 100 events)", 
                rbp_counts$n_rbp[rbp_counts$condition == "FUS"],
                rbp_counts$rbp_per_100_events[rbp_counts$condition == "FUS"]))
message(sprintf("  - TAF: %d RBPs (%.2f per 100 events)", 
                rbp_counts$n_rbp[rbp_counts$condition == "TAF"],
                rbp_counts$rbp_per_100_events[rbp_counts$condition == "TAF"]))
message("\n  Pairwise comparisons (Poisson regression, accounting for event counts):")
message(sprintf("  - FUS vs EWSR1: rate ratio = %.3f, p = %.4f", 
                coef_df$rate_ratio[coef_df$condition == "FUS"],
                coef_df$p_value[coef_df$condition == "FUS"]))
message(sprintf("  - TAF vs EWSR1: rate ratio = %.3f, p = %.4f", 
                coef_df$rate_ratio[coef_df$condition == "TAF"],
                coef_df$p_value[coef_df$condition == "TAF"]))
message(sprintf("  - FUS vs TAF: rate ratio = %.3f, p = %.4f", 
                coef_df$rate_ratio[coef_df$condition == "FUS vs TAF"],
                coef_df$p_value[coef_df$condition == "FUS vs TAF"]))

# Check if any pairwise comparison is significant
any_sig <- any(coef_df$p_value[coef_df$condition != "EWSR1 (reference)"] < 0.05, na.rm = TRUE)
if (any_sig) {
  message("  -> Some differences are statistically significant even after accounting for event counts")
} else {
  message("  -> Differences are NOT statistically significant after accounting for event counts")
  message("  -> The pattern is likely due to more events = more RBPs")
}

