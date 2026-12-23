# ============================================================
# Final promoter-group RNA stability analysis
# GM12878 Actinomycin-D RNA-seq: 0, 2, 8, 24 hours
# Uses all 12 sample-level observations per gene.
#
# IMPORTANT:
# This script uses the FIRST column of the normalized matrix
# as the gene ID column, regardless of its header.
# ============================================================

options(stringsAsFactors = FALSE)

cat("\n============================================\n")
cat("PROMOTER-GROUP RNA STABILITY ANALYSIS\n")
cat("============================================\n\n")

# ------------------------------------------------------------
# 1. Define input and output paths
# ------------------------------------------------------------

matrix_file <- "results/final/DESeq2_12samples_normalized.tsv"

metadata_file <- "results/final/verified_sample_metadata.tsv"

group_file <- "results/statistics/promoter_group_matrix_overlap.tsv"

output_dir <- "results/final"

statistics_dir <- "results/statistics"

plots_dir <- "results/plots/final"

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(statistics_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(plots_dir, recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 2. Check that input files exist
# ------------------------------------------------------------

required_files <- c(
  matrix_file,
  metadata_file,
  group_file
)

missing_files <- required_files[!file.exists(required_files)]

if (length(missing_files) > 0) {
  stop(
    "The following input files are missing:\n",
    paste(missing_files, collapse = "\n")
  )
}

# ------------------------------------------------------------
# 3. Read normalized expression matrix
# ------------------------------------------------------------

cat("Reading normalized expression matrix...\n")

expr <- read.delim(
  matrix_file,
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

if (nrow(expr) == 0 || ncol(expr) < 2) {
  stop("The normalized expression matrix is empty or invalid.")
}

# FIX:
# Do not assume the first column is named 'Geneid'.
# Take gene IDs directly from the first column.

gene_id_column <- names(expr)[1]

cat("Gene ID column detected:", gene_id_column, "\n")
cat("Rows in expression matrix:", nrow(expr), "\n")
cat("Columns in expression matrix:", ncol(expr), "\n\n")

gene_ids <- trimws(as.character(expr[[1]]))

# Remove Ensembl version suffixes, for example:
# ENSG00000141510.18 -> ENSG00000141510

gene_ids_versionless <- sub(
  "\\..*$",
  "",
  gene_ids
)

if (any(is.na(gene_ids_versionless)) ||
    any(gene_ids_versionless == "")) {
  stop("Missing or empty gene IDs were found in the matrix.")
}

if (anyDuplicated(gene_ids_versionless)) {
  warning(
    "Duplicate versionless gene IDs found in the matrix. ",
    "Check whether multiple transcript/version records exist."
  )
}

# ------------------------------------------------------------
# 4. Read sample metadata
# ------------------------------------------------------------

cat("Reading sample metadata...\n")

meta <- read.delim(
  metadata_file,
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_metadata_columns <- c(
  "SRR",
  "time_hr",
  "replicate"
)

missing_metadata_columns <- setdiff(
  required_metadata_columns,
  names(meta)
)

if (length(missing_metadata_columns) > 0) {
  stop(
    "Metadata is missing these columns: ",
    paste(missing_metadata_columns, collapse = ", ")
  )
}

meta$SRR <- trimws(as.character(meta$SRR))
meta$time_hr <- as.numeric(as.character(meta$time_hr))
meta$replicate <- as.character(meta$replicate)

if (nrow(meta) != 12) {
  warning(
    "Expected 12 samples, but metadata contains ",
    nrow(meta),
    " samples."
  )
}

if (anyNA(meta$time_hr)) {
  stop("Some time_hr values in metadata could not be converted to numbers.")
}

# ------------------------------------------------------------
# 5. Match metadata samples to matrix columns
# ------------------------------------------------------------

cat("Matching samples to expression matrix...\n")

sample_columns <- meta$SRR

missing_samples <- setdiff(
  sample_columns,
  names(expr)
)

if (length(missing_samples) > 0) {
  cat("\nAvailable expression matrix columns:\n")
  print(names(expr))

  stop(
    "\nThese sample IDs from metadata were not found ",
    "in the expression matrix:\n",
    paste(missing_samples, collapse = ", ")
  )
}

# Ensure samples are in metadata order.

sample_columns <- as.character(sample_columns)

expression_matrix <- as.matrix(
  expr[, sample_columns, drop = FALSE]
)

storage.mode(expression_matrix) <- "numeric"

if (anyNA(expression_matrix)) {
  stop(
    "NA values were found after converting expression ",
    "matrix sample columns to numeric."
  )
}

if (any(!is.finite(expression_matrix))) {
  stop("Non-finite values were found in the expression matrix.")
}

rownames(expression_matrix) <- gene_ids_versionless

cat("Matched samples:", length(sample_columns), "\n")
cat("Time points:", paste(sort(unique(meta$time_hr)), collapse = ", "), "\n\n")

# ------------------------------------------------------------
# 6. Read promoter-group audit file
# ------------------------------------------------------------

cat("Reading promoter-group assignments...\n")

groups <- read.delim(
  group_file,
  header = TRUE,
  check.names = FALSE,
  stringsAsFactors = FALSE
)

required_group_columns <- c(
  "Geneid_versionless",
  "Promoter_group"
)

missing_group_columns <- setdiff(
  required_group_columns,
  names(groups)
)

if (length(missing_group_columns) > 0) {
  stop(
    "Group audit file is missing these columns: ",
    paste(missing_group_columns, collapse = ", ")
  )
}

groups$Geneid_versionless <- trimws(
  as.character(groups$Geneid_versionless)
)

groups$Geneid_versionless <- sub(
  "\\..*$",
  "",
  groups$Geneid_versionless
)

groups$Promoter_group <- as.character(
  groups$Promoter_group
)

# Keep only the three intended promoter groups.

valid_groups <- c(
  "Positive_only",
  "Negative_only",
  "Mixed"
)

# Accommodate capitalization/spacing differences.

groups$Promoter_group <- trimws(groups$Promoter_group)

# Normalize promoter-group labels so that variations such as
# "Positive-only", "Positive_only", and "H3K4me3 positive"
# are mapped consistently.

group_key <- tolower(
  gsub("[^a-z]", "", groups$Promoter_group)
)

groups$Promoter_group <- ifelse(
  grepl("positive", group_key) & grepl("negative", group_key),
  "Mixed",
  ifelse(
    grepl("positive", group_key),
    "Positive_only",
    ifelse(
      grepl("negative", group_key),
      "Negative_only",
      ifelse(
        group_key %in% c("mixed", "both"),
        "Mixed",
        groups$Promoter_group
      )
    )
  )
)

cat("Normalized promoter-group labels:\\n")
print(table(groups$Promoter_group))

# If the audit uses another spelling, print it for inspection.

cat("Group labels found in audit file:\n")
print(sort(unique(groups$Promoter_group)))

# ------------------------------------------------------------
# 7. Match promoter groups to expression matrix
# ------------------------------------------------------------

cat("\nMatching genes to promoter groups...\n")

group_match <- match(
  gene_ids_versionless,
  groups$Geneid_versionless
)

promoter_group <- groups$Promoter_group[group_match]

promoter_group[
  is.na(promoter_group) |
    !promoter_group %in% valid_groups
] <- "Unclassified"

cat("\nGene counts by promoter group:\n")
print(table(promoter_group))

classified_rows <- which(
  promoter_group %in% valid_groups
)

if (length(classified_rows) == 0) {
  stop(
    "No genes were assigned to Positive_only, ",
    "Negative_only, or Mixed. Check group labels."
  )
}

# ------------------------------------------------------------
# 8. Calculate replicate-aware gene trends
# ------------------------------------------------------------
#
# For each gene:
#   y = log2(normalized expression + 1)
#   y = intercept + slope * time
#
# All 12 sample observations are used.
#
# A negative slope indicates decreasing relative expression.
#
# Half-life estimate:
#   half-life = -1 / slope
#
# This is a relative-expression trend estimate. Without
# external spike-ins, absolute RNA decay cannot be established.
# ------------------------------------------------------------

cat("\nCalculating gene-wise trends using all sample replicates...\n")

time_values <- meta$time_hr

if (length(time_values) != ncol(expression_matrix)) {
  stop("Metadata time vector does not match expression matrix columns.")
}

if (length(unique(time_values)) < 2) {
  stop("At least two distinct time points are required.")
}

# Log-transform normalized expression.

log_expression <- log2(expression_matrix + 1)

# Precalculate quantities for the linear slope.

time_mean <- mean(time_values)

time_centered <- time_values - time_mean

Sxx <- sum(time_centered^2)

if (Sxx == 0) {
  stop("Time values have no variation.")
}

n_samples <- length(time_values)

# Output vectors.

n_genes <- nrow(log_expression)

gene_slope <- numeric(n_genes)
gene_intercept <- numeric(n_genes)
gene_r_squared <- numeric(n_genes)
gene_p_value <- numeric(n_genes)
gene_half_life <- rep(NA_real_, n_genes)

# Calculate each gene's linear trend.

for (i in seq_len(n_genes)) {

  y <- log_expression[i, ]

  y_mean <- mean(y)

  slope <- sum(
    time_centered * (y - y_mean)
  ) / Sxx

  intercept <- y_mean - slope * time_mean

  fitted_values <- intercept + slope * time_values

  residuals <- y - fitted_values

  SSE <- sum(residuals^2)

  SST <- sum((y - y_mean)^2)

  if (SST > 0) {
    r_squared <- 1 - SSE / SST
  } else {
    r_squared <- NA_real_
  }

  # Standard error and p-value for the slope.

  residual_df <- n_samples - 2

  if (residual_df > 0 && Sxx > 0) {

    residual_variance <- SSE / residual_df

    slope_se <- sqrt(
      residual_variance / Sxx
    )

    if (slope_se > 0) {

      t_statistic <- slope / slope_se

      p_value <- 2 * pt(
        abs(t_statistic),
        df = residual_df,
        lower.tail = FALSE
      )

    } else {

      # Perfect linear fit.
      p_value <- ifelse(
        abs(slope) > 0,
        0,
        1
      )
    }

  } else {
    p_value <- NA_real_
  }

  gene_slope[i] <- slope
  gene_intercept[i] <- intercept
  gene_r_squared[i] <- r_squared
  gene_p_value[i] <- p_value

  # A half-life is calculated only for decreasing trends.

  if (is.finite(slope) && slope < 0) {
    gene_half_life[i] <- -1 / slope
  }
}

# ------------------------------------------------------------
# 9. Build gene-level results table
# ------------------------------------------------------------

cat("Building gene-level results...\n")

mean_expression_0h <- rowMeans(
  expression_matrix[, time_values == 0, drop = FALSE]
)

mean_expression_24h <- rowMeans(
  expression_matrix[, time_values == 24, drop = FALSE]
)

log2_change_0h_to_24h <- log2(
  (mean_expression_24h + 1) /
    (mean_expression_0h + 1)
)

results <- data.frame(
  Geneid_versionless = gene_ids_versionless,
  Promoter_group = promoter_group,
  Mean_normalized_expression_0h = mean_expression_0h,
  Mean_normalized_expression_24h = mean_expression_24h,
  Log2_change_0h_to_24h = log2_change_0h_to_24h,
  Slope_log2_expression_per_hour = gene_slope,
  Intercept = gene_intercept,
  R_squared = gene_r_squared,
  Slope_p_value = gene_p_value,
  Slope_p_adjusted_BH = p.adjust(
    gene_p_value,
    method = "BH"
  ),
  Estimated_half_life_hours = gene_half_life,
  stringsAsFactors = FALSE
)

# ------------------------------------------------------------
# 10. Save all gene-level trends
# ------------------------------------------------------------

all_results_file <- file.path(
  output_dir,
  "replicate_aware_gene_trends.tsv"
)

write.table(
  results,
  file = all_results_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("Saved:\n", all_results_file, "\n")

# ------------------------------------------------------------
# 11. Save classified-gene results
# ------------------------------------------------------------

primary_results <- results[
  results$Promoter_group %in% valid_groups,
]

primary_results_file <- file.path(
  output_dir,
  "primary_analysis_gene_trends.tsv"
)

write.table(
  primary_results,
  file = primary_results_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("Saved:\n", primary_results_file, "\n")

# ------------------------------------------------------------
# 12. Summarize results by promoter group
# ------------------------------------------------------------

cat("\nSummarizing promoter groups...\n")

group_summary <- do.call(
  rbind,
  lapply(valid_groups, function(g) {

    dat <- primary_results[
      primary_results$Promoter_group == g,
    ]

    decaying <- dat$Estimated_half_life_hours[
      is.finite(dat$Estimated_half_life_hours)
    ]

    data.frame(
      Promoter_group = g,
      Total_genes = nrow(dat),
      Negative_slope_genes = sum(
        dat$Slope_log2_expression_per_hour < 0,
        na.rm = TRUE
      ),
      Positive_or_zero_slope_genes = sum(
        dat$Slope_log2_expression_per_hour >= 0,
        na.rm = TRUE
      ),
      Median_slope = median(
        dat$Slope_log2_expression_per_hour,
        na.rm = TRUE
      ),
      Mean_slope = mean(
        dat$Slope_log2_expression_per_hour,
        na.rm = TRUE
      ),
      Median_estimated_half_life_hours = if (
        length(decaying) > 0
      ) {
        median(decaying, na.rm = TRUE)
      } else {
        NA_real_
      },
      Median_R_squared = median(
        dat$R_squared,
        na.rm = TRUE
      ),
      stringsAsFactors = FALSE
    )
  })
)

group_summary_file <- file.path(
  statistics_dir,
  "promoter_group_rna_stability_summary.tsv"
)

write.table(
  group_summary,
  file = group_summary_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("Saved:\n", group_summary_file, "\n")

print(group_summary)

# ------------------------------------------------------------
# 13. Compare gene-wise slopes between promoter groups
# ------------------------------------------------------------

cat("\nComparing gene-wise slopes between groups...\n")

pairwise_comparisons <- list(
  c("Positive_only", "Negative_only"),
  c("Positive_only", "Mixed"),
  c("Negative_only", "Mixed")
)

pairwise_results <- do.call(
  rbind,
  lapply(pairwise_comparisons, function(pair) {

    group_a <- pair[1]
    group_b <- pair[2]

    slopes_a <- primary_results$Slope_log2_expression_per_hour[
      primary_results$Promoter_group == group_a
    ]

    slopes_b <- primary_results$Slope_log2_expression_per_hour[
      primary_results$Promoter_group == group_b
    ]

    slopes_a <- slopes_a[is.finite(slopes_a)]
    slopes_b <- slopes_b[is.finite(slopes_b)]

    if (length(slopes_a) > 0 && length(slopes_b) > 0) {

      test <- wilcox.test(
        slopes_a,
        slopes_b,
        alternative = "two.sided",
        exact = FALSE
      )

      p_value <- test$p.value

    } else {
      p_value <- NA_real_
    }

    data.frame(
      Group_1 = group_a,
      Group_2 = group_b,
      N_group_1 = length(slopes_a),
      N_group_2 = length(slopes_b),
      Median_slope_group_1 = if (
        length(slopes_a) > 0
      ) median(slopes_a) else NA_real_,
      Median_slope_group_2 = if (
        length(slopes_b) > 0
      ) median(slopes_b) else NA_real_,
      Wilcoxon_p_value = p_value,
      stringsAsFactors = FALSE
    )
  })
)

pairwise_results$Wilcoxon_p_adjusted_BH <- p.adjust(
  pairwise_results$Wilcoxon_p_value,
  method = "BH"
)

pairwise_file <- file.path(
  statistics_dir,
  "promoter_group_pairwise_slope_tests.tsv"
)

write.table(
  pairwise_results,
  file = pairwise_file,
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

cat("Saved:\n", pairwise_file, "\n")

print(pairwise_results)

# ------------------------------------------------------------
# 14. Plot promoter-group expression trajectories
# ------------------------------------------------------------

cat("\nCreating expression trajectory plot...\n")

png(
  filename = file.path(
    plots_dir,
    "promoter_group_expression_trajectory.png"
  ),
  width = 1200,
  height = 800,
  res = 140
)

plot(
  NA,
  xlim = range(time_values),
  ylim = range(log_expression, finite = TRUE),
  xlab = "Actinomycin-D treatment time (hours)",
  ylab = "log2(normalized expression + 1)",
  main = "RNA expression trajectories by promoter group",
  xaxt = "n"
)

axis(
  1,
  at = sort(unique(time_values))
)

group_colors <- c(
  Positive_only = "red",
  Negative_only = "blue",
  Mixed = "darkgreen"
)

for (g in valid_groups) {

  group_gene_rows <- which(
    promoter_group == g
  )

  if (length(group_gene_rows) == 0) {
    next
  }

  group_mean_by_sample <- colMeans(
    log_expression[
      group_gene_rows,
      ,
      drop = FALSE
    ],
    na.rm = TRUE
  )

  # Average biological replicates at each time point.

  group_time_means <- sapply(
    sort(unique(time_values)),
    function(t) {
      mean(
        group_mean_by_sample[time_values == t],
        na.rm = TRUE
      )
    }
  )

  lines(
    sort(unique(time_values)),
    group_time_means,
    type = "b",
    pch = 16,
    lwd = 2,
    col = group_colors[g]
  )
}

legend(
  "topright",
  legend = valid_groups,
  col = group_colors[valid_groups],
  lty = 1,
  pch = 16,
  lwd = 2,
  bty = "n"
)

dev.off()

# ------------------------------------------------------------
# 15. Plot gene-wise slope distributions
# ------------------------------------------------------------

cat("Creating slope distribution plot...\n")

png(
  filename = file.path(
    plots_dir,
    "promoter_group_gene_slope_boxplot.png"
  ),
  width = 1200,
  height = 800,
  res = 140
)

boxplot(
  Slope_log2_expression_per_hour ~ Promoter_group,
  data = primary_results,
  col = c("lightcoral", "lightblue", "lightgreen"),
  xlab = "Promoter group",
  ylab = "Gene-wise slope (log2 expression per hour)",
  main = "Gene-wise expression trends by promoter group",
  outline = FALSE
)

abline(
  h = 0,
  lty = 2,
  lwd = 2
)

dev.off()

# ------------------------------------------------------------
# 16. Final report
# ------------------------------------------------------------

cat("\n============================================\n")
cat("ANALYSIS COMPLETED\n")
cat("============================================\n")

cat("\nMain output files:\n")
cat("1. ", all_results_file, "\n", sep = "")
cat("2. ", primary_results_file, "\n", sep = "")
cat("3. ", group_summary_file, "\n", sep = "")
cat("4. ", pairwise_file, "\n", sep = "")

cat("\nPlots:\n")
cat(
  "1. ",
  file.path(
    plots_dir,
    "promoter_group_expression_trajectory.png"
  ),
  "\n",
  sep = ""
)

cat(
  "2. ",
  file.path(
    plots_dir,
    "promoter_group_gene_slope_boxplot.png"
  ),
  "\n",
  sep = ""
)

cat("\nImportant interpretation note:\n")
cat(
  "These are relative-expression trend estimates from ",
  "normalized RNA-seq counts. Without external spike-ins, ",
  "they should not be interpreted as absolute RNA decay ",
  "or definitive molecular half-lives.\n",
  sep = ""
)

cat("\nDone.\n")
