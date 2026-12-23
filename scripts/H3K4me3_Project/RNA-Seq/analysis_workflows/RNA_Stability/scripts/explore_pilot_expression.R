# Exploratory RNA expression trends
# Pilot: 0h, 8h, 24h; one sample per time point

data <- read.table(
  "results/pilot_DESeq2_normalized.tsv",
  header = TRUE,
  sep = "\t",
  row.names = 1,
  check.names = FALSE
)

# Confirm expected sample columns
expected_samples <- c(
  "SRR30478475_0h",
  "SRR30478464_8h",
  "SRR30478470_24h"
)

if (!all(expected_samples %in% colnames(data))) {
  stop("Expected sample columns were not found.")
}

# Extract normalized expression
expr_0h  <- data[[expected_samples[1]]]
expr_8h  <- data[[expected_samples[2]]]
expr_24h <- data[[expected_samples[3]]]

# Calculate log2 fold changes using a pseudocount
# Pseudocount avoids division by zero for low/zero expression
log2FC_8h <- log2((expr_8h + 1) / (expr_0h + 1))
log2FC_24h <- log2((expr_24h + 1) / (expr_0h + 1))

# Build exploratory results table
results <- data.frame(
  GeneID = rownames(data),
  Expression_0h = expr_0h,
  Expression_8h = expr_8h,
  Expression_24h = expr_24h,
  log2FC_8h = log2FC_8h,
  log2FC_24h = log2FC_24h
)

# Retain genes with reasonable baseline expression
results_filtered <- results[results$Expression_0h >= 10, ]

# Sort by strongest apparent decrease at 24h
results_sorted <- results_filtered[
  order(results_filtered$log2FC_24h),
]

write.table(
  results_sorted,
  "results/pilot_expression_trends.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

# Summarize exploratory trends
cat("Genes in normalized matrix:", nrow(results), "\n")
cat("Genes with baseline expression >= 10:", nrow(results_filtered), "\n")
cat(
  "Genes with lower expression at 24h than 0h:",
  sum(results_filtered$log2FC_24h < 0),
  "\n"
)

# Plot baseline vs 24h log2 fold change
png(
  "results/plots/pilot_0h_vs_24h_log2FC.png",
  width = 1200,
  height = 900,
  res = 150
)

plot(
  log2(results_filtered$Expression_0h + 1),
  results_filtered$log2FC_24h,
  pch = 16,
  cex = 0.5,
  xlab = "Log2 normalized expression at 0h (with pseudocount)",
  ylab = "Log2 fold change: 24h vs 0h",
  main = "Pilot RNA expression trend after Actinomycin-D"
)

abline(h = 0, lty = 2)

dev.off()

cat("Exploratory analysis completed.\n")
