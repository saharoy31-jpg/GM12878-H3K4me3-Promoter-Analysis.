# ==========================================================
# H3K4me3 promoter groups: RNA-seq expression analysis
# Cell line: GM12878
# Data: ENCODE RSEM gene-level TPM, two biological replicates
# ==========================================================

# Load packages from personal R library
.libPaths(c("~/R/library", .libPaths()))

library(ggplot2)
library(dplyr)
library(tidyr)

# 1. Define project directories

.libPaths(c("~/R/library", .libPaths()))

library(ggplot2)
library(dplyr)
library(tidyr)

# 1. Define directories
input_dir <- "~/H3K4me3_Project/RNA-Seq/processed_data"
output_dir <- "~/H3K4me3_Project/Results/Expression_Analysis"

input_dir <- path.expand(input_dir)
output_dir <- path.expand(output_dir)

# 2. Read TPM files
read_group <- function(filename, group_name) {
  data <- read.table(
    file.path(input_dir, filename),
    sep = "\t",
    header = FALSE,
    stringsAsFactors = FALSE
  )

  colnames(data) <- c(
    "Gene_ID", "Rep2_TPM", "Rep1_TPM", "Mean_TPM"
  )

  data$Group <- group_name
  data
}

positive <- read_group(
  "positive_only_genes_TPM_both_reps.tsv", "Positive"
)

negative <- read_group(
  "negative_only_genes_TPM_both_reps.tsv", "Negative"
)

mixed <- read_group(
  "genes_in_both_groups_TPM_both_reps.tsv", "Mixed"
)

# 3. Combine groups
expression_data <- bind_rows(positive, negative, mixed)

stopifnot(
  all(c("Gene_ID", "Rep2_TPM", "Rep1_TPM",
        "Mean_TPM", "Group") %in% names(expression_data))
)

write.table(
  expression_data,
  file.path(output_dir, "combined_expression_data.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# 4. Descriptive statistics
summary_table <- expression_data %>%
  group_by(Group) %>%
  summarise(
    Genes = n(),
    Median_TPM = median(Mean_TPM),
    Mean_TPM = mean(Mean_TPM),
    Rep2_Mean = mean(Rep2_TPM),
    Rep1_Mean = mean(Rep1_TPM),
    Zero_in_both_percent =
      mean(Rep2_TPM == 0 & Rep1_TPM == 0) * 100,
    Zero_in_either_percent =
      mean(Rep2_TPM == 0 | Rep1_TPM == 0) * 100,
    Expressed_in_both_percent =
      mean(Rep2_TPM > 0 & Rep1_TPM > 0) * 100,
    .groups = "drop"
  )

write.table(
  summary_table,
  file.path(output_dir, "expression_summary.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

# 5. Transform expression
expression_data <- expression_data %>%
  mutate(
    Log_Mean_TPM = log10(Mean_TPM + 1),
    Log_Rep1_TPM = log10(Rep1_TPM + 0.1),
    Log_Rep2_TPM = log10(Rep2_TPM + 0.1)
  )

# 6. Expression distribution
p1 <- ggplot(
  expression_data,
  aes(x = Group, y = Log_Mean_TPM, fill = Group)
) +
  geom_violin(trim = TRUE, alpha = 0.6) +
  geom_boxplot(width = 0.15, outlier.shape = NA) +
  labs(
    title = "Expression distribution across promoter groups",
    subtitle = "GM12878 RNA-seq; log10(mean TPM + 1)",
    x = "H3K4me3 promoter category",
    y = "log10(mean TPM + 1)"
  ) +
  theme_classic() +
  theme(legend.position = "none")

ggsave(
  file.path(output_dir, "01_expression_distribution.png"),
  p1, width = 8, height = 6, dpi = 300
)

# 7. Expression density
p2 <- ggplot(
  expression_data,
  aes(x = Log_Mean_TPM, colour = Group, fill = Group)
) +
  geom_density(alpha = 0.2) +
  labs(
    title = "Expression density across promoter groups",
    x = "log10(mean TPM + 1)",
    y = "Density"
  ) +
  theme_classic()

ggsave(
  file.path(output_dir, "02_expression_density.png"),
  p2, width = 8, height = 6, dpi = 300
)

# 8. Replicate correlation
correlation_table <- expression_data %>%
  group_by(Group) %>%
  summarise(
    Genes = n(),
    Pearson = cor(Rep1_TPM, Rep2_TPM, method = "pearson"),
    Spearman = cor(Rep1_TPM, Rep2_TPM, method = "spearman"),
    .groups = "drop"
  )

write.table(
  correlation_table,
  file.path(output_dir, "replicate_correlations.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE
)

p3 <- ggplot(
  expression_data,
  aes(x = Log_Rep1_TPM, y = Log_Rep2_TPM)
) +
  geom_point(alpha = 0.25, size = 0.5) +
  geom_abline(slope = 1, intercept = 0, linetype = "dashed") +
  facet_wrap(~Group) +
  labs(
    title = "RNA-seq replicate concordance",
    x = "log10(Replicate 1 TPM + 0.1)",
    y = "log10(Replicate 2 TPM + 0.1)"
  ) +
  theme_classic()

ggsave(
  file.path(output_dir, "03_replicate_correlation.png"),
  p3, width = 10, height = 6, dpi = 300
)

# 9. Print results
cat("\nEXPRESSION SUMMARY\n")
print(summary_table)

cat("\nREPLICATE CORRELATIONS\n")
print(correlation_table)
cat("\nAll outputs saved in:", output_dir, "\n")
project_dir <- path.expand("~/H3K4me3_Project")

