library(DESeq2)

counts <- read.table(
  "counts/gene_counts_pilot_filtered.tsv",
  header = TRUE,
  sep = "\t",
  row.names = 1,
  check.names = FALSE
)

count_matrix <- as.matrix(counts)
storage.mode(count_matrix) <- "integer"

col_data <- data.frame(
  row.names = colnames(count_matrix),
  timepoint = factor(c("0h", "8h", "24h"))
)

dds <- DESeqDataSetFromMatrix(
  countData = count_matrix,
  colData = col_data,
  design = ~ 1
)

dds <- estimateSizeFactors(dds)

normalized_counts <- counts(dds, normalized = TRUE)

write.table(
  normalized_counts,
  "results/pilot_DESeq2_normalized.tsv",
  sep = "\t",
  quote = FALSE,
  col.names = NA
)

size_factors <- sizeFactors(dds)

write.table(
  data.frame(
    Sample = names(size_factors),
    SizeFactor = as.numeric(size_factors)
  ),
  "results/pilot_size_factors.tsv",
  sep = "\t",
  row.names = FALSE,
  quote = FALSE
)

cat("DESeq2 normalization completed.\n")
cat("Genes:", nrow(normalized_counts), "\n")
cat("Samples:", ncol(normalized_counts), "\n")
print(size_factors)
