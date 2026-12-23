suppressPackageStartupMessages({
    library(DESeq2)
})

# ============================================================
# Final DESeq2 normalization and RNA half-life estimation
# GM12878 | Actinomycin-D time course
# ============================================================

project_dir <- "~/H3K4me3_Project/RNA-Seq/raw_data/RNA_Stability"
project_dir <- path.expand(project_dir)

setwd(project_dir)

count_file <- "counts/gene_counts_12samples.tsv"
metadata_file <- "metadata/GM12878_sample_sheet.tsv"

dir.create("results/final", recursive = TRUE, showWarnings = FALSE)

# ------------------------------------------------------------
# 1. Read count matrix
# ------------------------------------------------------------

count_data <- read.delim(
    count_file,
    header = TRUE,
    check.names = FALSE,
    stringsAsFactors = FALSE
)

rownames(count_data) <- count_data$Geneid
count_data$Geneid <- NULL

counts <- as.matrix(count_data)
storage.mode(counts) <- "integer"

cat("Count matrix loaded\n")
cat("Genes:", nrow(counts), "\n")
cat("Samples:", ncol(counts), "\n")

# ------------------------------------------------------------
# 2. Read and match sample metadata
# ------------------------------------------------------------

metadata <- read.delim(
    metadata_file,
    header = TRUE,
    stringsAsFactors = FALSE
)

metadata <- metadata[match(colnames(counts), metadata$SRR), ]

if (any(is.na(metadata$SRR))) {
    stop("Some count-matrix samples are missing from metadata.")
}

if (!identical(metadata$SRR, colnames(counts))) {
    stop("Sample order mismatch between counts and metadata.")
}

rownames(metadata) <- metadata$SRR
metadata$time_hr <- as.numeric(metadata$time_hr)
metadata$replicate <- as.numeric(metadata$replicate)

expected_times <- c(0, 2, 8, 24)

if (!all(expected_times %in% metadata$time_hr)) {
    stop("Expected time points 0, 2, 8 and 24 hours were not found.")
}

if (any(table(metadata$time_hr) != 3)) {
    stop("Expected exactly 3 replicates at each time point.")
}

cat("\nSample distribution:\n")
print(table(metadata$time_hr))

# Save the verified metadata in count-matrix order
write.table(
    metadata,
    "results/final/verified_sample_metadata.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

# ------------------------------------------------------------
# 3. DESeq2 normalization using all 12 samples
# ------------------------------------------------------------

dds <- DESeqDataSetFromMatrix(
    countData = counts,
    colData = metadata,
    design = ~ 1
)

# Use the standard DESeq2 median-ratio method.
# If it cannot estimate size factors due to zeros, use poscounts.
dds <- tryCatch(
    estimateSizeFactors(dds),
    error = function(e) {
        message("Standard size-factor estimation failed; using poscounts.")
        estimateSizeFactors(dds, type = "poscounts")
    }
)

size_factors <- sizeFactors(dds)

normalized_counts <- counts(dds, normalized = TRUE)

write.table(
    normalized_counts,
    "results/final/DESeq2_12samples_normalized.tsv",
    sep = "\t",
    quote = FALSE,
    col.names = NA
)

size_factor_table <- data.frame(
    SRR = names(size_factors),
    size_factor = as.numeric(size_factors)
)

write.table(
    size_factor_table,
    "results/final/DESeq2_12samples_size_factors.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

saveRDS(
    dds,
    "results/final/DESeq2_12samples_object.rds"
)

cat("\nDESeq2 normalization completed.\n")
cat("Genes:", nrow(normalized_counts), "\n")
cat("Samples:", ncol(normalized_counts), "\n")
print(size_factor_table)

# ------------------------------------------------------------
# 4. Calculate mean normalized expression at each time point
# ------------------------------------------------------------

times <- c(0, 2, 8, 24)

mean_expression <- do.call(
    cbind,
    lapply(times, function(t) {
        rowMeans(
            normalized_counts[
                ,
                metadata$time_hr == t,
                drop = FALSE
            ]
        )
    })
)

colnames(mean_expression) <- paste0(times, "h")

write.table(
    mean_expression,
    "results/final/mean_normalized_expression_by_time.tsv",
    sep = "\t",
    quote = FALSE,
    col.names = NA
)

# ------------------------------------------------------------
# 5. Estimate decay rate and half-life
# ------------------------------------------------------------

# Filter for genes with at least 10 raw counts in 3 or more
# samples. This reduces unreliable estimates from very low counts.

keep_genes <- rowSums(counts >= 10) >= 3

filtered_expression <- mean_expression[keep_genes, , drop = FALSE]

results_list <- lapply(
    seq_len(nrow(filtered_expression)),
    function(i) {

        gene_id <- rownames(filtered_expression)[i]
        expression_values <- as.numeric(filtered_expression[i, ])

        # Avoid taking log of zero
        log_expression <- log(expression_values + 0.5)

        model <- lm(log_expression ~ times)

        slope <- unname(coef(model)[2])
        decay_rate <- -slope

        model_summary <- summary(model)

        # Half-life is defined only for a positive decay rate
        half_life <- if (decay_rate > 0) {
            log(2) / decay_rate
        } else {
            NA_real_
        }

        data.frame(
            Geneid = gene_id,
            mean_0h = expression_values[1],
            mean_2h = expression_values[2],
            mean_8h = expression_values[3],
            mean_24h = expression_values[4],
            log_expression_slope = slope,
            decay_rate_per_hour = decay_rate,
            half_life_hours = half_life,
            R_squared = model_summary$r.squared,
            slope_pvalue = model_summary$coefficients[2, 4],
            stringsAsFactors = FALSE
        )
    }
)

half_life_table <- do.call(rbind, results_list)

# Add a simple decay classification
half_life_table$decay_status <- ifelse(
    half_life_table$decay_rate_per_hour > 0,
    "Decaying",
    "Non-decaying_or_increasing"
)

write.table(
    half_life_table,
    "results/final/gene_RNA_decay_half_life.tsv",
    sep = "\t",
    quote = FALSE,
    row.names = FALSE
)

cat("\nHalf-life estimation completed.\n")
cat("Genes tested:", nrow(half_life_table), "\n")
cat(
    "Genes with positive decay rates:",
    sum(half_life_table$decay_rate_per_hour > 0, na.rm = TRUE),
    "\n"
)
cat(
    "Genes with estimated half-lives:",
    sum(!is.na(half_life_table$half_life_hours)),
    "\n"
)

cat("\nOutput files saved in results/final/\n")
