project_dir <- path.expand("~/H3K4me3_Project")
data_dir <- file.path(project_dir, "RNA-Seq/processed_data")
out_dir <- file.path(project_dir, "Results/FPKM_Analysis")

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# Read RSEM gene-level FPKM data
read_rsem <- function(file) {
    x <- read.delim(file.path(data_dir, file),
                    check.names = FALSE,
                    stringsAsFactors = FALSE)

    fpkm_col <- which(toupper(names(x)) == "FPKM")

    if (length(fpkm_col) == 0 && ncol(x) >= 7) {
        fpkm_col <- 7
    }

    if (length(fpkm_col) == 0) {
        stop("Could not identify the FPKM column in ", file)
    }

    gene_id <- as.character(x[[1]])
    gene_id <- sub("\\.[0-9]+$", "", gene_id)

    result <- data.frame(
        gene_id = gene_id,
        FPKM = as.numeric(x[[fpkm_col[1]]])
    )

    result <- result[grepl("^ENSG", result$gene_id), ]
    result
}

# Load both biological replicates
rep1 <- read_rsem("ENCFF783VBA.tsv")
rep2 <- read_rsem("ENCFF906LSJ.tsv")

# Combine replicate expression values
expression <- merge(
    rep1, rep2,
    by = "gene_id",
    all = TRUE,
    suffixes = c("_rep1", "_rep2")
)

expression$Mean_FPKM <- rowMeans(
    expression[, c("FPKM_rep1", "FPKM_rep2")],
    na.rm = TRUE
)

expression$Mean_FPKM[
    is.nan(expression$Mean_FPKM)
] <- NA

# Define the three promoter groups
groups <- c(
    "positive_only_genes" = "H3K4me3-positive",
    "negative_only_genes" = "H3K4me3-negative",
    "genes_in_both_groups" = "Mixed"
)

all_data <- data.frame()
unmatched_data <- data.frame()
summary_data <- data.frame()

for (file_name in names(groups)) {

    group_name <- groups[[file_name]]

    genes <- unique(readLines(
        file.path(data_dir, paste0(file_name, ".txt"))
    ))

    matched <- intersect(genes, expression$gene_id)
    unmatched <- setdiff(genes, expression$gene_id)

    current <- expression[
        match(matched, expression$gene_id),
    ]

    current$Group <- group_name

    all_data <- rbind(all_data, current)

    unmatched_data <- rbind(
        unmatched_data,
        data.frame(Group = group_name, gene_id = unmatched)
    )

    summary_data <- rbind(
        summary_data,
        data.frame(
            Group = group_name,
            Total_genes = length(genes),
            Matched_genes = length(matched),
            Unmatched_genes = length(unmatched),
            Coverage_percent = round(
                100 * length(matched) / length(genes), 2
            ),
            Expressed_genes = sum(current$Mean_FPKM > 0, na.rm = TRUE),
            Mean_FPKM = mean(current$Mean_FPKM, na.rm = TRUE),
            Median_FPKM = median(current$Mean_FPKM, na.rm = TRUE)
        )
    )
}

# Save numerical results
write.csv(
    all_data,
    file.path(out_dir, "FPKM_three_group_gene_data.csv"),
    row.names = FALSE
)

write.csv(
    summary_data,
    file.path(out_dir, "FPKM_group_summary.csv"),
    row.names = FALSE
)

write.csv(
    unmatched_data,
    file.path(out_dir, "FPKM_unmatched_genes.csv"),
    row.names = FALSE
)

# Prepare data for visualization
all_data$Group <- factor(
    all_data$Group,
    levels = c("H3K4me3-positive", "H3K4me3-negative", "Mixed")
)

all_data$Log10_FPKM <- log10(all_data$Mean_FPKM + 1)

library(ggplot2)

# Violin plot
p_violin <- ggplot(
    all_data,
    aes(x = Group, y = Log10_FPKM, fill = Group)
) +
    geom_violin(trim = FALSE, alpha = 0.7) +
    geom_boxplot(width = 0.12, outlier.shape = NA, fill = "white") +
    labs(
        title = "FPKM distribution across promoter groups",
        x = "Promoter group",
        y = "log10(Mean FPKM + 1)"
    ) +
    theme_bw() +
    theme(legend.position = "none")

# Boxplot
p_box <- ggplot(
    all_data,
    aes(x = Group, y = Log10_FPKM, fill = Group)
) +
    geom_boxplot(outlier.shape = NA) +
    labs(
        title = "FPKM comparison across promoter groups",
        x = "Promoter group",
        y = "log10(Mean FPKM + 1)"
    ) +
    theme_bw() +
    theme(legend.position = "none")

ggsave(file.path(out_dir, "01_FPKM_violin.png"),
       p_violin, width = 9, height = 6, dpi = 300)

ggsave(file.path(out_dir, "01_FPKM_violin.pdf"),
       p_violin, width = 9, height = 6)

ggsave(file.path(out_dir, "02_FPKM_boxplot.png"),
       p_box, width = 9, height = 6, dpi = 300)

ggsave(file.path(out_dir, "02_FPKM_boxplot.pdf"),
       p_box, width = 9, height = 6)

cat("\n===== FPKM GROUP SUMMARY =====\n")
print(summary_data)

cat("\nOutputs saved in:", out_dir, "\n")
