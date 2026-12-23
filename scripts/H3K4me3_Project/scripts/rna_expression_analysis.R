.libPaths(c("~/R/library", .libPaths()))

suppressPackageStartupMessages({
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  library(scales)
})

base <- path.expand("~/H3K4me3_Project")
out  <- file.path(base, "Results/RNA_Expression")
dir.create(out, recursive=TRUE, showWarnings=FALSE)

count_file <- file.path(base, "RNA-Seq/cufflinks/genomewide/SRR3192396_gene_counts.txt")
group_dir  <- file.path(base, "RNA-Seq/processed_data")

# Read featureCounts output
counts <- read.delim(count_file, comment.char="#", check.names=FALSE)
names(counts)[ncol(counts)] <- "RawCount"

# Remove version suffix from gene IDs if present
counts$Geneid <- sub("\\.[0-9]+$", "", counts$Geneid)

# Calculate CPM using assigned fragments
library_size <- 66823789

expr <- counts %>%
  select(Geneid, RawCount) %>%
  group_by(Geneid) %>%
  summarise(RawCount=sum(RawCount), .groups="drop") %>%
  mutate(CPM=RawCount/library_size*1e6)

# Read the three promoter gene lists
read_genes <- function(file) {
  unique(trimws(readLines(file)))
}

groups <- list(
  "H3K4me3-positive only" = read_genes(file.path(group_dir, "positive_only_genes.txt")),
  "H3K4me3-negative only" = read_genes(file.path(group_dir, "negative_only_genes.txt")),
  "Mixed" = read_genes(file.path(group_dir, "genes_in_both_groups.txt"))
)

# Match promoter genes with RNA-seq counts
all_data <- bind_rows(lapply(names(groups), function(g) {
  data.frame(Geneid=groups[[g]], Group=g)
})) %>%
  left_join(expr, by="Geneid") %>%
  mutate(
    RawCount=replace_na(RawCount, 0),
    CPM=replace_na(CPM, 0),
    Status=ifelse(CPM >= 1, "Expressed", "Not detected"),
    Group=factor(Group, levels=names(groups))
  )

# Summary table
summary_table <- all_data %>%
  group_by(Group) %>%
  summarise(
    Total_genes=n(),
    Expressed=sum(Status=="Expressed"),
    Not_detected=sum(Status=="Not detected"),
    Percent_expressed=100*Expressed/Total_genes,
    Mean_CPM=mean(CPM),
    Median_CPM=median(CPM),
    .groups="drop"
  )

write.csv(summary_table, file.path(out, "three_group_expression_summary.csv"), row.names=FALSE)

# Negative promoter genes that are expressed
negative_expressed <- all_data %>%
  filter(Group=="H3K4me3-negative only", Status=="Expressed") %>%
  arrange(desc(CPM))

write.csv(negative_expressed, file.path(out, "H3K4me3_negative_expressed_genes.csv"), row.names=FALSE)

# Save complete matched gene-level data
write.csv(all_data, file.path(out, "all_three_group_gene_expression.csv"), row.names=FALSE)

# Plot 1: Violin plot
p_violin <- ggplot(all_data, aes(Group, log10(CPM+0.01), fill=Group)) +
  geom_violin(trim=TRUE) +
  labs(title="Gene expression distribution", x=NULL, y="log10(CPM + 0.01)") +
  theme_bw() + theme(legend.position="none")

# Plot 2: Boxplot
p_box <- ggplot(all_data, aes(Group, log10(CPM+0.01), fill=Group)) +
  geom_boxplot(outlier.size=0.3) +
  labs(title="Expression by promoter group", x=NULL, y="log10(CPM + 0.01)") +
  theme_bw() + theme(legend.position="none")

# Plot 3: Density among detected genes
p_density <- ggplot(filter(all_data, CPM>0), aes(CPM, colour=Group, fill=Group)) +
  geom_density(alpha=0.15) +
  scale_x_log10() +
  labs(title="Density of detected gene expression", x="CPM (log scale)", y="Density") +
  theme_bw()

# Plot 4: ECDF
p_ecdf <- ggplot(filter(all_data, CPM>0), aes(CPM, colour=Group)) +
  stat_ecdf(linewidth=0.8) +
  scale_x_log10() +
  labs(title="Cumulative expression distribution", x="CPM (log scale)", y="Cumulative fraction") +
  theme_bw()

# Plot 5: Percentage expressed
p_fraction <- ggplot(summary_table, aes(Group, Percent_expressed, fill=Group)) +
  geom_col(width=0.7) +
  geom_text(aes(label=sprintf("%.1f%%", Percent_expressed)), vjust=-0.4) +
  labs(title="Percentage of expressed genes", x=NULL, y="Expressed genes (%)") +
  theme_bw() + theme(legend.position="none")

# Plot 6: Expressed vs not detected
status_data <- all_data %>%
  count(Group, Status) %>%
  group_by(Group) %>%
  mutate(Percent=100*n/sum(n))

p_status <- ggplot(status_data, aes(Group, Percent, fill=Status)) +
  geom_col() +
  labs(title="Expressed versus not detected genes", x=NULL, y="Genes (%)") +
  theme_bw()

plots <- list(
  "01_violin"=p_violin,
  "02_boxplot"=p_box,
  "03_density"=p_density,
  "04_ecdf"=p_ecdf,
  "05_expressed_fraction"=p_fraction,
  "06_expression_status"=p_status
)

for (nm in names(plots)) {
  ggsave(file.path(out, paste0(nm, ".png")), plots[[nm]], width=9, height=6, dpi=300)
  ggsave(file.path(out, paste0(nm, ".pdf")), plots[[nm]], width=9, height=6)
}

cat("\n===== EXPRESSION SUMMARY =====\n")
print(summary_table)
cat("\n===== OUTPUT DIRECTORY =====\n", out, "\n")
cat("\n===== NEGATIVE GROUP EXPRESSED GENES =====\n", nrow(negative_expressed), "\n")
