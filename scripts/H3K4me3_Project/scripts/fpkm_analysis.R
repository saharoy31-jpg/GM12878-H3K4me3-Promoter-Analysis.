#!/usr/bin/env Rscript
# Stage 3 — FPKM analysis from Cufflinks output
# Compares positive-only / negative-only / mixed genes.
# Run:  R_LIBS_USER=$HOME/R/library Rscript fpkm_analysis.R

suppressPackageStartupMessages({
  library(ggplot2); library(dplyr); library(tidyr)
})

proj <- file.path(Sys.getenv("HOME"), "H3K4me3_Project")
fpkm_file <- file.path(proj, "RNA-Seq/cufflinks/combined_clean.fpkm")
out_dir   <- file.path(proj, "Results/FPKM_Analysis")
dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)

if (!file.exists(fpkm_file)) stop("Cufflinks FPKM file not found: ", fpkm_file)

## ---- 1. Cufflinks FPKM -----------------------------------------------------
fpkm <- read.delim(fpkm_file, stringsAsFactors = FALSE) %>%
  mutate(gene_id = sub("\\..*$", "", gene_id)) %>%
  filter(!duplicated(gene_id)) %>%
  select(gene_id, gene_short_name, locus, FPKM)

cat("Cufflinks genes:", nrow(fpkm), "\n")
cat("Genes with FPKM > 0:", sum(fpkm$FPKM > 0), "\n")

## ---- 2. Promoter groups (Stage 1, gene level) ------------------------------
read_group <- function(f, label) {
  readLines(file.path(proj, "RNA-Seq/processed_data", f), warn = FALSE) %>%
    trimws() %>% .[. != ""] %>% unique() %>%
    tibble(gene_id = ., group = label)
}

groups <- bind_rows(
  read_group("positive_only_genes.txt",   "Positive-only"),
  read_group("negative_only_genes.txt",   "Negative-only"),
  read_group("genes_in_both_groups.txt",  "Mixed")
)
cat("Group genes:", nrow(groups), "\n")

## ---- 3. Join ---------------------------------------------------------------
dat <- inner_join(groups, fpkm, by = "gene_id")
cat("Matched to Cufflinks output:", nrow(dat), "\n")
write.table(dat, file.path(out_dir, "fpkm_by_promoter_group.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

## ---- 4. Summary ------------------------------------------------------------
summ <- dat %>%
  group_by(group) %>%
  summarise(
    genes            = n(),
    median_FPKM      = median(FPKM),
    mean_FPKM        = mean(FPKM),
    q25_FPKM         = quantile(FPKM, 0.25),
    q75_FPKM         = quantile(FPKM, 0.75),
    pct_FPKM_gt0     = 100 * mean(FPKM > 0),
    pct_FPKM_ge1     = 100 * mean(FPKM >= 1),
    pct_FPKM_ge10    = 100 * mean(FPKM >= 10),
    .groups = "drop"
  ) %>%
  mutate(across(where(is.numeric), ~ round(.x, 4)))

print(as.data.frame(summ))
write.table(summ, file.path(out_dir, "fpkm_summary.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

## ---- 5. Plots --------------------------------------------------------------
dat <- dat %>%
  mutate(
    group = factor(group, levels = c("Positive-only", "Negative-only", "Mixed")),
    logFPKM = log10(FPKM + 0.001)
  )

pal <- c("Positive-only" = "#C0392B", "Negative-only" = "#2C7FB8", "Mixed" = "#27AE60")

p_violin <- ggplot(dat, aes(group, logFPKM, fill = group)) +
  geom_violin(trim = TRUE, alpha = 0.75) +
  geom_boxplot(width = 0.12, outlier.size = 0.1, fill = "white", alpha = 0.6) +
  scale_fill_manual(values = pal) +
  labs(x = NULL, y = expression(log[10]("FPKM + 0.001")),
       title = "FPKM distribution by H3K4me3 promoter group",
       subtitle = "GM12878, SRR3192396, Cufflinks 2.2.1 (single replicate, descriptive)") +
  theme_bw(base_size = 12) + theme(legend.position = "none")

p_box <- ggplot(dat, aes(group, logFPKM, fill = group)) +
  geom_boxplot(outlier.size = 0.2, alpha = 0.8) +
  scale_fill_manual(values = pal) +
  labs(x = NULL, y = expression(log[10]("FPKM + 0.001")),
       title = "FPKM boxplot by H3K4me3 promoter group") +
  theme_bw(base_size = 12) + theme(legend.position = "none")

p_density <- ggplot(dat, aes(logFPKM, fill = group, colour = group)) +
  geom_density(alpha = 0.35, linewidth = 0.7) +
  scale_fill_manual(values = pal) + scale_colour_manual(values = pal) +
  labs(x = expression(log[10]("FPKM + 0.001")), y = "Density",
       title = "FPKM density by H3K4me3 promoter group", fill = NULL, colour = NULL) +
  theme_bw(base_size = 12)

p_ecdf <- ggplot(dat, aes(FPKM, colour = group)) +
  stat_ecdf(linewidth = 0.8) +
  scale_x_log10(limits = c(0.001, NA)) +
  scale_colour_manual(values = pal) +
  labs(x = "FPKM (log scale)", y = "Cumulative fraction of genes",
       title = "Cumulative FPKM distribution", colour = NULL) +
  theme_bw(base_size = 12)

p_frac <- dat %>%
  mutate(expressed = ifelse(FPKM > 0, "FPKM > 0", "FPKM = 0")) %>%
  ggplot(aes(group, fill = expressed)) +
  geom_bar(position = "fill") +
  scale_y_continuous(labels = scales::percent) +
  labs(x = NULL, y = "Fraction of genes", fill = NULL,
       title = "Fraction of genes with detectable FPKM") +
  theme_bw(base_size = 12)

save_plot <- function(p, name, w = 7, h = 5) {
  ggsave(file.path(out_dir, paste0(name, ".png")), p, width = w, height = h, dpi = 300)
  ggsave(file.path(out_dir, paste0(name, ".pdf")), p, width = w, height = h)
}

save_plot(p_violin,  "01_fpkm_violin")
save_plot(p_box,     "02_fpkm_boxplot")
save_plot(p_density, "03_fpkm_density")
save_plot(p_ecdf,    "04_fpkm_cumulative")
save_plot(p_frac,    "05_fpkm_detected_fraction")

cat("\nOutputs written to:", out_dir, "\n")
