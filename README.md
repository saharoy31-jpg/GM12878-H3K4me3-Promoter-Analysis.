# Promoters without detected H3K4me3 in GM12878

**Integrative epigenomics and transcriptomics | IIIT Delhi — Department of Computational Biology | Group 07, Project 7**

**Cell line:** GM12878 (human B-lymphoblastoid) · **Genome:** GRCh38/hg38 · **Mentor:** Jaidev

## Research question

Can genes associated with promoters that lack a called H3K4me3 peak nevertheless retain measurable RNA, and what chromatin features or RNA-abundance dynamics could explain this?

This project integrates promoter annotation, H3K4me3 ChIP-seq, RNA-seq, DNase-seq, transcription-factor motif enrichment, whole-genome bisulfite sequencing (WGBS), and an RNA decay time course. A missing called peak is not evidence of complete molecular absence of H3K4me3. RNA-seq measures steady-state RNA abundance rather than promoter-specific transcription rates.

## Analysis workflow

```mermaid
flowchart TD
    A[GRCh38 annotations and ENCODE H3K4me3 peaks] --> B[Promoter classification and gene mapping]
    B --> C[RNA abundance: ENCODE RSEM FPKM and TPM]
    B --> D[DNase accessibility and coverage matching]
    B --> E[WGBS promoter methylation]
    B --> F[Actinomycin-D time course]
    D --> G[HOMER motif enrichment and TF expression]
    C --> H[Integrative interpretation]
    E --> H
    F --> H
    G --> H
    I[Separate HISAT2 and Cufflinks workflow] --> H
```

## Key results

### 1. Promoter classification

| Classified group | Recorded group count |
| --- | ---: |
| H3K4me3 positive-only | 11,907 |
| H3K4me3 negative-only | 54,714 |
| Mixed | 11,403 |
| **Total classified entries** | **78,024** |

Positive-only and negative-only distinguish the recorded gene-associated promoter groups; mixed genes have both positive and negative associated promoters. The exported BED records retain transcript and gene identifiers (`ENST` | `ENSG`). Do not interpret overlapping promoter intervals or multiple transcripts as independent genes.

The inspected BED records are 1,500 bp long, consistent with the recorded canonical promoter filename (1 kb upstream, 500 bp downstream). The original TSS-generation script and annotation version must be checked before claiming the precise strand-aware window across every stage; the earlier −2,000/+500 bp description is not supported by these inspected intervals.

[Classified promoter BED files](results/Promoter_Classification/) · [Three-dataset consensus assignments](results/Stage5/results/H3K4me3_validation/three_dataset_promoter_consensus.tsv)

### 2. RNA expression: measurable RNA in negative-only genes

The following FPKM results were generated from **two ENCODE RSEM gene-quantification tables**, ENCFF783VBA and ENCFF906LSJ. The uploaded plotting script averages the available replicate FPKM values per gene. These are **not** the output of the separate single-sample Cufflinks pipeline.

| Metric | Positive-only | Negative-only | Mixed |
| --- | ---: | ---: | ---: |
| Matched genes | 7,715 | 36,949 | 10,478 |
| Mean FPKM | 303.37 | 3.06 | 20.68 |
| Median FPKM | 0.67 | 0 | 6.735 |
| Mean FPKM > 0 | 5,623 | 7,050 | 9,578 |
| Detected among matched | 72.88% | 19.08% | 91.41% |
| Two-replicate mean TPM | 107.05 | 1.08 | 7.31 |
| TPM > 0 in both replicates | 65.09% | 11.10% | 85.88% |

**Interpretation:** Negative-only genes generally have lower RNA abundance. Nevertheless, 7,050 of 36,949 matched negative-only genes have nonzero mean FPKM, while 11.10% have nonzero TPM in both replicates. Detectability is not proof of active transcription at a specific promoter. The large positive-group mean is sensitive to highly expressed outliers, and unmatched genes are missing rather than silent.

![Violin plot of mean RSEM FPKM by promoter group, on log10(Mean FPKM + 1) scale](figures/FPKM_Analysis/01_FPKM_violin.png)

[FPKM summary](results/FPKM_Analysis/FPKM_group_summary.csv) · [Gene-level FPKM table](results/FPKM_Analysis/FPKM_three_group_gene_data.csv) · [TPM summary](results/Expression_Analysis/expression_summary.tsv) · [R script](scripts/H3K4me3_Project/scripts/fpkm_violin_boxplot.R)

The independent raw RNA-seq workflow used HISAT2, SAMtools, Cufflinks and featureCounts on SRR3192396. Its original analysis scripts are included. The final source-verified Cufflinks-specific FPKM summary and exact inferential statistics still require separate confirmation. Previously reported Kruskal–Wallis and Wilcoxon statistics must not be assigned to Cufflinks without that verification.

### 3. Chromatin accessibility and coverage-matched comparisons

| Consensus group | Promoters | Valid DNase signal | Median DNase signal |
| --- | ---: | ---: | ---: |
| H3K4me3 positive | 18,887 | 18,887 | 0.4851 |
| H3K4me3 negative | 56,115 | 52,711 | 0.0681 |
| DNase-accessible negative subset | 1,888 | 1,888 | 0.2001 |

For the independent consensus-positive versus consensus-negative comparison, the exported Mann–Whitney comparison reports Cliff's delta = **0.9715**. After matching DNase coverage, the 0.02-caliper comparison used **6,503 matched pairs** and reported paired rank-biserial correlation **0.9460** and median paired signal difference **0.2266**. These are distinct comparisons with distinct denominators. Extremely small p-values underflow to zero in the exported ordinary p-value fields; the log-p-value tables retain the reported calculation.

**Interpretation:** Accessible H3K4me3-negative intervals exist, but positive intervals generally show stronger DNase signal. Matching on coverage addresses one measurement-related concern, not all possible confounding.

[Consensus DNase statistics](results/Stage5/results/H3K4me3_validation/statistics/consensus_dnase_group_statistics.tsv) · [Mann–Whitney statistics](results/Stage5/results/H3K4me3_validation/statistics/consensus_dnase_statistical_comparisons.tsv) · [Coverage-matched tests](results/Stage5/results/H3K4me3_validation/coverage_matching/coverage_matched_statistical_results.tsv) · [DNase figures](figures/Stage5/results/H3K4me3_corrected/plots/)

### 4. Transcription-factor motifs and TF expression

HOMER compared 1,888 accessible H3K4me3-negative target intervals against 13,181 accessible positive background intervals.

| Known motif | Target frequency | Background frequency | Reported HOMER p-value |
| --- | ---: | ---: | ---: |
| CTCF | 34.85% | 9.03% | 1e−209 |
| BORIS/CTCFL | 38.56% | 14.27% | 1e−148 |
| REST/NRSF | 1.80% | 0.13% | 1e−27 |

CTCF mRNA was detected at mean TPM 5.41, whereas CTCFL had zero TPM in both expression tables. The BORIS/CTCFL-like motif may be shared with related binding specificities; motif enrichment is not protein occupancy or functional regulation.

![Known HOMER motif enrichment in accessible H3K4me3-negative regions](figures/Stage5/results/H3K4me3_validation/HOMER_TF_motifs/figures/01_known_motif_enrichment.png)

[Original known motif report](results/HOMER/knownResults.txt) · [Known motif statistics](results/Stage5/results/H3K4me3_validation/HOMER_TF_motifs/figures/known_motif_statistics.csv) · [TF expression](results/Stage5/results/TF_expression/HOMER_candidate_TF_expression.tsv)

### 5. DNA methylation

WGBS experiment ENCSR890UQO; bedMethyl replicates ENCFF279HCL and ENCFF835NTC. The recorded analysis uses CpG coverage >=5 and coverage-weighted promoter methylation.

| Group | Replicate 1 mean % (usable promoters) | Replicate 2 mean % (usable promoters) |
| --- | ---: | ---: |
| Positive-only | 20.31 (11,890) | 21.31 (11,900) |
| Negative-only | 47.49 (53,534) | 51.55 (53,511) |
| Mixed | 17.90 (11,397) | 20.00 (11,393) |

**Interpretation:** Negative-only promoters show substantially greater mean CpG methylation in both replicates. This descriptive association is consistent with a comparatively repressive chromatin environment, but does not establish causation or methylation–expression coupling in individual genes. Missing qualifying CpGs are not equivalent to zero methylation.

![Promoter methylation distributions by H3K4me3 group](figures/06_DNA_Methylation/01_methylation_group_boxplot.png)

[Methylation summary](results/06_DNA_Methylation/methylation_group_summary.tsv) · [Promoter-level methylation](results/06_DNA_Methylation/promoter_methylation_all.tsv) · [Replicate comparison](figures/06_DNA_Methylation/02_replicate_correlation.png)

### 6. RNA stability: exploratory time-course analysis

The uploaded metadata records an Actinomycin-D time course with 12 RNA-seq samples: 0, 2, 8 and 24 hours, with three samples at each time. DESeq2 normalization and gene-wise trends of log2(normalized expression + 1) were calculated using all 12 observations.

| Group | Total matched genes | Negative-slope genes | Median estimated half-life (h; negative slopes only) | Median R² |
| --- | ---: | ---: | ---: | ---: |
| Positive-only | 7,715 | 3,487 | 35.72 | 0.305 |
| Negative-only | 36,949 | 14,333 | 91.31 | 0.074 |
| Mixed | 10,478 | 5,594 | 34.72 | 0.510 |

The reported positive-only versus negative-only BH-adjusted Wilcoxon slope p-value is 0.00942, but both groups have median slope zero. The negative-only group has very low median fit quality, and its median estimated half-life exceeds the 24-hour observation window. These normalized counts measure relative expression without confirmed external spike-in calibration; they do not establish absolute RNA decay. The half-life estimates therefore remain **exploratory**, not evidence that greater RNA stability explains H3K4me3-negative expression.

[Time-course sample metadata](results/RNA_Stability/results/final/verified_sample_metadata.tsv) · [Group summary](results/RNA_Stability/results/statistics/promoter_group_rna_stability_summary.tsv) · [Pairwise slope tests](results/RNA_Stability/results/statistics/promoter_group_pairwise_slope_tests.tsv) · [Expression trajectory](figures/RNA_Stability/results/plots/final/promoter_group_expression_trajectory.png)

## Integrated conclusion

H3K4me3 peak-positive promoter-associated genes generally show greater RNA abundance and DNase signal, while negative-only promoters show greater mean DNA methylation. A subset of genes in the negative-only group nevertheless has detectable RNA, including in both ENCODE expression replicates. The accessible negative intervals also show distinct motif frequencies. These findings motivate further investigation of regulatory alternatives without establishing a causal mechanism.

## Repository navigation

| Directory | Contents |
| --- | --- |
| [scripts/](scripts/) | Original R, Python, Bash and AWK workflows |
| [figures/](figures/) | Original RNA, DNase, motif, methylation and time-course plots |
| [results/](results/) | Original summary tables, BED records and statistical outputs |
| [docs/](docs/) | Methodology, interpretation and release guidance |
| [data/](data/) | Dataset accession inventory and provenance |

See [Methods](docs/METHODS.md), [Results and interpretation](docs/RESULTS_AND_INTERPRETATION.md), [Data sources](data/DATA_SOURCES.md), and the [Reproducibility and execution guide](docs/REPRODUCIBILITY.md).

## Tools and reproducibility

- ENCODE, NCBI SRA, Ensembl GRCh38 annotation
- HISAT2 2.2.3, SAMtools, Cufflinks 2.2.1, featureCounts 2.1.1
- BEDTools 2.31.1, HOMER, DESeq2, R, Python, Bash and AWK

This repository now archives the original analysis scripts, selected plots, and result exports. It is **not an independently tested end-to-end workflow**. Some scripts retain the original server directory layout and require the reference genome, annotation, raw datasets, intermediate files or software environments that are not included. Large raw sequencing files are intentionally omitted; use the [data accession inventory](data/DATA_SOURCES.md).

Before a reproducible release, record exact dependencies and checksums, resolve original paths, confirm gene-ID mapping and TSS-window conventions, distinguish RSEM from Cufflinks outputs, validate expression thresholds and RNA-decay fit quality, and verify the final statistical exports. Histone acetylation and additional repressive-mark analysis are not represented here as verified findings.

**Provenance note:** The numerical observations in this README were checked against uploaded original summary tables and relevant scripts, not independently recomputed from the raw datasets. The legacy starter file `results/cufflinks_fpkm_summary.csv` is misleadingly named; for the ENCODE RSEM results, use the original `results/FPKM_Analysis/FPKM_group_summary.csv` instead.

## Collaboration and release

See [AUTHORS.md](AUTHORS.md) and [CONTRIBUTING.md](CONTRIBUTING.md). Contributor roles and authorship must be agreed by the research team. The repository is private during research review; public release and licensing require team/mentor approval.
