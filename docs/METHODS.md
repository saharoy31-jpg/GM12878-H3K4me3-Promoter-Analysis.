# Methods and reproducibility notes

> **Provenance**: This document summarizes a previously reported analysis; it is not a substitute for the original scripts and logs. Parameter values should be checked against those files before publication.

## 1. Promoter annotation and H3K4me3 classification

- Human genome assembly: **GRCh38/hg38**.
- The inspected classified BED intervals span **1,500 bp**, consistent with the recorded canonical promoter filename (1,000 bp upstream, 500 bp downstream). The original strand-aware TSS-generation script and reference annotation should be recovered to confirm this for every stage. The earlier 2,000 bp upstream statement is not supported by the inspected BED records.
- ENCODE H3K4me3 peak intervals were intersected with annotated promoters to classify detectable promoter peak overlap.
- Recorded gene-level categories: Positive-only (11,907), Negative-only (54,714), Mixed (11,403). Mixed means some assigned promoter intervals are positive while others are negative; preserve transcript/promoter vs gene distinctions.
- Three recorded primary/validation H3K4me3 peak comparisons were used; the original BED files and their checksums should accompany a final release.
- Transcript-to-gene assignment used an Ensembl GRCh38 annotation, recorded as release 116.

## 2. RNA-seq expression analysis

### 2a. Separate raw-read workflow (Cufflinks)

- Public GM12878 RNA-seq source: **SRR3192396** (SRX1603381), paired-end.
- Reads aligned to GRCh38 with **HISAT2 v2.2.3** and transcript-oriented `--dta` option; sorted BAM processed using **SAMtools**.
- The recorded alignment summary contained 244,277,283 total alignment records, 236,252,069 mapped records (96.7%), 88.7% properly paired. Alignment records are not necessarily distinct reads or fragments.
- **Cufflinks v2.2.1** used for FPKM estimation. The original run used per-chromosome processing and a combined cleaned FPKM table; recover exact commands and transcript-to-gene aggregation rules from original scripts.
- **featureCounts v2.1.1** separately quantified count-based gene expression; CPM>=1 summaries are **not** equivalent to Cufflinks FPKM>0 summaries.
- This raw-read workflow used one RNA-seq sample. The source-verified Cufflinks-specific summary and exact inferential outputs have not been confirmed in the uploaded exports.

### 2b. ENCODE RSEM expression tables (the exported FPKM figures)

- [fpkm_violin_boxplot.R](../scripts/H3K4me3_Project/scripts/fpkm_violin_boxplot.R) explicitly reads ENCFF783VBA and ENCFF906LSJ, extracts gene-level FPKM, removes Ensembl version suffixes, merges the two tables and calculates the mean of available FPKM measurements per gene.
- Unique classified gene IDs are matched to the expression table. Unmatched IDs are missing, not zero expression.
- The reported FPKM group table uses mean FPKM >0 as a permissive detection criterion and plots log10(mean FPKM+1). Sensitivity at FPKM>=1 should be checked separately.
- **Do not attribute** 303.37, 3.06 and 20.68 mean FPKM, or 7,050 detected negative-only genes, to Cufflinks. These values come from the ENCODE RSEM exports.
- The previously reported Kruskal–Wallis and Wilcoxon results require source and exact-output verification before formal citation.

## 3. DNase accessibility

- Chromatin accessibility analyzed by intersecting DNase regions/signals with H3K4me3 promoter classes.
- Recorded comparison sets: 1,888 DNase-accessible H3K4me3-negative regions and 13,181 DNase-accessible H3K4me3-positive background regions.
- Recover exact DNase peak source, consensus criteria, accessibility threshold, and whether observations refer to promoter intervals or distinct genes before finalizing a manuscript.
- For independent promoter groups use the two-sample Wilcoxon rank-sum test; do not call it a paired Wilcoxon test unless genomic intervals were explicitly matched one-to-one.

## 4. TF motif enrichment

- HOMER known and de novo motif analysis compared the 1,888 target intervals against 13,181 positive accessible background intervals.
- Known motifs included CTCF and BORIS/CTCFL among several significantly enriched motif families.
- Sequence-motif enrichment is **not** a direct protein occupancy assay; ChIP-seq/CUT&RUN or related experiments would be needed to test binding.
- Recover original HOMER version, genome references, motif window size, exact options and multiple-testing fields from `knownResults.txt` and execution history.

## 5. DNA methylation

- ENCODE GM12878 WGBS experiment: **ENCSR890UQO**.
- Two selected **bedMethyl** biological replicates: **ENCFF279HCL** (rep 1), **ENCFF835NTC** (rep 2); other dataset formats should not be counted as extra biological replicates.
- Per-CpG coverage cutoff: >=5; selected bedMethyl files recorded coverage in column 10 and methylation percent in column 11.
- Coverage-weighted promoter methylation: `sum(coverage * methylation_percent) / sum(coverage)` for qualifying overlapping CpG records. Check original code for how boundary overlaps and missing promoters were handled.
- Analyze biological replicates separately before comparing agreement. Missing qualifying CpGs must remain NA rather than zero percent methylation.
- Methylation group summaries in this repository are descriptive unless statistical results are attached.

## 6. Relative RNA abundance dynamics

- Uploaded verified metadata describes the GM12878 Actinomycin-D time course at 0, 2, 8 and 24 hours with three samples at each time point (12 total).
- DESeq2 median-ratio size factors (with poscounts fallback) normalize the count matrix. The original scripts estimate gene-wise trends from log2(normalized abundance +1) over all 12 samples; a relative half-life estimate is calculated as -1/slope only for negative slopes.
- Without confirmed external spike-in calibration, normalized trends do not establish absolute decay. Weak fits, zero slopes and extrapolations beyond 24 hours require careful interpretation. See the [original sample metadata](../results/RNA_Stability/results/final/verified_sample_metadata.tsv) and [group summary](../results/RNA_Stability/results/statistics/promoter_group_rna_stability_summary.tsv).

## 7. Pending/partially documented extensions
- H3K27ac/H3K27me3/H3K9me3 signal analysis: avoid claiming verified results before supplying analysis output.

## Scientific limitations

Called-peak absence is not proof of histone mark absence; gene-level FPKM is not promoter-level transcription; low FPKM may be noisy; overlap analyses are sensitive to genomic annotation; TF motifs do not prove occupancy; and observational associations do not prove causation.
