# Reproducibility and execution guide

## 1. Scope and status

This repository archives original GM12878 scripts, result exports, and figures. It is not a fully bundled pipeline. The original scripts were developed in two Linux project directories and have not been executed end-to-end in a clean environment from this repository. No raw FASTQ/BAM, complete genome indexes or software lockfiles are bundled. Read the [methods](METHODS.md), [data inventory](../data/DATA_SOURCES.md) and [README](../README.md) first.

## 2. Clone and inspect the archived outputs

Clone the repository using the HTTPS URL shown on GitHub. Authorization is required while the repository is private.

```bash
git clone https://github.com/saharoy31-jpg/GM12878-H3K4me3-Promoter-Analysis..git gm12878-analysis
cd gm12878-analysis
git status
```

The double dot preceding `git` is intentional: the actual repository name ends in a dot. Explore `results/` and `figures/` before attempting to rerun anything.

The following are useful initial audit targets:

| Data export | What to check |
| --- | --- |
| [RSEM FPKM summary](../results/FPKM_Analysis/FPKM_group_summary.csv) | Group counts, matching rates, detection threshold and mean/median FPKM |
| [TPM summary](../results/Expression_Analysis/expression_summary.tsv) | Two-replicate TPM detection |
| [Consensus DNase groups](../results/Stage5/results/H3K4me3_validation/statistics/consensus_dnase_group_statistics.tsv) | Valid signal counts and mean/median signal |
| [Coverage-matched comparisons](../results/Stage5/results/H3K4me3_validation/coverage_matching/coverage_matched_statistical_results.tsv) | Paired rank-biserial correlation and matched sample size |
| [WGBS summary](../results/06_DNA_Methylation/methylation_group_summary.tsv) | Usable promoters and replicate-specific methylation means |
| [RNA stability summary](../results/RNA_Stability/results/statistics/promoter_group_rna_stability_summary.tsv) | Negative slopes, relative half-life, model fit |

Example read-only check, from the clone root on Linux/WSL with Python 3 (no external Python packages required):

```bash
python3 - <<'PY'
import csv
with open("results/FPKM_Analysis/FPKM_group_summary.csv", newline="") as f:
    for row in csv.DictReader(f):
        total = int(row["Matched_genes"])
        detected = int(row["Expressed_genes"])
        print(row["Group"], total, detected, round(100 * detected / total, 2))
PY
```

Expected reported counts: 7,715 matched/5,623 detected positive; 36,949/7,050 negative; 10,478/9,578 mixed. This checks the archived summary, not raw-read reproducibility.

## 3. Software inventory

The versions below are from recorded project history; package builds and the complete original environment must still be exported from the execution server. Dependencies marked unspecified were present in the inspected scripts but a version was not established.

| Component | Recorded version / dependency |
| --- | --- |
| Linux shell | Bash, AWK, core utilities, gzip, curl |
| HISAT2 | 2.2.3 |
| SAMtools | 1.5 recorded; confirm each pipeline environment |
| Cufflinks | 2.2.1 |
| Subread / featureCounts | 2.1.1 |
| BEDTools | 2.31.1 |
| micromamba | 2.10.0 |
| R | 4.3.3 |
| R packages | ggplot2, dplyr, tidyr, scales, DESeq2 (exact versions unspecified) |
| Python 3 packages | pandas, numpy, scipy, pyBigWig, matplotlib, seaborn (exact versions unspecified) |
| RNA stability processing | fastp, STAR, SRA retrieval tools; exact versions unspecified |
| HOMER | findMotifsGenome.pl and the hg38 HOMER genome installation; exact version unspecified |

The source scripts use more than one software environment. In particular, the Cufflinks shell script invokes the named micromamba environment `cuffenv` and the HOMER script invokes the prefix `~/software/tf_motif_env`. Do not assume a single environment contains compatible versions of all tools. No test-solved Conda environment or exact lockfile is provided.

On the original Linux execution server, record environment information without rerunning the experiments:

```bash
mkdir -p ~/GM12878_environment_audit
cd ~/GM12878_environment_audit
python3 --version > python-version.txt 2>&1
python3 -m pip freeze > python-packages.txt
Rscript -e 'sessionInfo()' > r-session-info.txt 2>&1
Rscript -e 'write.csv(as.data.frame(installed.packages()[,c("Package","Version")]), row.names=FALSE)' > r-packages.csv
```

If the original micromamba environments still exist, capture their installed package lists in the appropriate original MAMBA_ROOT_PREFIX. Inspect exported records for private paths or tokens before sharing. Repeat the version capture for each distinct environment/process that generated a final result.

## 4. Original directory layout

The archived paths organize scripts for browsing, but scripts may refer to the original server layout:

```text
$HOME/H3K4me3_Project/
  RNA-Seq/reference/
  RNA-Seq/raw_data/Original_RNAseq/
  RNA-Seq/processed_data/
  RNA-Seq/alignment/
  RNA-Seq/cufflinks/
  RNA-Seq/raw_data/RNA_Stability/
  Results/
  data/methylation/
$HOME/GM12878_Stage5/
  data/
  promoters/classified/
  scripts/
  results/H3K4me3_validation/
  results/rna_integration/
  results/final_analysis/
```

The repo's RNA stability scripts are under `analysis_workflows/RNA_Stability` because the repository ignores raw-data directories. The original scripts still expect the original `raw_data/RNA_Stability` path. Restore the expected inputs in a separate working directory or carefully parameterize paths in copies of the scripts. Do not overwrite original analysis files. Start with [DATA_SOURCES.md](../data/DATA_SOURCES.md) and verify GRCh38 assembly, coordinate conventions, annotation version and sample identities.

## 5. Stage-by-stage execution map

The script links below are actual archived entry points. Run them only after restoring the input files named in the scripts and inspecting path assumptions. The suggested stage order is a guide, not a tested one-command workflow.

### A. Promoter classification

- Archived classified BED files: [results/Promoter_Classification/](../results/Promoter_Classification/).
- [Three-dataset promoter consensus export](../results/Stage5/results/H3K4me3_validation/three_dataset_promoter_consensus.tsv).
- Restore the exact GRCh38 annotation, original strand-aware promoter-generation script, primary and validation H3K4me3 peaks, and overlap rules. Verify the TSS window and unique gene/transcript identifiers before regenerating groups. The inspected BED intervals are 1,500 bp, not 2,500 bp.

The complete original promoter-generation/classification command history is not yet captured by this repo.

### B. RNA expression

**ENCODE RSEM FPKM:** [fpkm_violin_boxplot.R](../scripts/H3K4me3_Project/scripts/fpkm_violin_boxplot.R) reads ENCFF783VBA.tsv and ENCFF906LSJ.tsv and three gene-list files in `~/H3K4me3_Project/RNA-Seq/processed_data/`:

- positive_only_genes.txt
- negative_only_genes.txt
- genes_in_both_groups.txt

It calculates mean available FPKM and writes `Results/FPKM_Analysis/FPKM_group_summary.csv` plus gene-level tables and plots. Restore the exact gene lists and quantification tables first, then invoke the copied R script with Rscript.

**Separate Cufflinks raw-read workflow:** [run_cufflinks_pipeline.sh](../scripts/H3K4me3_Project/scripts/run_cufflinks_pipeline.sh) expects SRR3192396_1.fastq.gz and SRR3192396_2.fastq.gz, the HISAT2 GRCh38 index prefix `RNA-Seq/reference/grch38/genome`, Ensembl 116 GTF and micromamba cuffenv. It aligns with HISAT2 --dta, sorts/indexes BAM with SAMtools and invokes Cufflinks with the GTF. Review the tracking-file path in its final AWK step: Cufflinks is configured to write under `cufflinks/SRR3192396/`, while the AWK step points to a different filename at the parent level. Confirm the actual output location before rerunning.

The separate [fpkm_analysis.R](../scripts/H3K4me3_Project/scripts/fpkm_analysis.R) expects `RNA-Seq/cufflinks/combined_clean.fpkm`, not the gene table named by the shell pipeline. The exact concatenation/cleaning and gene-level aggregation steps must be documented. Do not substitute the RSEM results for missing Cufflinks outputs.

**Count-based expression:** [rna_expression_analysis.R](../scripts/H3K4me3_Project/scripts/rna_expression_analysis.R) expects `RNA-Seq/cufflinks/genomewide/SRR3192396_gene_counts.txt` and the gene lists. It calculates CPM using 66,823,789 assigned fragments and a CPM>=1 threshold. It explicitly replaces unmatched counts with zero after joining; verify the ID-match assumptions so missing annotation records are not confused with undetected expression. Recalculate the library-size denominator if counts are regenerated differently.

### C. Consensus DNase accessibility

1. Restore `GM12878_DNase_signal.bigWig` in Stage5 `data/` and the three consensus BED files consumed by [calculate_consensus_dnase_signal.py](../scripts/Stage5/scripts/calculate_consensus_dnase_signal.py). Exact primary DNase track accession and BED construction rules still require recovery.
2. Run signal extraction with pyBigWig. It calculates finite-base signal statistics and coverage fractions for each interval.
3. Use [analyze_consensus_dnase_statistics.py](../scripts/Stage5/scripts/analyze_consensus_dnase_statistics.py) for independent group comparisons.
4. Use [coverage_matched_dnase_analysis.py](../scripts/Stage5/scripts/coverage_matched_dnase_analysis.py) for coverage-matched paired comparisons. Paired and independent tests should not be conflated.

The processed signal and statistical tables are already archived. They can serve as starting inputs when checking the later comparison stages without repeating bigWig extraction, after restoring required relative paths.

### D. HOMER motifs and TF expression

[run_homer.sh](../scripts/Stage5/Motif_analysis_raw_code/run_homer.sh) invokes findMotifsGenome.pl in the original motif environment with genome hg38, `-size given`, and an explicit accessible-positive background BED. Restore the accessible negative target and positive background BED files first. Use the archived [knownResults.txt](../results/HOMER/knownResults.txt) for a result audit without rerunning HOMER.

[analyze_homer_tf_expression.py](../scripts/Stage5/scripts/analyze_homer_tf_expression.py) expects `data/annotation/gencode.v44.annotation.gtf.gz` and `results/rna_integration/final_candidate_expression.tsv` (gene-level TPM fields). Confirm annotation compatibility with the Ensembl GRCh38 analysis before merging results. Motifs are sequence predictions, not measured TF binding.

### E. DNA methylation

[download_methylation.sh](../scripts/H3K4me3_Project/scripts/download_methylation.sh) records the download stage. The selected analysis files are the two bedMethyl replicates ENCFF279HCL and ENCFF835NTC. Each qualifying overlapping CpG record uses coverage>=5; promoter methylation is estimated as sum(coverage × methylation percentage)/sum(coverage). Missing qualifying records remain NA.

The repo contains promoter metadata, both replicate aggregate TSVs, merged promoter table, group summary and plots. The complete final aggregation/plotting script is not archived and must be recovered before claiming reproducibility from raw WGBS. No raw WGBS reprocessing is required to review the archived outputs.

### F. RNA stability

The [time-course sample metadata](../results/RNA_Stability/results/final/verified_sample_metadata.tsv) identifies 12 samples over 0/2/8/24 h. The scripts are archived in [RNA_Stability/scripts/](../scripts/H3K4me3_Project/RNA-Seq/analysis_workflows/RNA_Stability/scripts/).

- The download, trimming and STAR alignment scripts named `remaining` operate on a subset of accessions and assume earlier pilot samples were already processed. They are not a complete twelve-sample raw-read pipeline.
- `merge_counts_12samples.py` merges sample counts; verify the original counting settings.
- `final_normalization_and_half_life.R` expects `counts/gene_counts_12samples.tsv` and `metadata/GM12878_sample_sheet.tsv` in the original stability directory and estimates DESeq2 size factors and relative decay.
- `final_promoter_rna_stability_analysis.R` uses normalized counts, verified metadata and the promoter-group overlap audit and evaluates all 12 sample-level observations.

Check for negative slopes, model goodness of fit and plausible estimates within the observed time range. Without independently verified spike-in normalization, relative abundance trends do not establish absolute RNA half-life.

## 6. Release checklist

- [x] Original scripts and selected output tables/figures archived.
- [x] Distinguish ENCODE RSEM summaries from the single-sample Cufflinks workflow.
- [ ] Recover exact raw-read, peak, DNase and annotation identifiers/checksums.
- [ ] Export complete per-stage software environments.
- [ ] Verify gene-ID mapping, promoter TSS definition, thresholds and missing-data handling.
- [ ] Recover missing intermediate-generation, promoter-classification and methylation plotting/aggregation code.
- [ ] Confirm exact Cufflinks outputs and statistical tests.
- [ ] Validate a clean run with regenerated output checksums and reproducible figures.
- [ ] Obtain mentor/team permission and finalize attribution before making the repository public.

This guide documents the inspected script dependencies and remaining gaps. It does not imply that the full original workflow is runnable as-is or that the archived findings have been independently replicated.
