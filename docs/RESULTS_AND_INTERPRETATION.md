# Results and biological interpretation

## Promoter classification

| Gene-level class | Count |
| --- | ---: |
| Positive-only | 11,907 |
| Negative-only | 54,714 |
| Mixed | 11,403 |

The mixed category reflects heterogeneity in the promoter-associated annotation for a gene and should not be treated as a single experimentally observed promoter state.

## ENCODE RSEM FPKM (two expression tables)

| Metric | Positive-only | Negative-only | Mixed |
| --- | ---: | ---: | ---: |
| Classified genes | 11,907 | 54,714 | 11,403 |
| Matched to RSEM tables | 7,715 | 36,949 | 10,478 |
| Genes with FPKM>0 | 5,623 | 7,050 | 9,578 |
| Expressed among matched | 72.88% | 19.08% | 91.41% |
| Mean FPKM | 303.37 | 3.06 | 20.68 |
| Median FPKM | 0.67 | 0 | 6.735 |

Provenance: the [original FPKM plotting script](../scripts/H3K4me3_Project/scripts/fpkm_violin_boxplot.R) reads ENCFF783VBA and ENCFF906LSJ and averages their RSEM FPKM measurements. The [original summary](../results/FPKM_Analysis/FPKM_group_summary.csv) confirms the values above. The independent Cufflinks pipeline is a separate workflow; do not attribute these results to Cufflinks. Previously reported Kruskal–Wallis H=27,696 and pairwise Wilcoxon statistics require original test-output and source confirmation.

**Interpretation:** Negative-only genes have markedly lower steady-state RNA abundance on average, but 7,050 matched genes (19.08%) have FPKM>0. This is **detectable RNA**, not proof of active transcription specifically from an H3K4me3-negative promoter. The positive group's mean far exceeds its median, indicating outlier sensitivity and a strongly skewed distribution. Mixed-group high expression is compatible with several mechanisms including alternative promoter use, which remains unproven.

## Independently recorded ENCODE TPM comparison

| Metric | Positive-only | Negative-only | Mixed |
| --- | ---: | ---: | ---: |
| Matched genes | 7,715 | 36,949 | 10,478 |
| Mean TPM (two-replicate average) | 107.05 | 1.0775 | 7.3058 |
| Zero TPM in both replicates | 28.09% | 82.28% | 9.75% |

TPM and the FPKM summary above were obtained from the same two public quantification tables (ENCFF783VBA and ENCFF906LSJ), not directly from the single-sample Cufflinks workflow. They are two measures of the same data source, not independent datasets.

## DNase accessibility and motif analysis

- Recorded accessible negative subset: 1,888 intervals; accessible positive background: 13,181 intervals.
- CTCF known motif: 34.85% target vs 9.03% background; HOMER reported p=1e-209.
- BORIS/CTCFL known motif: 38.56% target vs 14.27% background; reported p=1e-148.

**Interpretation:** Enrichment suggests candidate DNA sequence features of accessible negative regions. Motifs are not direct evidence of TF binding or regulatory necessity. Avoid inferring that CTCF causes RNA expression from motif frequency alone.

## WGBS DNA methylation

| Group | Rep1 usable promoters | Rep1 mean % | Rep1 median % | Rep2 usable promoters | Rep2 mean % | Rep2 median % |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Positive | 11,890 | 20.306 | 9.910 | 11,900 | 21.313 | 11.778 |
| Negative | 53,534 | 47.492 | 44.629 | 53,511 | 51.549 | 50.000 |
| Mixed | 11,397 | 17.904 | 10.333 | 11,393 | 20.003 | 12.849 |

**Interpretation:** Negative-only promoters have higher average DNA methylation in both biological replicates. This pattern is consistent with, but does not prove, a contribution of promoter DNA methylation to reduced gene expression. Actual covariation with expression should be tested with properly matched promoter/gene data.

## Exploratory RNA stability

The uploaded time course includes 12 samples across 0, 2, 8 and 24 hours. The negative-only group has an estimated median half-life of 91.31 h among negative slopes, versus 35.72 h in positive-only and 34.72 h in mixed. Its median fit R² is only 0.074; the median estimate extrapolates well beyond the observation window. Both positive-only and negative-only groups have median slope zero. Therefore, relative RNA stability remains a hypothesis rather than an established explanation. See the [group summary](../results/RNA_Stability/results/statistics/promoter_group_rna_stability_summary.tsv) and [pairwise slope tests](../results/RNA_Stability/results/statistics/promoter_group_pairwise_slope_tests.tsv).

## Working conclusion

H3K4me3 peak positivity correlates with RNA abundance at group level, while a subset of negative-only genes retain measurable RNA. Investigations of DNase accessibility, candidate motif enrichment, DNA methylation, alternative promoters, other histone marks and RNA stability can help disentangle possible explanations. These are **mechanistic hypotheses**, not established causal findings.

## Evidence provenance

The repository includes original BED, expression, methylation, motif and time-course result exports, figures and scripts. Selected numerical values and source scripts were checked against these uploads. Raw FASTQ/BAM and genome indices are intentionally omitted. Recompute the statistics and verify the complete environment before formal submission or public release.
