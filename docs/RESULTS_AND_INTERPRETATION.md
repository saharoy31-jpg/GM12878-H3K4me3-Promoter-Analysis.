# Results and biological interpretation

## Promoter classification

| Gene-level class | Count |
| --- | ---: |
| Positive-only | 11,907 |
| Negative-only | 54,714 |
| Mixed | 11,403 |

The mixed category reflects heterogeneity in the promoter-associated annotation for a gene and should not be treated as a single experimentally observed promoter state.

## Cufflinks FPKM

| Metric | Positive-only | Negative-only | Mixed |
| --- | ---: | ---: | ---: |
| Classified genes | 11,907 | 54,714 | 11,403 |
| Matched to Cufflinks | 7,715 | 36,949 | 10,478 |
| Genes with FPKM>0 | 5,623 | 7,050 | 9,578 |
| Expressed among matched | 72.88% | 19.08% | 91.41% |
| Mean FPKM | 303.37 | 3.06 | 20.68 |
| Median FPKM | 0.67 | 0 | 6.735 |

Kruskal–Wallis: H=27,696, df=2, p<2.2e-16. Pairwise Wilcoxon comparisons reportedly all significant after Benjamini–Hochberg correction. The original per-pair output should be attached before citing exact adjusted p-values.

**Interpretation:** Negative-only genes have markedly lower steady-state RNA abundance on average, but 7,050 matched genes (19.08%) have FPKM>0. This is **detectable RNA**, not proof of active transcription specifically from an H3K4me3-negative promoter. The positive group's mean far exceeds its median, indicating outlier sensitivity and a strongly skewed distribution. Mixed-group high expression is compatible with several mechanisms including alternative promoter use, which remains unproven.

## Independently recorded ENCODE TPM comparison

| Metric | Positive-only | Negative-only | Mixed |
| --- | ---: | ---: | ---: |
| Matched genes | 7,715 | 36,949 | 10,478 |
| Mean TPM (two-replicate average) | 107.05 | 1.0775 | 7.3058 |
| Zero TPM in both replicates | 28.09% | 82.28% | 9.75% |

TPM was taken from two public quantification tables (ENCFF783VBA and ENCFF906LSJ), **not** directly from the single-sample Cufflinks workflow. Do not mix the two measures or use them interchangeably.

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

## Working conclusion

H3K4me3 peak positivity correlates with RNA abundance at group level, while a subset of negative-only genes retain measurable RNA. Investigations of DNase accessibility, candidate motif enrichment, DNA methylation, alternative promoters, other histone marks and RNA stability can help disentangle possible explanations. These are **mechanistic hypotheses**, not established causal findings.

## Evidence provenance

Values above are extracted from previously supplied project summaries. The current starter package does not contain the underlying BED/FASTQ/BAM, expression tables, motif reports, original statistical code or figures. Verify all statistics from the original exports before formal submission or public release.
