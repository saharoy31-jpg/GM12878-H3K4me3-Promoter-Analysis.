# Promoters without detected H3K4me3 in GM12878

**Integrative epigenomic and transcriptomic analysis | IIIT Delhi | Group 07, Project 7**

**Genome:** GRCh38/hg38  
**Cell model:** GM12878 human B-lymphoblastoid cells  
**Project mentor:** Jaidev  
**Status:** Research documentation and data release in progress

## Research questions

1. Where are promoters without detected H3K4me3 enrichment?
2. Which H3K4me3-negative promoters remain chromatin-accessible, and what mechanisms could explain this?
3. Can detectable RNA be observed for genes whose classified promoters lack detectable H3K4me3, and could RNA stability or other regulation contribute?

H3K4me3 is associated with active promoters, but lack of a called H3K4me3 peak does **not** prove complete absence of the modification. RNA-seq measures steady-state abundance, not direct transcription rates.

## Workflow

```text
GRCh38 promoter annotations + ENCODE H3K4me3 peaks
               |
    Promoter classification
      /         |        \
 Positive    Negative    Mixed
      \         |        /
         Gene-level mapping
              |
      +-------+--------+-----------------+
      |                |                 |
 RNA-seq / FPKM   DNase accessibility  DNA methylation
      |                |                 |
      +----------- TF motif analysis ----+
                         |
         Regulatory hypotheses and validation
```

Promoters were operationally defined as **-2,000 bp to +500 bp relative to the transcription start site** in the main analysis. Validate whether every input BED file follows this same convention before combining data.

## Key observations

| Analysis | Previously reported observation | Interpretation / caveat |
| --- | --- | --- |
| Gene-level classification | Positive-only: **11,907**; Negative-only: **54,714**; Mixed: **11,403** | Groups refer to assigned promoter-associated genes in the recorded classification. |
| Cufflinks FPKM (SRR3192396) | Matched genes: **7,715 / 36,949 / 10,478** (positive / negative / mixed) | Unmatched genes are missing, not zero-expression. |
| Cufflinks mean FPKM | **303.37 / 3.06 / 20.68** | Strongly skewed distributions; means are outlier-sensitive. |
| Cufflinks median FPKM | **0.67 / 0 / 6.735** | Mixed group has the highest median. |
| Genes with FPKM > 0 | **5,623 / 7,050 / 9,578** | FPKM > 0 is a permissive detectability criterion. |
| RNA expression group comparison | Kruskal–Wallis **H=27,696**, df=2, **p < 2.2e-16** | Pairwise Wilcoxon comparisons were reported significant after BH correction; check original statistics export for exact p-values. |
| DNase accessible promoter subsets | Negative accessible: **1,888**; positive accessible background: **13,181** | Used as target/background for HOMER motifs; denominator definitions must be checked before inferring prevalence. |
| Known HOMER CTCF motif | **34.85%** target versus **9.03%** background; reported p=1e-209 | Motif enrichment does not establish measured CTCF binding. |
| Known HOMER BORIS/CTCFL motif | **38.56%** target versus **14.27%** background; reported p=1e-148 | Indicates a sequence-pattern difference, not functional causality. |
| WGBS mean promoter methylation, replicate 1 | Positive **20.31%**, Negative **47.49%**, Mixed **17.90%** | Descriptive group means from promoters with usable CpGs. |
| WGBS mean promoter methylation, replicate 2 | Positive **21.31%**, Negative **51.55%**, Mixed **20.00%** | Independent biological replicate; not yet a causal conclusion. |

All numbers above are transcribed from earlier project analyses. They have **not** been independently recomputed from the original server files in this starter repository.

### Main interpretation

In the single-replicate Cufflinks analysis, **7,050 of 36,949 matched negative-only genes (19.08%)** had FPKM > 0. This supports the existence of detectable steady-state RNA in a subset of genes whose classified promoters lacked a detectable H3K4me3 peak. It does **not** alone establish ongoing transcription from those specific promoters, nor rule out low-level quantification noise. Additional chromatin, promoter-usage, TF-binding and RNA-stability evidence is needed.

## Tools and data sources

- **ENCODE**: H3K4me3, DNase-seq, WGBS, RNA expression datasets
- **NCBI SRA**: RNA-seq accession **SRR3192396** (linked to SRX1603381)
- **Ensembl**: GRCh38 gene/transcript annotation (recorded release 116)
- **HISAT2 2.2.3**: alignment; **SAMtools**: alignment QC
- **Cufflinks 2.2.1**: transcript-level abundance estimation; **featureCounts 2.1.1**: read counting
- **BEDTools 2.31.1**: genomic interval analysis
- **HOMER**: known/de novo motif enrichment
- **R 4.3.3**, Python, Bash and AWK: data analysis and visualization

See [docs/METHODS.md](docs/METHODS.md), [docs/RESULTS_AND_INTERPRETATION.md](docs/RESULTS_AND_INTERPRETATION.md) and [data/DATA_SOURCES.md](data/DATA_SOURCES.md).

## Repository layout

- `docs/`: methodology, findings, reproducibility notes, collaboration guide.
- `results/`: compact, previously recorded summary tables (not raw sequencing outputs).
- `scripts/`: **place original verified analysis scripts here**.
- `figures/`: **place your final validated charts here**.
- `data/`: accessions and instructions; do not commit large raw datasets.

## Reproducibility and scope

This is an initial **documentation-first** package. It does **not** yet provide executable end-to-end reproduction of the scientific results. To make it reproducible, add the exact scripts, software environments, input accessions, reference file checksums, peak-calling parameters, plot-generation code and output checksums used in the original analysis.

## Collaboration

Use feature branches and pull requests. See [CONTRIBUTING.md](CONTRIBUTING.md). Add exact contributor names and roles in [AUTHORS.md](AUTHORS.md) after mutual confirmation.

## Publication and sharing

Keep the repository private until the mentor/team approves release. Verify provenance, research ownership, permissions and accession/redistribution policies. No license is assigned in this starter package.
