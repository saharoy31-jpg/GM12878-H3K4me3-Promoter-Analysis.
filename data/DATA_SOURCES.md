# Data sources and provenance

The project combines public data from GM12878. Raw sequencing files and genome indices are intentionally not stored in Git.

| Resource | Accession / recorded source | Role |
| --- | --- | --- |
| ENCODE RSEM gene quantification, replicate table 1 | [ENCFF783VBA](https://www.encodeproject.org/files/ENCFF783VBA/) | FPKM and TPM |
| ENCODE RSEM gene quantification, replicate table 2 | [ENCFF906LSJ](https://www.encodeproject.org/files/ENCFF906LSJ/) | FPKM and TPM |
| NCBI SRA | [SRR3192396](https://www.ncbi.nlm.nih.gov/sra/SRR3192396) / SRX1603381 | Separate raw RNA-seq HISAT2/Cufflinks workflow |
| ENCODE H3K4me3 validation peak files | [ENCFF188SZS](https://www.encodeproject.org/files/ENCFF188SZS/), [ENCFF228GWY](https://www.encodeproject.org/files/ENCFF228GWY/) | H3K4me3 peak validation; primary replicate peak file accession still to document |
| ENCODE DNase-seq | Exact track and experiment accession still to document | Accessibility and DNase signal |
| ENCODE WGBS experiment | [ENCSR890UQO](https://www.encodeproject.org/experiments/ENCSR890UQO/) | GM12878 methylation |
| WGBS, bedMethyl replicate 1 | [ENCFF279HCL](https://www.encodeproject.org/files/ENCFF279HCL/) | Promoter methylation |
| WGBS, bedMethyl replicate 2 | [ENCFF835NTC](https://www.encodeproject.org/files/ENCFF835NTC/) | Promoter methylation |
| WGBS alternative outputs | ENCFF570TIL and ENCFF614QHA | Same recorded replicate classes, different processing; not extra biological replicates |
| RNA stability, 0, 2, 8, 24 hours | [12 SRA/GEO sample accessions and replicate labels](../results/RNA_Stability/results/final/verified_sample_metadata.tsv) | Actinomycin-D time course |
| Ensembl GRCh38 annotation | Release 116 recorded in project history; verify exact GTF file, genome FASTA and annotation used at each stage | Transcript-to-gene mapping and promoter coordinates |

The accession inventory is taken from original project records and the uploaded scripts/metadata. Check each experiment, file format, assembly, release version, download date, checksum, sample ID, data processing level and redistribution policy before a formal reproducible release. Do not count different file formats as separate biological samples.
