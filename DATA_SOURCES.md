# Data sources and retrieval identifiers

Public data should be accessed from their originating repositories. Keep versioned identifiers and record retrieval date, genome assembly, reference file and checksum.

| Resource | Identifier | Purpose |
| --- | --- | --- |
| ENCODE WGBS GM12878 | ENCSR890UQO | Whole-genome bisulfite sequencing |
| ENCODE bedMethyl biological replicate 1 | ENCFF279HCL | Promoter methylation |
| ENCODE bedMethyl biological replicate 2 | ENCFF835NTC | Promoter methylation |
| ENCODE alternative WGBS format rep 1 | ENCFF570TIL | Same biological-replicate class; different file format |
| ENCODE alternative WGBS format rep 2 | ENCFF614QHA | Same biological-replicate class; different file format |
| ENCODE TPM table, replicate 1 | ENCFF783VBA | Public TPM reference |
| ENCODE TPM table, replicate 2 | ENCFF906LSJ | Public TPM reference |
| ENCODE H3K4me3 validation peak example | ENCFF188SZS | H3K4me3 promoter overlap validation |
| NCBI SRA | SRR3192396 | Cufflinks RNA-seq alignment and quantification |
| NCBI SRA experiment | SRX1603381 | RNA-seq provenance |
| Ensembl GRCh38 annotation | release 116 (as recorded) | Gene/transcript mapping; verify exact GTF file |

Search accessions at <https://www.encodeproject.org/> and <https://www.ncbi.nlm.nih.gov/sra/>.

**To complete provenance:** include every input file accession (including DNase and H3K4me3 primary peak inputs), stable download URL, genome build, date accessed, checksum, data processing level, replicate, original source, file format and applicable terms.

Do not upload duplicate raw FASTQ files, large BAMs, massive bedMethyl tracks, proprietary files, credentials or institutional server paths containing private details. Prefer accession references or download scripts whose URL and expected checksums have been verified.
