# Collaborating on this project

## Suggested workflow

1. Repository owner invites collaborators in **Settings > Collaborators**.
2. Each collaborator clones the repository and creates a feature branch, e.g. `rna-seq-docs`, `dnase-figures`, `methylation-qc`.
3. Commit small, reviewable changes with informative messages.
4. Open a pull request describing inputs, methods, results and checks performed.
5. One collaborator reviews the changes before merging to `main`.
6. Record exact command versions, data sources, reference files, sample IDs and checksum for any newly added results.

## Scientific checks before merging

- Ensure original data can be traced to authoritative accession IDs.
- Do not call a missing result zero or a detection threshold a biological definition.
- Verify that statistical tests and effect-size formulas match actual scripts and design.
- Document replicate counts accurately and separate pooled estimates from independent samples.
- Include units, labels and output file names for figures.
- Avoid checking in raw sequencing data or credentials.

## Attribution

Each collaborator should commit under their own GitHub identity. Record **actual contributions** in `AUTHORS.md`; neither authorship nor research credit should be inferred merely from repository access.

## Suggested commit messages

- `docs: explain promoter classification and data provenance`
- `analysis: add verified RNA-seq QC script`
- `figures: add validated DNase accessibility visualization`
- `results: record WGBS replicate methylation statistics`
