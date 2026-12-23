from pathlib import Path
import csv

PROJECT = Path.home() / "H3K4me3_Project"
DATA = PROJECT / "RNA-Seq" / "processed_data"
RESULTS = PROJECT / "RNA-Seq" / "raw_data" / "RNA_Stability" / "results" / "statistics"

GROUP_FILES = {
    "H3K4me3_positive_only":
        DATA / "positive_only_genes_rnaseq_overlap.txt",
    "H3K4me3_negative_only":
        DATA / "negative_only_genes_rnaseq_overlap.txt",
    "Mixed":
        DATA / "genes_in_both_groups_rnaseq_overlap.txt",
}

MATRIX = (
    PROJECT / "RNA-Seq" / "raw_data" / "RNA_Stability"
    / "results" / "final" / "DESeq2_12samples_normalized.tsv"
)


def versionless(gene_id):
    return gene_id.strip().split(".")[0]


def read_gene_list(path):
    with open(path) as handle:
        return {
            versionless(line)
            for line in handle
            if line.strip()
        }


def main():
    RESULTS.mkdir(parents=True, exist_ok=True)

    groups = {
        name: read_gene_list(path)
        for name, path in GROUP_FILES.items()
    }

    matrix_genes = set()

    with open(MATRIX) as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)

        for row in reader:
            if row:
                matrix_genes.add(versionless(row[0]))

    print("========== INPUT AUDIT ==========")
    print(f"Normalized matrix samples: {len(header) - 1}")
    print(f"Normalized matrix genes: {len(matrix_genes)}")

    for name, genes in groups.items():
        matched = genes & matrix_genes
        unmatched = genes - matrix_genes

        print(f"\n{name}")
        print(f"  Unique promoter-list genes: {len(genes)}")
        print(f"  Matched to RNA matrix:      {len(matched)}")
        print(f"  Not in RNA matrix:          {len(unmatched)}")

    print("\n========== GROUP OVERLAPS ==========")

    names = list(groups)

    for i in range(len(names)):
        for j in range(i + 1, len(names)):
            overlap = groups[names[i]] & groups[names[j]]
            print(f"{names[i]} vs {names[j]}: {len(overlap)}")

    # Build a gene-level classification.
    # If a gene appears in more than one list, flag it rather
    # than silently assigning an arbitrary group.
    membership = {}

    for group, genes in groups.items():
        for gene in genes:
            membership.setdefault(gene, []).append(group)

    output = RESULTS / "promoter_group_matrix_overlap.tsv"

    with open(output, "w", newline="") as handle:
        writer = csv.writer(handle, delimiter="\t")
        writer.writerow([
            "Geneid_versionless",
            "Promoter_group",
            "In_RNA_stability_matrix"
        ])

        for gene in sorted(membership):
            labels = membership[gene]

            if len(labels) == 1:
                group = labels[0]
            else:
                group = "CONFLICT:" + ";".join(sorted(labels))

            writer.writerow([
                gene,
                group,
                "Yes" if gene in matrix_genes else "No"
            ])

    print(f"\nAudit table written to:\n{output}")


if __name__ == "__main__":
    main()
