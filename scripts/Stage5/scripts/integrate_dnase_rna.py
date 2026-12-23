import csv
import os

dnase_file = "results/dnase_signal/promoter_dnase_signal.csv"
expression_file = "results/rna_integration/existing_expression_match.tsv"
output_file = "results/final_analysis/integrated_dnase_rna.tsv"

os.makedirs("results/final_analysis", exist_ok=True)

expression = {}

with open(expression_file, newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:
        gene_id = row["Gene_ID"].split(".")[0]
        expression[gene_id] = row

merged = []
matched_dnase = set()

with open(dnase_file, newline="") as f:
    reader = csv.DictReader(f)

    for row in reader:
        if row["group"] != "negative_only":
            continue

        identifiers = row["transcript_gene_id"].split("|")
        gene_id = identifiers[-1].split(".")[0]

        if gene_id not in expression:
            continue

        exp = expression[gene_id]
        matched_dnase.add(gene_id)

        merged.append([
            gene_id,
            row["chrom"],
            row["start"],
            row["end"],
            row["mean_dnase_signal"],
            row["coverage_fraction"],
            exp["Rep1_TPM"],
            exp["Rep2_TPM"],
            exp["Mean_TPM"],
            exp["Group"]
        ])

with open(output_file, "w", newline="") as f:
    writer = csv.writer(f, delimiter="\t")

    writer.writerow([
        "Gene_ID",
        "Chromosome",
        "Start",
        "End",
        "Mean_DNase_Signal",
        "Coverage_Fraction",
        "TPM_Rep1",
        "TPM_Rep2",
        "Mean_TPM",
        "Expression_Group"
    ])

    writer.writerows(merged)

print("RNA-seq matched genes:", len(expression))
print("Integrated genes:", len(matched_dnase))
print("Output:", output_file)
