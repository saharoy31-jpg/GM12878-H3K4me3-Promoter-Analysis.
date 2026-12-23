import csv
import os

base = os.path.expanduser("~/GM12878_Stage5")

expression_file = f"{base}/results/rna_integration/candidate_expression_corrected.tsv"
coordinate_file = f"{base}/results/rna_integration/unresolved_promoter_coordinates.bed"
candidate_file = f"{base}/results/dnase_signal/DNase_accessible_H3K4me3_peak_negative_candidates.bed"

output_dir = f"{base}/results/final_analysis"
os.makedirs(output_dir, exist_ok=True)

expression = {}

with open(expression_file) as f:
    for row in csv.DictReader(f, delimiter="\t"):
        expression[row["gene_id"]] = row

coordinates = {}

with open(coordinate_file) as f:
    for line in f:
        fields = line.strip().split("\t")
        if len(fields) >= 5:
            coordinates[fields[0]] = fields[1:]

final_records = []

with open(candidate_file) as f:
    for line in f:
        fields = line.strip().split("\t")

        if len(fields) < 4:
            continue

        gene_id = fields[3].split("|")[-1].split(".")[0]

        if gene_id not in expression:
            continue

        row = expression[gene_id]

        final_records.append([
            gene_id,
            fields[0],
            fields[1],
            fields[2],
            row["TPM_rep1"],
            row["TPM_rep2"],
            row["mean_TPM"],
            row["expression_status"]
        ])

output = f"{output_dir}/final_accessible_H3K4me3_negative_expression.tsv"

with open(output, "w", newline="") as f:
    writer = csv.writer(f, delimiter="\t")
    writer.writerow([
        "gene_id", "chromosome", "start", "end",
        "TPM_rep1", "TPM_rep2", "mean_TPM",
        "expression_status"
    ])
    writer.writerows(final_records)

print("Final records:", len(final_records))
print("Output:", output)
