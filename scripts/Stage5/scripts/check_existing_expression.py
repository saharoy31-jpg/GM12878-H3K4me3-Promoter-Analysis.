import csv

candidate_file = "results/dnase_signal/candidate_gene_ids.txt"
expression_file = "data/combined_expression_data.tsv"

with open(candidate_file) as f:
    candidates = {
        line.strip().split(".")[0]
        for line in f
        if line.strip()
    }

expression = {}

with open(expression_file, newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:
        gene_id = row["Gene_ID"].split(".")[0]
        expression[gene_id] = row

matched = candidates.intersection(expression)
unmatched = candidates.difference(expression)

print("Total candidates:", len(candidates))
print("Matched candidates:", len(matched))
print("Unmatched candidates:", len(unmatched))

output = "results/rna_integration/existing_expression_match.tsv"

with open(output, "w", newline="") as f:
    writer = csv.writer(f, delimiter="\t")

    writer.writerow([
        "Gene_ID",
        "Rep1_TPM",
        "Rep2_TPM",
        "Mean_TPM",
        "Group"
    ])

    for gene_id in sorted(matched):
        row = expression[gene_id]

        writer.writerow([
            gene_id,
            row["Rep1_TPM"],
            row["Rep2_TPM"],
            row["Mean_TPM"],
            row["Group"]
        ])

print("Output saved:", output)
