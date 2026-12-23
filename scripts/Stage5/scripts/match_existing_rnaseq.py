import csv

candidate_file = "results/dnase_signal/candidate_gene_ids.txt"
expression_file = "data/combined_expression_data.tsv"
output_file = "results/rna_integration/candidates_using_existing_rnaseq.tsv"

expression = {}

with open(expression_file) as f:
    reader = csv.DictReader(f, delimiter="\t")
    for row in reader:
        gene = row["Gene_ID"].split(".")[0]
        expression[gene] = row

matched = 0
unmatched = 0

with open(candidate_file) as f, open(output_file, "w", newline="") as out:
    writer = csv.writer(out, delimiter="\t")

    writer.writerow([
        "Gene_ID", "Rep1_TPM", "Rep2_TPM",
        "Mean_TPM", "Group", "Status"
    ])

    for line in f:
        gene = line.strip().split(".")[0]

        if gene in expression:
            row = expression[gene]
            status = "Expressed" if float(row["Mean_TPM"]) > 0 else "Zero_expression"
            matched += 1

            writer.writerow([
                gene,
                row["Rep1_TPM"],
                row["Rep2_TPM"],
                row["Mean_TPM"],
                row["Group"],
                status
            ])
        else:
            unmatched += 1
            writer.writerow([gene, "NA", "NA", "NA", "NA", "Unmatched"])

print("Total candidates:", matched + unmatched)
print("Matched:", matched)
print("Unmatched:", unmatched)
print("Output:", output_file)
