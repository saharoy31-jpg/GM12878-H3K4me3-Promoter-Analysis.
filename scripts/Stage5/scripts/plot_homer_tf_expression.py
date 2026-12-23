import csv
import os
import matplotlib.pyplot as plt

source = "data/combined_expression_data.tsv"
output = "results/TF_expression/HOMER_candidate_TF_expression.tsv"
plot = "plots/TF_expression/HOMER_candidate_TF_expression.png"

# HOMER-associated candidate TFs and their Ensembl gene IDs
candidates = [
    ("CTCF", "CTCF", "ENSG00000102974"),
    ("BORIS/CTCFL", "CTCFL", "ENSG00000124092"),
    ("REST", "REST", "ENSG00000084093"),
    ("Snail1", "SNAI1", "ENSG00000124216"),
    ("Slug", "SNAI2", "ENSG00000019549"),
    ("NeuroD1", "NEUROD1", "ENSG00000162992"),
    ("E2A/TCF3", "TCF3", "ENSG00000071564"),
    ("Jun/AP-1", "JUN", "ENSG00000177606"),
    ("Fosl2", "FOSL2", "ENSG00000075426"),
    ("Bcl11a", "BCL11A", "ENSG00000119866"),
    ("Ascl1", "ASCL1", "ENSG00000139352"),
    ("NPAS2", "NPAS2", "ENSG00000170485"),
    ("BHLHA15", "BHLHA15", "ENSG00000180535"),
]

# Read expression data by Ensembl gene ID
expression = {}

with open(source, newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:
        gene_id = row["Gene_ID"].split(".")[0]

        expression[gene_id] = {
            "Rep1_TPM": row["Rep1_TPM"],
            "Rep2_TPM": row["Rep2_TPM"],
            "Mean_TPM": row["Mean_TPM"],
            "Group": row["Group"]
        }

rows = []

for motif, symbol, gene_id in candidates:
    if gene_id in expression:
        values = expression[gene_id]
        mean = float(values["Mean_TPM"])

        status = "Detected" if mean > 0 else "Zero TPM"

        rows.append({
            "HOMER_motif_candidate": motif,
            "TF_symbol": symbol,
            "Ensembl_gene_ID": gene_id,
            "Rep1_TPM": values["Rep1_TPM"],
            "Rep2_TPM": values["Rep2_TPM"],
            "Mean_TPM": mean,
            "Expression_status": status,
            "Source_Group": values["Group"]
        })
    else:
        rows.append({
            "HOMER_motif_candidate": motif,
            "TF_symbol": symbol,
            "Ensembl_gene_ID": gene_id,
            "Rep1_TPM": "",
            "Rep2_TPM": "",
            "Mean_TPM": "",
            "Expression_status": "Gene not found",
            "Source_Group": ""
        })

os.makedirs(os.path.dirname(output), exist_ok=True)
os.makedirs(os.path.dirname(plot), exist_ok=True)

columns = [
    "HOMER_motif_candidate", "TF_symbol", "Ensembl_gene_ID",
    "Rep1_TPM", "Rep2_TPM", "Mean_TPM",
    "Expression_status", "Source_Group"
]

with open(output, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=columns, delimiter="\t")
    writer.writeheader()
    writer.writerows(rows)

# Plot candidates with numeric expression
valid = [r for r in rows if isinstance(r["Mean_TPM"], float)]
valid.sort(key=lambda r: r["Mean_TPM"], reverse=True)

labels = [r["TF_symbol"] for r in valid]
values = [r["Mean_TPM"] for r in valid]

plt.figure(figsize=(11, 6))
plt.bar(labels, values)
plt.ylabel("Mean TPM (two RNA-seq replicates)")
plt.xlabel("HOMER-associated candidate TF")
plt.title("Candidate TF expression in GM12878")
plt.xticks(rotation=45, ha="right")
plt.tight_layout()
plt.savefig(plot, dpi=300)
plt.close()

print("Expression table:", output)
print("Expression plot:", plot)
print("Candidates processed:", len(rows))
print("Candidates with expression records:", len(valid))
print("Candidates with mean TPM > 0:",
      sum(r["Mean_TPM"] > 0 for r in valid))
print("Candidates with mean TPM = 0:",
      sum(r["Mean_TPM"] == 0 for r in valid))
print("Completed.")
