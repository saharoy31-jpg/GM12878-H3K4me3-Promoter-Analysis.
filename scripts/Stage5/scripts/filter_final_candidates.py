import csv
import os

candidate_file = "results/dnase_signal/candidate_gene_ids.txt"
integrated_file = "results/final_analysis/integrated_dnase_rna.tsv"
output_file = "results/final_analysis/final_candidate_dataset.tsv"

os.makedirs("results/final_analysis", exist_ok=True)

with open(candidate_file) as f:
    candidates = {
        line.strip().split(".")[0]
        for line in f
        if line.strip()
    }

filtered = []

with open(integrated_file, newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:
        gene_id = row["Gene_ID"].split(".")[0]

        if gene_id in candidates:
            filtered.append(row)

with open(output_file, "w", newline="") as f:
    writer = csv.DictWriter(
        f,
        fieldnames=[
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
        ],
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(filtered)

print("Total H3K4me3-negative accessible candidates:", len(candidates))
print("Candidates with RNA-seq and DNase data:", len(filtered))
print("Candidates without matched RNA-seq:", len(candidates) - len(filtered))
print("Output:", output_file)
