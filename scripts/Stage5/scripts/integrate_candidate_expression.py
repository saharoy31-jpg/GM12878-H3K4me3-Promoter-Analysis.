import csv

base = "/home/group7/GM12878_Stage5"
rna = "/home/group7/H3K4me3_Project/RNA-Seq/processed_data"

candidate_file = f"{base}/results/dnase_signal/candidate_gene_ids.txt"

rep1_file = f"{rna}/ENCFF906LSJ.tsv"
rep2_file = f"{rna}/ENCFF783VBA.tsv"

output_file = f"{base}/results/rna_integration/final_candidate_expression.tsv"

def load_expression(filename):
    expression = {}

    with open(filename) as f:
        reader = csv.reader(f, delimiter="\t")
        next(reader)

        for row in reader:
            gene_id = row[0].split(".")[0]

            if gene_id.startswith("ENSG"):
                expression[gene_id] = float(row[5])

    return expression

with open(candidate_file) as f:
    candidates = sorted({line.strip() for line in f if line.strip()})

rep1 = load_expression(rep1_file)
rep2 = load_expression(rep2_file)

with open(output_file, "w", newline="") as f:
    writer = csv.writer(f, delimiter="\t")

    writer.writerow([
        "gene_id",
        "TPM_rep1",
        "TPM_rep2",
        "mean_TPM",
        "expression_category",
        "mapping_status"
    ])

    for gene in candidates:
        tpm1 = rep1.get(gene)
        tpm2 = rep2.get(gene)

        if tpm1 is None or tpm2 is None:
            writer.writerow([
                gene,
                "NA" if tpm1 is None else tpm1,
                "NA" if tpm2 is None else tpm2,
                "NA",
                "Unresolved",
                "Missing_in_one_or_both_replicates"
            ])
            continue

        mean_tpm = (tpm1 + tpm2) / 2

        if mean_tpm == 0:
            category = "Zero"
        elif mean_tpm < 1:
            category = "Low"
        elif mean_tpm < 10:
            category = "Moderate"
        else:
            category = "High"

        writer.writerow([
            gene,
            tpm1,
            tpm2,
            round(mean_tpm, 4),
            category,
            "Matched"
        ])

print("Total candidates:", len(candidates))
print("Replicate 1 genes:", len(rep1))
print("Replicate 2 genes:", len(rep2))
print("Output:", output_file)
