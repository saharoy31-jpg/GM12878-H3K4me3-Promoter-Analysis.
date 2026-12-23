import csv
import os

base = os.path.expanduser("~/GM12878_Stage5")

candidate_file = f"{base}/results/dnase_signal/candidate_gene_ids.txt"

rna_dir = os.path.expanduser("~/H3K4me3_Project/RNA-Seq/processed_data")

rep1_file = f"{rna_dir}/ENCFF906LSJ.tsv"
rep2_file = f"{rna_dir}/ENCFF783VBA.tsv"

output_file = f"{base}/results/rna_integration/candidate_expression_corrected.tsv"

def load_expression(filename):
    expression = {}

    with open(filename) as f:
        reader = csv.reader(f, delimiter="\t")
        next(reader)

        for row in reader:
            if row[0].startswith("ENSG"):
                gene_id = row[0].split(".")[0]
                expression[gene_id] = float(row[5])

    return expression

rep1 = load_expression(rep1_file)
rep2 = load_expression(rep2_file)

with open(candidate_file) as f:
    candidates = [line.strip() for line in f if line.strip()]

with open(output_file, "w", newline="") as f:
    writer = csv.writer(f, delimiter="\t")

    writer.writerow([
        "gene_id", "TPM_rep1", "TPM_rep2",
        "mean_TPM", "expression_status"
    ])

    for gene in candidates:
        a = rep1.get(gene)
        b = rep2.get(gene)

        if a is None or b is None:
            status = "Not_quantified"
            mean = "NA"
        else:
            mean = (a + b) / 2
            status = "Zero_expression" if mean == 0 else "Expressed"

        writer.writerow([
            gene,
            a if a is not None else "NA",
            b if b is not None else "NA",
            mean,
            status
        ])

print("Output:", output_file)
print("Candidates:", len(candidates))
print("Matched in both:", sum(1 for g in candidates if g in rep1 and g in rep2))
