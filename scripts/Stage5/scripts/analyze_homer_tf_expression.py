import csv
import gzip
import re
import os

# --------------------------------------------------
# INPUT FILES
# --------------------------------------------------

TPM_FILE = (
    "results/rna_integration/"
    "final_candidate_expression.tsv"
)

GTF_FILE = "data/annotation/gencode.v44.annotation.gtf.gz"

# --------------------------------------------------
# HOMER-ASSOCIATED CANDIDATE TFs
# --------------------------------------------------

candidate_tfs = {
    "CTCF": "CTCF",
    "BORIS_CTCFL": "CTCFL",
    "REST": "REST",
    "Snail1": "SNAI1",
    "Slug": "SNAI2",
    "NeuroD1": "NEUROD1",
    "E2A_TCF3": "TCF3",
    "Jun_AP1": "JUN",
    "Fosl2": "FOSL2",
    "Bcl11a": "BCL11A",
    "Ascl1": "ASCL1",
    "NPAS2": "NPAS2",
    "BHLHA15": "BHLHA15",
}

# --------------------------------------------------
# STEP 1: READ GENCODE GENE ANNOTATION
# --------------------------------------------------

gene_id_to_symbol = {}

print("Reading GENCODE annotation...")

with gzip.open(GTF_FILE, "rt") as gtf:

    for line in gtf:

        if line.startswith("#"):
            continue

        fields = line.rstrip("\n").split("\t")

        if len(fields) < 9:
            continue

        if fields[2] != "gene":
            continue

        attributes = fields[8]

        gene_id_match = re.search(
            r'gene_id "([^"]+)"', attributes
        )

        gene_name_match = re.search(
            r'gene_name "([^"]+)"', attributes
        )

        if gene_id_match and gene_name_match:

            gene_id = gene_id_match.group(1)
            gene_symbol = gene_name_match.group(1)

            # Remove Ensembl version suffix
            gene_id = gene_id.split(".")[0]

            gene_id_to_symbol[gene_id] = gene_symbol

print("Genes mapped:", len(gene_id_to_symbol))

# --------------------------------------------------
# STEP 2: READ TPM EXPRESSION TABLE
# --------------------------------------------------

expression = {}

print("Reading TPM expression table...")

with open(TPM_FILE, "r", newline="") as file:

    reader = csv.DictReader(file, delimiter="\t")

    for row in reader:

        gene_id = row["gene_id"].strip()
        gene_id = gene_id.split(".")[0]

        try:
            tpm1 = float(row["TPM_rep1"])
        except:
            tpm1 = None

        try:
            tpm2 = float(row["TPM_rep2"])
        except:
            tpm2 = None

        try:
            mean_tpm = float(row["mean_TPM"])
        except:
            mean_tpm = None

        expression[gene_id] = {
            "TPM_rep1": tpm1,
            "TPM_rep2": tpm2,
            "mean_TPM": mean_tpm
        }

print("Genes in TPM table:", len(expression))

# --------------------------------------------------
# STEP 3: MATCH TF SYMBOLS TO EXPRESSION
# --------------------------------------------------

output_rows = []

for motif_name, symbol in candidate_tfs.items():

    matching_gene_ids = [
        gene_id
        for gene_id, gene_symbol
        in gene_id_to_symbol.items()
        if gene_symbol == symbol
    ]

    if not matching_gene_ids:

        output_rows.append({
            "HOMER_motif_candidate": motif_name,
            "TF_symbol": symbol,
            "Ensembl_gene_id": "Not found in GENCODE",
            "TPM_rep1": "",
            "TPM_rep2": "",
            "mean_TPM": "",
            "expression_status": "Gene mapping not found"
        })

        continue

    for gene_id in matching_gene_ids:

        if gene_id not in expression:

            output_rows.append({
                "HOMER_motif_candidate": motif_name,
                "TF_symbol": symbol,
                "Ensembl_gene_id": gene_id,
                "TPM_rep1": "",
                "TPM_rep2": "",
                "mean_TPM": "",
                "expression_status": "Not quantified in TPM table"
            })

            continue

        values = expression[gene_id]

        mean_tpm = values["mean_TPM"]

        if mean_tpm is None:
            status = "Not quantified"
        elif mean_tpm == 0:
            status = "Zero expression"
        else:
            status = "Detected expression"

        output_rows.append({
            "HOMER_motif_candidate": motif_name,
            "TF_symbol": symbol,
            "Ensembl_gene_id": gene_id,
            "TPM_rep1": values["TPM_rep1"],
            "TPM_rep2": values["TPM_rep2"],
            "mean_TPM": mean_tpm,
            "expression_status": status
        })

# --------------------------------------------------
# STEP 4: SAVE RESULT TABLE
# --------------------------------------------------

output_file = (
    "results/TF_expression/"
    "HOMER_candidate_TF_expression.tsv"
)

with open(output_file, "w", newline="") as file:

    columns = [
        "HOMER_motif_candidate",
        "TF_symbol",
        "Ensembl_gene_id",
        "TPM_rep1",
        "TPM_rep2",
        "mean_TPM",
        "expression_status"
    ]

    writer = csv.DictWriter(
        file,
        fieldnames=columns,
        delimiter="\t"
    )

    writer.writeheader()
    writer.writerows(output_rows)

print("Expression table saved:", output_file)

# --------------------------------------------------
# STEP 5: CREATE BARPLOT
# --------------------------------------------------

try:

    import matplotlib.pyplot as plt

    plot_rows = [
        row for row in output_rows
        if isinstance(row["mean_TPM"], float)
    ]

    plot_rows.sort(
        key=lambda row: row["mean_TPM"],
        reverse=True
    )

    if plot_rows:

        labels = [
            row["TF_symbol"]
            for row in plot_rows
        ]

        values = [
            row["mean_TPM"]
            for row in plot_rows
        ]

        plt.figure(figsize=(11, 6))

        plt.bar(labels, values)

        plt.ylabel("Mean TPM")
        plt.xlabel("Candidate transcription factor")
        plt.title(
            "Expression of HOMER-associated TF candidates "
            "in GM12878"
        )

        plt.xticks(rotation=45, ha="right")
        plt.tight_layout()

        plot_file = (
            "plots/TF_expression/"
            "HOMER_candidate_TF_expression.png"
        )

        plt.savefig(plot_file, dpi=300)
        plt.close()

        print("Plot saved:", plot_file)

    else:
        print("No quantified TF candidates available for plotting.")

except ImportError:

    print(
        "Matplotlib is not installed. "
        "Expression table was still generated."
    )

print("TF expression analysis completed.")
