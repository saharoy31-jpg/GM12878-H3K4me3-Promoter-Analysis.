import pandas as pd
from pathlib import Path

base = Path.home() / "GM12878_Stage5"
rna_dir = Path.home() / "H3K4me3_Project/RNA-Seq/processed_data"
out_dir = base / "results/H3K4me3_corrected"
out_dir.mkdir(parents=True, exist_ok=True)

candidates = pd.read_csv(
    out_dir / "candidate_gene_ids.txt",
    header=None,
    names=["Gene_ID"]
)

candidates["Gene_ID"] = candidates["Gene_ID"].astype(str).str.split(".").str[0]

def load_rnaseq(filename, column_name):
    df = pd.read_csv(rna_dir / filename, sep="\t", dtype=str)

    df = df[df["gene_id"].str.startswith("ENSG", na=False)].copy()

    df["Gene_ID"] = df["gene_id"].str.split(".").str[0]
    df[column_name] = pd.to_numeric(df["TPM"], errors="coerce")

    df = df[["Gene_ID", column_name]]

    if df["Gene_ID"].duplicated().any():
        raise ValueError(f"Duplicate gene IDs found in {filename}")

    return df

rep1 = load_rnaseq("ENCFF906LSJ.tsv", "Rep1_TPM")
rep2 = load_rnaseq("ENCFF783VBA.tsv", "Rep2_TPM")

result = candidates.merge(rep1, on="Gene_ID", how="left")
result = result.merge(rep2, on="Gene_ID", how="left")

result["Mean_TPM"] = result[["Rep1_TPM", "Rep2_TPM"]].mean(axis=1)

result["Expression_Status"] = "Not quantified"

both_present = result[["Rep1_TPM", "Rep2_TPM"]].notna().all(axis=1)

result.loc[both_present, "Expression_Status"] = "Zero expression"
result.loc[
    both_present & (result["Mean_TPM"] > 0),
    "Expression_Status"
] = "Expressed"

result.to_csv(
    out_dir / "corrected_candidate_RNA_expression.tsv",
    sep="\t",
    index=False
)

print("RNA-seq integration completed")
print("\nExpression classification:")
print(result["Expression_Status"].value_counts())

print("\nReplicate matching:")
print("Total candidates:", len(result))
print("Matched in both replicates:", both_present.sum())
print("Not quantified in at least one replicate:", (~both_present).sum())

print("\nOutput:")
print(out_dir / "corrected_candidate_RNA_expression.tsv")
