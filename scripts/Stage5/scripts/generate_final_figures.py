import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import numpy as np
import os

input_file = "results/final_analysis/final_candidate_dataset.tsv"
output_dir = "results/final_analysis/figures"

os.makedirs(output_dir, exist_ok=True)

df = pd.read_csv(input_file, sep="\t")

df["Expression_Status"] = np.where(
    df["Mean_TPM"] > 0,
    "Expressed",
    "Zero expression"
)

df["Log2_TPM"] = np.log2(df["Mean_TPM"] + 1)

sns.set_theme(style="whitegrid")

plt.figure(figsize=(8, 6))
sns.boxplot(data=df, x="Expression_Status",
            y="Mean_DNase_Signal")
plt.title("DNase Signal by Expression Status")
plt.xlabel("Expression Status")
plt.ylabel("Mean DNase Signal")
plt.tight_layout()
plt.savefig(f"{output_dir}/figure1_dnase_boxplot.png", dpi=300)
plt.close()

plt.figure(figsize=(8, 6))
sns.violinplot(data=df, x="Expression_Status",
               y="Mean_DNase_Signal", inner="quartile")
plt.title("Distribution of DNase Signal")
plt.xlabel("Expression Status")
plt.ylabel("Mean DNase Signal")
plt.tight_layout()
plt.savefig(f"{output_dir}/figure2_dnase_violin.png", dpi=300)
plt.close()

plt.figure(figsize=(8, 6))
sns.scatterplot(data=df, x="Mean_DNase_Signal",
                y="Log2_TPM", alpha=0.5)
plt.title("DNase Signal versus RNA Abundance")
plt.xlabel("Mean DNase Signal")
plt.ylabel("log2(Mean TPM + 1)")
plt.tight_layout()
plt.savefig(f"{output_dir}/figure3_dnase_rna_scatter.png", dpi=300)
plt.close()

counts = df["Expression_Status"].value_counts()

plt.figure(figsize=(7, 6))
plt.bar(counts.index, counts.values)
plt.title("Expression Classification of Candidate Promoters")
plt.xlabel("Expression Status")
plt.ylabel("Number of Promoters")
plt.tight_layout()
plt.savefig(f"{output_dir}/figure4_expression_distribution.png", dpi=300)
plt.close()

plt.figure(figsize=(8, 6))
sns.boxplot(data=df, x="Expression_Status",
            y="Coverage_Fraction")
plt.title("DNase Signal Coverage by Expression Status")
plt.xlabel("Expression Status")
plt.ylabel("Promoter Coverage Fraction")
plt.tight_layout()
plt.savefig(f"{output_dir}/figure5_coverage_comparison.png", dpi=300)
plt.close()

print("All five figures generated.")
print("Saved in:", output_dir)
