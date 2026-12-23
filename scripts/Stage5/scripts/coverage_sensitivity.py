import csv
import statistics
from scipy.stats import mannwhitneyu, spearmanr

input_file = "results/final_analysis/final_candidate_dataset.tsv"
thresholds = [0.70, 0.80, 0.90]

data = []

with open(input_file, newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:
        data.append({
            "dnase": float(row["Mean_DNase_Signal"]),
            "coverage": float(row["Coverage_Fraction"]),
            "tpm": float(row["Mean_TPM"])
        })

output_file = "results/final_analysis/coverage_sensitivity_results.tsv"

with open(output_file, "w") as f:
    f.write(
        "Threshold\tTotal\tExpressed\tZero_expression\t"
        "Mean_DNase_Expressed\tMean_DNase_Zero\t"
        "MW_Pvalue\tSpearman_Rho\tSpearman_Pvalue\n"
    )

    for threshold in thresholds:
        subset = [x for x in data if x["coverage"] >= threshold]

        expressed = [x for x in subset if x["tpm"] > 0]
        zero = [x for x in subset if x["tpm"] == 0]

        dnase_expressed = [x["dnase"] for x in expressed]
        dnase_zero = [x["dnase"] for x in zero]

        u, mw_p = mannwhitneyu(
            dnase_expressed,
            dnase_zero,
            alternative="two-sided"
        )

        rho, corr_p = spearmanr(
            [x["dnase"] for x in subset],
            [x["tpm"] for x in subset]
        )

        f.write(
            f"{threshold}\t{len(subset)}\t"
            f"{len(expressed)}\t{len(zero)}\t"
            f"{statistics.mean(dnase_expressed):.6f}\t"
            f"{statistics.mean(dnase_zero):.6f}\t"
            f"{mw_p:.8g}\t{rho:.6f}\t{corr_p:.8g}\n"
        )

print("Coverage sensitivity analysis completed.")
print("Output:", output_file)
