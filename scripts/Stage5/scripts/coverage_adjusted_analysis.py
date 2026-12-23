import csv
import math
import statistics
from scipy.stats import mannwhitneyu, spearmanr

input_file = "results/final_analysis/final_candidate_dataset.tsv"
output_file = "results/final_analysis/coverage_adjusted_results.txt"

data = []

with open(input_file, newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:
        dnase = float(row["Mean_DNase_Signal"])
        coverage = float(row["Coverage_Fraction"])
        tpm = float(row["Mean_TPM"])

        if not all(math.isfinite(x) for x in [dnase, coverage, tpm]):
            continue

        data.append({
            "dnase": dnase,
            "coverage": coverage,
            "tpm": tpm,
            "status": "Expressed" if tpm > 0 else "Zero_expression"
        })

threshold = 0.80

filtered = [x for x in data if x["coverage"] >= threshold]

expressed = [x["dnase"] for x in filtered if x["status"] == "Expressed"]
zero = [x["dnase"] for x in filtered if x["status"] == "Zero_expression"]

all_dnase = [x["dnase"] for x in filtered]
all_log_tpm = [math.log2(x["tpm"] + 1) for x in filtered]

u_stat, p_value = mannwhitneyu(
    expressed,
    zero,
    alternative="two-sided"
)

rho, correlation_p = spearmanr(all_dnase, all_log_tpm)

with open(output_file, "w") as f:
    f.write("COVERAGE-ADJUSTED ANALYSIS\n\n")

    f.write(f"Coverage threshold: {threshold}\n")
    f.write(f"Total retained candidates: {len(filtered)}\n")
    f.write(f"Expressed candidates: {len(expressed)}\n")
    f.write(f"Zero-expression candidates: {len(zero)}\n\n")

    f.write("DNASE SIGNAL COMPARISON\n")
    f.write(f"Expressed mean: {statistics.mean(expressed):.6f}\n")
    f.write(f"Zero-expression mean: {statistics.mean(zero):.6f}\n")
    f.write(f"Mean difference: {statistics.mean(expressed) - statistics.mean(zero):.6f}\n")
    f.write(f"Mann-Whitney U: {u_stat:.6f}\n")
    f.write(f"P-value: {p_value:.10g}\n\n")

    f.write("SPEARMAN CORRELATION\n")
    f.write(f"Correlation coefficient: {rho:.6f}\n")
    f.write(f"P-value: {correlation_p:.10g}\n")

print("Coverage-adjusted analysis completed.")
print("Results saved:", output_file)
