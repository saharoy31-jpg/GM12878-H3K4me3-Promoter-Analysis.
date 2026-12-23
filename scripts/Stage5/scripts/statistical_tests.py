import csv
import math
from scipy.stats import mannwhitneyu, spearmanr

input_file = "results/final_analysis/final_candidate_dataset.tsv"

expressed_dnase = []
zero_dnase = []

all_dnase = []
all_tpm = []

with open(input_file, newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:
        dnase = float(row["Mean_DNase_Signal"])
        tpm = float(row["Mean_TPM"])

        if not math.isfinite(dnase) or not math.isfinite(tpm):
            continue

        all_dnase.append(dnase)
        all_tpm.append(tpm)

        if tpm > 0:
            expressed_dnase.append(dnase)
        else:
            zero_dnase.append(dnase)

u_stat, p_value = mannwhitneyu(
    expressed_dnase,
    zero_dnase,
    alternative="two-sided"
)

rho, correlation_p = spearmanr(all_dnase, all_tpm)

effect = (
    sum(expressed_dnase) / len(expressed_dnase)
    - sum(zero_dnase) / len(zero_dnase)
)

with open("results/final_analysis/statistical_test_results.txt", "w") as f:
    f.write("MANN-WHITNEY U TEST\n")
    f.write(f"U statistic: {u_stat:.6f}\n")
    f.write(f"P-value: {p_value:.10g}\n\n")

    f.write("SPEARMAN CORRELATION\n")
    f.write(f"Correlation coefficient: {rho:.6f}\n")
    f.write(f"P-value: {correlation_p:.10g}\n\n")

    f.write("MEAN DNASE SIGNAL DIFFERENCE\n")
    f.write(f"Difference: {effect:.6f}\n")

print("Statistical tests completed.")
