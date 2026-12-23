import csv
from scipy.stats import mannwhitneyu

input_file = "results/final_analysis/final_candidate_dataset.tsv"

data = []

with open(input_file, newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:
        data.append({
            "dnase": float(row["Mean_DNase_Signal"]),
            "coverage": float(row["Coverage_Fraction"]),
            "tpm": float(row["Mean_TPM"])
        })

thresholds = [0.70, 0.80, 0.90]

print("COVERAGE-DEPENDENT EFFECT SIZE ANALYSIS")

for threshold in thresholds:
    subset = [x for x in data if x["coverage"] >= threshold]

    expressed = [x["dnase"] for x in subset if x["tpm"] > 0]
    zero = [x["dnase"] for x in subset if x["tpm"] == 0]

    u, p = mannwhitneyu(expressed, zero)

    delta = (2 * u) / (len(expressed) * len(zero)) - 1

    if abs(delta) < 0.147:
        magnitude = "Negligible"
    elif abs(delta) < 0.33:
        magnitude = "Small"
    elif abs(delta) < 0.474:
        magnitude = "Medium"
    else:
        magnitude = "Large"

    print(f"\nCoverage threshold: {threshold:.0%}")
    print(f"Expressed: {len(expressed)}")
    print(f"Zero expression: {len(zero)}")
    print(f"Cliff's delta: {delta:.5f}")
    print(f"Mann-Whitney p-value: {p:.8g}")
    print(f"Effect magnitude: {magnitude}")
