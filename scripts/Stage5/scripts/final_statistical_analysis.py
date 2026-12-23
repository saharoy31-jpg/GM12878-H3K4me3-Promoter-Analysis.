import csv
import math
import statistics
from collections import defaultdict

input_file = "results/final_analysis/final_candidate_dataset.tsv"
output_file = "results/final_analysis/candidate_statistics.txt"

groups = defaultdict(list)
all_data = []

with open(input_file, newline="") as f:
    reader = csv.DictReader(f, delimiter="\t")

    for row in reader:
        dnase = float(row["Mean_DNase_Signal"])
        coverage = float(row["Coverage_Fraction"])
        tpm = float(row["Mean_TPM"])

        if not all(math.isfinite(x) for x in [dnase, coverage, tpm]):
            continue

        status = "Expressed" if tpm > 0 else "Zero_expression"

        record = {
            "dnase": dnase,
            "coverage": coverage,
            "tpm": tpm,
            "status": status
        }

        groups[status].append(record)
        all_data.append(record)


def summarize(records):
    dnase = [x["dnase"] for x in records]
    tpm = [x["tpm"] for x in records]
    coverage = [x["coverage"] for x in records]

    return {
        "count": len(records),
        "mean_dnase": statistics.mean(dnase),
        "median_dnase": statistics.median(dnase),
        "mean_tpm": statistics.mean(tpm),
        "median_tpm": statistics.median(tpm),
        "mean_coverage": statistics.mean(coverage)
    }


with open(output_file, "w") as f:
    f.write("CANDIDATE EXPRESSION ANALYSIS\n\n")

    f.write(f"Total matched candidates: {len(all_data)}\n\n")

    for name, records in groups.items():
        result = summarize(records)

        f.write(f"{name}\n")
        for key, value in result.items():
            f.write(f"{key}: {value:.6f}\n")
        f.write("\n")

    expressed = len(groups["Expressed"])
    zero = len(groups["Zero_expression"])

    f.write("EXPRESSION DISTRIBUTION\n")
    f.write(f"Expressed: {expressed} ({expressed / len(all_data) * 100:.2f}%)\n")
    f.write(f"Zero expression: {zero} ({zero / len(all_data) * 100:.2f}%)\n")

print("Statistical analysis completed.")
print("Results saved:", output_file)
