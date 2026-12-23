import csv

signal_file = "results/dnase_signal/promoter_dnase_signal.csv"
accessible_file = "results/dnase_overlap/negative_only_DNase_accessible_promoters.bed"
output_file = "results/dnase_signal/negative_only_accessible_candidates.csv"

accessible_ids = set()

with open(accessible_file) as f:
    for line in f:
        fields = line.strip().split("\t")
        accessible_ids.add(fields[3])

candidates = []

with open(signal_file) as f:
    reader = csv.DictReader(f)

    for row in reader:
        if row["group"] != "negative_only":
            continue

        if row["transcript_gene_id"] not in accessible_ids:
            continue

        if row["mean_dnase_signal"] == "":
            continue

        candidates.append(row)

candidates.sort(
    key=lambda x: float(x["mean_dnase_signal"]),
    reverse=True
)

columns = [
    "group", "chrom", "start", "end",
    "transcript_gene_id", "strand",
    "mean_dnase_signal", "covered_bases",
    "promoter_length", "coverage_fraction"
]

with open(output_file, "w", newline="") as f:
    writer = csv.DictWriter(f, fieldnames=columns)
    writer.writeheader()
    writer.writerows(candidates)

print("DNase-accessible negative-only promoters:", len(accessible_ids))
print("Candidates with valid signal:", len(candidates))
print("\nTop 10 candidates:")

for row in candidates[:10]:
    print(
        row["chrom"],
        row["start"],
        row["end"],
        row["transcript_gene_id"],
        row["mean_dnase_signal"],
        row["covered_bases"]
    )

print("\nSaved:", output_file)
