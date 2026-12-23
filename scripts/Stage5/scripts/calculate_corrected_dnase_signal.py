import pyBigWig
import pandas as pd
import numpy as np
from pathlib import Path

base = Path.home() / "GM12878_Stage5"
data_dir = base / "data"
result_dir = base / "results/H3K4me3_corrected"
output_dir = result_dir / "dnase_signal"
output_dir.mkdir(parents=True, exist_ok=True)

groups = {
    "H3K4me3_positive": result_dir / "H3K4me3_positive_promoters.bed",
    "H3K4me3_negative": result_dir / "H3K4me3_negative_promoters.bed",
    "DNase_accessible_H3K4me3_negative":
        result_dir / "DNase_accessible_H3K4me3_negative_promoters.bed"
}

bw = pyBigWig.open(str(data_dir / "GM12878_DNase_signal.bigWig"))

if bw is None:
    raise RuntimeError("Unable to open DNase BigWig file")

all_results = []

for group, bed_file in groups.items():
    if not bed_file.exists():
        raise FileNotFoundError(bed_file)

    records = []

    with open(bed_file) as bed:
        for line in bed:
            fields = line.strip().split("\t")

            chrom = fields[0]
            start = int(fields[1])
            end = int(fields[2])
            promoter_length = end - start

            values = np.array(
                bw.values(chrom, start, end),
                dtype=float
            )

            valid = values[np.isfinite(values)]

            covered_bases = len(valid)
            coverage_fraction = covered_bases / promoter_length

            records.append({
                "group": group,
                "chrom": chrom,
                "start": start,
                "end": end,
                "transcript_gene_id": fields[3],
                "strand": fields[5],
                "mean_dnase_signal": np.mean(valid) if covered_bases else np.nan,
                "median_dnase_signal": np.median(valid) if covered_bases else np.nan,
                "max_dnase_signal": np.max(valid) if covered_bases else np.nan,
                "covered_bases": covered_bases,
                "promoter_length": promoter_length,
                "coverage_fraction": coverage_fraction
            })

    df = pd.DataFrame(records)
    df.to_csv(output_dir / f"{group}_dnase_signal.tsv",
              sep="\t", index=False)

    all_results.append(df)

    print(f"\n{group}")
    print("Promoters:", len(df))
    print("Mean DNase signal:", df["mean_dnase_signal"].mean())
    print("Median DNase signal:", df["mean_dnase_signal"].median())
    print("Mean coverage:", df["coverage_fraction"].mean())
    print("Promoters without signal:", df["covered_bases"].eq(0).sum())

bw.close()

combined = pd.concat(all_results, ignore_index=True)

combined.to_csv(
    output_dir / "all_corrected_promoters_dnase_signal.tsv",
    sep="\t",
    index=False
)

summary = combined.groupby("group").agg(
    promoter_count=("group", "size"),
    mean_dnase_signal=("mean_dnase_signal", "mean"),
    median_dnase_signal=("mean_dnase_signal", "median"),
    mean_coverage_fraction=("coverage_fraction", "mean"),
    median_coverage_fraction=("coverage_fraction", "median"),
    mean_covered_bases=("covered_bases", "mean"),
    promoters_without_signal=("covered_bases",
                              lambda x: (x == 0).sum())
).reset_index()

summary.to_csv(
    output_dir / "corrected_dnase_signal_summary.tsv",
    sep="\t",
    index=False
)

print("\nAnalysis completed.")
print("Output directory:", output_dir)
print("\nSummary:")
print(summary.to_string(index=False))
