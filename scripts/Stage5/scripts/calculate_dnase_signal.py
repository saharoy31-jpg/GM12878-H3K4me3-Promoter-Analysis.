import pyBigWig
import csv
import os
import math

base_dir = os.path.expanduser("~/GM12878_Stage5")

bigwig_file = os.path.join(
    base_dir, "data/GM12878_DNase_signal.bigWig"
)

output_file = os.path.join(
    base_dir, "results/dnase_signal/promoter_dnase_signal.csv"
)

groups = [
    "positive_only",
    "negative_only",
    "genes_in_both_groups",
    "unclassified"
]

bw = pyBigWig.open(bigwig_file)

if bw is None:
    raise RuntimeError("Unable to open bigWig file")

with open(output_file, "w", newline="") as out:
    writer = csv.writer(out)

    writer.writerow([
        "group", "chrom", "start", "end",
        "transcript_gene_id", "strand",
        "mean_dnase_signal", "covered_bases",
        "promoter_length", "coverage_fraction"
    ])

    for group in groups:
        bed_file = os.path.join(
            base_dir,
            f"promoters/classified/{group}_promoters.bed"
        )

        with open(bed_file) as bed:
            for line in bed:
                fields = line.strip().split("\t")

                chrom = fields[0]
                start = int(fields[1])
                end = int(fields[2])

                values = bw.values(chrom, start, end)

                valid_values = [
                    value for value in values
                    if value is not None and math.isfinite(value)
                ]

                covered = len(valid_values)
                length = end - start

                mean_signal = (
                    sum(valid_values) / covered
                    if covered > 0 else ""
                )

                coverage_fraction = covered / length

                writer.writerow([
                    group,
                    chrom,
                    start,
                    end,
                    fields[3],
                    fields[5],
                    mean_signal,
                    covered,
                    length,
                    coverage_fraction
                ])

bw.close()

print("Analysis completed successfully.")
print("Output:", output_file)
