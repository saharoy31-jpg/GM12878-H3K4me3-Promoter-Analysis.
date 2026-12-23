import csv
import re
from pathlib import Path

matrix_file = Path("counts/gene_counts_4samples.tsv")
new_counts_file = Path("counts/featureCounts_remaining8.txt")
output_file = Path("counts/gene_counts_12samples.tsv")


def read_matrix(path):
    with path.open() as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)

        # Convert existing sample labels to accession IDs
        header = [
            re.match(r"(SRR\d+)", column).group(1)
            if re.match(r"(SRR\d+)", column)
            else column
            for column in header
        ]

        data = {}
        for row in reader:
            if not row:
                continue
            data[row[0]] = row[1:]

    return header, data


def read_featurecounts(path):
    with path.open() as handle:
        reader = csv.reader(handle, delimiter="\t")

        header = None
        data = {}

        for row in reader:
            if not row or row[0].startswith("#"):
                continue

            if header is None:
                header = row
                continue

            gene_id = row[0]
            data[gene_id] = row[6:]

    # Extract SRR IDs from featureCounts BAM column names
    sample_ids = [
        re.search(r"SRR\d+", column).group(0)
        for column in header[6:]
    ]

    return sample_ids, data


old_header, old_data = read_matrix(matrix_file)
new_samples, new_data = read_featurecounts(new_counts_file)

if len(new_samples) != 8:
    raise ValueError(
        f"Expected 8 new samples, found {len(new_samples)}"
    )

if len(set(old_header[1:])) != len(old_header[1:]):
    raise ValueError("Duplicate sample IDs in existing matrix")

if set(old_header[1:]) & set(new_samples):
    raise ValueError("Some new samples already exist in the matrix")

if set(old_data) != set(new_data):
    raise ValueError(
        "Gene IDs differ between matrices. "
        "Stop and inspect before merging."
    )

all_samples = old_header[1:] + new_samples

with output_file.open("w", newline="") as handle:
    writer = csv.writer(handle, delimiter="\t")

    writer.writerow(["Geneid"] + all_samples)

    for gene_id, old_counts in old_data.items():
        new_counts = new_data[gene_id]
        writer.writerow([gene_id] + old_counts + new_counts)

print(f"Created: {output_file}")
print(f"Genes: {len(old_data)}")
print(f"Samples: {len(all_samples)}")
print("Sample IDs:", ", ".join(all_samples))
