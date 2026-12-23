#!/bin/bash
set -euo pipefail

cd ~/H3K4me3_Project/RNA-Seq/raw_data/RNA_Stability

STAR=/usr/lib/rna-star/bin/STAR-avx2
INDEX=reference/STAR_index_gencode44

samples=(
    SRR30478473
    SRR30478472
    SRR30478471
    SRR30478469
    SRR30478468
    SRR30478467
    SRR30478466
    SRR30478465
)

for sample in "${samples[@]}"; do
    echo "======================================"
    echo "Aligning sample: $sample"
    echo "======================================"

    mkdir -p "aligned/${sample}"

    "$STAR" \
        --runThreadN 8 \
        --genomeDir "$INDEX" \
        --readFilesIn \
            "trimmed/${sample}_1.trimmed.fastq.gz" \
            "trimmed/${sample}_2.trimmed.fastq.gz" \
        --readFilesCommand zcat \
        --outFileNamePrefix "aligned/${sample}/${sample}_" \
        --outSAMtype BAM SortedByCoordinate \
        --quantMode GeneCounts

    echo "SUCCESS: $sample"
done

echo "All remaining GM12878 samples aligned successfully."
