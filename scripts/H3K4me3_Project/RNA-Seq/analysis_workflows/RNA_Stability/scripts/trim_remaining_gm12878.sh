#!/bin/bash
set -euo pipefail

cd ~/H3K4me3_Project/RNA-Seq/raw_data/RNA_Stability

mkdir -p trimmed qc/fastp logs/fastp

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
    echo "Processing sample: $sample"
    echo "======================================"

    ~/bin/fastp \
        -i "${sample}_1.fastq.gz" \
        -I "${sample}_2.fastq.gz" \
        -o "trimmed/${sample}_1.trimmed.fastq.gz" \
        -O "trimmed/${sample}_2.trimmed.fastq.gz" \
        --detect_adapter_for_pe \
        --trim_poly_g \
        --thread 4 \
        --html "qc/fastp/${sample}_fastp.html" \
        --json "qc/fastp/${sample}_fastp.json" \
        --report_title "${sample} Fastp Report" \
        > "logs/fastp/${sample}.log" 2>&1

    echo "SUCCESS: $sample"
done

echo "All remaining GM12878 samples trimmed successfully."
