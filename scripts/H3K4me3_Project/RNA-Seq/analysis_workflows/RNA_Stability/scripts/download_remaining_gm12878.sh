#!/bin/bash
set -euo pipefail
eval "$(~/bin/micromamba shell hook -s bash)"
micromamba activate rna_stability
cd ~/H3K4me3_Project/RNA-Seq/raw_data/RNA_Stability

mkdir -p sra_cache fastq_tmp logs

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

for srr in "${samples[@]}"; do
    echo "===== Processing $srr ====="

    # Skip if both final FASTQ files already exist
    if [[ -s "${srr}_1.fastq.gz" && -s "${srr}_2.fastq.gz" ]]; then
        echo "$srr FASTQs already exist; skipping download/conversion."
        continue
    fi

    prefetch "$srr" \
      --output-directory sra_cache \
      --max-size 50G

    fasterq-dump "sra_cache/${srr}/${srr}.sra" \
      --split-files \
      --threads 4 \
      --outdir fastq_tmp

    gzip -f "fastq_tmp/${srr}_1.fastq"
    gzip -f "fastq_tmp/${srr}_2.fastq"

    mv "fastq_tmp/${srr}_1.fastq.gz" .
    mv "fastq_tmp/${srr}_2.fastq.gz" .

    gzip -t "${srr}_1.fastq.gz" "${srr}_2.fastq.gz"

    # Remove SRA copy only after FASTQs pass gzip validation
    rm "sra_cache/${srr}/${srr}.sra"

    echo "Completed $srr"
done

echo "All remaining GM12878 FASTQs processed."
