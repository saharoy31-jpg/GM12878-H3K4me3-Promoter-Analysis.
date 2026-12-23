
#!/bin/bash

set -euo pipefail

# Project directories
PROJECT="$HOME/H3K4me3_Project"
DATA="$PROJECT/RNA-Seq/processed_data"

cd "$DATA"

# Step 1: Extract stable Ensembl gene IDs from both RNA-seq replicates
for f in ENCFF783VBA.tsv ENCFF906LSJ.tsv
do
    awk -F'\t' 'NR>1 && $1~/^ENSG/ {
        sub(/\..*/, "", $1)
        print $1
    }' "$f" | sort -u > "${f%.tsv}_ensembl_ids.txt"
done

# Step 2: Match promoter groups with both RNA-seq replicates
for group in positive_only_genes negative_only_genes genes_in_both_groups
do
    comm -12 \
        <(sort -u "$group.txt") \
        ENCFF783VBA_ensembl_ids.txt \
        > "${group}_rnaseq_overlap.txt"
done

# Step 3: Extract TPM values from both replicates
for group in positive_only_genes negative_only_genes genes_in_both_groups
do
    awk -F'\t' -v OFS='\t' '
    FILENAME==ARGV[1] {
        if (FNR>1) {
            id=$1
            sub(/\..*/, "", id)
            tpm1[id]=$6
        }
        next
    }

    FILENAME==ARGV[2] {
        if (FNR>1) {
            id=$1
            sub(/\..*/, "", id)
            tpm2[id]=$6
        }
        next
    }

    FILENAME==ARGV[3] {
        id=$1
        if (id in tpm1 && id in tpm2) {
            mean=(tpm1[id]+tpm2[id])/2
            print id, tpm1[id], tpm2[id], mean
        }
    }
    ' ENCFF783VBA.tsv ENCFF906LSJ.tsv "$group.txt" \
    > "${group}_TPM_both_reps.tsv"
done

echo "RNA-seq integration completed."

