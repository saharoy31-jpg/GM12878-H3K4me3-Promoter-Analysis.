#!/usr/bin/env bash
# Stage 3 — Cufflinks/FPKM pipeline for SRR3192396 (GM12878 total RNA-seq, GRCh38)
# Run on iiitd as group7.  Usage:  nohup bash run_cufflinks_pipeline.sh > pipeline.log 2>&1 &
set -euo pipefail

export MAMBA_ROOT_PREFIX=$HOME/software/mamba
MM=$HOME/software/bin/micromamba
RUN() { $MM run -n cuffenv "$@"; }

PROJ=$HOME/H3K4me3_Project
REF=$PROJ/RNA-Seq/reference
RAW=$PROJ/RNA-Seq/raw_data/Original_RNAseq
OUT=$PROJ/RNA-Seq/alignment
CL=$PROJ/RNA-Seq/cufflinks
GTF=$REF/Homo_sapiens.GRCh38.116.gtf

THREADS_ALN=32
THREADS_SORT=16
THREADS_CUFF=16

mkdir -p "$OUT" "$CL"

step() { echo; echo "===== [$(date '+%F %T')] $* ====="; }

IDX=$REF/grch38/genome

step "0. Verify inputs"
ls -lh "$IDX".*.ht2 | head -3
ls -lh "$RAW"/SRR3192396_*.fastq.gz
[ -s "$GTF" ] || { echo "ERROR: GTF not found at $GTF"; exit 1; }

step "1. HISAT2 paired-end alignment (--dta for Cufflinks/StringTie)"
RUN hisat2 -p $THREADS_ALN --dta \
    --new-summary --summary-file "$OUT"/hisat2_summary.txt \
    -x "$IDX" \
    -1 "$RAW"/SRR3192396_1.fastq.gz \
    -2 "$RAW"/SRR3192396_2.fastq.gz \
  | RUN samtools sort -@ $THREADS_SORT -m 2G -T "$OUT"/tmp_sort \
      -o "$OUT"/SRR3192396.sorted.bam -

step "2. Index BAM + flagstat"
RUN samtools index -@ $THREADS_SORT "$OUT"/SRR3192396.sorted.bam
RUN samtools flagstat "$OUT"/SRR3192396.sorted.bam > "$OUT"/SRR3192396.flagstat.txt
RUN samtools idxstats "$OUT"/SRR3192396.sorted.bam > "$OUT"/SRR3192396.idxstats.txt
cat "$OUT"/SRR3192396.flagstat.txt

step "3. Cufflinks quantification (-G guided by Ensembl 116)"
RUN cufflinks -p $THREADS_CUFF \
    -G "$GTF" \
    -o "$CL"/SRR3192396 \
    "$OUT"/SRR3192396.sorted.bam

step "4. Gene-level FPKM table"
awk 'BEGIN{FS=OFS="\t"} NR==1{
        for(i=1;i<=NF;i++){h[$i]=i}
        print "gene_id","gene_short_name","locus","FPKM","FPKM_conf_low","FPKM_conf_high","status"
        next
     }
     {print $h["gene_id"],$h["gene_short_name"],$h["locus"],$h["FPKM"],$h["FPKM_conf_lo"],$h["FPKM_conf_hi"],$h["FPKM_status"]}' \
    "$CL"/SRR3192396.genes.fpkm_tracking > "$CL"/SRR3192396.gene_fpkm.tsv

step "5. Summary"
wc -l "$CL"/SRR3192396.gene_fpkm.tsv
awk 'NR>1 && $4>0 {n++} END{print "genes with FPKM > 0:", n+0}' "$CL"/SRR3192396.gene_fpkm.tsv
echo "DONE at $(date '+%F %T')"
