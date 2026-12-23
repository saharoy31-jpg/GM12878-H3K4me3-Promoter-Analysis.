#!/bin/bash
set -e

PROJECT="$HOME/GM12878_Stage5"
cd "$PROJECT"

mkdir -p results/H3K4me3_validation/HOMER_TF_motifs

"$HOME/software/bin/micromamba" run \
  -p "$HOME/software/tf_motif_env" \
  findMotifsGenome.pl \
  results/H3K4me3_validation/DNase_accessible_consensus_negative.bed \
  hg38 \
  results/H3K4me3_validation/HOMER_TF_motifs \
  -size given \
  -bg results/H3K4me3_validation/DNase_accessible_consensus_positive.bed
