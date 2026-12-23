#!/usr/bin/env bash
set -euo pipefail
cd "$HOME/H3K4me3_Project/data/methylation"
BASE=https://www.encodeproject.org/files
for f in ENCFF570TIL ENCFF835NTC ENCFF614QHA ENCFF279HCL; do
  echo "[$(date +%T)] downloading $f"
  curl -L -C - --retry 5 --retry-delay 5 -o ${f}.bed.gz ${BASE}/${f}/@@download/${f}.bed.gz
done
echo "[$(date +%T)] methylation download complete"
ls -lh
