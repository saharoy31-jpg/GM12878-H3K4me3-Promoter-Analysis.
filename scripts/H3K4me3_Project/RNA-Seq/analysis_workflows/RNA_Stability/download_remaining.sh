#!/bin/bash
set -e

runs=(
SRR30478475
SRR30478474
SRR30478473
SRR30478469
SRR30478468
SRR30478467
SRR30478466
SRR30478465
SRR30478472
SRR30478471
SRR30478470
)

for run in "${runs[@]}"; do
    echo "================================"
    echo "Downloading $run"

    ftp_paths=$(curl -fsSL \
      "https://www.ebi.ac.uk/ena/portal/api/filereport?accession=${run}&result=read_run&format=tsv&fields=run_accession,fastq_ftp" \
      | awk -F '\t' 'NR==2 {print $2}')

    if [[ -z "$ftp_paths" ]]; then
        echo "ERROR: No FASTQ URLs found for $run"
        exit 1
    fi

    IFS=';' read -ra files <<< "$ftp_paths"

    for file in "${files[@]}"; do
        wget -c "https://${file}"
    done
done

echo "All downloads completed."
