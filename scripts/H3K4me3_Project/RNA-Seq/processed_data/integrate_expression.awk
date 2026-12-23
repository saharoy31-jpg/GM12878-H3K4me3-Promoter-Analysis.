BEGIN {
    FS = OFS = "\t"
}

FILENAME == ARGV[1] {
    if (FNR > 1) rep1[$1] = $6
    next
}

FILENAME == ARGV[2] {
    if (FNR > 1) rep2[$1] = $6
    next
}

FILENAME == ARGV[3] { positive[$1] = 1; next }
FILENAME == ARGV[4] { negative[$1] = 1; next }
FILENAME == ARGV[5] { mixed[$1] = 1; next }

END {
    print "gene_id", "TPM_rep1", "TPM_rep2", "promoter_group"

    for (g in rep1) {
        if (!(g in rep2)) continue

        if (g in mixed)
            group = "Mixed"
        else if (g in positive)
            group = "Positive-only"
        else if (g in negative)
            group = "Negative-only"
        else
            continue

        print g, rep1[g], rep2[g], group
    }
}
