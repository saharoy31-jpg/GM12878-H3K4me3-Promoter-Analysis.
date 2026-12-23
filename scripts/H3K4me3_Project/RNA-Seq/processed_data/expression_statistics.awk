
BEGIN {
    FS = "\t"
    OFS = "\t"
    print "Group", "Genes", "Rep2_mean_TPM", "Rep2_median_TPM", \
          "Rep1_mean_TPM", "Rep1_median_TPM", \
          "Mean_TPM", "Zero_TPM_percent"
}

{
    n++
    r2[n] = $2
    r1[n] = $3
    mean[n] = $4

    sum2 += $2
    sum1 += $3
    summ += $4

    if ($2 == 0 && $3 == 0)
        zero++
}

END {
    for (i = 1; i <= n; i++) {
        a[i] = r2[i]
        b[i] = r1[i]
    }

    for (i = 1; i <= n; i++)
        for (j = i + 1; j <= n; j++) {
            if (a[i] > a[j]) {
                t = a[i]; a[i] = a[j]; a[j] = t
            }
            if (b[i] > b[j]) {
                t = b[i]; b[i] = b[j]; b[j] = t
            }
        }

    if (n % 2)
        median2 = a[(n+1)/2]
    else
        median2 = (a[n/2] + a[n/2+1])/2

    if (n % 2)
        median1 = b[(n+1)/2]
    else
        median1 = (b[n/2] + b[n/2+1])/2

    print group, n, sum2/n, median2, sum1/n, median1, summ/n, 100*zero/n
}

