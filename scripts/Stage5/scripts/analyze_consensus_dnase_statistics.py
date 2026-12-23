import pandas as pd
import numpy as np
from pathlib import Path
from scipy.stats import mannwhitneyu, norm

base = Path.home() / "GM12878_Stage5"
data_dir = base / "results/H3K4me3_validation/dnase_signal"
out_dir = base / "results/H3K4me3_validation/statistics"
out_dir.mkdir(parents=True, exist_ok=True)

positive = pd.read_csv(
    data_dir / "consensus_H3K4me3_positive_dnase_signal.tsv",
    sep="\t"
)

negative = pd.read_csv(
    data_dir / "consensus_H3K4me3_negative_dnase_signal.tsv",
    sep="\t"
)

accessible = pd.read_csv(
    data_dir / "DNase_accessible_consensus_negative_dnase_signal.tsv",
    sep="\t"
)

def get_complement(negative, accessible):
    keys = ["chrom", "start", "end", "promoter_id"]

    accessible_keys = set(
        map(tuple, accessible[keys].itertuples(index=False, name=None))
    )

    negative_keys = negative[keys].apply(tuple, axis=1)

    return negative.loc[~negative_keys.isin(accessible_keys)].copy()

nonaccessible = get_complement(negative, accessible)

groups = {
    "consensus_H3K4me3_positive": positive,
    "consensus_H3K4me3_negative": negative,
    "DNase_accessible_consensus_negative": accessible,
    "DNase_no_peak_consensus_negative": nonaccessible
}

def cliffs_delta(x, y):
    sorted_y = np.sort(y)

    less = np.searchsorted(sorted_y, x, side="left")
    less_or_equal = np.searchsorted(sorted_y, x, side="right")

    greater = len(y) - less_or_equal

    return (
        np.sum(less) - np.sum(greater)
    ) / (len(x) * len(y))

def stable_mann_whitney(x, y):
    test = mannwhitneyu(
        x, y,
        alternative="two-sided",
        method="asymptotic"
    )

    n1 = len(x)
    n2 = len(y)
    n = n1 + n2

    combined = np.concatenate([x, y])
    _, counts = np.unique(combined, return_counts=True)

    tie_sum = np.sum(counts**3 - counts)

    variance = (
        n1 * n2 / 12
    ) * (
        n + 1 - tie_sum / (n * (n - 1))
    )

    mean_u = n1 * n2 / 2

    if variance == 0:
        log10_p = 0.0
    else:
        z = max(
            abs(test.statistic - mean_u) - 0.5,
            0
        ) / np.sqrt(variance)

        log10_p = (
            np.log(2) + norm.logsf(z)
        ) / np.log(10)

    return test.statistic, log10_p

def compare(label, group1, group2, coverage_filter=None):
    x = group1.dropna(subset=["mean_dnase_signal"]).copy()
    y = group2.dropna(subset=["mean_dnase_signal"]).copy()

    if coverage_filter is not None:
        x = x[x["coverage_fraction"] >= coverage_filter]
        y = y[y["coverage_fraction"] >= coverage_filter]

    a = x["mean_dnase_signal"].to_numpy()
    b = y["mean_dnase_signal"].to_numpy()

    if len(a) == 0 or len(b) == 0:
        raise ValueError(f"Empty group in comparison: {label}")

    u_statistic, log10_p = stable_mann_whitney(a, b)

    return {
        "comparison": label,
        "coverage_threshold": (
            coverage_filter if coverage_filter is not None else "All"
        ),
        "n_group1": len(a),
        "n_group2": len(b),
        "mean_group1": np.mean(a),
        "mean_group2": np.mean(b),
        "median_group1": np.median(a),
        "median_group2": np.median(b),
        "mann_whitney_U": u_statistic,
        "log10_p_value": log10_p,
        "cliffs_delta": cliffs_delta(a, b)
    }

def bh_adjust_log10(log10_p_values):
    log_p = np.asarray(log10_p_values, dtype=float)
    n = len(log_p)

    order = np.argsort(log_p)
    sorted_p = log_p[order]
    ranks = np.arange(1, n + 1)

    adjusted = sorted_p + np.log10(n / ranks)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.minimum(adjusted, 0)

    output = np.empty(n)
    output[order] = adjusted

    return output

print("Group counts:")

for name, df in groups.items():
    print(f"{name}: {len(df)}")

print("\nNegative promoter partition:")
print("Accessible:", len(accessible))
print("No DNase peak:", len(nonaccessible))
print("Combined:", len(accessible) + len(nonaccessible))
print("Original negative group:", len(negative))

if len(accessible) + len(nonaccessible) != len(negative):
    raise ValueError("Negative promoter partition does not match parent group")

comparisons = [
    (
        "Consensus_positive_vs_negative",
        positive,
        negative
    ),
    (
        "Accessible_negative_vs_no_peak_negative",
        accessible,
        nonaccessible
    )
]

results = []

for label, group1, group2 in comparisons:
    results.append(compare(label, group1, group2))

    for threshold in [0.8, 0.9]:
        results.append(
            compare(label, group1, group2, threshold)
        )

results_df = pd.DataFrame(results)

results_df["log10_BH_adjusted_p"] = bh_adjust_log10(
    results_df["log10_p_value"]
)

results_df["p_value"] = np.power(
    10.0, results_df["log10_p_value"]
)

results_df["BH_adjusted_p"] = np.power(
    10.0, results_df["log10_BH_adjusted_p"]
)

results_df.to_csv(
    out_dir / "consensus_dnase_statistical_comparisons.tsv",
    sep="\t",
    index=False
)

summary = []

for name, df in groups.items():
    valid = df.dropna(subset=["mean_dnase_signal"])

    summary.append({
        "group": name,
        "promoters": len(df),
        "valid_signal_measurements": len(valid),
        "mean_dnase_signal": valid["mean_dnase_signal"].mean(),
        "median_dnase_signal": valid["mean_dnase_signal"].median(),
        "mean_coverage": df["coverage_fraction"].mean(),
        "median_coverage": df["coverage_fraction"].median(),
        "promoters_coverage_ge_80": (
            df["coverage_fraction"] >= 0.8
        ).sum(),
        "promoters_coverage_ge_90": (
            df["coverage_fraction"] >= 0.9
        ).sum(),
        "promoters_without_signal": (
            df["covered_bases"] == 0
        ).sum()
    })

summary_df = pd.DataFrame(summary)

summary_df.to_csv(
    out_dir / "consensus_dnase_group_statistics.tsv",
    sep="\t",
    index=False
)

print("\nStatistical comparisons:")
print(results_df.to_string(index=False))

print("\nGroup statistics:")
print(summary_df.to_string(index=False))

print("\nOutput directory:", out_dir)
print("Analysis completed.")
