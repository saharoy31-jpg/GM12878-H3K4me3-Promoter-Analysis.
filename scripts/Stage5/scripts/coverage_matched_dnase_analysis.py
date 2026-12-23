import pandas as pd
import numpy as np
from pathlib import Path
from scipy.stats import wilcoxon

base = Path.home() / "GM12878_Stage5"

data_dir = base / "results/H3K4me3_validation/dnase_signal"
out_dir = base / "results/H3K4me3_validation/coverage_matching"
out_dir.mkdir(parents=True, exist_ok=True)

positive = pd.read_csv(
    data_dir / "consensus_H3K4me3_positive_dnase_signal.tsv",
    sep="\t"
)

negative = pd.read_csv(
    data_dir / "consensus_H3K4me3_negative_dnase_signal.tsv",
    sep="\t"
)

def prepare(df):
    return (
        df.dropna(subset=["mean_dnase_signal", "coverage_fraction"])
        .loc[lambda x: x["coverage_fraction"] > 0]
        .sort_values("coverage_fraction")
        .reset_index(drop=True)
    )

positive = prepare(positive)
negative = prepare(negative)

def match_promoters(pos, neg, caliper):
    p = pos.reset_index(drop=True)
    n = neg.reset_index(drop=True)

    pairs = []
    used_negative = set()

    for i, row in p.iterrows():
        differences = (
            n["coverage_fraction"] - row["coverage_fraction"]
        ).abs()

        if used_negative:
            differences.loc[list(used_negative)] = np.inf

        candidates = differences[differences <= caliper]

        if candidates.empty:
            continue

        j = candidates.idxmin()
        used_negative.add(j)

        pairs.append({
            "positive_id": row["promoter_id"],
            "negative_id": n.loc[j, "promoter_id"],
            "positive_coverage": row["coverage_fraction"],
            "negative_coverage": n.loc[j, "coverage_fraction"],
            "coverage_difference": (
                row["coverage_fraction"] -
                n.loc[j, "coverage_fraction"]
            ),
            "positive_signal": row["mean_dnase_signal"],
            "negative_signal": n.loc[j, "mean_dnase_signal"]
        })

    return pd.DataFrame(pairs)

def bh_adjust(pvalues):
    p = np.asarray(pvalues, dtype=float)
    n = len(p)

    order = np.argsort(p)
    ranked = p[order]

    adjusted = ranked * n / np.arange(1, n + 1)
    adjusted = np.minimum.accumulate(adjusted[::-1])[::-1]
    adjusted = np.minimum(adjusted, 1.0)

    output = np.empty(n)
    output[order] = adjusted

    return output

results = []

for caliper in [0.02, 0.01]:

    matched = match_promoters(positive, negative, caliper)

    if len(matched) < 2:
        print(f"Insufficient pairs for caliper {caliper}")
        continue

    a = matched["positive_signal"].to_numpy()
    b = matched["negative_signal"].to_numpy()
    differences = a - b

    test = wilcoxon(
        a, b,
        alternative="two-sided",
        method="approx"
    )

    nonzero = differences != 0

    if nonzero.any():
        ranks = pd.Series(
            np.abs(differences[nonzero])
        ).rank(method="average").to_numpy()

        signed_ranks = np.sign(
            differences[nonzero]
        ) * ranks

        paired_rank_biserial = (
            signed_ranks.sum() / ranks.sum()
        )
    else:
        paired_rank_biserial = 0.0

    matched.to_csv(
        out_dir / f"matched_pairs_caliper_{caliper:.2f}.tsv",
        sep="\t",
        index=False
    )

    results.append({
        "caliper": caliper,
        "matched_pairs": len(matched),
        "mean_positive_coverage": matched["positive_coverage"].mean(),
        "mean_negative_coverage": matched["negative_coverage"].mean(),
        "mean_absolute_coverage_difference":
            matched["coverage_difference"].abs().mean(),
        "mean_positive_signal": a.mean(),
        "mean_negative_signal": b.mean(),
        "median_positive_signal": np.median(a),
        "median_negative_signal": np.median(b),
        "median_paired_signal_difference": np.median(differences),
        "positive_signal_higher_pairs": int((differences > 0).sum()),
        "negative_signal_higher_pairs": int((differences < 0).sum()),
        "equal_signal_pairs": int((differences == 0).sum()),
        "wilcoxon_statistic": test.statistic,
        "wilcoxon_p_value": test.pvalue,
        "paired_rank_biserial": paired_rank_biserial
    })

if not results:
    raise RuntimeError("No valid matched analysis was produced")

results_df = pd.DataFrame(results)

results_df["BH_adjusted_p"] = bh_adjust(
    results_df["wilcoxon_p_value"]
)

results_df.to_csv(
    out_dir / "coverage_matched_statistical_results.tsv",
    sep="\t",
    index=False
)

print("\nCoverage-matched statistical results:")
print(results_df.to_string(index=False))

print("\nOutput directory:", out_dir)
print("Analysis completed.")
