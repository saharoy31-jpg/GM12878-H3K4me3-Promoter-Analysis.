import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from pathlib import Path

base = Path.home() / "GM12878_Stage5"
data_dir = base / "results/H3K4me3_corrected/dnase_signal"
out_dir = base / "results/H3K4me3_corrected/plots"
out_dir.mkdir(parents=True, exist_ok=True)

positive = pd.read_csv(
    data_dir / "H3K4me3_positive_dnase_signal.tsv", sep="\t"
)

negative = pd.read_csv(
    data_dir / "H3K4me3_negative_dnase_signal.tsv", sep="\t"
)

accessible = pd.read_csv(
    data_dir / "DNase_accessible_H3K4me3_negative_dnase_signal.tsv",
    sep="\t"
)

keys = ["chrom", "start", "end", "transcript_gene_id"]

accessible_keys = set(
    map(tuple, accessible[keys].itertuples(index=False, name=None))
)

nonaccessible = negative.loc[
    ~negative[keys].apply(tuple, axis=1).isin(accessible_keys)
].copy()

groups = {
    "H3K4me3-positive": positive,
    "Accessible H3K4me3-negative": accessible,
    "No DNase peak\nH3K4me3-negative": nonaccessible
}

def get_signal(df):
    return df["mean_dnase_signal"].dropna().to_numpy()

def save_figure(fig, name):
    fig.savefig(out_dir / f"{name}.png", dpi=300, bbox_inches="tight")
    fig.savefig(out_dir / f"{name}.pdf", bbox_inches="tight")
    plt.close(fig)

# Figure 1: DNase signal distributions
fig, ax = plt.subplots(figsize=(10, 6))

signal_data = [
    np.log1p(get_signal(df))
    for df in groups.values()
]

ax.boxplot(
    signal_data,
    tick_labels=list(groups.keys()),
    showfliers=False,
    patch_artist=False
)

ax.set_ylabel("log(1 + mean DNase signal)")
ax.set_xlabel("Promoter classification")
ax.set_title("DNase signal distribution across promoter groups")
ax.grid(axis="y", alpha=0.3)

save_figure(fig, "Figure1_DNase_signal_boxplot")

# Figure 2: Empirical cumulative distribution
fig, ax = plt.subplots(figsize=(10, 6))

for label, df in groups.items():
    values = np.sort(get_signal(df))
    cumulative = np.arange(1, len(values) + 1) / len(values)
    ax.plot(values, cumulative, label=label)

ax.set_xlabel("Mean DNase signal")
ax.set_ylabel("Cumulative proportion of promoters")
ax.set_title("Cumulative distribution of promoter DNase signal")
ax.legend()
ax.grid(alpha=0.3)

save_figure(fig, "Figure2_DNase_signal_ECDF")

# Figure 3: BigWig coverage distribution
fig, ax = plt.subplots(figsize=(10, 6))

coverage_data = [
    df["coverage_fraction"].dropna().to_numpy()
    for df in groups.values()
]

ax.boxplot(
    coverage_data,
    tick_labels=list(groups.keys()),
    showfliers=False
)

ax.set_ylabel("BigWig coverage fraction")
ax.set_xlabel("Promoter classification")
ax.set_title("DNase BigWig coverage across promoter groups")
ax.grid(axis="y", alpha=0.3)

save_figure(fig, "Figure3_DNase_coverage_boxplot")

# Figure 4: Signal distribution after coverage filtering
filtered_groups = {}

for label, df in groups.items():
    filtered = df[
        (df["coverage_fraction"] >= 0.80) &
        (df["mean_dnase_signal"].notna())
    ]
    filtered_groups[label] = filtered

fig, ax = plt.subplots(figsize=(10, 6))

filtered_data = [
    np.log1p(get_signal(df))
    for df in filtered_groups.values()
]

ax.boxplot(
    filtered_data,
    tick_labels=list(filtered_groups.keys()),
    showfliers=False
)

ax.set_ylabel("log(1 + mean DNase signal)")
ax.set_xlabel("Promoter classification")
ax.set_title("DNase signal distribution (BigWig coverage ≥80%)")
ax.grid(axis="y", alpha=0.3)

save_figure(fig, "Figure4_DNase_signal_coverage80")

# Save numerical summaries used in the figures
summary = []

for label, df in groups.items():
    values = get_signal(df)

    summary.append({
        "group": label.replace("\n", " "),
        "promoter_count": len(df),
        "valid_signal_count": len(values),
        "mean_signal": np.mean(values),
        "median_signal": np.median(values),
        "mean_coverage": df["coverage_fraction"].mean(),
        "coverage_ge_80_count": (
            df["coverage_fraction"] >= 0.80
        ).sum()
    })

pd.DataFrame(summary).to_csv(
    out_dir / "plot_data_summary.tsv",
    sep="\t",
    index=False
)

print("Visualization completed.")
print("Figures saved in:", out_dir)
print("\nGenerated files:")

for file in sorted(out_dir.iterdir()):
    print(file.name)
