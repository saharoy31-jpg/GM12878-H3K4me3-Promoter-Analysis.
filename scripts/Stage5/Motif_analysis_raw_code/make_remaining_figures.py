import os
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.abspath(__file__))
HOMER = os.path.dirname(BASE)

# Figure 5: Top 10 motifs by fold enrichment
df = pd.read_csv(os.path.join(BASE, "de_novo_motif_statistics.csv"))
df = df.sort_values("Fold_enrichment", ascending=False).head(10)
df = df.sort_values("Fold_enrichment")

plt.figure(figsize=(11, 7))
bars = plt.barh(df["Consensus"], df["Fold_enrichment"])
plt.xlabel("Fold enrichment (Target / Background)")
plt.ylabel("De novo motif consensus")
plt.title("Top 10 Enriched De Novo Motifs")
plt.grid(axis="x", linestyle="--", alpha=0.35)

for bar, value in zip(bars, df["Fold_enrichment"]):
    plt.text(value + 0.04, bar.get_y() + bar.get_height()/2,
             f"{value:.2f}x", va="center", fontsize=9)

plt.tight_layout()
plt.savefig(os.path.join(BASE, "05_top10_de_novo_fold_enrichment.png"),
            dpi=300, bbox_inches="tight")
plt.close()

# Figure 6: Sequence logos from HOMER probability matrices
colors = {"A": "#2ca02c", "C": "#1f77b4",
          "G": "#f0a000", "T": "#d62728"}
letters = ["A", "C", "G", "T"]

fig, axes = plt.subplots(5, 1, figsize=(14, 13))

for rank, ax in enumerate(axes, start=1):
    motif_file = os.path.join(HOMER, "homerResults", f"motif{rank}.motif")

    with open(motif_file) as f:
        lines = f.readlines()

    consensus = lines[0].split()[0].replace(">", "")
    matrix = np.array([
        [float(x) for x in line.split()]
        for line in lines[1:] if len(line.split()) == 4
    ])

    # Information content (bits) at each position
    matrix = np.clip(matrix, 1e-6, 1)
    entropy = -np.sum(matrix * np.log2(matrix), axis=1)
    information = 2 - entropy
    heights = matrix * information[:, None]

    for pos in range(matrix.shape[0]):
        order = np.argsort(heights[pos])
        bottom = 0
        for idx in order:
            letter = letters[idx]
            height = heights[pos, idx]
            if height > 0.03:
                ax.text(pos + 1, bottom, letter,
                        color=colors[letter],
                        fontsize=8 + height * 25,
                        ha="center", va="bottom",
                        fontweight="bold")
            bottom += height

    ax.set_xlim(0, matrix.shape[0] + 1)
    ax.set_ylim(0, 2.1)
    ax.set_ylabel("Bits")
    ax.set_title(f"De novo Motif {rank}: {consensus}", loc="left")
    ax.set_xticks(range(1, matrix.shape[0] + 1))
    ax.grid(axis="y", linestyle=":", alpha=0.25)

axes[-1].set_xlabel("Motif position")
fig.suptitle("Sequence Logos of Top 5 De Novo Motifs", fontsize=16)
plt.tight_layout(rect=[0, 0, 1, 0.98])
plt.savefig(os.path.join(BASE, "06_top5_de_novo_sequence_logos.png"),
            dpi=300, bbox_inches="tight")
plt.close()

print("Created:")
print("05_top10_de_novo_fold_enrichment.png")
print("06_top5_de_novo_sequence_logos.png")
