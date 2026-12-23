import os
import re
import pandas as pd
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(BASE, "figures")
os.makedirs(OUT, exist_ok=True)

# ---------- Known motif results ----------
known_file = os.path.join(BASE, "knownResults.txt")
known = pd.read_csv(known_file, sep="\t")

known.columns = [c.strip() for c in known.columns]

target_pct = "% of Target Sequences with Motif"
background_pct = "% of Background Sequences with Motif"

known["Target_percent"] = (
    known[target_pct].astype(str).str.replace("%", "", regex=False).astype(float)
)
known["Background_percent"] = (
    known[background_pct].astype(str).str.replace("%", "", regex=False).astype(float)
)

known["Fold_enrichment"] = (
    known["Target_percent"] / known["Background_percent"].replace(0, float("nan"))
)

known["P_value"] = pd.to_numeric(known["P-value"], errors="coerce")

known.to_csv(os.path.join(OUT, "known_motif_statistics.csv"), index=False)

# Short readable TF labels
known["Short_name"] = known["Motif Name"].str.split("/").str[0]

# Plot 1: top 15 known motifs by HOMER ranking
top_known = known.head(15).copy().iloc[::-1]

plt.figure(figsize=(11, 8))
plt.barh(top_known["Short_name"], top_known["Fold_enrichment"])
plt.xlabel("Fold enrichment (target / background)")
plt.ylabel("Known motif")
plt.title("Top Known TF Motif Enrichment")
plt.tight_layout()
plt.savefig(os.path.join(OUT, "01_known_motif_enrichment.png"), dpi=300)
plt.close()

# Plot 3: target vs background frequencies
freq_known = known.head(10).copy().iloc[::-1]

plt.figure(figsize=(11, 7))
y = range(len(freq_known))
plt.barh(
    [v - 0.18 for v in y],
    freq_known["Target_percent"],
    height=0.35,
    label="Accessible H3K4me3-negative"
)
plt.barh(
    [v + 0.18 for v in y],
    freq_known["Background_percent"],
    height=0.35,
    label="Accessible H3K4me3-positive"
)
plt.yticks(list(y), freq_known["Short_name"])
plt.xlabel("Promoters containing motif (%)")
plt.title("Known Motif Frequency: Target vs Background")
plt.legend()
plt.tight_layout()
plt.savefig(os.path.join(OUT, "03_known_target_background_frequency.png"), dpi=300)
plt.close()

# ---------- De novo motif results ----------
motif_file = os.path.join(BASE, "homerMotifs.motifs12")
rows = []

with open(motif_file) as f:
    for line in f:
        if not line.startswith(">"):
            continue

        consensus = line.split()[0][1:]
        target_match = re.search(r"T:[\d.]+\(([\d.]+)%\)", line)
        background_match = re.search(r"B:[\d.]+\(([\d.]+)%\)", line)
        p_match = re.search(r"P:([0-9eE.+-]+)", line)
        rank_match = re.search(r"\s(\d+)-", line)

        if target_match and background_match and p_match:
            target = float(target_match.group(1))
            background = float(background_match.group(1))
            p_value = float(p_match.group(1))

            rows.append({
                "Motif_rank": int(rank_match.group(1)) if rank_match else len(rows) + 1,
                "Consensus": consensus,
                "Target_percent": target,
                "Background_percent": background,
                "Fold_enrichment": target / background if background else float("nan"),
                "P_value": p_value
            })

de_novo = pd.DataFrame(rows)
de_novo.to_csv(os.path.join(OUT, "de_novo_motif_statistics.csv"), index=False)

# Plot 2: top 10 de novo motifs
top_de_novo = de_novo.head(10).copy().iloc[::-1]

plt.figure(figsize=(10, 7))
plt.barh(top_de_novo["Consensus"], top_de_novo["Fold_enrichment"])
plt.xlabel("Fold enrichment (target / background)")
plt.ylabel("De novo consensus motif")
plt.title("Top 10 De Novo Motif Enrichment")
plt.tight_layout()
plt.savefig(os.path.join(OUT, "02_de_novo_motif_enrichment.png"), dpi=300)
plt.close()

# Plot 4: significance vs fold enrichment
plot_data = de_novo.copy()
plot_data = plot_data[
    (plot_data["P_value"] > 0) &
    (plot_data["Fold_enrichment"] > 0)
]
plot_data["Minus_log10_p"] = -plot_data["P_value"].apply(
    lambda p: __import__("math").log10(p)
)

plt.figure(figsize=(9, 7))
plt.scatter(plot_data["Fold_enrichment"], plot_data["Minus_log10_p"])
plt.xlabel("Fold enrichment")
plt.ylabel("-log10(P-value)")
plt.title("De Novo Motif Enrichment Significance")
plt.tight_layout()
plt.savefig(os.path.join(OUT, "04_de_novo_motif_significance.png"), dpi=300)
plt.close()

print("Finished. Figures and CSV tables saved in:")
print(OUT)
print("\nCreated files:")
for name in sorted(os.listdir(OUT)):
    print(name)
