"""Plot p-value histogram and the strongest feature x miRNA pair from correlations.csv.

Usage: python scripts/plot_correlations.py results/tcga-gbm-vasari-mirna /path/to/mirna_cache
"""
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

d = sys.argv[1]
res = pd.read_csv(f"{d}/correlations.csv")
fig, ax = plt.subplots(1, 2, figsize=(11, 4.2))
ax[0].hist(res["p"], bins=20, range=(0, 1), color="#0b1f4b", edgecolor="white")
ax[0].axhline(len(res) / 20, color="#e0115f", ls="--", label="expected with no real association")
ax[0].set_xlabel("p-value"); ax[0].set_ylabel("number of tests"); ax[0].legend(fontsize=9)
ax[0].set_title(f"{len(res)} tests: p-value distribution")
top = res.iloc[0]
ax[1].text(0.5, 0.5, f"Strongest pair\n{top.feature} x {top.mirna}\nrho = {top.rho:.2f}, p = {top.p:.4f}\nFDR q = {top.q_fdr:.2f}\n(n = {int(top.n)})",
           ha="center", va="center", fontsize=13, transform=ax[1].transAxes)
ax[1].axis("off")
plt.tight_layout(); plt.savefig(f"{d}/summary.png", dpi=100)
