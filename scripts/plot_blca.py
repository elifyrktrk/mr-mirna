"""Figures for the TCGA-BLCA pilot: bladder mask examples and the site-confounding check.

Usage: python scripts/plot_blca.py <results_dir> <nifti_dir> <mirna_cache> <out_dir>
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import SimpleITK as sitk

from mrmirna.gdc import download_rpm, list_mirna_files
from mrmirna.stats import filter_and_log

T = {
    "en": dict(seg="Bladder masks from TotalSegmentator (red outline), 4 example patients",
               nsig="Feature x miRNA pairs passing FDR < 0.05 (bladder miRNA panel)",
               unadj="not adjusted", adj="adjusted for hospital",
               scat="Strongest unadjusted pair, coloured by hospital", ml="bladder"),
}


def window(a):
    return np.clip((a + 160) / 400.0, 0, 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("results"); ap.add_argument("nifti"); ap.add_argument("cache"); ap.add_argument("out")
    ap.add_argument("--lang", default="en", choices=sorted(T), help="label language")
    a = ap.parse_args()
    t = T[a.lang]
    os.makedirs(a.out, exist_ok=True)
    cases = pd.read_csv(os.path.join(a.results, "cases.csv"))

    # 1. Example masks
    pids = sorted(p[:-len("_bladder.nii.gz")] for p in os.listdir(a.nifti) if p.endswith("_bladder.nii.gz"))
    pick = [pids[i] for i in np.linspace(0, len(pids) - 1, 4).astype(int)]
    fig, axs = plt.subplots(1, 4, figsize=(14, 4), facecolor="black")
    for ax, pid in zip(axs, pick):
        ct = sitk.GetArrayFromImage(sitk.ReadImage(os.path.join(a.nifti, f"{pid}_ct.nii.gz")))
        mk = sitk.ReadImage(os.path.join(a.nifti, f"{pid}_bladder.nii.gz"))
        m = sitk.GetArrayFromImage(mk)
        z = int(np.argmax(m.sum(axis=(1, 2))))
        ml = m.sum() * np.prod(mk.GetSpacing()) / 1000
        ax.imshow(window(ct[z]), cmap="gray", origin="lower")
        ax.contour(m[z], levels=[0.5], colors="red", linewidths=1.5, origin="lower")
        ys, xs = np.where(m[z])
        cy, cx = ys.mean(), xs.mean()
        ax.set_xlim(cx - 130, cx + 130); ax.set_ylim(cy - 110, cy + 110)
        ax.set_title(f"{pid}  ({t['ml']} {ml:.0f} ml)", color="white", fontsize=10)
        ax.axis("off")
    fig.suptitle(t["seg"], color="white")
    plt.tight_layout(); plt.savefig(os.path.join(a.out, "bladder_masks.png"), dpi=90, facecolor="black")
    plt.close()

    # 2. Site confounding
    rp = pd.read_csv(os.path.join(a.results, "correlations_panel.csv.gz"))
    ra = pd.read_csv(os.path.join(a.results, "correlations_panel_site_adjusted.csv.gz"))
    top = rp.iloc[0]
    X = pd.read_csv(os.path.join(a.results, "features.csv"), index_col=0)
    files = list_mirna_files("TCGA-BLCA")
    expr = filter_and_log(download_rpm(files[files.case.isin(X.index)], a.cache))
    site = cases.set_index("case").site
    fig, ax = plt.subplots(1, 2, figsize=(12, 4.6), gridspec_kw={"width_ratios": [1, 1.4]})
    vals = [(rp.q_fdr < 0.05).sum(), (ra.q_fdr < 0.05).sum()]
    ax[0].bar([t["unadj"], t["adj"]], vals, color=["#9aa3bd", "#e0115f"])
    for i, v in enumerate(vals):
        ax[0].text(i, v + 2, str(v), ha="center", fontsize=16, fontweight="bold")
    ax[0].set_ylim(0, max(vals) * 1.2 + 5); ax[0].set_title(t["nsig"], fontsize=11)
    ax[0].spines[["top", "right"]].set_visible(False)
    cmap = plt.get_cmap("tab10")
    for i, s in enumerate(sorted(site.unique())):
        idx = site.index[site == s]
        ax[1].scatter(X.loc[idx, top.feature], expr.loc[idx, top.mirna], s=30, color=cmap(i), label=s)
    ax[1].set_xlabel(top.feature); ax[1].set_ylabel(f"{top.mirna} (log2 RPM)")
    ax[1].set_title(f"{t['scat']} (rho {top.rho:.2f})", fontsize=11)
    ax[1].legend(fontsize=8, ncol=2, title="site")
    ax[1].spines[["top", "right"]].set_visible(False)
    plt.tight_layout(); plt.savefig(os.path.join(a.out, "site_confounding.png"), dpi=90)


if __name__ == "__main__":
    main()
