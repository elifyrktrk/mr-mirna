"""For each case, the axial slice with the largest tumour area: FLAIR + model mask (colour) + expert outline (white).

Usage: mrmirna-figure --data Task01_BrainTumour --out out --png slices.png
"""
import argparse, json, math

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import nibabel as nib
import numpy as np
from matplotlib.colors import ListedColormap

CMAP = ListedColormap([(0, 0, 0, 0), (1, .85, 0, .45), (1, .45, 0, .6), (.9, 0, .35, .75)])


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--data", required=True); ap.add_argument("--out", required=True); ap.add_argument("--png", required=True)
    a = ap.parse_args()
    rows = json.load(open(f"{a.out}/results.json"))
    cols = min(5, len(rows)); nr = math.ceil(len(rows) / cols)
    fig, axs = plt.subplots(nr, cols, figsize=(3.4 * cols, 3.8 * nr), facecolor="black", squeeze=False)
    for ax in axs.flat: ax.axis("off")
    for ax, r in zip(axs.flat, rows):
        c = r["case"]
        img = np.asarray(nib.load(f"{a.data}/imagesTr/{c}.nii.gz").dataobj)[..., 0]
        pr = np.asarray(nib.load(f"{a.out}/{c}_seg.nii.gz").dataobj)
        try:
            gt = np.asarray(nib.load(f"{a.data}/labelsTr/{c}.nii.gz").dataobj)
        except FileNotFoundError:
            gt = None
        ref = gt if gt is not None else pr
        z = int(np.argmax((ref > 0).sum((0, 1))))
        ax.imshow(np.rot90(img[:, :, z]), cmap="gray")
        ax.imshow(np.rot90(pr[:, :, z]), cmap=CMAP, vmin=0, vmax=3, interpolation="nearest")
        if gt is not None:
            ax.contour(np.rot90(gt[:, :, z] > 0), levels=[.5], colors="white", linewidths=1)
        t = f"{c}" + (f"  Dice WT {r['dice_WT']:.2f}" if "dice_WT" in r else "")
        ax.set_title(t, color="white", fontsize=11)
    fig.suptitle("Colour = model (yellow edema, orange core, pink enhancing) · white line = expert", color="white")
    plt.tight_layout(); plt.savefig(a.png, dpi=90, facecolor="black")


if __name__ == "__main__":
    main()
