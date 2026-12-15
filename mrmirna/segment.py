"""Brain tumour segmentation with the MONAI `brats_mri_segmentation` model, plus Dice against expert labels.

Input: Medical Segmentation Decathlon (MSD) Task01_BrainTumour layout
  <data>/imagesTr/<case>.nii.gz   4 channels: FLAIR, T1, T1 contrast-enhanced, T2 (co-registered, skull-stripped, 1 mm)
  <data>/labelsTr/<case>.nii.gz   (optional) 1 edema, 2 non-enhancing tumour, 3 enhancing tumour
Output: <out>/<case>_seg.nii.gz (1 edema, 2 tumour core, 3 enhancing tumour) and <out>/results.json

Usage:
  mrmirna-segment --data Task01_BrainTumour --model bundles/brats_mri_segmentation --out out --n 10
"""
import argparse, glob, json, os, time

import nibabel as nib
import numpy as np
import torch
from monai.inferers import SlidingWindowInferer
from monai.networks.nets import SegResNet
from monai.transforms import NormalizeIntensity

MSD_TO_BUNDLE = [2, 1, 3, 0]  # MSD order (FLAIR, T1, T1c, T2) -> model order (T1c, T1, T2, FLAIR)


def load_model(bundle_dir: str) -> torch.nn.Module:
    net = SegResNet(blocks_down=[1, 2, 2, 4], blocks_up=[1, 1, 1], init_filters=16,
                    in_channels=4, out_channels=3, dropout_prob=0.2)
    net.load_state_dict(torch.load(f"{bundle_dir}/models/model.pt", map_location="cpu"))
    return net.eval()


def predict(net: torch.nn.Module, image_4ch: np.ndarray) -> dict:
    """image_4ch: (H, W, D, 4) in MSD channel order. Returns boolean TC/WT/ET masks."""
    x = np.moveaxis(image_4ch.astype(np.float32), -1, 0)[MSD_TO_BUNDLE]
    x = NormalizeIntensity(nonzero=True, channel_wise=True)(torch.from_numpy(x.copy()))[None]
    inferer = SlidingWindowInferer(roi_size=[240, 240, 160], sw_batch_size=1, overlap=0.5)
    with torch.no_grad():
        y = torch.sigmoid(inferer(x, net))[0].numpy() > 0.5
    return {"TC": y[0], "WT": y[1], "ET": y[2]}


def to_label(m: dict) -> np.ndarray:
    lab = np.zeros(m["WT"].shape, np.uint8)
    lab[m["WT"]] = 1; lab[m["TC"]] = 2; lab[m["ET"]] = 3
    return lab


def dice(a: np.ndarray, b: np.ndarray) -> float:
    s = a.sum() + b.sum()
    return float(2 * (a & b).sum() / s) if s else 1.0


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--data", required=True); ap.add_argument("--model", required=True)
    ap.add_argument("--out", required=True); ap.add_argument("--n", type=int, default=10)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    net = load_model(a.model)
    rows = []
    for p in sorted(glob.glob(f"{a.data}/imagesTr/*.nii.gz"))[: a.n]:
        cid = os.path.basename(p)[: -len(".nii.gz")]
        img = nib.load(p)
        t = time.time(); pr = predict(net, np.asarray(img.dataobj)); sec = time.time() - t
        nib.save(nib.Nifti1Image(to_label(pr), img.affine), f"{a.out}/{cid}_seg.nii.gz")
        ml = float(np.prod(img.header.get_zooms()[:3])) / 1000.0
        r = {"case": cid, "seconds": round(sec, 1), "wt_volume_ml_model": round(float(pr["WT"].sum()) * ml, 1)}
        lp = f"{a.data}/labelsTr/{cid}.nii.gz"
        if os.path.exists(lp):
            gt = np.asarray(nib.load(lp).dataobj)
            g = {"WT": gt > 0, "TC": (gt == 2) | (gt == 3), "ET": gt == 3}
            r.update({f"dice_{k}": round(dice(pr[k], g[k]), 3) for k in ("WT", "TC", "ET")})
            r["wt_volume_ml_expert"] = round(float(g["WT"].sum()) * ml, 1)
        rows.append(r); print(r, flush=True)
    json.dump(rows, open(f"{a.out}/results.json", "w"), indent=1)


if __name__ == "__main__":
    main()
