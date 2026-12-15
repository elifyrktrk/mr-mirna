"""Stage 1 of the TCGA-BLCA pilot: bladder radiomics from open CT scans in the NCI Imaging Data Commons.

For each patient, candidate CT series (see --candidates) are tried in order until one contains the
urinary bladder. The bladder is segmented with TotalSegmentator and pyradiomics features are
extracted inside the whole-bladder mask. Results are appended to a CSV, so the run can be resumed.
"""
import argparse
import os
import shutil
import time

import numpy as np
import pandas as pd
import SimpleITK as sitk

from mrmirna.ct import dicom_to_nifti, radiomic_features, segment_organ

MIN_BLADDER_ML = 10.0


def mask_info(mask_path):
    m = sitk.ReadImage(mask_path)
    a = sitk.GetArrayViewFromImage(m)
    ml = float(a.sum()) * np.prod(m.GetSpacing()) / 1000.0
    z = np.where(a.any(axis=(1, 2)))[0]
    touches_edge = bool(len(z) and (z[0] == 0 or z[-1] == a.shape[0] - 1))
    return ml, touches_edge


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--candidates", required=True, help="CSV with PatientID, SeriesInstanceUID, rank")
    ap.add_argument("--dicom", required=True, help="folder laid out as <PatientID>/<SeriesInstanceUID>/")
    ap.add_argument("--work", required=True, help="scratch folder for NIfTI volumes and masks")
    ap.add_argument("--out", required=True, help="output features CSV (appended to)")
    ap.add_argument("--delete-dicom", action="store_true", help="remove each patient's DICOM when done")
    args = ap.parse_args()

    os.makedirs(args.work, exist_ok=True)
    cand = pd.read_csv(args.candidates).sort_values(["PatientID", "rank"])
    done = set(pd.read_csv(args.out).PatientID) if os.path.exists(args.out) else set()

    for pid, rows in cand.groupby("PatientID"):
        if pid in done:
            continue
        rec = {"PatientID": pid, "status": "no_bladder_found"}
        t0 = time.time()
        for _, r in rows.iterrows():
            sdir = os.path.join(args.dicom, pid, r.SeriesInstanceUID)
            ct = os.path.join(args.work, f"{pid}_ct.nii.gz")
            mask = os.path.join(args.work, f"{pid}_bladder.nii.gz")
            try:
                dicom_to_nifti(sdir, ct)
                segment_organ(ct, mask)
                ml, edge = mask_info(mask)
            except Exception as e:  # noqa: BLE001 - keep going on bad series
                print(f"{pid} {r.SeriesInstanceUID[-8:]}: {e}", flush=True)
                continue
            if ml < MIN_BLADDER_ML:
                continue
            rec = {"PatientID": pid, "status": "ok", "SeriesInstanceUID": r.SeriesInstanceUID,
                   "SeriesDescription": r.SeriesDescription, "bladder_ml": round(ml, 1),
                   "mask_touches_edge": edge}
            try:
                rec.update(radiomic_features(ct, mask))
            except Exception as e:  # noqa: BLE001
                rec["status"] = f"radiomics_failed: {e}"
            break
        rec["seconds"] = round(time.time() - t0, 1)
        pd.DataFrame([rec]).to_csv(args.out, mode="a", header=not os.path.exists(args.out), index=False)
        print(pid, rec["status"], rec.get("bladder_ml"), rec["seconds"], flush=True)
        if args.delete_dicom:
            shutil.rmtree(os.path.join(args.dicom, pid), ignore_errors=True)
        for f in os.listdir(args.work):
            if f.startswith(pid) and f.endswith("_ct.nii.gz") and rec["status"] != "ok":
                os.remove(os.path.join(args.work, f))


if __name__ == "__main__":
    main()
