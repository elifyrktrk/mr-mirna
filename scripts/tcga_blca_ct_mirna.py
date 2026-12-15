"""Stage 2 of the TCGA-BLCA pilot: bladder CT radiomics x miRNA expression.

Joins the radiomic features from tcga_blca_ct_features.py with GDC miRNA-seq (primary tumour,
log2 RPM) and runs Spearman correlations with Benjamini-Hochberg FDR in two sets:
  1. a pre-specified panel of miRNAs often reported in bladder cancer (own FDR), and
  2. all expressed miRNAs (exploratory scan, own FDR).
Each set is run unadjusted and adjusted for the contributing hospital (TCGA tissue source site,
characters 6-7 of the barcode), because both the CT protocol and the patient mix differ by site.
"""
import argparse
import os

import pandas as pd

from mrmirna.gdc import download_rpm, list_mirna_files
from mrmirna.stats import correlate, correlate_adjusted, filter_and_log

# Pre-specified before looking at the data: miRNA families frequently reported in bladder cancer
# (miR-200 family and miR-205: epithelial/luminal state; miR-99a/100, miR-143/145, miR-1/133:
# tumour suppressors; miR-21, miR-182/183/96, miR-221/222, miR-155, miR-210: oncogenic/hypoxia).
PANEL_PREFIXES = ["hsa-mir-21", "hsa-mir-143", "hsa-mir-145", "hsa-mir-200a", "hsa-mir-200b",
                  "hsa-mir-200c", "hsa-mir-141", "hsa-mir-205", "hsa-mir-221", "hsa-mir-222",
                  "hsa-mir-155", "hsa-mir-125b", "hsa-mir-1-", "hsa-mir-133a", "hsa-mir-133b",
                  "hsa-mir-182", "hsa-mir-183", "hsa-mir-96", "hsa-mir-210", "hsa-mir-99a",
                  "hsa-mir-100"]


def in_panel(name: str) -> bool:
    return any(name == p or (name.startswith(p) and (p.endswith("-") or name[len(p)] == "-"))
               for p in PANEL_PREFIXES)


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--features", required=True, help="CSV from tcga_blca_ct_features.py")
    ap.add_argument("--cache", required=True, help="folder for downloaded GDC files")
    ap.add_argument("--out", required=True, help="results folder")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    feat = pd.read_csv(args.features)
    feat = feat[feat.status == "ok"].copy()
    feat["case"] = feat.PatientID.str[:12]
    site = feat.set_index("case").PatientID.str[5:7]
    meta_cols = ["PatientID", "status", "SeriesInstanceUID", "SeriesDescription", "mask_touches_edge",
                 "seconds"]
    meta_cols.append("bladder_ml")
    X = feat.set_index("case").drop(columns=[c for c in meta_cols if c in feat.columns])
    X = X.select_dtypes("number").astype(float)
    X = X.loc[:, X.nunique() > 1]

    files = list_mirna_files("TCGA-BLCA")
    files = files[files.case.isin(X.index)]
    expr = filter_and_log(download_rpm(files, args.cache))
    common = X.index.intersection(expr.index)
    X, expr = X.loc[common], expr.loc[common]
    print(f"patients with CT features and miRNA: {len(common)}; features: {X.shape[1]}; "
          f"expressed miRNAs: {expr.shape[1]}")

    panel = [m for m in expr.columns if in_panel(m)]
    cov = pd.get_dummies(site.loc[common], drop_first=True).astype(float)
    results = {
        "panel": correlate(X, expr[panel]),
        "all": correlate(X, expr),
        "panel_site_adjusted": correlate_adjusted(X, expr[panel], cov),
        "all_site_adjusted": correlate_adjusted(X, expr, cov),
    }
    for name, r in results.items():
        r.to_csv(os.path.join(args.out, f"correlations_{name}.csv.gz"), index=False)
    pd.DataFrame({"case": common, "site": site.loc[common].values}).to_csv(
        os.path.join(args.out, "cases.csv"), index=False)
    X.round(6).to_csv(os.path.join(args.out, "features.csv"))

    for name, r in results.items():
        print(f"[{name}] miRNAs={r.mirna.nunique()} tests={len(r)} p<0.05={int((r.p < 0.05).sum())} "
              f"(expected by chance {0.05 * len(r):.0f}) q<0.05={int((r.q_fdr < 0.05).sum())} "
              f"q<0.10={int((r.q_fdr < 0.10).sum())}")
        print(r.head(5).to_string(index=False))


if __name__ == "__main__":
    main()
