"""First association analysis: VASARI MRI features (Gutman et al. 2012) x miRNA-seq (GDC) in TCGA-GBM.

TCGA-GBM MR images are under NIH controlled access on TCIA, so this uses the openly published,
radiologist-scored MRI features from the TCGA-GBM-Radiogenomics analysis result instead of computed radiomics.

Usage: python scripts/tcga_gbm_vasari_mirna.py --out results/tcga-gbm-vasari-mirna --cache data/gdc
"""
import argparse
import os
import re

import pandas as pd
import requests

from mrmirna.gdc import download_rpm, list_mirna_files
from mrmirna.stats import correlate, filter_and_log

VASARI_URL = "https://www.cancerimagingarchive.net/wp-content/uploads/Gutman2012_Supp.xlsx"


def pct_midpoint(v):
    """'06-33%' -> 19.5, '0' -> 0; numbers pass through."""
    if isinstance(v, (int, float)):
        return float(v)
    m = re.match(r"\s*(\d+)\s*-\s*(\d+)\s*%?", str(v))
    if m:
        return (int(m.group(1)) + int(m.group(2))) / 2
    try:
        return float(str(v).strip().rstrip("%"))
    except ValueError:
        return float("nan")


def load_vasari(cache: str) -> pd.DataFrame:
    path = os.path.join(cache, "Gutman2012_Supp.xlsx")
    if not os.path.exists(path):
        os.makedirs(cache, exist_ok=True)
        open(path, "wb").write(requests.get(VASARI_URL, timeout=120).content)
    v = pd.read_excel(path, "CombinedRadiologyPredictors", header=1)
    v = v[v["Case"].astype(str).str.startswith("TCGA")]
    v = v[~v.iloc[:, -1].astype(str).str.contains("disqualified", case=False)]
    feats = ["LesionSizeMajor", "LesionSizeMinor", "PropEnhance", "PropnCET", "PropNecro", "PropEdema"]
    out = v.set_index("Case")[feats].map(pct_midpoint)
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", required=True); ap.add_argument("--cache", required=True)
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    feats = load_vasari(a.cache)
    files = list_mirna_files("TCGA-GBM")
    files = files[files["case"].isin(feats.index)]
    rpm = download_rpm(files, os.path.join(a.cache, "mirna"))
    expr = filter_and_log(rpm)
    feats = feats.loc[feats.index.intersection(expr.index)]
    print(f"patients: {len(feats)}, features: {feats.shape[1]}, miRNAs after filtering: {expr.shape[1]}")
    res = correlate(feats, expr)
    res.to_csv(os.path.join(a.out, "correlations.csv"), index=False)
    feats.to_csv(os.path.join(a.out, "features.csv"))
    n_tests = len(res)
    print(f"tests: {n_tests}; p<0.05: {(res.p < 0.05).sum()} (expected by chance ~{0.05 * n_tests:.0f}); "
          f"q<0.05: {(res.q_fdr < 0.05).sum()}; q<0.10: {(res.q_fdr < 0.10).sum()}")
    print(res.head(15).to_string(index=False))


if __name__ == "__main__":
    main()
