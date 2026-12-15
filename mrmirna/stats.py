"""Association testing between image features and miRNA expression."""
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
from statsmodels.stats.multitest import multipletests


def filter_and_log(rpm: pd.DataFrame, min_rpm: float = 10.0, min_frac: float = 0.5) -> pd.DataFrame:
    """Keep miRNAs with RPM >= min_rpm in at least min_frac of samples; return log2(RPM + 1)."""
    keep = (rpm >= min_rpm).mean() >= min_frac
    return np.log2(rpm.loc[:, keep] + 1)


def correlate(features: pd.DataFrame, expr: pd.DataFrame) -> pd.DataFrame:
    """Spearman correlation for every feature x miRNA pair, with Benjamini-Hochberg FDR across all tests."""
    common = features.index.intersection(expr.index)
    f, e = features.loc[common], expr.loc[common]
    rows = []
    for fc in f.columns:
        x = f[fc]
        ok = x.notna()
        for mc in e.columns:
            rho, p = spearmanr(x[ok], e.loc[ok, mc])
            rows.append({"feature": fc, "mirna": mc, "n": int(ok.sum()), "rho": rho, "p": p})
    out = pd.DataFrame(rows).dropna(subset=["p"])
    out["q_fdr"] = multipletests(out["p"], method="fdr_bh")[1]
    return out.sort_values("p").reset_index(drop=True)
