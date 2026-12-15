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


def correlate_adjusted(features: pd.DataFrame, expr: pd.DataFrame, covariates: pd.DataFrame) -> pd.DataFrame:
    """Partial Spearman correlation: rank both sides, regress out covariates, correlate the residuals.

    covariates holds numeric columns (one-hot encode categories first); p-values use n - 2 - k degrees
    of freedom. Benjamini-Hochberg FDR across all tests.
    """
    from scipy import stats

    common = features.index.intersection(expr.index).intersection(covariates.index)
    f, e, c = features.loc[common], expr.loc[common], covariates.loc[common]
    Z = np.column_stack([np.ones(len(common)), c.to_numpy(dtype=float)])
    proj = Z @ np.linalg.pinv(Z)

    def resid(v):
        r = stats.rankdata(v)
        return r - proj @ r

    rf = {fc: resid(f[fc].to_numpy()) for fc in f.columns}
    re_ = {mc: resid(e[mc].to_numpy()) for mc in e.columns}
    dof = len(common) - 2 - c.shape[1]
    rows = []
    for fc, a in rf.items():
        for mc, b in re_.items():
            den = np.sqrt((a @ a) * (b @ b))
            if den == 0:
                continue
            r = float(a @ b / den)
            t = r * np.sqrt(dof / max(1e-12, 1 - r * r))
            rows.append({"feature": fc, "mirna": mc, "n": len(common), "rho_partial": r,
                         "p": 2 * stats.t.sf(abs(t), dof)})
    out = pd.DataFrame(rows)
    out["q_fdr"] = multipletests(out["p"], method="fdr_bh")[1]
    return out.sort_values("p").reset_index(drop=True)
