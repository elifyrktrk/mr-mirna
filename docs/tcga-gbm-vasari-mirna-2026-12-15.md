# First association analysis: MRI features x miRNA in TCGA-GBM (2026-12-15)

## Data
- **Imaging features:** VASARI features scored by radiologists on pre-operative MRI, published with
  Gutman et al., *Radiology* 2013 (TCIA analysis result "TCGA-GBM-Radiogenomics", file `Gutman2012_Supp.xlsx`,
  sheet `CombinedRadiologyPredictors`). Six features: lesion size (major/minor axis, mm) and the proportion of the
  lesion that is enhancing, non-enhancing, necrotic, and edema (ordinal ranges converted to range midpoints).
- **miRNA:** GDC "miRNA Expression Quantification" (miRNA-seq, reads per million), TCGA-GBM primary tumours.
- **Why not computed radiomics:** TCGA-GBM MR images on TCIA are now under the NIH Controlled Data Access Policy
  (dbGaP authorisation required) and are not in the Imaging Data Commons, so the raw images could not be downloaded.
- **Patients:** 75 with VASARI features (72 after excluding 3 disqualified) ∩ 273 with miRNA-seq = **27 patients**.

## Method
- miRNAs kept if RPM ≥ 10 in at least 50% of patients (264 miRNAs), then log2(RPM + 1).
- Spearman correlation for each of 6 features x 264 miRNAs = 1,584 tests.
- Benjamini-Hochberg FDR across all tests.

## Result
- **No association survives multiple-testing correction** (0 pairs with q < 0.10).
- 87 tests had p < 0.05, versus ~79 expected by chance alone; the p-value histogram is flat (`summary.png`),
  which is what no real signal looks like.
- Strongest pair: PropNecro x hsa-mir-1292, rho = 0.64, p = 0.0003, q = 0.42.

## Interpretation and limits
- With n = 27, a correlation needs |rho| ≥ 0.38 for nominal p < 0.05 but roughly |rho| ≥ 0.71 to survive a
  Bonferroni-level threshold for 1,584 tests. Only very strong effects are detectable at this sample size.
- Six coarse, radiologist-scored features carry far less information than computed radiomics (100+ features).
- This is a negative pilot, not evidence of no association. The pipeline (GDC download, filtering, correlation, FDR)
  is reusable unchanged for larger cohorts or computed radiomics.

## Reproduce
```bash
python scripts/tcga_gbm_vasari_mirna.py --out results/tcga-gbm-vasari-mirna --cache data/cache
python scripts/plot_correlations.py results/tcga-gbm-vasari-mirna
```
