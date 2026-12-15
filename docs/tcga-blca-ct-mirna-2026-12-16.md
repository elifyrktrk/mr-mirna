# Pilot 2: bladder CT radiomics x miRNA (TCGA-BLCA, 2026-12-16)

**Question (sub-question 1):** are CT radiomic features of the bladder associated with the tumour's
miRNA expression?

## Data
- **CT:** TCGA-BLCA collection in the [NCI Imaging Data Commons](https://portal.imaging.datacommons.cancer.gov/)
  (open access). 107 patients have CT; one series per patient was used.
- **miRNA:** TCGA-BLCA miRNA-seq from the [NCI GDC](https://portal.gdc.cancer.gov/projects/TCGA-BLCA),
  primary tumour, reads per million. miRNAs kept if RPM >= 10 in >= 50% of patients (220), log2(RPM + 1).

## Pipeline
1. `scripts/select_blca_series.py`: up to 3 candidate axial series per patient (266 series, 30.5 GB).
2. `scripts/tcga_blca_ct_features.py`: DICOM -> NIfTI, TotalSegmentator (`--fast`, CPU) urinary bladder,
   first candidate with a bladder >= 10 ml is used; pyradiomics original-image features
   (shape, first order, GLCM, GLRLM, GLSZM, GLDM, NGTDM; 1 mm isotropic resampling, bin width 25).
   About 42 s per patient on 4 CPU cores, 1.3 h in total.
3. `scripts/tcga_blca_ct_mirna.py`: Spearman correlation and Benjamini-Hochberg FDR in two sets,
   each unadjusted and adjusted for hospital (partial Spearman with TCGA tissue-source-site dummies).
4. `scripts/plot_blca.py`: figures.

## Result
- Bladder found in 100/106 patients (6 scans did not reach the pelvis); volume median 173 ml
  (20-670 ml). 99 patients had both CT features and miRNA; 107 features.

| Test set | Tests | p < 0.05 (chance) | FDR q < 0.05 |
|---|---|---|---|
| Bladder miRNA panel (19 miRNAs), unadjusted | 2,033 | 524 (102) | **113** |
| Bladder miRNA panel, adjusted for hospital | 2,033 | 328 (102) | **0** |
| All 220 miRNAs, unadjusted | 23,540 | 2,941 (1,177) | 0 |
| All 220 miRNAs, adjusted for hospital | 23,540 | 1,406 (1,177) | 0 |

The unadjusted panel hits (mostly texture features x miR-200 family, miR-96, miR-210) are explained
by the hospital: both the texture features (Kruskal-Wallis p ~ 1e-7) and the miRNAs (p 0.0002-0.04)
differ by contributing site, and the association disappears once site is adjusted for. Scanner and
protocol (contrast phase, slice thickness, delayed images with contrast in the bladder) vary by site,
and so may the patient mix.

![site confounding](../results/tcga-blca-ct-mirna/site_confounding.png)
![bladder masks](../results/tcga-blca-ct-mirna/bladder_masks.png)

## Limitations
- **Whole-bladder mask, not tumour.** No open model segments bladder tumours on CT; urine, wall and
  contrast dominate the features. A tumour mask (manual or a trained model) is the main next step.
- Heterogeneous protocols: contrast and non-contrast, different phases and slice thicknesses. No
  intensity harmonisation (e.g. ComBat) yet.
- n = 99; features are highly correlated, so the excess of nominal p-values is not evidence on its own.
- The adjusted p-values still show some excess in the panel (328 vs 102); worth a follow-up with
  tumour masks and harmonisation, not a finding.

## Reproduce
```bash
python scripts/select_blca_series.py --out cand.csv --dicom data/blca_dicom
python scripts/tcga_blca_ct_features.py --candidates cand.csv --dicom data/blca_dicom \
    --work data/blca_nii --out features_raw.csv --delete-dicom
python scripts/tcga_blca_ct_mirna.py --features features_raw.csv --cache data/cache/mirna_blca \
    --out results/tcga-blca-ct-mirna
python scripts/plot_blca.py results/tcga-blca-ct-mirna data/blca_nii data/cache/mirna_blca results/tcga-blca-ct-mirna
```
pyradiomics has no wheel for Python 3.13 yet; install it from source:
`pip install git+https://github.com/AIM-Harvard/pyradiomics`.
