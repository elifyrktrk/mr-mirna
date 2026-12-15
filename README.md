# mr-mirna

A multimodal analysis pipeline that combines features extracted from MRI with miRNA results.

## Research Question

**Primary question:** In patients with [tumor type], are MRI radiomic features associated with the tumor's miRNA expression profile, and does combining MRI and miRNA data predict [clinical outcome] better than either modality alone?

### Sub-questions

1. **Association:** Which radiomic features show significant correlations with which miRNAs? (Correlation analysis with p-values and multiple-testing correction, e.g. Benjamini–Hochberg FDR.)
2. **Prediction:** Can MRI predict whether a given miRNA is highly or lowly expressed?
3. **Fusion:** Does a multimodal model (MRI + miRNA) improve prediction of survival, stage, or treatment response compared with single-modality models?

## Pipeline

```
MRI (DICOM) → NIfTI + preprocessing → segmentation → radiomics ─┐
                                                                ├→ statistics (correlation, FDR) → fusion model
miRNA results ──────────────────────────────────────────────────┘
LLM (API): literature summaries, explanations, baseline for comparison
```

| Step | Status |
|---|---|
| Segmentation (MONAI BraTS) | ✅ dry run works, see `docs/dryrun-2026-12-15.md` |
| DICOM → NIfTI, preprocessing | ✅ CT (TCGA-BLCA), `mrmirna/ct.py` |
| Radiomics (pyradiomics) | ✅ whole-bladder CT radiomics, 100 TCGA-BLCA patients |
| miRNA data (GDC) + statistics | ✅ first pilot (27 TCGA-GBM patients, VASARI features), see `docs/tcga-gbm-vasari-mirna-2026-12-15.md`; second pilot (99 TCGA-BLCA patients, CT radiomics, hospital-adjusted), see `docs/tcga-blca-ct-mirna-2026-12-16.md` |
| Fusion model | ⏳ |
| LLM comparison | ⏳ |

## Setup and dry run

```bash
python -m venv .venv && source .venv/bin/activate   # Windows: .venv\Scripts\activate
pip install -e .
bash scripts/download_dryrun_data.sh                # model + MSD Task01 (7.6 GB)
mrmirna-segment --data data/Task01_BrainTumour --model bundles/brats_mri_segmentation --out out --n 10
mrmirna-figure  --data data/Task01_BrainTumour --out out --png slices.png
```

~8 seconds per case on CPU.

## Data rule

Patient data (DICOM, NIfTI, miRNA tables) must **never** be committed. `.gitignore` keeps them out.
Real patient data is processed only on local disk, after ethics board and data-protection (KVKK) approval.

## Model licences

- MONAI `brats_mri_segmentation`: Apache 2.0 (trained on BraTS 2018).
