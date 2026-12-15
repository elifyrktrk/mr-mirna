# mr-mirna

A multimodal analysis pipeline that combines features extracted from MRI with miRNA results.

**Research question:** is there a significant association between quantitative MRI features and a patient's miRNA profile,
and does a model using both predict better than either alone?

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
| DICOM → NIfTI, preprocessing | ⏳ |
| Radiomics (pyradiomics) | ⏳ |
| miRNA data (GDC) + statistics | ⏳ |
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

No GPU required; ~8 seconds per case on CPU.

## Data rule

Patient data (DICOM, NIfTI, miRNA tables) must **never** be committed. `.gitignore` keeps them out.
Real patient data is processed only on local disk, after ethics board and data-protection (KVKK) approval.

## Model licences

- MONAI `brats_mri_segmentation`: Apache 2.0 (trained on BraTS 2018).
