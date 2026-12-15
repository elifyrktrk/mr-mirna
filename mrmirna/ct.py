"""CT helpers: DICOM series to NIfTI, organ segmentation and radiomic features."""
import logging
import os

import SimpleITK as sitk


def dicom_to_nifti(series_dir: str, out_path: str) -> str:
    """Read one DICOM series directory and write it as a NIfTI volume."""
    reader = sitk.ImageSeriesReader()
    ids = reader.GetGDCMSeriesIDs(series_dir)
    if not ids:
        raise ValueError(f"no DICOM series in {series_dir}")
    # Take the series with the most slices if the folder holds more than one.
    files = max((reader.GetGDCMSeriesFileNames(series_dir, i) for i in ids), key=len)
    reader.SetFileNames(files)
    sitk.WriteImage(reader.Execute(), out_path)
    return out_path


def segment_organ(ct_path: str, out_path: str, organ: str = "urinary_bladder", fast: bool = True) -> str:
    """Segment one organ with TotalSegmentator (CPU is fine with fast=True)."""
    from totalsegmentator.python_api import totalsegmentator

    tmp_dir = out_path + "_tmp"
    totalsegmentator(ct_path, tmp_dir, fast=fast, roi_subset=[organ], device="cpu", quiet=True)
    os.replace(os.path.join(tmp_dir, f"{organ}.nii.gz"), out_path)
    for f in os.listdir(tmp_dir):
        os.remove(os.path.join(tmp_dir, f))
    os.rmdir(tmp_dir)
    return out_path


def radiomic_features(ct_path: str, mask_path: str, min_voxels: int = 500) -> dict:
    """Original-image pyradiomics features (shape, first order, texture) inside the mask."""
    from radiomics import featureextractor

    logging.getLogger("radiomics").setLevel(logging.ERROR)
    mask = sitk.ReadImage(mask_path)
    n = int(sitk.GetArrayViewFromImage(mask).sum())
    if n < min_voxels:
        raise ValueError(f"mask too small ({n} voxels)")
    ext = featureextractor.RadiomicsFeatureExtractor(
        binWidth=25, resampledPixelSpacing=[1, 1, 1], interpolator="sitkBSpline", label=1)
    ext.disableAllFeatures()
    for cls in ["shape", "firstorder", "glcm", "glrlm", "glszm", "gldm", "ngtdm"]:
        ext.enableFeatureClassByName(cls)
    out = ext.execute(ct_path, mask_path)
    return {k.replace("original_", ""): float(v) for k, v in out.items() if k.startswith("original_")}
