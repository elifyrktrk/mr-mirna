#!/usr/bin/env bash
# Downloads the model and dry-run data. Usage: bash scripts/download_dryrun_data.sh
set -euo pipefail
mkdir -p bundles data
curl -L -o bundles/brats.zip https://github.com/Project-MONAI/model-zoo/releases/download/hosting_storage_v1/brats_mri_segmentation_v0.4.8.zip
(cd bundles && unzip -q -o brats.zip && rm brats.zip)
# MSD Task01_BrainTumour (7.6 GB). If slow, use parallel download, e.g. aria2c -x 16.
curl -L -o data/Task01_BrainTumour.tar https://msd-for-monai.s3-us-west-2.amazonaws.com/Task01_BrainTumour.tar
tar -xf data/Task01_BrainTumour.tar -C data --wildcards "Task01_BrainTumour/dataset.json" \
  "Task01_BrainTumour/*/BRATS_00[1-9].nii.gz" "Task01_BrainTumour/*/BRATS_010.nii.gz"
