#!/usr/bin/env bash
# Sequentially execute Phase 1-2 notebooks in-place using nbconvert.
# 08_capstone.ipynb is intentionally skipped (it's a student-facing skeleton
# with TODOs that don't execute).
set -euo pipefail

cd "$(dirname "$0")"

# Activate the conda env
source "$(conda info --base)/etc/profile.d/conda.sh"
conda activate sc-tutorial

NOTEBOOKS=(
  "00_intro.ipynb"
  "01_qc.ipynb"
  "02_norm_hvg.ipynb"
  "03_pca_neighbors.ipynb"
  "04_batch.ipynb"
  "05_clustering_markers.ipynb"
  "06_annotation.ipynb"
  "07_trajectory.ipynb"
)

for nb in "${NOTEBOOKS[@]}"; do
  echo ""
  echo "=================================================="
  echo "▶ Running $nb"
  echo "=================================================="
  START=$(date +%s)
  jupyter nbconvert \
    --to notebook --execute --inplace \
    --ExecutePreprocessor.timeout=3600 \
    "notebooks/$nb" 2>&1 | tail -5
  END=$(date +%s)
  echo "✓ $nb finished in $((END - START))s"
done

echo ""
echo "=================================================="
echo "All Phase 1-2 notebooks executed successfully."
echo "08_capstone.ipynb skipped (student-facing skeleton)."
echo "=================================================="
