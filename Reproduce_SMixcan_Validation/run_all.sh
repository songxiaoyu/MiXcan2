#!/usr/bin/env bash
# =============================================================================
# Run the complete S-MiXcan validation pipeline:
#   1. prepare and check the prediction weights
#   2. S-MiXcan association tests (MD, BCAC overall, BCAC subtypes)
#   3. check and write the final MD and BCAC result tables
#
# Optional input rebuilding runs first only if the full GWAS folders are given:
#   SMIXCAN_FULL_BCAC_DIR=...  rebuild data/gwas_bcac/ from the full BCAC files
#   SMIXCAN_FULL_MD_DIR=...    rebuild data/gwas_md/   from the full MD files
#
# Run from anywhere:
#   bash Reproduce_SMixcan_Validation/run_all.sh
# =============================================================================
set -euo pipefail

WORKFLOW_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
SCRIPTS="${WORKFLOW_DIR}/scripts"
PYTHON_BIN="${PYTHON_BIN:-python3}"

Rscript "${SCRIPTS}/01_prepare_weights.R"

if [[ -n "${SMIXCAN_FULL_BCAC_DIR:-}" ]]; then
  "${PYTHON_BIN}" "${SCRIPTS}/optional/subset_full_bcac.py"
fi
if [[ -n "${SMIXCAN_FULL_MD_DIR:-}" ]]; then
  "${PYTHON_BIN}" "${SCRIPTS}/optional/subset_full_md.py"
fi

Rscript "${SCRIPTS}/02_run_associations.R"
Rscript "${SCRIPTS}/03_write_results.R"

echo "Association results : ${WORKFLOW_DIR}/work/associations/"
echo "Final results       : ${WORKFLOW_DIR}/results/"
