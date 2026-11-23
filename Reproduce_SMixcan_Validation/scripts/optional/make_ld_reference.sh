#!/usr/bin/env bash
# =============================================================================
# OPTIONAL. Build per-gene 1000 Genomes EUR LD references for genes that do not
# yet have one in data/ld_reference/. Only needed if new genes are added to the
# weights; all 21 current genes already have a reference.
#
# Requires plink2 and 1000 Genomes hg38 per-chromosome pgen files:
#   SMIXCAN_PGEN_DIR      folder with chr<N>_hg38.pgen/.pvar   (required)
#   SMIXCAN_EUR_SAMPLES   EUR sample list   (default: $SMIXCAN_PGEN_DIR/eur_ids.txt)
#   SMIXCAN_PSAM_FILE     shared .psam file (default: $SMIXCAN_PGEN_DIR/hg38_corrected.psam)
#   PLINK2_BIN            plink2 binary     (default: plink2 on PATH)
#
# Run from the repository root after step 1:
#   SMIXCAN_PGEN_DIR=/path/to/1kg bash Reproduce_SMixcan_Validation/scripts/optional/make_ld_reference.sh
# =============================================================================
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
WORKFLOW_DIR="$(cd "${SCRIPT_DIR}/../.." && pwd)"
: "${SMIXCAN_PGEN_DIR:?Set SMIXCAN_PGEN_DIR to the folder with chr<N>_hg38.pgen/.pvar files}"
EUR_SAMPLES="${SMIXCAN_EUR_SAMPLES:-${SMIXCAN_PGEN_DIR}/eur_ids.txt}"
PSAM_FILE="${SMIXCAN_PSAM_FILE:-${SMIXCAN_PGEN_DIR}/hg38_corrected.psam}"
PLINK2_BIN="${PLINK2_BIN:-$(command -v plink2 || true)}"
OUTPUT_DIR="${WORKFLOW_DIR}/data/ld_reference"
LIST_DIR="${WORKFLOW_DIR}/work/ld_reference_snplists"
PFILE_LINK_DIR="${WORKFLOW_DIR}/work/plink_pfile_links"
MANIFEST="${LIST_DIR}/missing_reference_manifest.tsv"

# Write one SNP list per gene that lacks a reference
Rscript "${SCRIPT_DIR}/make_ld_snplists.R"

check_local_file() {
  local path="$1"
  if [[ ! -s "${path}" ]]; then
    echo "ERROR: missing or empty input: ${path}" >&2; exit 1
  fi
  # On macOS, cloud-only (Dropbox/iCloud) placeholders have zero allocated blocks
  if [[ "$(uname -s)" == "Darwin" && "$(stat -f '%b' "${path}")" == "0" ]]; then
    echo "ERROR: ${path} is a cloud-only placeholder; download it locally first." >&2; exit 1
  fi
}

check_local_file "${EUR_SAMPLES}"
check_local_file "${PSAM_FILE}"
if [[ -z "${PLINK2_BIN}" || ! -x "${PLINK2_BIN}" ]]; then
  echo "ERROR: plink2 not found. Install it or set PLINK2_BIN." >&2; exit 1
fi
mkdir -p "${OUTPUT_DIR}" "${PFILE_LINK_DIR}"

while IFS=$'\t' read -r gene chr; do
  [[ -z "${gene}" ]] && continue
  source_prefix="${SMIXCAN_PGEN_DIR}/chr${chr}_hg38"
  pgen_prefix="${PFILE_LINK_DIR}/chr${chr}_hg38"
  snplist="${LIST_DIR}/${gene}_snplist.txt"
  output_prefix="${OUTPUT_DIR}/${gene}_eur_hg38"

  check_local_file "${source_prefix}.pgen"
  check_local_file "${source_prefix}.pvar"
  check_local_file "${snplist}"

  # The per-chromosome .psam files in this dataset are empty stubs, so link
  # each chromosome to the shared corrected sample file.
  ln -sfn "${source_prefix}.pgen" "${pgen_prefix}.pgen"
  ln -sfn "${source_prefix}.pvar" "${pgen_prefix}.pvar"
  ln -sfn "${PSAM_FILE}" "${pgen_prefix}.psam"

  echo "Generating EUR reference for ${gene} on chr${chr}"
  "${PLINK2_BIN}" --pfile "${pgen_prefix}" --extract "${snplist}" --keep "${EUR_SAMPLES}" \
    --make-bed --out "${output_prefix}"
  "${PLINK2_BIN}" --bfile "${output_prefix}" --export A --out "${output_prefix}_012"

  if [[ ! -s "${output_prefix}.bim" || ! -s "${output_prefix}_012.raw" ]]; then
    echo "ERROR: reference generation failed for ${gene}" >&2; exit 1
  fi
  rm -f "${output_prefix}.bed" "${output_prefix}.fam" "${output_prefix}"*.log
done < <(tail -n +2 "${MANIFEST}")

echo "Missing references were generated in ${OUTPUT_DIR}."
