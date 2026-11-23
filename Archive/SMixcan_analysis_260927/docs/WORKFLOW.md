# Current workflow

This document describes the active S-MiXcan workflow using the September 2026
prediction weights.

## Primary MD correction

The primary mammographic-density correction keeps the complete September
analysis setting:

- September 2026 prediction weights;
- the same SNP inputs and matched SNP sets;
- the same per-gene EUR LD references;
- fixed regularization scale `0.1`;
- corrected MD effect/non-effect allele orientation.

This isolates the harmonization correction. Across all 237 rows, input and
matched SNP counts and two-sided p-values are identical to September, while
both cell-component Z-scores are exact negatives of the September values.

The previous scale-`0.001` Result3-compatible delivery is retained separately
and is not overwritten.

## Directory layout

```text
SMixcan_analysis_260927/
  README.md
  docs/                              Method and audit documentation
  scripts/                           Executable workflow, Steps 1-5
  inputs/                            September 2026 prediction weights
  data/                              Compact inputs and EUR LD references
  results/final_md_scale0p1_20261116/ Primary scale-0.1 corrected result
  results/final_md/                   Previous scale-0.001 result, unchanged
  MD_SMiXcan_delivery_Sinan_20261116_scale0p1/
  MD_SMiXcan_delivery_Sinan_20261113/
```

Generated intermediate files are written to `work/` and
`results/current_run/`; both are ignored by Git.

## Inputs

Prediction weights:

```text
inputs/mixcan_predixcan_weights_v3_2026-09-21.csv
```

The primary Step 5 inputs are:

```text
data/derived/md_results_corrected_reg0p1_all_models.csv
data/reference/september_2026_md_wrong_direction_benchmark.csv
```

The repository also includes compact DA, NDA, PMD, BCAC overall, and BCAC
subtype inputs and per-gene `.bim` and `_012.raw` EUR reference files for all
21 genes.

## Run the complete workflow

From the repository root:

```bash
bash SMixcan_analysis_260927/scripts/run_all.sh
```

The runner performs:

1. weight validation and normalization;
2. reproducibility-input checks;
3. MD, BCAC overall, and BCAC subtype association analysis;
4. combination of association outputs;
5. construction and validation of the scale-`0.1` September-compatible MD
   correction.

The default association setting is fixed regularization scale `0.1`.

## Run individual steps

```bash
Rscript SMixcan_analysis_260927/scripts/1_validate_weights.R
Rscript SMixcan_analysis_260927/scripts/2_download_reproducibility_inputs.R
Rscript SMixcan_analysis_260927/scripts/2b_prepare_ld_reference_lists.R
bash SMixcan_analysis_260927/scripts/2c_generate_missing_ld_reference.sh
python3 SMixcan_analysis_260927/scripts/2d_prepare_full_bcac.py
python3 SMixcan_analysis_260927/scripts/2e_prepare_full_md.py
Rscript SMixcan_analysis_260927/scripts/3_run_associations.R
Rscript SMixcan_analysis_260927/scripts/4_combine_results.R
Rscript SMixcan_analysis_260927/scripts/5_build_final_md_result.R
```

Steps 2b and 2c are only needed after adding genes without an LD reference.
Steps 2d and 2e are only needed when rebuilding compact inputs from complete
GWAS files.

## Outputs

Association outputs from a fresh run:

```text
results/current_run/
  md_results.csv
  bcac_overall_results.csv
  bcac_subtype_results.csv
  all_results.csv
  weight_coverage_manifest.csv
```

Primary corrected MD outputs:

```text
results/final_md_scale0p1_20261116/
  smixcan_september_direction_corrected_scale0p1.csv
  predixcanlike_september_direction_corrected_scale0p1.csv
  september_direction_validation.csv
  validation_summary.csv
```

The S-MiXcan table contains 177 rows for epithelial, fibroblast, and adipose
models. The separate PrediXcan-like comparator contains 60 rows. Neither table
contains multiple-testing columns.

## Acceptance criteria

For all 237 rows:

- input SNP counts equal September;
- matched SNP counts equal September;
- `p_cell_1`, `p_cell_2`, and `p_join` equal September within `1e-12`;
- corrected `Z_cell_1` equals negative September `Z_cell_1` within `1e-12`;
- corrected `Z_cell_2` equals negative September `Z_cell_2` within `1e-12`.

Step 5 enforces these checks and stops if any criterion fails.
