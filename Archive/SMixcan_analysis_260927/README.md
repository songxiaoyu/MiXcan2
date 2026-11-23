# S-MiXcan analysis with updated prediction weights

This directory contains the current, reviewable S-MiXcan workflow for the
September 2026 prediction weights. Historical caches and large raw downloads
are not part of the active GitHub project.

## Primary collaborator delivery

The primary correction for Joe is:

```text
MD_SMiXcan_delivery_Sinan_20261116_scale0p1/
```

It contains:

- `smixcan_september_direction_corrected_scale0p1_20261116.csv`
- `predixcanlike_september_direction_corrected_scale0p1_20261116.csv`
- `SEPTEMBER_DIRECTION_CORRECTION_GUIDE_20261116.md`

This delivery keeps the September fixed regularization scale `0.1`, prediction
weights, SNP inputs, matched SNP sets, and LD references unchanged. Across all
237 rows, the corrected Z-scores are exact negatives of September and all
two-sided p-values are identical.

Composition:

| Model group | Genes | Models | Rows across DA/NDA/PMD |
|---|---:|---:|---:|
| Epithelial, fibroblast, and adipose S-MiXcan | 21 | 59 | 177 |
| PrediXcan-like comparator | 20 | 20 | 60 |
| Total | 21 | 79 | 237 |

Neither table applies multiple-testing correction.

## Previous delivery retained

The November 13 scale-`0.001` Result3-compatible delivery remains unchanged at:

```text
MD_SMiXcan_delivery_Sinan_20261113/
```

Its supporting result files are retained under
`results/final_md/`. It is a separate method/sensitivity result and
is not the primary September correction.

## Project layout

```text
SMixcan_analysis_260927/
  README.md
  docs/
    WORKFLOW.md
    MD_HARMONIZATION_AUDIT.md
    RESULT3_DIRECTION_CORRECTED_WORKFLOW.md
  scripts/
    1_validate_weights.R
    2_download_reproducibility_inputs.R
    2b_prepare_ld_reference_lists.R
    2c_generate_missing_ld_reference.sh
    2d_prepare_full_bcac.py
    2e_prepare_full_md.py
    3_run_associations.R
    4_combine_results.R
    5_build_final_md_result.R
    config.R
    run_all.sh
  inputs/
  data/
  results/
    final_md_scale0p1_20261116/  Primary scale-0.1 correction
    final_md/                    Previous scale-0.001 result, unchanged
  MD_SMiXcan_delivery_Sinan_20261116_scale0p1/
  MD_SMiXcan_delivery_Sinan_20261113/
```

## Run

From the repository root:

```bash
bash SMixcan_analysis_260927/scripts/run_all.sh
```

The default regularization is fixed scale `0.1`. Intermediate outputs are
written to ignored directories under `work/` and `results/current_run/`.
The primary corrected MD tables are written to
`results/final_md_scale0p1_20261116/` and copied
to the November 16 collaborator delivery.

To rebuild only the primary corrected MD tables:

```bash
Rscript SMixcan_analysis_260927/scripts/5_build_final_md_result.R
```

Step 5 validates exact model coverage, SNP counts, p-value preservation, and
Z-score reversal against the original September table and stops if any check
fails.

## Documentation

- [Current workflow](docs/WORKFLOW.md)
- [MD harmonization audit](docs/MD_HARMONIZATION_AUDIT.md)
- [Previous Result3 scale-0.001 workflow](docs/RESULT3_DIRECTION_CORRECTED_WORKFLOW.md)
- [Primary September correction guide](MD_SMiXcan_delivery_Sinan_20261116_scale0p1/SEPTEMBER_DIRECTION_CORRECTION_GUIDE_20261116.md)

## Inputs retained in Git

- September 2026 weights;
- compact MD and BCAC analysis inputs;
- per-gene 1000 Genomes EUR `.bim` and `_012.raw` files;
- original September wrong-direction benchmark;
- corrected scale-`0.1` MD input used to build the primary tables;
- previous scale-`0.001` input and Result3 benchmark.

Complete raw GWAS downloads and generated caches are intentionally excluded.
