# September 2026 MD results with corrected direction

## Purpose

This delivery corrects the mammographic-density effect-allele orientation in
the September 2026 results without changing the analysis setting.

The September run used fixed regularization scale `0.1`. This correction keeps
that scale, the September prediction weights, the SNP inputs, the matched SNP
sets, and the LD references unchanged. Therefore, the only statistical change
is reversal of the incorrectly oriented Z-scores.

The previous November 13 scale-`0.001` delivery remains available separately
and has not been overwritten.

## Result files

```text
smixcan_september_direction_corrected_scale0p1_20261116.csv
predixcanlike_september_direction_corrected_scale0p1_20261116.csv
```

The first table contains 177 epithelial, fibroblast, and adipose S-MiXcan
rows for 21 genes. The second contains 60 PrediXcan-like rows for 20 genes.
No multiple-testing columns are added.

PrediXcan-like models use identical weights in the two stored weight columns,
so `Z_cell_1 = Z_cell_2` and `p_cell_1 = p_cell_2 = p_join` in every row.

## Validation against September

All 237 rows were matched to the original September result using:

```text
outcome + model_type + gene_id + training_model_type
```

The validation requires:

- identical input SNP counts for all 237 rows;
- identical matched SNP counts for all 237 rows;
- corrected `Z_cell_1 = -September Z_cell_1` within `1e-12`;
- corrected `Z_cell_2 = -September Z_cell_2` within `1e-12`;
- identical `p_cell_1`, `p_cell_2`, and `p_join` within `1e-12`.

Step 5 stops with an error if any requirement fails.

## Reproduce

From the repository root:

```bash
Rscript SMixcan_analysis_260927/scripts/5_build_final_md_result.R
```

The active outputs are written to:

```text
SMixcan_analysis_260927/results/final_md/
SMixcan_analysis_260927/MD_SMiXcan_delivery_Sinan_20261116_scale0p1/
```

The compact inputs used by Step 5 are:

```text
data/derived/md_results_corrected_reg0p1_all_models.csv
data/reference/september_2026_md_wrong_direction_benchmark.csv
```

## Why the scale-0.001 results differ

Regularization is applied during the joint association test by adding the
scale to the diagonal of the predicted-expression correlation matrix before
inversion. Changing the scale from `0.1` to `0.001` changes some
cell-type-specific Z-scores and p-values. It is therefore a method change, not
a direction-only correction.

Non-specific and PrediXcan-like models use perfectly collinear prediction
columns and enter the separate-model fallback, bypassing the regularized
inverse. Their p-values consequently did not change between the two scales.
