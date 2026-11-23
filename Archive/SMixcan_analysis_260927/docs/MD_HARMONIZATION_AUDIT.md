# Mammographic density allele-harmonization audit

## Finding

The September 2026 mammographic density (MD) analysis passed the MD allele
columns to the reference harmonizer in the wrong order. In the MD summary
statistics, `Allele1` is the effect allele for `Zscore` and `Allele2` is the
non-effect allele. The PLINK marker/reference dosage is oriented to the second
allele in marker IDs such as `1:11548365:G:A_A`. Therefore MD must be supplied
to the harmonizer as non-effect/effect: `Allele2`, then `Allele1`.

The previous call used `Allele1`, then `Allele2`. BCAC is not affected
because its `Baseline.Meta`/`Effect.Meta` order was already passed correctly.

## Correction

The maintained MD call in `scripts/3_run_associations.R` uses:

```r
a1_col = "Allele2"
a2_col = "Allele1"
```

## Primary September-compatible rerun

The primary correction retains the original September fixed regularization
scale `0.1`. This avoids combining the allele correction with a change to the
joint association method.

Validation against the original September table confirms:

- all 237 model/phenotype rows are present;
- input SNP counts match for all 237 rows;
- matched SNP counts match for all 237 rows;
- every corrected `Z_cell_1` is the exact negative of September within
  `1e-12`;
- every corrected `Z_cell_2` is the exact negative of September within
  `1e-12`;
- every `p_cell_1`, `p_cell_2`, and `p_join` is unchanged within
  `1e-12`;
- BCAC overall and subtype results are unchanged.

The allele-orientation correction therefore changes direction only. A
two-sided p-value cannot change solely because its Z-score sign is reversed.

## Primary files

```text
data/derived/md_results_corrected_reg0p1_all_models.csv
data/reference/september_2026_md_wrong_direction_benchmark.csv
results/final_md_scale0p1_20261116/
MD_SMiXcan_delivery_Sinan_20261116_scale0p1/
```

The primary delivery contains separate S-MiXcan and PrediXcan-like tables and
does not include multiple-testing columns.

## Previous scale-0.001 delivery

The November 13 Result3-compatible scale-`0.001` delivery remains unchanged:

```text
MD_SMiXcan_delivery_Sinan_20261113/
results/final_md/
```

Changing the regularization scale from `0.1` to `0.001` changes the
regularized inverse used by cell-type-specific joint tests. It therefore
changes some CTS Z-score magnitudes and p-values and must not be described as a
pure direction correction.

Non-specific and PrediXcan-like models have perfectly collinear prediction
columns and use the separate-model fallback, bypassing the regularized inverse.
Their p-values are unchanged between the two scales.

The full project archive is stored outside GitHub at:

```text
Dropbox/Paper_MiXcan2/Archive/Paper_MiXcan2_local_archive_20261113/
```
