# Reproducing the Current Results

This document describes the two maintained workflows in this repository.
Legacy publication snapshots and superseded result directories are not part of
the active GitHub tree.

## 1. Software

Install R and the MiXcan2 package:

```r
install.packages("remotes")
remotes::install_github("songxiaoyu/MiXcan2", subdir = "Package")
library(MiXcan2)
```

The S-MiXcan workflow also requires the `SMiXcan` package and the R packages
listed in [`SMixcan_analysis_260927/README.md`](SMixcan_analysis_260927/README.md).

## 2. MiXcan2 Individual-Level Workflow

The general scripts are retained under [`scripts/`](scripts/):

1. [`run_ensemble_mixcan2.R`](scripts/run_ensemble_mixcan2.R): train MiXcan2 ensemble prediction models.
2. [`predict_expression.R`](scripts/predict_expression.R): predict cell-type-level GReX in application data.
3. [`association_analysis.R`](scripts/association_analysis.R): test predicted GReX for phenotype association.

These scripts require controlled individual-level genotype, expression,
cell-fraction, covariate, and phenotype data. Those protected datasets are not
distributed through GitHub. Set the input and output paths inside each script
before running it.

## 3. Current S-MiXcan Summary-Statistics Workflow

The complete maintained workflow is under
[`SMixcan_analysis_260927/`](SMixcan_analysis_260927/). Start with its
[`README.md`](SMixcan_analysis_260927/README.md) for input definitions,
configuration, commands, and output descriptions.

Run the full pipeline from the repository root with:

```bash
bash SMixcan_analysis_260927/scripts/run_all.sh
```

The pipeline performs:

1. weight validation;
2. reproducibility-input preparation;
3. LD-reference list preparation and optional reference generation;
4. GWAS preparation and association testing;
5. result combination; and
6. construction and validation of the September-compatible, direction-corrected MD table.

## 4. Final MD Result

The primary reviewable delivery is stored directly in:

```text
SMixcan_analysis_260927/MD_SMiXcan_delivery_Sinan_20261116_scale0p1/
```

It contains:

```text
smixcan_september_direction_corrected_scale0p1_20261116.csv
predixcanlike_september_direction_corrected_scale0p1_20261116.csv
SEPTEMBER_DIRECTION_CORRECTION_GUIDE_20261116.md
```

Supporting validation files are in:

```text
SMixcan_analysis_260927/results/final_md_scale0p1_20261116/
```

This result uses the original September fixed regularization scale `0.1` and
model set. Validation requires all 237 rows to retain identical input and
matched SNP counts and identical two-sided p-values while both cell-specific
Z-scores reverse sign. The final tables include all models from the September
2026 weight table and omit multiple-testing columns.

The previous scale-`0.001` delivery has not been overwritten. It remains at:

```text
SMixcan_analysis_260927/MD_SMiXcan_delivery_Sinan_20261113/
SMixcan_analysis_260927/results/final_md/
```

Changing the regularization scale can alter cell-type-specific joint-test
Z-score magnitudes and p-values. The scale-`0.001` output is therefore retained
as a separate sensitivity result rather than presented as the primary
direction-only September correction.

## 5. Archived Material

Large raw GWAS inputs, superseded outputs, generated PLINK files, and the older
publication snapshot are maintained outside the active GitHub repository. They
are not required to review the final delivery, and adding them back would make
the repository ambiguous and unnecessarily large.

The project-owner archive is stored at:

```text
Dropbox/Paper_MiXcan2/Archive/Paper_MiXcan2_local_archive_20261113/
```
