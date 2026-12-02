# S-MiXcan validation analysis

This folder validates the MiXcan2 discovery findings with **summary
statistics** (S-MiXcan). It tests 21 genes with the September 2026 MiXcan2 and
PrediXcan-like prediction weights against public GWAS of mammographic density
(MD: dense area DA, non-dense area NDA, percent density PMD) and breast cancer
(BCAC 2020, overall and five subtypes).

The final MD and breast-cancer results are in [`results/`](results/).

## Quick start

From the repository root:

```bash
bash Reproduce_SMixcan_Validation/run_all.sh
```

Requirements: R with `data.table` and the `SMiXcan` package
<!-- TODO: add SMiXcan install line -->. Python 3 (and `pyliftover`) and
`plink2` are only needed for the optional input-rebuilding scripts.

## Folder layout

```text
Reproduce_SMixcan_Validation/
├── README.md
├── run_all.sh                     Runs steps 1–3
├── scripts/
│   ├── config.R                   All paths and settings (sourced by every step)
│   ├── 01_prepare_weights.R       Check inputs, normalize weights
│   ├── 02_run_associations.R      S-MiXcan tests: MD, BCAC overall, BCAC subtypes
│   ├── 03_write_results.R         Check and write the final MD and BCAC result tables
│   └── optional/                  Only needed if the weights or genes change
│       ├── subset_full_md.py      Rebuild data/gwas_md/ from the full MD GWAS
│       ├── subset_full_bcac.py    Rebuild data/gwas_bcac/ from the full BCAC GWAS
│       ├── make_ld_reference.sh   Build LD references for new genes (plink2)
│       └── make_ld_snplists.R     Helper for make_ld_reference.sh
├── data/                          All inputs
│   ├── weights/                   September 2026 prediction weights (2,226 rows, 21 genes)
│   ├── gwas_md/                   MD GWAS (DA, NDA, PMD), weight SNPs only
│   ├── gwas_bcac/                 BCAC overall + subtype GWAS, weight SNPs only
│   ├── ld_reference/              Per-gene 1000 Genomes EUR LD reference (.bim + _012.raw)
│   └── liftover/                  hg38→hg19 chain file (optional BCAC rebuild only)
├── results/                       Final MD and BCAC result tables
└── work/                          Intermediate files, created by the run, git-ignored
```

## What each step does

| Step | Script | Input | Output |
| --- | --- | --- | --- |
| 1 | `01_prepare_weights.R` | `data/weights/` | `work/weights_normalized.csv`: SNP IDs converted to `chr:pos:ref:alt` (hg38); checks that every input file and LD reference exists |
| 2 | `02_run_associations.R` | step 1, `data/gwas_*`, `data/ld_reference/` | `work/associations/`: `md_results.csv` (237 rows), `bcac_overall_results.csv` (79), `bcac_subtype_results.csv` (395), `all_results.csv` |
| 3 | `03_write_results.R` | `work/associations/{md,bcac_overall,bcac_subtype}_results.csv` | Six tables in `results/` (below) |

In step 2, for each model × gene × outcome, GWAS alleles are aligned to the LD
reference as (non-effect, effect) — `Allele2, Allele1` for MD and
`Baseline.Meta, Effect.Meta` for BCAC — SNPs present in the weights, GWAS and
LD reference are kept, and `SMiXcan::SMiXcan_assoc_test_K()` is run with fixed
regularization scale 0.1. Step 3 checks, for MD, BCAC overall and BCAC
subtypes alike, that every outcome has exactly the 79 models in the weights
file (59 S-MiXcan, 20 PrediXcan-like), that no p-value is missing, and that
non-specific models have identical statistics for both components. It writes
nothing if any check fails.

Settings can be changed with environment variables (see `scripts/config.R`),
e.g. `SMIXCAN_REG_SCALE` for the regularization scale.

## Results (`results/`)

| File | Rows | Contents |
| --- | ---: | --- |
| `smixcan_md_results.csv` | 177 | Epithelial, fibroblast, adipose MiXcan2 models: 21 genes, 59 models × DA/NDA/PMD |
| `predixcanlike_md_results.csv` | 60 | PrediXcan-like (bulk) comparator: 20 genes × DA/NDA/PMD |
| `smixcan_bcac_overall_results.csv` | 59 | MiXcan2 models × overall breast cancer |
| `predixcanlike_bcac_overall_results.csv` | 20 | PrediXcan-like × overall breast cancer |
| `smixcan_bcac_subtype_results.csv` | 295 | MiXcan2 models × 5 subtypes (Luminal A, Luminal B, Luminal B HER2-negative, HER2-enriched, triple-negative) |
| `predixcanlike_bcac_subtype_results.csv` | 100 | PrediXcan-like × 5 subtypes |

All six tables have the same columns:

| Column | Meaning |
| --- | --- |
| `analysis` | `MD`, `BCAC_overall`, or `BCAC_subtype` |
| `outcome` | DA, NDA, PMD; `Breast_cancer`; or the subtype name |
| `model_type` | Cell type of the prediction model (`epithelial`, `fibroblast`, `adipose`, `predixcanlike`) |
| `training_model_type` | `CellTypeSpecific` (different weights per cell component) or `NonSpecific` (same weight for both) |
| `input_snp_num` / `matched_snp_num` | SNPs in the model / SNPs also in the GWAS and LD reference |
| `Z_cell_1`, `p_cell_1` | Association of the cell type of interest (positive Z = higher predicted expression, higher MD or higher breast-cancer risk) |
| `Z_cell_2`, `p_cell_2` | Association of the remaining cell types |
| `p_join` | Joint test of both components; the main p-value |

No multiple-testing correction is applied. For `NonSpecific` and PrediXcan-like
models the two components are identical, so `Z_cell_1 = Z_cell_2` and
`p_cell_1 = p_cell_2 = p_join`.

BCAC overall uses the log-odds ratio and its SE (106,278 cases, 91,477
controls); BCAC subtypes use Z-scores.

**MD summary.** Of the 177 S-MiXcan rows, 60 have `p_join < 0.05` and 27 have
`p_join < 0.001` (21 of the 60 PrediXcan-like rows have `p < 0.05`). The
strongest associations are with NDA for ENSG00000183779.6 (fibroblast and
epithelial cell-type-specific models, `p_join` 2.3e-24 and 8.6e-17) and
ENSG00000236036.1 (adipose, 4.5e-19), and with DA for ENSG00000232871.8
(all three non-specific models, `p_join` ≈ 1e-11, negative direction).

**Breast-cancer summary.** For overall breast cancer, 17 of 59 S-MiXcan rows
have `p_join < 0.05` and 13 have `p_join < 0.001` (8 of 20 PrediXcan-like rows
have `p < 0.05`). The strongest is again ENSG00000183779.6 (fibroblast and
epithelial cell-type-specific models, `p_join` 2.6e-19 and 1.5e-12, positive
direction), followed by ENSG00000140400.16 (non-specific, ≈ 4e-6, negative)
and ENSG00000226445.1 (non-specific, ≈ 1e-5, positive). Across the five
subtypes, 50 of 295 S-MiXcan rows have `p_join < 0.05` and 14 have
`p_join < 0.001` (19 of 100 PrediXcan-like rows have `p < 0.05`); the strongest
is ENSG00000183779.6 with Luminal A (fibroblast, 2.2e-9).
