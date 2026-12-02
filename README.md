# MiXcan2: Cell-Type-Aware TWAS with Bulk Tissue Data

MiXcan2 builds cell-type-level gene-expression prediction models from bulk
tissue, predicts cell-type-level genetically regulated expression (GReX) in new
samples, and tests it for association with a phenotype. It extends
[MiXcan](https://www.nature.com/articles/s41467-023-35888-4) with an ensemble
(bootstrap-aggregated) model-fitting step.

This repository contains the R package and the code for the two analyses in
the paper:

| Folder | Contents |
| --- | --- |
| [`Package/`](Package/) | The `MiXcan2` R package. |
| [`Reproduce_Discovery_Analysis/`](Reproduce_Discovery_Analysis/) | Discovery analysis with individual-level data: train MiXcan2 models in GTEx breast tissue, predict cell-type-level expression, test association with mammographic density. |
| [`Reproduce_SMixcan_Validation/`](Reproduce_SMixcan_Validation/) | Validation with GWAS summary statistics (S-MiXcan): mammographic density and BCAC breast cancer. Includes all inputs and the final validated result. |

---

## 1. Install the package

```r
install.packages("remotes")
remotes::install_github("songxiaoyu/MiXcan2", subdir = "Package")
library(MiXcan2)
```

Dependencies (`glmnet`, `doParallel`, `foreach`, `dplyr`, `ACAT` from
[`yaowuliu/ACAT`](https://github.com/yaowuliu/ACAT), …) are installed
automatically. See [`Package/DESCRIPTION`](Package/DESCRIPTION).

### Quick example (simulated data)

```r
library(MiXcan2)
foreach::registerDoSEQ()          # or doParallel::registerDoParallel(<cores>)
set.seed(1)

N <- 100; P <- 10
x  <- matrix(sample(0:2, N * P, replace = TRUE), N, P,
             dimnames = list(NULL, paste0("V", 1:P)))
pi <- runif(N, 0.1, 0.9)                         # fraction of the cell type of interest
y  <- rnorm(N, 2 * x[, 1]) * pi + rnorm(N) * (1 - pi)
cov <- matrix(rnorm(N * 3), N, 3)
snp_info <- data.frame(varID = colnames(x))

# 1. Train
fit <- MiXcan2_ensemble(y = y, x = x, cov = cov, pi = pi,
                        xNameMatrix = snp_info, yName = "GENE1", B = 10)

# 2. Predict in new genotypes
x_new <- matrix(sample(0:2, 200 * P, replace = TRUE), 200, P)
idx   <- match(fit$ensemble_weight$varID, snp_info$varID)
w     <- as.matrix(fit$ensemble_weight[, c("weight_cell_1", "weight_cell_2")])
grex  <- MiXcan2_prediction(weight = w, new_x = x_new[, idx, drop = FALSE])

# 3. Associate
outcome <- rnorm(200, 2 * grex[, 1])
MiXcan2_association(new_y = grex, new_outcome = outcome, family = gaussian)
```

## 2. Discovery analysis (`Reproduce_Discovery_Analysis/`)

Run the scripts in order:

| File | What it does | Output |
| --- | --- | --- |
| [`1_run_ensemble_mixcan2.R`](Reproduce_Discovery_Analysis/1_run_ensemble_mixcan2.R) | Trains MiXcan2 ensemble models per gene with GTEx v8 female breast tissue (European ancestry) and BayesDeBulk cell-type fractions (epithelial, fibroblast, adipose). | Per-gene weights, intercepts, and summaries (`.rds`, `.csv`) per cell type |
| [`1b_combine_filter_weights.R`](Reproduce_Discovery_Analysis/1b_combine_filter_weights.R) | Combines the per-gene step-1 results into one weight table per cell type, then keeps models with cross-validated R² > 0 and a cell-type-specific (CTS) or non-specific (NS) proportion > 0.5 across the ensemble. | `<cell_type>_weights.csv` (all genes, same layout as the Zenodo files) and `<cell_type>_weights_filtered.csv` (input to step 2) |
| [`2_predict_expression.R`](Reproduce_Discovery_Analysis/2_predict_expression.R) | Predicts cell-type-level GReX from genotype dosages using the selected weights. | `predictions/prediction_<gene>_chr<NN>.csv` |
| [`3_association_analysis.R`](Reproduce_Discovery_Analysis/3_association_analysis.R) | Tests predicted GReX for association with DA, NDA, or PD, separately by mammography manufacturer (Hologic, GE). | Per-gene and combined association CSVs |

**Before running:** the scripts use controlled-access genotype, expression,
cell-fraction, covariate, and phenotype data that are not distributed here.
Set the `path/to/...` variables in the config block at the top of each script.
The combined weight tables from step 1b are on Zenodo: 

- Trained MiXcan2 models (GTEx v8 breast, female, European ancestry):
  <https://zenodo.org/records/19075631>

## 3. Validation analysis (`Reproduce_SMixcan_Validation/`)

```bash
bash Reproduce_SMixcan_Validation/run_all.sh
```

Three steps: prepare weights → S-MiXcan association tests (MD and BCAC) →
write the final MD and breast-cancer result tables. All inputs are included.

**Final results:** [`Reproduce_SMixcan_Validation/results/`](Reproduce_SMixcan_Validation/results/)
— S-MiXcan (21 genes; epithelial, fibroblast, adipose models) and
PrediXcan-like results for mammographic density (DA, NDA, PMD) and for BCAC
breast cancer (overall and five subtypes).

Details, column definitions, and a results summary are in
[`Reproduce_SMixcan_Validation/README.html`](Reproduce_SMixcan_Validation/README.html).

## 4. Citation

- Song X. *et al.* MiXcan: a framework for cell-type-aware
  transcriptome-wide association studies with an application to breast
  cancer. *Nature Communications* (2023).
  <https://www.nature.com/articles/s41467-023-35888-4>
- Cell-type-aware mammographic-density TWAS (preprint):
  <https://www.medrxiv.org/content/10.1101/2025.11.25.25341027v1>
- S-MiXcan (preprint):
  <https://www.medrxiv.org/content/10.64898/2026.03.22.26349035v1>

## License

GPL (>= 3). See [`Package/LICENSE.md`](Package/LICENSE.md).
