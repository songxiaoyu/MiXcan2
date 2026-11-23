## =============================================================================
## Step 1b of the discovery analysis.
## Combine the per-gene MiXcan2 ensemble results from 1_run_ensemble_mixcan2.R
## into one weight table per cell type, then keep the well-predicted models
## used by 2_predict_expression.R.
##
## Input (written by 1_run_ensemble_mixcan2.R, one folder per cell type):
##   <results_dir>/<cell_type>/ensemble_weights_<gene>.rds        averaged SNP weights
##   <results_dir>/<cell_type>/ensbl_summary_<gene>.rds           CTS / NS proportions
##   <results_dir>/<cell_type>/ensbl_summary_by_type_<gene>.rds   CV and in-sample metrics
##
## Output (in <output_dir>):
##   <cell_type>_weights.csv           all genes; same layout as the Zenodo files
##                                     (https://zenodo.org/records/19075631)
##   <cell_type>_weights_filtered.csv  models kept for prediction:
##                                       cv.R2 > 0, and
##                                       CTS proportion > 0.5 for a cell-type-specific model, or
##                                       NS  proportion > 0.5 for a non-specific model.
##                                     Use this file as `weights_file` in 2_predict_expression.R.
##
## Columns: ID / yName (gene), xNameMatrix (SNP), type, weight_cell_1,
##   weight_cell_2, CTS, NS (proportion of the B ensemble models of each type),
##   cv.R2, cv.cor, in.sample.cor, in.sample.R2 (means over ensemble models of
##   that type).
## =============================================================================

library(dplyr)

## ---------------------------------------------------------------------------
## Config -- EDIT THESE
## ---------------------------------------------------------------------------

results_dir <- "path/to/results"            # `output_dir` used in 1_run_ensemble_mixcan2.R
cell_types  <- c("Epi", "Fibr", "Adipose")  # sub-folders of results_dir (the `cell_type` values used in step 1)
output_dir  <- "path/to/weights"

min_cv_r2      <- 0      # keep models with cv.R2 > min_cv_r2
min_proportion <- 0.5    # keep models whose type was chosen in > min_proportion of ensemble fits

## ---------------------------------------------------------------------------
## Combine one cell type
## ---------------------------------------------------------------------------

combine_cell_type <- function(cell_dir) {
  weight_files <- list.files(cell_dir, pattern = "^ensemble_weights_.*\\.rds$", full.names = TRUE)
  genes <- sub("^ensemble_weights_(.*)\\.rds$", "\\1", basename(weight_files))
  if (!length(genes)) stop("No ensemble_weights_<gene>.rds files in ", cell_dir)

  bind_rows(lapply(genes, function(gene) {
    weights <- readRDS(file.path(cell_dir, paste0("ensemble_weights_", gene, ".rds")))
    proportion <- readRDS(file.path(cell_dir, paste0("ensbl_summary_", gene, ".rds")))
    metrics <- readRDS(file.path(cell_dir, paste0("ensbl_summary_by_type_", gene, ".rds")))
    if (!nrow(weights)) return(NULL)   # every ensemble model had zero weights

    metrics <- metrics %>%
      ungroup() %>%
      select(type = model_type, cv.R2, cv.cor, in.sample.cor, in.sample.R2)

    weights %>%
      ungroup() %>%
      transmute(ID = gene, xNameMatrix, type, weight_cell_1, weight_cell_2,
                CTS = proportion$CTS[1], NS = proportion$NS[1]) %>%
      left_join(metrics, by = "type")
  }))
}

## ---------------------------------------------------------------------------
## Run
## ---------------------------------------------------------------------------

dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)

for (cell_type in cell_types) {
  all_weights <- combine_cell_type(file.path(results_dir, cell_type))
  write.csv(all_weights, file.path(output_dir, paste0(cell_type, "_weights.csv")), row.names = FALSE)

  filtered <- all_weights %>%
    filter(cv.R2 > min_cv_r2,
           (type == "CellTypeSpecific" & CTS > min_proportion) |
             (type == "NonSpecific" & NS > min_proportion)) %>%
    mutate(yName = ID, .before = 1)   # 2_predict_expression.R expects a yName column
  write.csv(filtered, file.path(output_dir, paste0(cell_type, "_weights_filtered.csv")), row.names = FALSE)

  cat(sprintf("%s: %d genes combined, %d genes kept (%d SNP weights)\n",
              cell_type, n_distinct(all_weights$ID), n_distinct(filtered$ID), nrow(filtered)))
}
