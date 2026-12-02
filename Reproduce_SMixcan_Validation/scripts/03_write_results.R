# =============================================================================
# Step 3: write the final result tables for mammographic density (MD) and
# breast cancer (BCAC overall and BCAC subtypes).
#
# For each analysis, splits the step-2 results into the cell-type-aware
# S-MiXcan models (epithelial, fibroblast, adipose) and the PrediXcan-like
# (bulk) comparator, checks that every expected model is present, and writes:
#
#   results/smixcan_md_results.csv                   177 rows (59 models x DA, NDA, PMD)
#   results/predixcanlike_md_results.csv              60 rows (20 models x DA, NDA, PMD)
#   results/smixcan_bcac_overall_results.csv          59 rows (overall breast cancer)
#   results/predixcanlike_bcac_overall_results.csv    20 rows
#   results/smixcan_bcac_subtype_results.csv         295 rows (59 models x 5 subtypes)
#   results/predixcanlike_bcac_subtype_results.csv   100 rows (20 models x 5 subtypes)
#
# Input : work/associations/{md,bcac_overall,bcac_subtype}_results.csv (step 2)
#         Override the folder with SMIXCAN_ASSOCIATION_DIR=<folder>.
#
# Run from the repository root:
#   Rscript Reproduce_SMixcan_Validation/scripts/03_write_results.R
# =============================================================================

script_arg <- gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)  # Rscript encodes spaces as ~+~
script_dir <- if (length(script_arg)) dirname(normalizePath(script_arg[1])) else "Reproduce_SMixcan_Validation/scripts"
source(file.path(script_dir, "config.R"))

input_dir <- Sys.getenv("SMIXCAN_ASSOCIATION_DIR", unset = association_dir)
tol <- 1e-12
key <- c("outcome", "model_type", "gene_id", "training_model_type")

# analysis label -> step-2 file, output name, expected outcomes
analyses <- list(
  list(label = "MD",           file = "md_results.csv",           name = "md",
       outcomes = names(md_files)),
  list(label = "BCAC_overall", file = "bcac_overall_results.csv", name = "bcac_overall",
       outcomes = "Breast_cancer"),
  list(label = "BCAC_subtype", file = "bcac_subtype_results.csv", name = "bcac_subtype",
       outcomes = bcac_subtypes)
)

# Every analysis must contain exactly the models in the weights file:
# 59 S-MiXcan models (21 genes) and 20 PrediXcan-like models (20 genes).
weights <- fread(require_files(normalized_weights_file))
expected_models <- unique(weights[, .(model_type, gene_id,
                                      training_model_type = type)])
n_smixcan_models   <- expected_models[model_type != "predixcanlike", .N]
n_predixcan_models <- expected_models[model_type == "predixcanlike", .N]

check_and_split <- function(a) {
  res <- fread(require_files(file.path(input_dir, a$file)))
  what <- function(msg) paste0(a$label, ": ", msg)

  if (length(setdiff(result_columns, names(res)))) stop(what("missing required columns"))
  if (anyDuplicated(res, by = key)) stop(what("duplicate model rows"))
  if (!all(res$analysis == a$label)) stop(what("unexpected 'analysis' values"))
  if (!setequal(res$outcome, a$outcomes)) stop(what("unexpected set of outcomes"))
  if (anyNA(res$p_join)) stop(what("missing p_join"))

  # every outcome has every expected model, and nothing else
  for (o in a$outcomes) {
    got <- res[outcome == o, .(model_type, gene_id, training_model_type)]
    if (nrow(fsetdiff(expected_models, got)) || nrow(fsetdiff(got, expected_models))) {
      stop(what(paste("model set for", o, "does not match the weights file")))
    }
  }

  # NonSpecific (including all PrediXcan-like) models use the same weight in
  # both columns, so both cell statistics and the joint p-value must agree.
  ns <- res[training_model_type == "NonSpecific"]
  if (ns[!(abs(Z_cell_1 - Z_cell_2) < tol & abs(p_cell_1 - p_cell_2) < tol &
           abs(p_cell_1 - p_join) < tol), .N]) {
    stop(what("NonSpecific rows with unequal cell statistics"))
  }
  if (!all(res[model_type == "predixcanlike", training_model_type] == "NonSpecific")) {
    stop(what("PrediXcan-like models must be NonSpecific"))
  }

  smixcan   <- res[model_type != "predixcanlike"]
  predixcan <- res[model_type == "predixcanlike"]
  setorder(smixcan, model_type, gene_id, outcome)
  setorder(predixcan, gene_id, outcome)
  stopifnot(nrow(smixcan)   == n_smixcan_models   * length(a$outcomes),
            nrow(predixcan) == n_predixcan_models * length(a$outcomes))
  list(smixcan = smixcan, predixcan = predixcan)
}

# Check everything first, then write, so a failure leaves results/ untouched.
tables <- lapply(analyses, check_and_split)

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
for (i in seq_along(analyses)) {
  name <- analyses[[i]]$name
  fwrite(tables[[i]]$smixcan,   file.path(results_dir, paste0("smixcan_", name, "_results.csv")))
  fwrite(tables[[i]]$predixcan, file.path(results_dir, paste0("predixcanlike_", name, "_results.csv")))
  cat(sprintf("%-13s S-MiXcan rows: %3d | PrediXcan-like rows: %3d\n",
              analyses[[i]]$label, nrow(tables[[i]]$smixcan), nrow(tables[[i]]$predixcan)))
}
cat("Results written to:", results_dir, "\n")
