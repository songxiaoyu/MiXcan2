# =============================================================================
# Step 3: write the final mammographic-density (MD) result tables.
#
# Splits the MD association results from step 2 into the cell-type-aware
# S-MiXcan models and the PrediXcan-like (bulk) comparator, checks that the
# expected models are all present, and writes:
#
#   results/smixcan_md_results.csv        epithelial, fibroblast, adipose models
#   results/predixcanlike_md_results.csv  PrediXcan-like models
#
# Input : work/associations/md_results.csv (step 2)
#         Override with SMIXCAN_MD_RESULTS=<file>.
#
# Run from the repository root:
#   Rscript Reproduce_SMixcan_Validation/scripts/03_write_md_results.R
# =============================================================================

script_arg <- gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)  # Rscript encodes spaces as ~+~
script_dir <- if (length(script_arg)) dirname(normalizePath(script_arg[1])) else "Reproduce_SMixcan_Validation/scripts"
source(file.path(script_dir, "config.R"))

md_results_file <- Sys.getenv("SMIXCAN_MD_RESULTS",
                              unset = file.path(association_dir, "md_results.csv"))
md <- fread(require_files(md_results_file))
tol <- 1e-12

key <- c("outcome", "model_type", "gene_id", "training_model_type")
if (length(setdiff(result_columns, names(md)))) stop("MD results are missing required columns.")
if (anyDuplicated(md, by = key)) stop("MD results contain duplicate model rows.")

smixcan   <- md[model_type != "predixcanlike"]
predixcan <- md[model_type == "predixcanlike"]
setorder(smixcan, model_type, gene_id, outcome)
setorder(predixcan, gene_id, outcome)

# PrediXcan-like models use the same weight in both columns, so both cell
# statistics and the joint p-value must be identical.
predixcan_equal <- predixcan[
  abs(Z_cell_1 - Z_cell_2) < tol & abs(p_cell_1 - p_cell_2) < tol & abs(p_cell_1 - p_join) < tol, .N
]

stopifnot(
  "expected 237 MD rows for 21 genes"     = nrow(md) == 237L && uniqueN(md$gene_id) == 21L,
  "expected 177 S-MiXcan rows (21 genes)" = nrow(smixcan) == 177L && uniqueN(smixcan$gene_id) == 21L,
  "expected 60 PrediXcan-like rows"       = nrow(predixcan) == 60L && uniqueN(predixcan$gene_id) == 20L,
  "PrediXcan-like models are NonSpecific" = all(predixcan$training_model_type == "NonSpecific"),
  "PrediXcan-like cell statistics equal"  = predixcan_equal == nrow(predixcan),
  "no missing p_join"                     = !anyNA(md$p_join)
)

dir.create(results_dir, recursive = TRUE, showWarnings = FALSE)
fwrite(smixcan,   file.path(results_dir, "smixcan_md_results.csv"))
fwrite(predixcan, file.path(results_dir, "predixcanlike_md_results.csv"))

cat("MD results written to:", results_dir, "\n")
cat("S-MiXcan rows:", nrow(smixcan), "| PrediXcan-like rows:", nrow(predixcan), "\n")
