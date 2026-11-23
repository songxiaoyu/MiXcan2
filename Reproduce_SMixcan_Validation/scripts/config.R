# =============================================================================
# config.R -- shared settings for the S-MiXcan validation pipeline.
#
# Sourced by every R step. Nothing here needs editing for the standard run;
# any setting can be overridden with the environment variable shown.
# =============================================================================

suppressPackageStartupMessages(library(data.table))

# `script_dir` is set by the calling script before sourcing this file.
workflow_dir <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)

# --- Inputs (all under data/) ------------------------------------------------
data_dir <- file.path(workflow_dir, "data")

# September 2026 MiXcan2 / PrediXcan-like prediction weights
weights_file <- Sys.getenv(
  "SMIXCAN_WEIGHTS_FILE",
  unset = file.path(data_dir, "weights", "mixcan_predixcan_weights_v3_2026-09-21.csv")
)

# Mammographic-density GWAS (2021 meta-analysis, hg38), restricted to weight SNPs
md_files <- setNames(
  file.path(data_dir, "gwas_md",
            paste0(c("DA", "NDA", "PMD"), "_MetaResultswInfo_20210609_hg38_weight_subset.csv")),
  c("DA", "NDA", "PMD")
)

# BCAC 2020 breast-cancer GWAS (hg19 lifted to hg38), restricted to weight SNPs
bcac_overall_file <- file.path(
  data_dir, "gwas_bcac", "bcac_2020_sumstats_for_s-mixcan_hg38_weight_subset.csv"
)
bcac_subtype_file <- file.path(
  data_dir, "gwas_bcac", "bcac_2020_subtype_zscores_for_s-mixcan_hg38_weight_subset.txt"
)
bcac_n_case    <- 106278
bcac_n_control <- 91477
bcac_subtypes  <- c("Luminal_A", "Luminal_B", "Luminal_B_HER2Neg",
                    "HER2_Enriched", "Triple_Neg")

# Per-gene 1000 Genomes EUR LD reference: <gene>_eur_hg38.bim + <gene>_eur_hg38_012.raw
ld_reference_dir <- file.path(data_dir, "ld_reference")

# --- Association-test settings -------------------------------------------------
# The regularization scale is added to the diagonal of the predicted-expression
# correlation matrix in the joint test.
regularization_mode  <- Sys.getenv("SMIXCAN_REGULARIZATION", unset = "fixed")
regularization_scale <- as.numeric(Sys.getenv("SMIXCAN_REG_SCALE", unset = "0.1"))
condition_max        <- as.numeric(Sys.getenv("SMIXCAN_CONDITION_MAX", unset = "100"))

stopifnot(
  "SMIXCAN_REGULARIZATION must be 'fixed' or 'estimate'" =
    regularization_mode %in% c("fixed", "estimate"),
  "SMIXCAN_REG_SCALE must be a non-negative number" =
    is.finite(regularization_scale) && regularization_scale >= 0
)

# --- Outputs -------------------------------------------------------------------
# Intermediate files (git-ignored)
work_dir                <- file.path(workflow_dir, "work")
normalized_weights_file <- file.path(work_dir, "weights_normalized.csv")
weights_manifest_file   <- file.path(work_dir, "weight_coverage_manifest.csv")
association_dir         <- file.path(work_dir, "associations")

# Final MD result tables
results_dir <- file.path(workflow_dir, "results")

result_columns <- c(
  "analysis", "outcome", "model_type", "gene_id", "chr",
  "training_model_type", "input_snp_num", "matched_snp_num",
  "Z_cell_1", "p_cell_1", "Z_cell_2", "p_cell_2", "p_join"
)

# --- Helpers -------------------------------------------------------------------
normalize_chr <- function(x) sub("^chr", "", as.character(x), ignore.case = TRUE)

require_files <- function(...) {
  files <- c(...)
  missing <- files[!file.exists(files)]
  if (length(missing)) {
    stop("Missing input file(s):\n  ", paste(missing, collapse = "\n  "), call. = FALSE)
  }
  invisible(files)
}

for (d in c(work_dir, association_dir)) dir.create(d, recursive = TRUE, showWarnings = FALSE)
