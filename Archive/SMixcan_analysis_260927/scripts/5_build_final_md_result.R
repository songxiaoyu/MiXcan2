suppressPackageStartupMessages(library(data.table))

script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- if (length(script_arg)) {
  dirname(normalizePath(sub("^--file=", "", script_arg[[1]])))
} else {
  getwd()
}
workflow_dir <- normalizePath(file.path(script_dir, ".."), mustWork = TRUE)

corrected_file <- Sys.getenv(
  "SMIXCAN_CORRECTED_MD_FILE",
  unset = file.path(
    workflow_dir, "data", "derived",
    "md_results_corrected_reg0p1_all_models.csv"
  )
)
september_file <- Sys.getenv(
  "SMIXCAN_SEPTEMBER_MD_FILE",
  unset = file.path(
    workflow_dir, "data", "reference",
    "september_2026_md_wrong_direction_benchmark.csv"
  )
)
output_dir <- Sys.getenv(
  "SMIXCAN_FINAL_MD_DIR",
  unset = file.path(
    workflow_dir, "results", "final_md_scale0p1_20261116"
  )
)
delivery_dir <- Sys.getenv(
  "SMIXCAN_MD_DELIVERY_DIR",
  unset = file.path(
    workflow_dir,
    "MD_SMiXcan_delivery_Sinan_20261116_scale0p1"
  )
)
dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(delivery_dir, recursive = TRUE, showWarnings = FALSE)

missing_files <- c(corrected_file, september_file)[
  !file.exists(c(corrected_file, september_file))
]
if (length(missing_files)) {
  stop("Missing input file(s): ", paste(missing_files, collapse = ", "))
}

corrected <- fread(corrected_file)
september <- fread(september_file)

key <- c("outcome", "model_type", "gene_id", "training_model_type")
required <- c(
  "analysis", key, "chr", "input_snp_num", "matched_snp_num",
  "Z_cell_1", "p_cell_1", "Z_cell_2", "p_cell_2", "p_join"
)
if (length(setdiff(required, names(corrected)))) {
  stop("The corrected scale-0.1 result is missing required columns.")
}
if (length(setdiff(required, names(september)))) {
  stop("The September benchmark is missing required columns.")
}
if (anyDuplicated(corrected, by = key)) {
  stop("The corrected result contains duplicate model rows.")
}
if (anyDuplicated(september, by = key)) {
  stop("The September benchmark contains duplicate model rows.")
}

comparison <- merge(
  corrected,
  september,
  by = key,
  all = TRUE,
  suffixes = c("_corrected", "_september")
)
if (nrow(comparison) != nrow(corrected) ||
    nrow(comparison) != nrow(september) ||
    anyNA(comparison$analysis_corrected) ||
    anyNA(comparison$analysis_september)) {
  stop("Corrected and September model sets do not match exactly.")
}

comparison[, `:=`(
  input_snp_diff = input_snp_num_corrected - input_snp_num_september,
  matched_snp_diff = matched_snp_num_corrected - matched_snp_num_september,
  Z_cell_1_direction_check = Z_cell_1_corrected + Z_cell_1_september,
  Z_cell_2_direction_check = Z_cell_2_corrected + Z_cell_2_september,
  p_cell_1_diff = p_cell_1_corrected - p_cell_1_september,
  p_cell_2_diff = p_cell_2_corrected - p_cell_2_september,
  p_join_diff = p_join_corrected - p_join_september
)]

smixcan <- corrected[model_type != "predixcanlike"]
predixcan <- corrected[model_type == "predixcanlike"]
setorder(smixcan, model_type, gene_id, outcome)
setorder(predixcan, gene_id, outcome)

predixcan_equal <- predixcan[
  abs(Z_cell_1 - Z_cell_2) < 1e-12 &
    abs(p_cell_1 - p_cell_2) < 1e-12 &
    abs(p_cell_1 - p_join) < 1e-12,
  .N
]

summary <- data.table(
  metric = c(
    "corrected_rows",
    "corrected_genes",
    "smixcan_rows",
    "smixcan_genes",
    "smixcan_models",
    "predixcanlike_rows",
    "predixcanlike_genes",
    "predixcanlike_models",
    "predixcanlike_equal_statistics_rows",
    "exact_input_snp_rows",
    "exact_matched_snp_rows",
    "direction_reversed_cell_1_within_1e_12",
    "direction_reversed_cell_2_within_1e_12",
    "p_cell_1_equal_within_1e_12",
    "p_cell_2_equal_within_1e_12",
    "p_join_equal_within_1e_12",
    "max_abs_p_cell_1_diff",
    "max_abs_p_cell_2_diff",
    "max_abs_p_join_diff",
    "max_abs_direction_check_cell_1",
    "max_abs_direction_check_cell_2"
  ),
  value = c(
    nrow(corrected),
    uniqueN(corrected$gene_id),
    nrow(smixcan),
    uniqueN(smixcan$gene_id),
    uniqueN(smixcan[, paste(model_type, gene_id, training_model_type)]),
    nrow(predixcan),
    uniqueN(predixcan$gene_id),
    uniqueN(predixcan[, paste(model_type, gene_id, training_model_type)]),
    predixcan_equal,
    sum(comparison$input_snp_diff == 0),
    sum(comparison$matched_snp_diff == 0),
    sum(abs(comparison$Z_cell_1_direction_check) < 1e-12),
    sum(abs(comparison$Z_cell_2_direction_check) < 1e-12),
    sum(abs(comparison$p_cell_1_diff) < 1e-12),
    sum(abs(comparison$p_cell_2_diff) < 1e-12),
    sum(abs(comparison$p_join_diff) < 1e-12),
    max(abs(comparison$p_cell_1_diff)),
    max(abs(comparison$p_cell_2_diff)),
    max(abs(comparison$p_join_diff)),
    max(abs(comparison$Z_cell_1_direction_check)),
    max(abs(comparison$Z_cell_2_direction_check))
  )
)

stopifnot(
  nrow(corrected) == 237L,
  uniqueN(corrected$gene_id) == 21L,
  nrow(smixcan) == 177L,
  uniqueN(smixcan$gene_id) == 21L,
  nrow(predixcan) == 60L,
  uniqueN(predixcan$gene_id) == 20L,
  all(predixcan$training_model_type == "NonSpecific"),
  predixcan_equal == nrow(predixcan),
  !anyNA(corrected$p_join),
  all(comparison$input_snp_diff == 0),
  all(comparison$matched_snp_diff == 0),
  all(abs(comparison$Z_cell_1_direction_check) < 1e-12),
  all(abs(comparison$Z_cell_2_direction_check) < 1e-12),
  all(abs(comparison$p_cell_1_diff) < 1e-12),
  all(abs(comparison$p_cell_2_diff) < 1e-12),
  all(abs(comparison$p_join_diff) < 1e-12)
)

fwrite(
  smixcan,
  file.path(
    output_dir,
    "smixcan_september_direction_corrected_scale0p1.csv"
  )
)
fwrite(
  predixcan,
  file.path(
    output_dir,
    "predixcanlike_september_direction_corrected_scale0p1.csv"
  )
)
fwrite(
  comparison,
  file.path(output_dir, "september_direction_validation.csv")
)
fwrite(summary, file.path(output_dir, "validation_summary.csv"))

fwrite(
  smixcan,
  file.path(
    delivery_dir,
    "smixcan_september_direction_corrected_scale0p1_20261116.csv"
  )
)
fwrite(
  predixcan,
  file.path(
    delivery_dir,
    "predixcanlike_september_direction_corrected_scale0p1_20261116.csv"
  )
)

cat("Scale-0.1 September-compatible result written to:", output_dir, "\n")
cat("New collaborator delivery written to:", delivery_dir, "\n")
print(summary)
