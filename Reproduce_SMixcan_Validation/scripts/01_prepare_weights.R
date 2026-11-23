# =============================================================================
# Step 1: check inputs and normalize the prediction weights.
#
# Input : data/weights/mixcan_predixcan_weights_v3_2026-09-21.csv
#         (columns cell_type, yName, xNameMatrix, type, weight_cell_1, weight_cell_2)
# Output: work/weights_normalized.csv       one row per model x gene x SNP,
#                                           SNP IDs as chr:pos:ref:alt (hg38)
#         work/weight_coverage_manifest.csv SNPs per model and gene
#
# Run from the repository root:
#   Rscript Reproduce_SMixcan_Validation/scripts/01_prepare_weights.R
# =============================================================================

script_arg <- gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)  # Rscript encodes spaces as ~+~
script_dir <- if (length(script_arg)) dirname(normalizePath(script_arg[1])) else "Reproduce_SMixcan_Validation/scripts"
source(file.path(script_dir, "config.R"))

# --- Check that every input the pipeline needs is present ----------------------
require_files(weights_file, md_files, bcac_overall_file, bcac_subtype_file)

# --- Read and check the weights ------------------------------------------------
weights <- fread(weights_file)
required <- c("cell_type", "yName", "xNameMatrix", "type", "weight_cell_1", "weight_cell_2")
missing_columns <- setdiff(required, names(weights))
if (length(missing_columns)) {
  stop("Weights file is missing: ", paste(missing_columns, collapse = ", "), call. = FALSE)
}
if (weights[, anyNA(.SD), .SDcols = required]) {
  stop("Weights file contains missing values in required columns.", call. = FALSE)
}

# Weight-file cell types -> model labels used in all outputs
cell_map <- c(
  epithelial  = "epithelial",
  fibroblasts = "fibroblast",
  adipocytes  = "adipose",
  predixcan   = "predixcanlike"
)
unknown_cells <- setdiff(unique(weights$cell_type), names(cell_map))
if (length(unknown_cells)) {
  stop("Unknown cell_type values: ", paste(unknown_cells, collapse = ", "), call. = FALSE)
}

# --- Normalize -----------------------------------------------------------------
# xNameMatrix "chr1_11548365_G_A_b38" -> MarkerName_hg38 "1:11548365:G:A"
weights[, model_type := unname(cell_map[cell_type])]
weights[, gene_id := yName]
weights[, MarkerName_hg38 := sub("^chr", "", xNameMatrix, ignore.case = TRUE)]
weights[, MarkerName_hg38 := sub("_b38$", "", MarkerName_hg38)]
weights[, MarkerName_hg38 := gsub("_", ":", MarkerName_hg38, fixed = TRUE)]

valid_marker <- grepl("^[^:]+:[0-9]+:[^:]+:[^:]+$", weights$MarkerName_hg38)
if (!all(valid_marker)) {
  stop("Could not parse xNameMatrix for ", sum(!valid_marker), " rows.", call. = FALSE)
}
weights[, chr := tstrsplit(MarkerName_hg38, ":", fixed = TRUE)[[1]]]
weights[, position := as.integer(tstrsplit(MarkerName_hg38, ":", fixed = TRUE)[[2]])]

duplicate_n <- weights[, sum(duplicated(.SD)), .SDcols = c("model_type", "gene_id", "MarkerName_hg38")]
if (duplicate_n) stop("Duplicate model/gene/variant rows found: ", duplicate_n, call. = FALSE)

setcolorder(weights, c(
  "model_type", "gene_id", "MarkerName_hg38", "chr", "position",
  "type", "weight_cell_1", "weight_cell_2", "cell_type", "yName", "xNameMatrix"
))
fwrite(weights, normalized_weights_file)

manifest <- weights[, .(
  input_weight_rows   = .N,
  input_weight_snps   = uniqueN(MarkerName_hg38),
  model_type_selected = paste(sort(unique(type)), collapse = ";")
), by = .(model_type, gene_id, chr)]
fwrite(manifest, weights_manifest_file)

# --- Check that every gene has an LD reference ---------------------------------
genes <- sort(unique(weights$gene_id))
has_reference <- file.exists(file.path(ld_reference_dir, paste0(genes, "_eur_hg38.bim"))) &
  file.exists(file.path(ld_reference_dir, paste0(genes, "_eur_hg38_012.raw")))
if (!all(has_reference)) {
  warning("No LD reference for ", sum(!has_reference), " gene(s): ",
          paste(genes[!has_reference], collapse = ", "),
          ". Build them with scripts/optional/make_ld_reference.sh.", call. = FALSE)
}

cat("Weights:", weights_file, "\n")
cat("Rows:", nrow(weights), "| Genes:", length(genes),
    "| Variants:", uniqueN(weights$MarkerName_hg38),
    "| Genes with LD reference:", sum(has_reference), "\n")
print(weights[, .(rows = .N, genes = uniqueN(gene_id)), by = model_type])
