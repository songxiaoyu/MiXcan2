# =============================================================================
# OPTIONAL helper for make_ld_reference.sh: write a SNP list for every gene in
# the weights that has no LD reference in data/ld_reference/.
#
# Output: work/ld_reference_snplists/<gene>_snplist.txt
#         work/ld_reference_snplists/missing_reference_manifest.tsv (gene_id, chr)
# =============================================================================

script_arg <- gsub("~+~", " ", sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)), fixed = TRUE)  # Rscript encodes spaces as ~+~
script_dir <- if (length(script_arg)) dirname(dirname(normalizePath(script_arg[1]))) else "Reproduce_SMixcan_Validation/scripts"
source(file.path(script_dir, "config.R"))

if (!file.exists(normalized_weights_file)) stop("Run step 1 first.", call. = FALSE)

weights  <- fread(normalized_weights_file)
list_dir <- file.path(work_dir, "ld_reference_snplists")
dir.create(list_dir, recursive = TRUE, showWarnings = FALSE)

manifest <- unique(weights[, .(gene_id, chr)])
manifest[, reference_exists :=
  file.exists(file.path(ld_reference_dir, paste0(gene_id, "_eur_hg38.bim"))) &
  file.exists(file.path(ld_reference_dir, paste0(gene_id, "_eur_hg38_012.raw")))]
missing <- manifest[reference_exists == FALSE]

for (gene in missing$gene_id) {
  markers <- sort(unique(weights[gene_id == gene, MarkerName_hg38]))
  fwrite(data.table(marker = markers),
         file.path(list_dir, paste0(gene, "_snplist.txt")), col.names = FALSE)
}
fwrite(missing[, .(gene_id, chr)], file.path(list_dir, "missing_reference_manifest.tsv"), sep = "\t")

cat("Prepared SNP lists for", nrow(missing), "gene(s) without an LD reference.\n")
