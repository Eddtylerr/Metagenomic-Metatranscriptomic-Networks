#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("R package 'data.table' is required.")
  }
})

dt <- data.table::fread

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) return(default)
  sub(paste0("^--", name, "="), "", hit[[1]])
}

data_root <- normalizePath(get_arg("data-root", Sys.getenv("DATA_ROOT", ".")), mustWork = TRUE)
default_in <- file.path(data_root, "cluster_scripts", "results", "network_inputs")
if (!dir.exists(default_in)) default_in <- file.path(data_root, "results", "network_inputs")
in_dir <- normalizePath(get_arg("input-dir", Sys.getenv("NETWORK_INPUT_DIR", default_in)), mustWork = TRUE)
out_dir <- get_arg("out-dir", Sys.getenv("NORMALIZED_NETWORK_INPUT_DIR", file.path(data_root, "cluster_scripts", "results", "network_inputs_normalized")))
min_prevalence <- as.integer(get_arg("min-prevalence", Sys.getenv("MIN_PREVALENCE", "2")))
pseudocount_mode <- get_arg("pseudocount", Sys.getenv("CLR_PSEUDOCOUNT", "half_min_positive"))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("[INFO] DATA_ROOT: ", data_root)
message("[INFO] INPUT_DIR: ", in_dir)
message("[INFO] OUT_DIR: ", out_dir)
message("[INFO] MIN_PREVALENCE: ", min_prevalence)
message("[INFO] CLR_PSEUDOCOUNT: ", pseudocount_mode)

read_matrix <- function(path) {
  x <- as.data.frame(dt(path), check.names = FALSE)
  if (!nrow(x)) stop("Empty matrix: ", path)
  if (!"sample_id" %in% names(x)) names(x)[1] <- "sample_id"
  sample_id <- as.character(x$sample_id)
  mat <- x[, setdiff(names(x), "sample_id"), drop = FALSE]
  mat[] <- lapply(mat, function(v) as.numeric(as.character(v)))
  mat[is.na(mat)] <- 0
  rownames(mat) <- sample_id
  as.matrix(mat)
}

write_matrix <- function(mat, path) {
  out <- data.frame(sample_id = rownames(mat), mat, check.names = FALSE)
  data.table::fwrite(out, path, sep = "\t")
}

copy_if_exists <- function(from, to_dir) {
  if (file.exists(from)) file.copy(from, file.path(to_dir, basename(from)), overwrite = TRUE)
}

matrix_type <- function(mat) {
  rs <- rowSums(mat, na.rm = TRUE)
  if (all(rs <= 1.01 & rs >= 0.99)) return("relative_abundance_fraction")
  if (all(rs <= 101 & rs >= 99)) return("relative_abundance_percent")
  if (all(rs <= 1000001 & rs >= 999999)) return("cpm")
  if (max(mat, na.rm = TRUE) > 1000 || max(rs, na.rm = TRUE) > 1000000) return("counts_or_cpm_mixed")
  "unknown_numeric"
}

prevalence_filter <- function(mat, min_prev) {
  if (!ncol(mat)) return(mat)
  keep <- colSums(mat > 0, na.rm = TRUE) >= min_prev
  mat <- mat[, keep, drop = FALSE]
  if (!ncol(mat)) return(mat)
  keep_var <- apply(mat, 2, stats::var, na.rm = TRUE) > 0
  mat[, keep_var, drop = FALSE]
}

to_cpm <- function(mat) {
  rs <- rowSums(mat, na.rm = TRUE)
  out <- mat
  nz <- rs > 0
  out[nz, ] <- sweep(mat[nz, , drop = FALSE], 1, rs[nz], "/") * 1e6
  out[!nz, ] <- 0
  out
}

to_relative <- function(mat) {
  to_cpm(mat) / 1e6
}

get_feature_lengths <- function(md_path, features) {
  if (!file.exists(md_path)) return(NULL)
  md <- as.data.frame(dt(md_path), stringsAsFactors = FALSE)
  if (!"feature_id" %in% names(md)) names(md)[1] <- "feature_id"
  len_cols <- grep("length|gene_length|feature_length|mean_length|effective_length", names(md), ignore.case = TRUE, value = TRUE)
  if (!length(len_cols)) return(NULL)
  len <- suppressWarnings(as.numeric(md[[len_cols[1]]]))
  names(len) <- md$feature_id
  len <- len[features]
  if (all(is.na(len)) || any(!is.finite(len)) || any(len <= 0, na.rm = TRUE)) return(NULL)
  len
}

to_tpm_or_cpm <- function(mat, md_path) {
  lengths <- get_feature_lengths(md_path, colnames(mat))
  if (is.null(lengths)) {
    return(list(mat = to_cpm(mat), method = "CPM_no_feature_length_available"))
  }
  rpk <- sweep(mat, 2, lengths / 1000, "/")
  rs <- rowSums(rpk, na.rm = TRUE)
  out <- rpk
  nz <- rs > 0
  out[nz, ] <- sweep(rpk[nz, , drop = FALSE], 1, rs[nz], "/") * 1e6
  out[!nz, ] <- 0
  list(mat = out, method = "TPM_like_feature_length_corrected")
}

clr_transform <- function(mat) {
  positives <- mat[mat > 0 & is.finite(mat)]
  if (!length(positives)) return(mat * 0)
  pseudo <- if (pseudocount_mode == "one") 1 else min(positives, na.rm = TRUE) / 2
  x <- log(mat + pseudo)
  gm <- rowMeans(x, na.rm = TRUE)
  sweep(x, 1, gm, "-")
}

summaries <- list()
prevalence_rows <- list()
library_rows <- list()
sample_sets <- list()

process_matrix <- function(file_name, out_stem, layer, md_file = NULL, marker = FALSE) {
  path <- file.path(in_dir, file_name)
  if (!file.exists(path)) {
    message("[WARN] Missing optional matrix: ", path)
    return(NULL)
  }
  raw <- read_matrix(path)
  sample_sets[[file_name]] <<- rownames(raw)
  raw_type <- matrix_type(raw)
  raw_library <- rowSums(raw, na.rm = TRUE)
  filtered_raw <- prevalence_filter(raw, min_prevalence)
  removed <- setdiff(colnames(raw), colnames(filtered_raw))
  md_path <- if (!is.null(md_file)) file.path(in_dir, md_file) else ""

  norm_info <- if (marker) to_tpm_or_cpm(filtered_raw, md_path) else list(mat = to_cpm(filtered_raw), method = "CPM_relative_abundance")
  norm <- norm_info$mat
  rel <- norm / 1e6
  clr <- clr_transform(norm)

  write_matrix(rel, file.path(out_dir, paste0(out_stem, "_relative_abundance.tsv")))
  write_matrix(norm, file.path(out_dir, paste0(out_stem, if (marker) "_tpm.tsv" else "_cpm.tsv")))
  write_matrix(clr, file.path(out_dir, paste0(out_stem, "_clr.tsv")))

  # Compatibility files consumed by existing network scripts.
  compat_name <- switch(
    file_name,
    "taxa_abundance.tsv" = "taxa_abundance.tsv",
    "expanded_taxa_bacteria_fungi_protists_abundance.tsv" = "expanded_taxa_bacteria_fungi_protists_abundance.tsv",
    "expanded_taxa_bacteria_fungi_protists_virus_abundance.tsv" = "expanded_taxa_bacteria_fungi_protists_virus_abundance.tsv",
    "marker_dna_abundance.tsv" = "marker_dna_abundance.tsv",
    "marker_rna_expression.tsv" = "marker_rna_expression.tsv",
    file_name
  )
  write_matrix(norm, file.path(out_dir, compat_name))

  summaries[[length(summaries) + 1L]] <<- data.frame(
    input_file = file_name,
    output_stem = out_stem,
    layer = layer,
    raw_samples = nrow(raw),
    raw_features = ncol(raw),
    retained_features = ncol(norm),
    removed_features = length(removed),
    raw_data_type_guess = raw_type,
    normalization_method = norm_info$method,
    clr_pseudocount_mode = pseudocount_mode,
    min_prevalence = min_prevalence,
    stringsAsFactors = FALSE
  )

  prevalence_rows[[length(prevalence_rows) + 1L]] <<- data.frame(
    input_file = file_name,
    feature_id = colnames(raw),
    prevalence_nonzero = colSums(raw > 0, na.rm = TRUE),
    retained_after_filter = colnames(raw) %in% colnames(norm),
    stringsAsFactors = FALSE
  )

  library_rows[[length(library_rows) + 1L]] <<- data.frame(
    input_file = file_name,
    sample_id = rownames(raw),
    raw_library_size = raw_library,
    normalized_library_size = rowSums(norm, na.rm = TRUE),
    stringsAsFactors = FALSE
  )

  invisible(norm)
}

process_matrix("taxa_abundance.tsv", "taxa", "taxa_DNA", "taxa_feature_metadata.tsv", marker = FALSE)
process_matrix("expanded_taxa_bacteria_fungi_protists_abundance.tsv", "expanded_taxa_bacteria_fungi_protists", "taxa_DNA", "expanded_taxa_bacteria_fungi_protists_feature_metadata.tsv", marker = FALSE)
process_matrix("expanded_taxa_bacteria_fungi_protists_virus_abundance.tsv", "expanded_taxa_with_virus", "taxa_DNA_virus", "expanded_taxa_bacteria_fungi_protists_virus_feature_metadata.tsv", marker = FALSE)
process_matrix("marker_dna_abundance.tsv", "marker_dna", "marker_DNA", "marker_dna_feature_metadata.tsv", marker = TRUE)
process_matrix("marker_rna_expression.tsv", "marker_rna", "marker_RNA", "marker_rna_feature_metadata.tsv", marker = TRUE)

metadata_files <- c(
  "taxa_feature_metadata.tsv",
  "expanded_taxa_bacteria_fungi_protists_feature_metadata.tsv",
  "expanded_taxa_bacteria_fungi_protists_virus_feature_metadata.tsv",
  "marker_dna_feature_metadata.tsv",
  "marker_rna_feature_metadata.tsv"
)
for (f in metadata_files) copy_if_exists(file.path(in_dir, f), out_dir)

summary <- if (length(summaries)) do.call(rbind, summaries) else data.frame()
prevalence <- if (length(prevalence_rows)) do.call(rbind, prevalence_rows) else data.frame()
library_sizes <- if (length(library_rows)) do.call(rbind, library_rows) else data.frame()

data.table::fwrite(summary, file.path(out_dir, "normalization_summary.tsv"), sep = "\t")
data.table::fwrite(prevalence, file.path(out_dir, "feature_prevalence_after_filtering.tsv"), sep = "\t")
data.table::fwrite(library_sizes, file.path(out_dir, "sample_library_sizes.tsv"), sep = "\t")

paired_path <- file.path(data_root, "metadata", "ags_paired_conditions.tsv")
if (file.exists(paired_path)) {
  paired <- as.data.frame(dt(paired_path), stringsAsFactors = FALSE)
  required_cols <- c("condition", "replicate", "metagenome_sample", "metatranscriptome_sample")
  if (all(required_cols %in% names(paired))) {
    dna_samples <- unique(unlist(sample_sets[intersect(names(sample_sets), c(
      "taxa_abundance.tsv",
      "expanded_taxa_bacteria_fungi_protists_abundance.tsv",
      "expanded_taxa_bacteria_fungi_protists_virus_abundance.tsv",
      "marker_dna_abundance.tsv"
    ))], use.names = FALSE))
    rna_samples <- unique(unlist(sample_sets[intersect(names(sample_sets), c("marker_rna_expression.tsv"))], use.names = FALSE))
    pair_check <- data.frame(
      condition = paired$condition,
      replicate = paired$replicate,
      metagenome_sample = paired$metagenome_sample,
      metatranscriptome_sample = paired$metatranscriptome_sample,
      metagenome_sample_present_in_dna_layers = paired$metagenome_sample %in% dna_samples,
      metatranscriptome_sample_present_in_rna_layer = paired$metatranscriptome_sample %in% rna_samples,
      paired_layers_available = paired$metagenome_sample %in% dna_samples & paired$metatranscriptome_sample %in% rna_samples,
      stringsAsFactors = FALSE
    )
    data.table::fwrite(pair_check, file.path(out_dir, "paired_sample_normalization_check.tsv"), sep = "\t")
  } else {
    warning("Paired metadata exists but lacks required columns: ", paired_path)
  }
} else {
  warning("Paired metadata not found: ", paired_path)
}

validate_matrix <- function(path) {
  mat <- read_matrix(path)
  if (any(duplicated(colnames(mat)))) stop("Duplicated feature IDs in ", path)
  if (any(rowSums(mat, na.rm = TRUE) == 0)) warning("All-zero sample in ", path)
  if (any(colSums(mat, na.rm = TRUE) == 0)) warning("All-zero feature in ", path)
}
for (path in list.files(out_dir, pattern = "\\.tsv$", full.names = TRUE)) {
  if (basename(path) %in% c(
    "normalization_summary.tsv",
    "feature_prevalence_after_filtering.tsv",
    "sample_library_sizes.tsv",
    "paired_sample_normalization_check.tsv"
  )) next
  if (grepl("metadata", basename(path))) next
  try(validate_matrix(path), silent = FALSE)
}

message("[INFO] Wrote normalized network inputs to ", out_dir)
message("[INFO] Summary: ", file.path(out_dir, "normalization_summary.tsv"))
