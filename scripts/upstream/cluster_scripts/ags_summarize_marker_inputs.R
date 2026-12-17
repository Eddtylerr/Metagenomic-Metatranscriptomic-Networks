#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("R package 'data.table' is required.")
  }
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) return(default)
  sub(paste0("^--", name, "="), "", hit[[1]])
}

data_root <- normalizePath(get_arg("data-root", Sys.getenv("DATA_ROOT", ".")), mustWork = TRUE)
catalog_path <- normalizePath(get_arg("catalog", file.path(data_root, "resources", "environmental_marker_ko_catalog.tsv")), mustWork = TRUE)
out_dir <- get_arg("out-dir", file.path(data_root, "results", "network_inputs"))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pairs <- data.table::fread(file.path(data_root, "metadata", "ags_paired_conditions.tsv"))
pairs <- pairs[use_for_balanced_illumina_network == "yes"]

catalog <- data.table::fread(catalog_path, fill = TRUE)
ko_col <- names(catalog)[vapply(catalog, function(x) any(grepl("^K[0-9]{5}$", as.character(x))), logical(1))][1]
if (is.na(ko_col)) stop("Could not identify KO column in catalog: ", catalog_path)

candidate_marker_cols <- grep("marker|process|pathway|category|function|name", names(catalog), ignore.case = TRUE, value = TRUE)
candidate_marker_cols <- setdiff(candidate_marker_cols, ko_col)
marker_col <- if (length(candidate_marker_cols)) candidate_marker_cols[[1]] else setdiff(names(catalog), ko_col)[[1]]

catalog_map <- unique(data.frame(
  ko = as.character(catalog[[ko_col]]),
  marker = make.names(as.character(catalog[[marker_col]]), unique = FALSE),
  label = as.character(catalog[[marker_col]]),
  cycle = if ("cycle" %in% names(catalog)) as.character(catalog$cycle) else NA_character_,
  process = if ("process" %in% names(catalog)) as.character(catalog$process) else NA_character_,
  direction = if ("direction" %in% names(catalog)) as.character(catalog$direction) else NA_character_,
  default_include = if ("default_include" %in% names(catalog)) as.character(catalog$default_include) else NA_character_,
  rationale = if ("rationale" %in% names(catalog)) as.character(catalog$rationale) else NA_character_,
  note = if ("note" %in% names(catalog)) as.character(catalog$note) else NA_character_,
  stringsAsFactors = FALSE
))
catalog_map <- catalog_map[grepl("^K[0-9]{5}$", catalog_map$ko) & catalog_map$marker != "", , drop = FALSE]

parse_kofam <- function(path) {
  x <- data.table::fread(path, header = FALSE, fill = TRUE, sep = "\t", quote = "")
  rows <- lapply(seq_len(nrow(x)), function(i) {
    vals <- as.character(unlist(x[i, ], use.names = FALSE))
    vals <- vals[!is.na(vals)]
    ko_idx <- grep("^K[0-9]{5}$", vals)[1]
    if (is.na(ko_idx)) return(NULL)
    before <- vals[seq_len(max(1, ko_idx - 1))]
    before <- before[before != "*" & before != ""]
    if (!length(before)) return(NULL)
    data.frame(gene_id = before[[1]], ko = vals[[ko_idx]], stringsAsFactors = FALSE)
  })
  out <- do.call(rbind, rows)
  if (is.null(out)) {
    return(data.frame(gene_id = character(), ko = character(), stringsAsFactors = FALSE))
  }
  unique(out)
}

read_idxstats <- function(path) {
  x <- data.table::fread(path, header = FALSE, fill = TRUE)
  if (ncol(x) < 3) stop("Unexpected idxstats format: ", path)
  data.frame(gene_id = as.character(x[[1]]), mapped = as.numeric(x[[3]]), stringsAsFactors = FALSE)
}

summarize_one <- function(sample_id, idxstats_path, gene_map) {
  counts <- read_idxstats(idxstats_path)
  x <- merge(counts, gene_map, by = "gene_id", all.x = FALSE, all.y = FALSE)
  if (!nrow(x)) {
    return(data.frame(sample_id = sample_id, stringsAsFactors = FALSE))
  }
  y <- aggregate(mapped ~ marker, x, sum)
  row <- as.data.frame(t(y$mapped), stringsAsFactors = FALSE)
  names(row) <- y$marker
  row$sample_id <- sample_id
  row[, c("sample_id", setdiff(names(row), "sample_id")), drop = FALSE]
}

all_rows <- function(rows) {
  features <- sort(unique(unlist(lapply(rows, function(x) setdiff(names(x), "sample_id")))))
  out <- do.call(rbind, lapply(rows, function(x) {
    missing <- setdiff(features, names(x))
    for (m in missing) x[[m]] <- 0
    x[, c("sample_id", features), drop = FALSE]
  }))
  out[is.na(out)] <- 0
  out
}

dna_rows <- list()
rna_rows <- list()

for (i in seq_len(nrow(pairs))) {
  mg <- pairs$metagenome_sample[[i]]
  mt <- pairs$metatranscriptome_sample[[i]]

  kofam_path <- file.path(data_root, "results", "markers", "kofamscan", paste0(mg, ".detail.tsv"))
  dna_idx <- file.path(data_root, "results", "mapping", "metagenome", paste0(mg, ".idxstats.tsv"))
  rna_idx <- file.path(data_root, "results", "mapping", "metatranscriptome", paste0(mt, ".idxstats.tsv"))

  if (!file.exists(kofam_path)) stop("Missing KOfam output: ", kofam_path)
  if (!file.exists(dna_idx)) stop("Missing DNA idxstats: ", dna_idx)
  if (!file.exists(rna_idx)) stop("Missing RNA idxstats: ", rna_idx)

  kofam <- parse_kofam(kofam_path)
  gene_map <- merge(kofam, catalog_map, by = "ko", all.x = FALSE, all.y = FALSE)
  gene_map <- unique(gene_map[, c("gene_id", "marker", "label")])

  dna_rows[[mg]] <- summarize_one(mg, dna_idx, gene_map)
  rna_rows[[mt]] <- summarize_one(mt, rna_idx, gene_map)
}

dna_mat <- all_rows(dna_rows)
rna_mat <- all_rows(rna_rows)

features <- sort(unique(c(setdiff(names(dna_mat), "sample_id"), setdiff(names(rna_mat), "sample_id"))))
marker_labels <- unique(catalog_map[, c("marker", "label", "ko", "cycle", "process", "direction", "default_include", "rationale", "note")])
marker_labels <- marker_labels[!duplicated(marker_labels$marker), , drop = FALSE]
marker_labels <- marker_labels[match(features, marker_labels$marker), , drop = FALSE]
marker_labels$label[is.na(marker_labels$label)] <- features[is.na(marker_labels$label)]

metadata_dna <- data.frame(
  feature_id = features,
  feature_type = "marker_dna",
  taxon_group = "marker",
  label = marker_labels$label,
  marker = marker_labels$marker,
  ko = marker_labels$ko,
  cycle = marker_labels$cycle,
  process = marker_labels$process,
  direction = marker_labels$direction,
  default_include = marker_labels$default_include,
  rationale = marker_labels$rationale,
  note = marker_labels$note,
  function_name = marker_labels$process,
  stringsAsFactors = FALSE
)
metadata_rna <- metadata_dna
metadata_rna$feature_type <- "marker_rna"

for (feature in setdiff(features, names(dna_mat))) dna_mat[[feature]] <- 0
for (feature in setdiff(features, names(rna_mat))) rna_mat[[feature]] <- 0
dna_mat <- dna_mat[, c("sample_id", features), drop = FALSE]
rna_mat <- rna_mat[, c("sample_id", features), drop = FALSE]

data.table::fwrite(dna_mat, file.path(out_dir, "marker_dna_abundance.tsv"), sep = "\t")
data.table::fwrite(rna_mat, file.path(out_dir, "marker_rna_expression.tsv"), sep = "\t")
data.table::fwrite(metadata_dna, file.path(out_dir, "marker_dna_feature_metadata.tsv"), sep = "\t")
data.table::fwrite(metadata_rna, file.path(out_dir, "marker_rna_feature_metadata.tsv"), sep = "\t")

message("[INFO] Wrote marker DNA/RNA matrices to ", out_dir)
