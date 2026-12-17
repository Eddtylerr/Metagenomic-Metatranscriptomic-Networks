#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) stop("R package 'data.table' is required.")
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) return(default)
  sub(paste0("^--", name, "="), "", hit[[1]])
}

input_dir <- normalizePath(get_arg("input-dir", Sys.getenv("NORMALIZED_NETWORK_INPUT_DIR", ".")), mustWork = TRUE)
catalog_path <- normalizePath(get_arg("marker-catalog", Sys.getenv("MARKER_CATALOG", "")), mustWork = TRUE)
conservative_dir <- get_arg("conservative-dir", Sys.getenv("CONSERVATIVE_INPUT_DIR", file.path(dirname(input_dir), "network_inputs_normalized_conservative")))
collapsed_dir <- get_arg("collapsed-dir", Sys.getenv("COLLAPSED_INPUT_DIR", file.path(dirname(input_dir), "network_inputs_normalized_collapsed_ambiguous")))
dir.create(conservative_dir, recursive = TRUE, showWarnings = FALSE)
dir.create(collapsed_dir, recursive = TRUE, showWarnings = FALSE)

message("[INFO] INPUT_DIR: ", input_dir)
message("[INFO] MARKER_CATALOG: ", catalog_path)
message("[INFO] CONSERVATIVE_DIR: ", conservative_dir)
message("[INFO] COLLAPSED_DIR: ", collapsed_dir)

read_tsv <- function(path) as.data.frame(data.table::fread(path, check.names = FALSE), check.names = FALSE, stringsAsFactors = FALSE)
catalog <- read_tsv(catalog_path)
required <- c("marker_id", "ko_id", "cycle", "process", "direction", "default_include", "rationale", "note")
missing <- setdiff(required, names(catalog))
if (length(missing)) stop("Marker catalog lacks columns: ", paste(missing, collapse = ", "))
catalog$marker_id <- as.character(catalog$marker_id)
catalog$ko_id <- as.character(catalog$ko_id)
catalog$default_include <- tolower(as.character(catalog$default_include))

duplicate_kos <- names(which(table(catalog$ko_id) > 1L))
if (!length(duplicate_kos)) stop("No duplicated KO groups were detected; expected ambiguous marker families.")
message("[INFO] Ambiguous duplicated KOs: ", paste(duplicate_kos, collapse = ", "))

copy_nonmarker_files <- function(out_dir) {
  files <- list.files(input_dir, full.names = TRUE)
  # Avoid carrying stale pre-filtered marker derivatives into the corrected directories.
  keep <- !grepl("^marker_(dna|rna)", basename(files), ignore.case = TRUE)
  file.copy(files[keep & file.info(files)$isdir == FALSE], out_dir, overwrite = TRUE)
}
copy_nonmarker_files(conservative_dir)
copy_nonmarker_files(collapsed_dir)

reclose_cpm <- function(x) {
  sample_id <- x$sample_id
  mat <- as.matrix(x[, setdiff(names(x), "sample_id"), drop = FALSE])
  storage.mode(mat) <- "numeric"
  totals <- rowSums(mat, na.rm = TRUE)
  nz <- totals > 0
  mat[nz, ] <- sweep(mat[nz, , drop = FALSE], 1, totals[nz], "/") * 1e6
  mat[!nz, ] <- 0
  data.frame(sample_id = sample_id, mat, check.names = FALSE)
}

make_metadata <- function(feature_id, feature_type, rows, action) {
  data.frame(
    feature_id = feature_id,
    feature_type = feature_type,
    taxon_group = "marker",
    label = rows$display_label,
    marker = rows$display_label,
    ko = rows$ko_id,
    cycle = rows$cycle,
    process = rows$process,
    direction = rows$direction,
    default_include = rows$default_include,
    rationale = rows$rationale,
    note = rows$note,
    function_name = rows$process,
    ambiguity_action = action,
    stringsAsFactors = FALSE
  )
}

process_layer <- function(matrix_file, feature_type) {
  matrix_path <- file.path(input_dir, matrix_file)
  if (!file.exists(matrix_path)) stop("Missing normalized marker matrix: ", matrix_path)
  x <- read_tsv(matrix_path)
  if (!"sample_id" %in% names(x)) names(x)[1] <- "sample_id"
  feature_ids <- setdiff(names(x), "sample_id")
  unknown <- setdiff(feature_ids, catalog$marker_id)
  if (length(unknown)) stop("Marker features absent from catalog in ", matrix_file, ": ", paste(unknown, collapse = ", "))

  cat_present <- catalog[match(feature_ids, catalog$marker_id), , drop = FALSE]
  diagnostic_features <- feature_ids[cat_present$default_include == "yes"]
  conservative_raw <- x[, c("sample_id", diagnostic_features), drop = FALSE]
  conservative <- reclose_cpm(conservative_raw)
  data.table::fwrite(conservative, file.path(conservative_dir, matrix_file), sep = "\t")

  con_rows <- catalog[match(diagnostic_features, catalog$marker_id), , drop = FALSE]
  con_rows$display_label <- con_rows$marker_id
  conservative_md <- make_metadata(diagnostic_features, feature_type, con_rows, "diagnostic_default_include_yes")

  collapsed <- conservative_raw
  collapsed_md <- conservative_md
  audit_rows <- list()

  for (ko in duplicate_kos) {
    members <- intersect(catalog$marker_id[catalog$ko_id == ko], feature_ids)
    if (!length(members)) next
    values <- as.matrix(x[, members, drop = FALSE])
    storage.mode(values) <- "numeric"
    collapsed_id <- paste0(ko, "__", paste(sort(members), collapse = "_"))
    collapsed[[collapsed_id]] <- rowMeans(values, na.rm = TRUE)

    rows <- catalog[catalog$marker_id %in% members, , drop = FALSE]
    collapsed_row <- data.frame(
      marker_id = collapsed_id,
      ko_id = ko,
      cycle = paste(sort(unique(rows$cycle)), collapse = ";"),
      process = paste(sort(unique(rows$process)), collapse = " / "),
      direction = paste(sort(unique(rows$direction)), collapse = ";"),
      default_include = "ambiguous_collapsed",
      rationale = paste(sort(unique(rows$rationale)), collapse = " | "),
      note = paste0("Collapsed ambiguous KO family: ", paste(sort(members), collapse = "/")),
      display_label = paste0(paste(sort(members), collapse = "/"), " [", ko, "]"),
      stringsAsFactors = FALSE
    )
    collapsed_md <- rbind(collapsed_md, make_metadata(collapsed_id, feature_type, collapsed_row, "collapsed_ambiguous_KO"))

    max_pairwise_difference <- if (ncol(values) > 1L) {
      max(apply(values, 1, function(v) max(v) - min(v)), na.rm = TRUE)
    } else 0
    audit_rows[[length(audit_rows) + 1L]] <- data.frame(
      matrix_file = matrix_file, ko_id = ko, members = paste(sort(members), collapse = ";"),
      collapsed_feature_id = collapsed_id, max_within_sample_member_difference = max_pairwise_difference,
      stringsAsFactors = FALSE
    )
  }

  collapsed <- reclose_cpm(collapsed)
  data.table::fwrite(collapsed, file.path(collapsed_dir, matrix_file), sep = "\t")
  md_name <- if (feature_type == "marker_dna") "marker_dna_feature_metadata.tsv" else "marker_rna_feature_metadata.tsv"
  data.table::fwrite(conservative_md, file.path(conservative_dir, md_name), sep = "\t")
  data.table::fwrite(collapsed_md, file.path(collapsed_dir, md_name), sep = "\t")

  removed <- feature_ids[!feature_ids %in% diagnostic_features]
  decision <- data.frame(
    matrix_file = matrix_file,
    marker_id = feature_ids,
    ko_id = cat_present$ko_id,
    default_include = cat_present$default_include,
    primary_action = ifelse(feature_ids %in% diagnostic_features, "retained", "excluded_non_diagnostic"),
    supplementary_action = ifelse(
      cat_present$ko_id %in% duplicate_kos,
      "collapsed_by_KO",
      ifelse(feature_ids %in% diagnostic_features, "retained", "excluded_non_diagnostic")
    ),
    stringsAsFactors = FALSE
  )
  list(
    decision = decision,
    audit = if (length(audit_rows)) do.call(rbind, audit_rows) else data.frame(),
    summary = data.frame(
      matrix_file = matrix_file, input_features = length(feature_ids),
      conservative_features = length(diagnostic_features), collapsed_features = ncol(collapsed) - 1L,
      excluded_primary = length(removed), ambiguous_KO_groups_added = length(audit_rows),
      stringsAsFactors = FALSE
    )
  )
}

dna <- process_layer("marker_dna_abundance.tsv", "marker_dna")
rna <- process_layer("marker_rna_expression.tsv", "marker_rna")

decisions <- data.table::rbindlist(list(dna$decision, rna$decision), fill = TRUE)
audits <- data.table::rbindlist(list(dna$audit, rna$audit), fill = TRUE)
summaries <- data.table::rbindlist(list(dna$summary, rna$summary), fill = TRUE)
for (dir in c(conservative_dir, collapsed_dir)) {
  data.table::fwrite(decisions, file.path(dir, "marker_diagnostic_filter_decisions.tsv"), sep = "\t")
  data.table::fwrite(audits, file.path(dir, "ambiguous_KO_collapse_audit.tsv"), sep = "\t")
  data.table::fwrite(summaries, file.path(dir, "marker_diagnostic_filter_summary.tsv"), sep = "\t")
}

message("[INFO] Diagnostic marker summary:")
print(summaries)
message("[OK] Conservative and collapsed-ambiguity marker inputs prepared.")
