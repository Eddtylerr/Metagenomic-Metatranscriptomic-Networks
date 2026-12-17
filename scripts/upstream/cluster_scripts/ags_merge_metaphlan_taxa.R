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
profile_dir <- normalizePath(get_arg("profile-dir", file.path(data_root, "results", "taxonomy", "metaphlan")), mustWork = TRUE)
out_dir <- get_arg("out-dir", file.path(data_root, "results", "network_inputs"))
rank <- get_arg("rank", Sys.getenv("TAXON_RANK", "g"))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

pairs <- data.table::fread(file.path(data_root, "metadata", "ags_paired_conditions.tsv"))
samples <- pairs[use_for_balanced_illumina_network == "yes", metagenome_sample]

rank_prefix <- paste0(rank, "__")

taxon_group_from_lineage <- function(x) {
  parts <- strsplit(x, "\\|", fixed = FALSE)[[1]]
  kingdom <- parts[grepl("^k__", parts)]
  if (!length(kingdom)) return("unknown")
  kingdom <- sub("^k__", "", kingdom[[1]])
  if (tolower(kingdom) == "eukaryota") {
    phylum <- parts[grepl("^p__", parts)]
    phylum <- if (length(phylum)) tolower(sub("^p__", "", phylum[[1]])) else ""
    if (grepl("ascomycota|basidiomycota|chytridiomycota|mucoromycota|zoopagomycota", phylum)) {
      return("fungi")
    }
    return("protist")
  }
  tolower(kingdom)
}

read_profile <- function(sample) {
  path <- file.path(profile_dir, paste0(sample, ".profile.tsv"))
  if (!file.exists(path)) stop("Missing MetaPhlAn profile: ", path)
  lines <- readLines(path, warn = FALSE)
  lines <- lines[!grepl("^#", lines) & nzchar(lines)]
  if (!length(lines)) stop("Empty MetaPhlAn profile after removing comments: ", path)
  x <- data.table::fread(text = paste(lines, collapse = "\n"), sep = "\t", header = FALSE, fill = TRUE)
  if (ncol(x) < 3) stop("Unexpected MetaPhlAn format: ", path)
  data.frame(
    sample_id = sample,
    lineage = x[[1]],
    abundance = as.numeric(x[[3]]),
    stringsAsFactors = FALSE
  )
}

profiles <- do.call(rbind, lapply(samples, read_profile))
profiles <- profiles[grepl(paste0("(^|\\|)", rank_prefix), profiles$lineage), , drop = FALSE]
profiles$feature_id <- vapply(strsplit(profiles$lineage, "\\|"), function(parts) {
  hit <- parts[grepl(paste0("^", rank_prefix), parts)]
  if (!length(hit)) return(NA_character_)
  sub(paste0("^", rank_prefix), "", hit[[length(hit)]])
}, character(1))
profiles <- profiles[!is.na(profiles$feature_id) & profiles$feature_id != "" & profiles$feature_id != "unclassified", , drop = FALSE]
profiles$feature_id <- make.names(profiles$feature_id, unique = FALSE)

wide <- data.table::dcast(
  data.table::as.data.table(profiles[, c("sample_id", "feature_id", "abundance")]),
  sample_id ~ feature_id,
  value.var = "abundance",
  fun.aggregate = sum,
  fill = 0
)

metadata <- unique(profiles[, c("feature_id", "lineage")])
metadata$feature_type <- "taxon"
metadata$taxon_group <- vapply(metadata$lineage, taxon_group_from_lineage, character(1))
metadata$label <- metadata$feature_id
metadata <- metadata[, c("feature_id", "feature_type", "taxon_group", "label", "lineage")]

data.table::fwrite(wide, file.path(out_dir, "taxa_abundance.tsv"), sep = "\t")
data.table::fwrite(metadata, file.path(out_dir, "taxa_feature_metadata.tsv"), sep = "\t")

message("[INFO] Wrote ", file.path(out_dir, "taxa_abundance.tsv"))
message("[INFO] Wrote ", file.path(out_dir, "taxa_feature_metadata.tsv"))
