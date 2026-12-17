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
default_matrix_dir <- file.path(data_root, "cluster_scripts", "results", "network_inputs")
if (!dir.exists(default_matrix_dir)) default_matrix_dir <- file.path(data_root, "results", "network_inputs")
matrix_dir <- normalizePath(get_arg("matrix-dir", Sys.getenv("MATRIX_DIR", default_matrix_dir)), mustWork = TRUE)
out_dir <- get_arg("out-dir", Sys.getenv("FIVE_NETWORK_OUTDIR", file.path(data_root, "cluster_scripts", "results", "five_sparcc_gephi_safe_networks")))
condition_filter <- get_arg("condition", Sys.getenv("NETWORK_CONDITION", "all"))
method <- tolower(get_arg("method", Sys.getenv("NETWORK_METHOD", "sparcc")))
allow_spearman_fallback <- as.integer(get_arg("allow-spearman-fallback", Sys.getenv("ALLOW_SPEARMAN_FALLBACK", "0")))
cor_cut <- as.numeric(get_arg("cor-cut", Sys.getenv("COR_CUT", "0.7")))
min_prevalence <- as.integer(get_arg("min-prevalence", Sys.getenv("MIN_PREVALENCE", "2")))
balanced_feature_filter <- as.integer(get_arg("balanced-feature-filter", Sys.getenv("BALANCED_FEATURE_FILTER", "1")))
strict_missing <- as.integer(get_arg("strict-missing", Sys.getenv("STRICT_MISSING", "1")))
include_complete_all_edges <- as.integer(get_arg("include-complete-all-edges", Sys.getenv("INCLUDE_COMPLETE_ALL_EDGES", "0")))
complete_all_edges_only <- as.integer(get_arg("complete-all-edges-only", Sys.getenv("COMPLETE_ALL_EDGES_ONLY", "0")))

max_bacteria <- as.integer(get_arg("max-bacteria", Sys.getenv("MAX_BACTERIA", "300")))
max_fungi <- as.integer(get_arg("max-fungi", Sys.getenv("MAX_FUNGI", "180")))
max_protists <- as.integer(get_arg("max-protists", Sys.getenv("MAX_PROTISTS", "180")))
max_virus <- as.integer(get_arg("max-virus", Sys.getenv("MAX_VIRUS", "300")))
max_archaea <- as.integer(get_arg("max-archaea", Sys.getenv("MAX_ARCHAEA", "80")))
max_marker_dna <- as.integer(get_arg("max-marker-dna", Sys.getenv("MAX_MARKER_DNA", "200")))
max_marker_rna <- as.integer(get_arg("max-marker-rna", Sys.getenv("MAX_MARKER_RNA", "200")))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("[INFO] DATA_ROOT: ", data_root)
message("[INFO] MATRIX_DIR: ", matrix_dir)
message("[INFO] OUT_DIR: ", out_dir)
message("[INFO] METHOD: ", method)
message("[INFO] COR_CUT: ", cor_cut)
message("[INFO] MIN_PREVALENCE: ", min_prevalence)
message("[INFO] BALANCED_FEATURE_FILTER: ", balanced_feature_filter)
message("[INFO] INCLUDE_COMPLETE_ALL_EDGES: ", include_complete_all_edges)
message("[INFO] COMPLETE_ALL_EDGES_ONLY: ", complete_all_edges_only)

safe_name <- function(x) {
  x <- tolower(gsub("[^A-Za-z0-9]+", "_", x))
  gsub("^_|_$", "", x)
}

xml_escape <- function(x) {
  x <- ifelse(is.na(x), "", as.character(x))
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x <- gsub("'", "&apos;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}

need_file <- function(path) {
  if (!file.exists(path)) stop("Missing required file: ", path)
  path
}

read_matrix <- function(path) {
  x <- as.data.frame(dt(need_file(path)), check.names = FALSE)
  if (!"sample_id" %in% names(x)) names(x)[1] <- "sample_id"
  rownames(x) <- x$sample_id
  x$sample_id <- NULL
  x[] <- lapply(x, function(v) as.numeric(as.character(v)))
  missing_values <- sum(is.na(x))
  if (missing_values > 0) {
    msg <- paste0("Matrix contains ", missing_values, " missing/non-numeric values: ", path)
    if (strict_missing == 1L) stop(msg)
    warning(msg, " Coercing to zero because STRICT_MISSING=0.")
    x[is.na(x)] <- 0
  }
  as.matrix(x)
}

read_md <- function(path, features, default_type, default_group = "unknown") {
  if (!file.exists(path)) {
    return(data.frame(
      feature_id = features,
      feature_type = default_type,
      taxon_group = default_group,
      label = features,
      lineage = NA_character_,
      marker = NA_character_,
      ko = NA_character_,
      process = NA_character_,
      function_name = NA_character_,
      stringsAsFactors = FALSE
    ))
  }
  md <- as.data.frame(dt(path), stringsAsFactors = FALSE)
  if (!"feature_id" %in% names(md)) names(md)[1] <- "feature_id"
  if (!"feature_type" %in% names(md)) md$feature_type <- default_type
  if (!"taxon_group" %in% names(md)) md$taxon_group <- default_group
  if (!"label" %in% names(md)) md$label <- md$feature_id
  if ("function" %in% names(md) && !"function_name" %in% names(md)) md$function_name <- md[["function"]]
  keep <- unique(c("feature_id", "feature_type", "taxon_group", "label", "lineage", "marker", "ko", "process", "function_name"))
  for (col in setdiff(keep, names(md))) md[[col]] <- NA_character_
  md <- md[, keep, drop = FALSE]
  md <- md[match(features, md$feature_id), , drop = FALSE]
  missing <- is.na(md$feature_id)
  if (any(missing)) {
    md$feature_id[missing] <- features[missing]
    md$feature_type[missing] <- default_type
    md$taxon_group[missing] <- default_group
    md$label[missing] <- features[missing]
  }
  md
}

metadata_text <- function(md) {
  cols <- intersect(c("feature_id", "feature_type", "taxon_group", "label", "lineage"), names(md))
  tolower(apply(md[, cols, drop = FALSE], 1, paste, collapse = " ; "))
}

matches_any <- function(x, patterns) {
  if (!length(patterns)) return(rep(FALSE, length(x)))
  Reduce(`|`, lapply(patterns, grepl, x = x, fixed = TRUE))
}

filter_true_protists_in_taxa <- function(mat, md) {
  txt <- metadata_text(md)
  group <- tolower(ifelse(is.na(md$taxon_group), "unknown", md$taxon_group))
  is_protist <- group %in% c("protist", "protists", "protista")
  non_protist_patterns <- c(
    "archaeplastida", "viridiplantae", "streptophyta", "embryophyta",
    "chloroplastida", "plantae", "metazoa", "animalia", "bilateria",
    "chordata", "vertebrata", "mammalia", "arthropoda", "mollusca",
    "annelida", "echinodermata", "cnidaria", "porifera", "bryophyta",
    "tracheophyta", "magnoliophyta"
  )
  true_protist_patterns <- c(
    "alveolata", "amoebozoa", "apicomplexa", "bigyra", "cercozoa",
    "ciliophora", "cryptista", "cryptophy", "discoba", "dinoflagell",
    "euglen", "excavata", "foraminifera", "haptista", "haptophy",
    "heterolobosea", "labyrinthul", "lobosa", "metamonada", "myzozoa",
    "oomyc", "opalozoa", "percolozoa", "radiozoa", "rhizaria",
    "sagenista", "stramenopiles", "tubulinea"
  )
  remove_false_protists <- is_protist & (
    matches_any(txt, non_protist_patterns) | !matches_any(txt, true_protist_patterns)
  )
  keep <- !remove_false_protists
  removed <- md[remove_false_protists, , drop = FALSE]
  mat <- mat[, keep, drop = FALSE]
  md <- md[keep, , drop = FALSE]
  attr(mat, "removed_false_protists") <- removed
  list(mat = mat, md = md, removed = removed)
}

feature_class <- function(md) {
  safe_col <- function(col, default = "") {
    if (!col %in% names(md)) return(rep(default, nrow(md)))
    x <- as.character(md[[col]])
    x[is.na(x)] <- default
    x
  }
  group <- tolower(safe_col("taxon_group", "unknown"))
  text <- tolower(paste(
    safe_col("feature_id"), safe_col("feature_type"), safe_col("taxon_group"),
    safe_col("omics_layer"), safe_col("node_side"), safe_col("original_feature_id"),
    sep = " ; "
  ))
  out <- rep("unknown", nrow(md))
  out[grepl("marker_dna|functional dna|marker_dna__", text)] <- "marker_DNA"
  out[grepl("marker_rna|functional rna|marker_rna__", text)] <- "marker_RNA"
  is_marker <- out %in% c("marker_DNA", "marker_RNA")
  out[!is_marker & group %in% c("bacteria", "bacterial", "bacterium")] <- "bacteria"
  out[!is_marker & group %in% c("fungi", "fungus", "fungal")] <- "fungi"
  out[!is_marker & group %in% c("protist", "protists", "protista")] <- "protist"
  out[!is_marker & group %in% c("virus", "viruses", "viral")] <- "virus"
  out[!is_marker & group %in% c("archaea", "archaeal", "archaeon")] <- "archaea"
  out
}

class_color <- function(cls) {
  switch(
    cls,
    marker_RNA = c(255, 191, 111),
    marker_DNA = c(228, 26, 28),
    bacteria = c(0, 209, 255),
    fungi = c(210, 175, 120),
    protist = c(235, 255, 0),
    virus = c(31, 31, 31),
    archaea = c(106, 0, 168),
    c(120, 120, 120)
  )
}

prefix_mat <- function(mat, prefix) {
  colnames(mat) <- paste(prefix, colnames(mat), sep = "__")
  mat
}

prefix_md <- function(md, prefix, layer) {
  md$original_feature_id <- md$feature_id
  md$display_label <- ifelse(is.na(md$label) | md$label == "", md$feature_id, md$label)
  md$marker_name <- ifelse(is.na(md$marker) | md$marker == "", md$display_label, md$marker)
  md$feature_id <- paste(prefix, md$feature_id, sep = "__")
  md$node_side <- prefix
  md$omics_layer <- layer
  md
}

filter_features <- function(mat, md) {
  if (!ncol(mat)) return(mat)
  md <- md[match(colnames(mat), md$feature_id), , drop = FALSE]
  prevalence <- colSums(mat > 0, na.rm = TRUE)
  keep <- prevalence >= min_prevalence
  mat <- mat[, keep, drop = FALSE]
  md <- md[keep, , drop = FALSE]
  if (!ncol(mat)) return(mat)
  variable <- apply(mat, 2, stats::var, na.rm = TRUE) > 0
  mat <- mat[, variable, drop = FALSE]
  md <- md[variable, , drop = FALSE]
  if (!ncol(mat)) return(mat)
  if (balanced_feature_filter == 1L) {
    classes <- feature_class(md)
    score <- colMeans(mat, na.rm = TRUE)
    caps <- c(
      bacteria = max_bacteria, fungi = max_fungi, protist = max_protists,
      virus = max_virus, archaea = max_archaea,
      marker_DNA = max_marker_dna, marker_RNA = max_marker_rna,
      unknown = 80
    )
    keep_names <- character()
    for (class_name in names(caps)) {
      class_features <- colnames(mat)[classes == class_name]
      if (!length(class_features)) next
      class_features <- names(sort(score[class_features], decreasing = TRUE))
      keep_names <- c(keep_names, head(class_features, caps[[class_name]]))
    }
    mat <- mat[, intersect(unique(keep_names), colnames(mat)), drop = FALSE]
  }
  mat
}

spearman_edges <- function(mat) {
  features <- colnames(mat)
  empty <- data.frame(source = character(), target = character(), rho = numeric(), pvalue = numeric(), fdr = numeric())
  if (length(features) < 2 || nrow(mat) < 3) return(empty)
  rows <- vector("list", length(features) * (length(features) - 1) / 2)
  k <- 1L
  for (i in seq_len(length(features) - 1L)) {
    for (j in seq.int(i + 1L, length(features))) {
      test <- suppressWarnings(stats::cor.test(mat[, i], mat[, j], method = "spearman", exact = FALSE))
      rows[[k]] <- data.frame(source = features[i], target = features[j], rho = unname(test$estimate), pvalue = test$p.value)
      k <- k + 1L
    }
  }
  edges <- do.call(rbind, rows)
  edges$fdr <- stats::p.adjust(edges$pvalue, method = "BH")
  edges
}

sparcc_edges <- function(mat) {
  if (!requireNamespace("SpiecEasi", quietly = TRUE)) {
    if (allow_spearman_fallback == 1L) {
      warning("SpiecEasi is not installed; falling back to Spearman because ALLOW_SPEARMAN_FALLBACK=1.")
      return(spearman_edges(mat))
    }
    stop("SpiecEasi is required for NETWORK_METHOD=sparcc. Install/load it or set ALLOW_SPEARMAN_FALLBACK=1.")
  }
  corr <- SpiecEasi::sparcc(mat)$Cor
  if (is.null(colnames(corr)) || !length(colnames(corr))) colnames(corr) <- colnames(mat)
  if (is.null(rownames(corr)) || !length(rownames(corr))) rownames(corr) <- colnames(mat)
  features <- colnames(corr)
  idx <- which(upper.tri(corr), arr.ind = TRUE)
  if (!nrow(idx)) {
    return(data.frame(source = character(), target = character(), rho = numeric(), pvalue = numeric(), fdr = numeric()))
  }
  data.frame(
    source = features[idx[, 1]],
    target = features[idx[, 2]],
    rho = corr[idx],
    pvalue = NA_real_,
    fdr = NA_real_,
    stringsAsFactors = FALSE
  )
}

calc_edges <- function(mat) {
  empty <- data.frame(source = character(), target = character(), rho = numeric(), pvalue = numeric(), fdr = numeric(), weight = numeric(), sign = character())
  if (ncol(mat) < 2 || nrow(mat) < 3) return(empty)
  edges <- if (method == "sparcc") sparcc_edges(mat) else spearman_edges(mat)
  edges <- edges[is.finite(edges$rho) & abs(edges$rho) >= cor_cut, , drop = FALSE]
  if (!nrow(edges)) return(empty)
  edges$weight <- abs(edges$rho)
  edges$sign <- ifelse(edges$rho >= 0, "positive", "negative")
  edges
}

add_topology <- function(nodes, edges) {
  nodes$degree <- 0L
  nodes$betweenness <- NA_real_
  nodes$module <- NA_character_
  if (!nrow(nodes)) return(nodes)
  if (!nrow(edges)) {
    nodes$module <- "M0"
    return(nodes)
  }
  nodes$degree <- tabulate(match(c(edges$source, edges$target), nodes$feature_id), nbins = nrow(nodes))
  if (requireNamespace("igraph", quietly = TRUE)) {
    g <- igraph::graph_from_data_frame(edges[, c("source", "target", "weight", "sign")], directed = FALSE, vertices = nodes)
    nodes$betweenness <- as.numeric(igraph::betweenness(g, directed = FALSE, weights = NA, normalized = TRUE))
    cl <- igraph::cluster_louvain(g, weights = edges$weight)
    membership <- igraph::membership(cl)
    nodes$module <- paste0("M", as.integer(membership[nodes$feature_id]))
  } else {
    warning("R package 'igraph' is not installed; betweenness and modules will be omitted.")
    nodes$module <- "MNA"
  }
  nodes
}

ensure_cols <- function(x, cols) {
  for (col in cols) if (!col %in% names(x)) x[[col]] <- NA
  x
}

prepare_node_labels <- function(nodes) {
  nodes <- ensure_cols(nodes, c(
    "feature_id", "label", "display_label", "original_feature_id",
    "lineage", "marker", "marker_name", "ko", "process", "function_name",
    "omics_layer", "node_side", "feature_type", "taxon_group"
  ))
  nodes$original_feature_id <- ifelse(
    is.na(nodes$original_feature_id) | nodes$original_feature_id == "",
    nodes$feature_id,
    nodes$original_feature_id
  )
  nodes$display_label <- ifelse(
    is.na(nodes$display_label) | nodes$display_label == "",
    ifelse(is.na(nodes$label) | nodes$label == "", nodes$original_feature_id, nodes$label),
    nodes$display_label
  )
  nodes$marker_name <- ifelse(
    is.na(nodes$marker_name) | nodes$marker_name == "",
    ifelse(is.na(nodes$marker) | nodes$marker == "", nodes$display_label, nodes$marker),
    nodes$marker_name
  )
  nodes$gephi_label <- nodes$display_label
  nodes$taxonomic_label <- ifelse(
    nodes$node_class %in% c("bacteria", "fungi", "protist", "virus", "archaea"),
    nodes$display_label,
    ""
  )
  nodes$functional_label <- ifelse(
    nodes$node_class %in% c("marker_DNA", "marker_RNA"),
    nodes$marker_name,
    ""
  )
  nodes
}

write_gexf <- function(nodes, edges, path) {
  nodes <- prepare_node_labels(nodes)
  nodes <- ensure_cols(nodes, c("feature_id", "display_label", "omics_layer", "node_side", "feature_type", "taxon_group",
                               "original_feature_id", "lineage", "marker_name", "ko", "process", "function_name",
                               "degree", "betweenness", "module", "node_class", "gephi_label", "taxonomic_label", "functional_label"))
  edges <- ensure_cols(edges, c("source", "target", "rho", "weight", "sign", "pvalue", "fdr"))
  ids <- setNames(seq_len(nrow(nodes)) - 1L, nodes$feature_id)
  node_attrs <- c("omics_layer", "node_side", "feature_type", "taxon_group", "display_label", "original_feature_id",
                  "lineage", "marker_name", "ko", "process", "function_name", "degree", "betweenness", "module", "node_class",
                  "gephi_label", "taxonomic_label", "functional_label")
  con <- file(path, "w", encoding = "UTF-8")
  on.exit(close(con), add = TRUE)
  writeLines('<?xml version="1.0" encoding="UTF-8"?>', con)
  writeLines('<gexf xmlns="http://www.gexf.net/1.2draft" xmlns:viz="http://www.gexf.net/1.2draft/viz" version="1.2">', con)
  writeLines('<graph mode="static" defaultedgetype="undirected">', con)
  writeLines('<attributes class="node">', con)
  for (attr in node_attrs) {
    type <- ifelse(attr == "degree", "integer", ifelse(attr == "betweenness", "double", "string"))
    writeLines(sprintf('<attribute id="node_%s" title="%s" type="%s" />', attr, attr, type), con)
  }
  writeLines('</attributes><attributes class="edge">', con)
  for (attr in c("rho", "abs_rho", "pvalue", "fdr")) writeLines(sprintf('<attribute id="edge_%s" title="%s" type="double" />', attr, attr), con)
  writeLines('<attribute id="edge_sign" title="sign" type="string" />', con)
  writeLines('</attributes><nodes>', con)
  for (i in seq_len(nrow(nodes))) {
    rgb <- class_color(nodes$node_class[i])
    size <- 6 + 28 * ifelse(is.finite(nodes$betweenness[i]), nodes$betweenness[i], 0)
    writeLines(sprintf('<node id="%s" label="%s">', ids[[nodes$feature_id[i]]], xml_escape(nodes$display_label[i])), con)
    writeLines("<attvalues>", con)
    for (attr in node_attrs) writeLines(sprintf('<attvalue for="node_%s" value="%s" />', attr, xml_escape(nodes[[attr]][i])), con)
    writeLines("</attvalues>", con)
    writeLines(sprintf('<viz:color r="%d" g="%d" b="%d" a="1.0" />', rgb[1], rgb[2], rgb[3]), con)
    writeLines(sprintf('<viz:size value="%.4f" />', size), con)
    writeLines("</node>", con)
  }
  writeLines("</nodes><edges>", con)
  for (i in seq_len(nrow(edges))) {
    if (!edges$source[i] %in% names(ids) || !edges$target[i] %in% names(ids)) next
    edge_rgb <- if (edges$rho[i] >= 0) c(57, 181, 74) else c(222, 64, 91)
    writeLines(sprintf('<edge id="%d" source="%s" target="%s" weight="%.8f">', i - 1L, ids[[edges$source[i]]], ids[[edges$target[i]]], edges$weight[i]), con)
    writeLines("<attvalues>", con)
    writeLines(sprintf('<attvalue for="edge_rho" value="%.8f" />', edges$rho[i]), con)
    writeLines(sprintf('<attvalue for="edge_abs_rho" value="%.8f" />', abs(edges$rho[i])), con)
    if (is.finite(edges$pvalue[i])) writeLines(sprintf('<attvalue for="edge_pvalue" value="%.8g" />', edges$pvalue[i]), con)
    if (is.finite(edges$fdr[i])) writeLines(sprintf('<attvalue for="edge_fdr" value="%.8g" />', edges$fdr[i]), con)
    writeLines(sprintf('<attvalue for="edge_sign" value="%s" />', edges$sign[i]), con)
    writeLines("</attvalues>", con)
    writeLines(sprintf('<viz:color r="%d" g="%d" b="%d" a="0.35" />', edge_rgb[1], edge_rgb[2], edge_rgb[3]), con)
    writeLines("</edge>", con)
  }
  writeLines("</edges></graph></gexf>", con)
}

write_graphml <- function(nodes, edges, path) {
  nodes <- prepare_node_labels(nodes)
  con <- file(path, "w", encoding = "UTF-8")
  on.exit(close(con), add = TRUE)
  writeLines('<?xml version="1.0" encoding="UTF-8"?>', con)
  writeLines('<graphml xmlns="http://graphml.graphdrawing.org/xmlns">', con)
  for (key in c("label", "gephi_label", "taxonomic_label", "functional_label", "display_label", "lineage",
                "node_class", "omics_layer", "taxon_group", "marker_name", "ko", "process", "function_name",
                "degree", "betweenness", "module")) {
    type <- ifelse(key == "degree", "int", ifelse(key == "betweenness", "double", "string"))
    writeLines(sprintf('<key id="%s" for="node" attr.name="%s" attr.type="%s"/>', key, key, type), con)
  }
  for (key in c("rho", "weight", "sign")) {
    type <- ifelse(key == "sign", "string", "double")
    writeLines(sprintf('<key id="%s" for="edge" attr.name="%s" attr.type="%s"/>', key, key, type), con)
  }
  writeLines('<graph id="G" edgedefault="undirected">', con)
  for (i in seq_len(nrow(nodes))) {
    writeLines(sprintf('<node id="%s">', xml_escape(nodes$feature_id[i])), con)
    values <- list(
      label = nodes$display_label[i], gephi_label = nodes$gephi_label[i],
      taxonomic_label = nodes$taxonomic_label[i], functional_label = nodes$functional_label[i],
      display_label = nodes$display_label[i], lineage = nodes$lineage[i],
      node_class = nodes$node_class[i], omics_layer = nodes$omics_layer[i],
      taxon_group = nodes$taxon_group[i], marker_name = nodes$marker_name[i], ko = nodes$ko[i],
      process = nodes$process[i], function_name = nodes$function_name[i], degree = nodes$degree[i],
      betweenness = nodes$betweenness[i], module = nodes$module[i]
    )
    for (key in names(values)) writeLines(sprintf('<data key="%s">%s</data>', key, xml_escape(values[[key]])), con)
    writeLines('</node>', con)
  }
  for (i in seq_len(nrow(edges))) {
    writeLines(sprintf('<edge id="e%d" source="%s" target="%s">', i, xml_escape(edges$source[i]), xml_escape(edges$target[i])), con)
    writeLines(sprintf('<data key="rho">%.8f</data>', edges$rho[i]), con)
    writeLines(sprintf('<data key="weight">%.8f</data>', edges$weight[i]), con)
    writeLines(sprintf('<data key="sign">%s</data>', edges$sign[i]), con)
    writeLines('</edge>', con)
  }
  writeLines('</graph></graphml>', con)
}

write_balance_tables <- function(nodes, edges, out_path) {
  empty_node <- data.frame(
    node_class = character(),
    nodes = integer(),
    node_percent = numeric(),
    edge_endpoints = integer(),
    edge_endpoint_percent = numeric()
  )
  empty_class <- data.frame(
    class_pair = character(),
    total_edges = integer(),
    positive_edges = integer(),
    negative_edges = integer(),
    positive_percent = numeric(),
    negative_percent = numeric()
  )
  empty_module <- data.frame(
    source_module = character(),
    total_edges = integer(),
    positive_edges = integer(),
    negative_edges = integer(),
    positive_percent = numeric(),
    negative_percent = numeric()
  )
  if (!nrow(nodes)) {
    write.table(empty_node, file.path(out_path, "node_class_balance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    write.table(empty_class, file.path(out_path, "layer_pair_edge_balance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    write.table(empty_module, file.path(out_path, "module_within_edge_balance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    return(invisible(NULL))
  }

  node_counts <- as.data.frame(table(nodes$node_class), stringsAsFactors = FALSE)
  names(node_counts) <- c("node_class", "nodes")
  node_counts$node_percent <- 100 * node_counts$nodes / sum(node_counts$nodes)
  endpoint_counts <- if (nrow(edges)) {
    as.data.frame(table(c(
      nodes$node_class[match(edges$source, nodes$feature_id)],
      nodes$node_class[match(edges$target, nodes$feature_id)]
    )), stringsAsFactors = FALSE)
  } else {
    data.frame(Var1 = character(), Freq = integer())
  }
  names(endpoint_counts) <- c("node_class", "edge_endpoints")
  node_balance <- merge(node_counts, endpoint_counts, by = "node_class", all.x = TRUE)
  node_balance$edge_endpoints[is.na(node_balance$edge_endpoints)] <- 0L
  total_endpoints <- sum(node_balance$edge_endpoints)
  node_balance$edge_endpoint_percent <- if (total_endpoints > 0) {
    100 * node_balance$edge_endpoints / total_endpoints
  } else {
    0
  }
  node_balance <- node_balance[order(-node_balance$nodes, node_balance$node_class), , drop = FALSE]
  write.table(node_balance, file.path(out_path, "node_class_balance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

  if (!nrow(edges)) {
    write.table(empty_class, file.path(out_path, "layer_pair_edge_balance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    write.table(empty_module, file.path(out_path, "module_within_edge_balance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
    return(invisible(NULL))
  }
  source_idx <- match(edges$source, nodes$feature_id)
  target_idx <- match(edges$target, nodes$feature_id)
  edge_nodes <- edges
  edge_nodes$source_class <- nodes$node_class[source_idx]
  edge_nodes$target_class <- nodes$node_class[target_idx]
  edge_nodes$source_module <- nodes$module[source_idx]
  edge_nodes$target_module <- nodes$module[target_idx]
  edge_nodes$class_pair <- ifelse(edge_nodes$source_class <= edge_nodes$target_class,
                                  paste(edge_nodes$source_class, edge_nodes$target_class, sep = "__"),
                                  paste(edge_nodes$target_class, edge_nodes$source_class, sep = "__"))
  class_balance <- as.data.frame(data.table::as.data.table(edge_nodes)[, .(
    total_edges = .N,
    positive_edges = sum(sign == "positive"),
    negative_edges = sum(sign == "negative"),
    positive_percent = 100 * sum(sign == "positive") / .N,
    negative_percent = 100 * sum(sign == "negative") / .N
  ), by = class_pair])
  within_module_edges <- edge_nodes[
    !is.na(edge_nodes$source_module) &
      !is.na(edge_nodes$target_module) &
      edge_nodes$source_module == edge_nodes$target_module,
    ,
    drop = FALSE
  ]
  if (nrow(within_module_edges)) {
    module_balance <- as.data.frame(data.table::as.data.table(within_module_edges)[, .(
      total_edges = .N,
      positive_edges = sum(sign == "positive"),
      negative_edges = sum(sign == "negative"),
      positive_percent = 100 * sum(sign == "positive") / .N,
      negative_percent = 100 * sum(sign == "negative") / .N
    ), by = source_module])
  } else {
    module_balance <- empty_module
  }
  write.table(class_balance, file.path(out_path, "layer_pair_edge_balance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(module_balance, file.path(out_path, "module_within_edge_balance.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}

map_samples <- function(mat, pairs, sample_col) {
  map <- setNames(pairs$unit_id, pairs[[sample_col]])
  keep <- intersect(rownames(mat), names(map))
  out <- mat[keep, , drop = FALSE]
  rownames(out) <- unname(map[keep])
  out[order(rownames(out)), , drop = FALSE]
}

filter_edges_by_assay <- function(edges, md, edge_filter = "all") {
  if (!nrow(edges) || identical(edge_filter, "all")) return(edges)
  classes <- feature_class(md)
  names(classes) <- md$feature_id
  source_class <- unname(classes[edges$source])
  target_class <- unname(classes[edges$target])
  microbial_taxa <- c("bacteria", "fungi", "protist", "archaea")
  if (identical(edge_filter, "taxa_virus")) {
    keep <- (source_class == "virus" & target_class %in% microbial_taxa) |
      (target_class == "virus" & source_class %in% microbial_taxa)
    return(edges[keep, , drop = FALSE])
  }
  stop("Unknown edge_filter: ", edge_filter)
}

subset_by_node_class <- function(mat, md, classes) {
  md <- md[match(colnames(mat), md$feature_id), , drop = FALSE]
  node_class <- feature_class(md)
  keep <- node_class %in% classes
  list(mat = mat[, keep, drop = FALSE], md = md[keep, , drop = FALSE])
}

run_network <- function(dataset_name, condition_name, assay_name, mat, md, condition_dir, edge_filter = "all") {
  assay_dir <- file.path(condition_dir, assay_name)
  dir.create(assay_dir, recursive = TRUE, showWarnings = FALSE)
  md <- md[match(colnames(mat), md$feature_id), , drop = FALSE]
  mat <- filter_features(mat, md)
  md <- md[match(colnames(mat), md$feature_id), , drop = FALSE]
  if (ncol(mat) < 2 || nrow(mat) < 3) {
    warning("Skipping ", dataset_name, " / ", condition_name, " / ", assay_name, ": insufficient matrix after filtering.")
  }
  edges <- calc_edges(mat)
  edges <- filter_edges_by_assay(edges, md, edge_filter)
  used <- if (nrow(edges)) sort(unique(c(edges$source, edges$target))) else colnames(mat)
  nodes <- md[match(used, md$feature_id), , drop = FALSE]
  nodes$feature_id <- used
  nodes$node_class <- feature_class(nodes)
  nodes <- add_topology(nodes, edges)
  nodes <- prepare_node_labels(nodes)
  edges <- edges[edges$source %in% nodes$feature_id & edges$target %in% nodes$feature_id, , drop = FALSE]

  write.table(data.frame(sample_id = rownames(mat), mat, check.names = FALSE), file.path(assay_dir, "input_matrix.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(edges, file.path(assay_dir, "edges.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(nodes, file.path(assay_dir, "nodes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write_balance_tables(nodes, edges, assay_dir)

  total_edges <- nrow(edges)
  positive_edges <- sum(edges$sign == "positive")
  negative_edges <- sum(edges$sign == "negative")
  summary <- data.frame(
    dataset = dataset_name,
    condition = condition_name,
    assay = assay_name,
    edge_filter = edge_filter,
    method = method,
    samples = nrow(mat),
    input_features = ncol(mat),
    nodes = nrow(nodes),
    total_edges = total_edges,
    positive_edges = positive_edges,
    negative_edges = negative_edges,
    positive_percent = ifelse(total_edges > 0, positive_edges / total_edges * 100, 0),
    negative_percent = ifelse(total_edges > 0, negative_edges / total_edges * 100, 0),
    positive_negative_ratio = ifelse(negative_edges > 0, positive_edges / negative_edges, NA_real_),
    cor_cut = cor_cut,
    min_prevalence = min_prevalence
  )
  write.table(summary, file.path(assay_dir, "summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write_gexf(nodes, edges, file.path(assay_dir, "network.gexf"))
  write_graphml(nodes, edges, file.path(assay_dir, "network.graphml"))
  message("[INFO] ", condition_name, " / ", assay_name, ": samples=", nrow(mat), " features=", ncol(mat), " nodes=", nrow(nodes), " edges=", total_edges, " positive=", positive_edges, " negative=", negative_edges)
  summary
}

pairs <- dt(file.path(data_root, "metadata", "ags_paired_conditions.tsv"))
pairs <- pairs[use_for_balanced_illumina_network == "yes"]
pairs[, unit_id := paste(gsub("[^A-Za-z0-9]+", "_", condition), replicate, sep = "_")]

conditions <- unique(pairs$condition)
conditions <- conditions[safe_name(conditions) %in% c("influent", "influen", "effluent")]
if (!identical(tolower(condition_filter), "all")) {
  target <- safe_name(condition_filter)
  conditions <- conditions[safe_name(conditions) == target | tolower(conditions) == tolower(condition_filter)]
}
if (!length(conditions)) stop("No matching conditions for NETWORK_CONDITION=", condition_filter)

matrix_file <- function(name) file.path(matrix_dir, name)

taxa_no_virus <- read_matrix(matrix_file("expanded_taxa_bacteria_fungi_protists_abundance.tsv"))
taxa_no_virus_md <- read_md(matrix_file("expanded_taxa_bacteria_fungi_protists_feature_metadata.tsv"), colnames(taxa_no_virus), "taxon", "unknown")
taxa_no_virus_filtered <- filter_true_protists_in_taxa(taxa_no_virus, taxa_no_virus_md)
taxa_no_virus <- taxa_no_virus_filtered$mat
taxa_no_virus_md <- taxa_no_virus_filtered$md

taxa_virus <- read_matrix(matrix_file("expanded_taxa_bacteria_fungi_protists_virus_abundance.tsv"))
taxa_virus_md <- read_md(matrix_file("expanded_taxa_bacteria_fungi_protists_virus_feature_metadata.tsv"), colnames(taxa_virus), "taxon", "unknown")
taxa_virus_filtered <- filter_true_protists_in_taxa(taxa_virus, taxa_virus_md)
taxa_virus <- taxa_virus_filtered$mat
taxa_virus_md <- taxa_virus_filtered$md

marker_dna <- read_matrix(matrix_file("marker_dna_abundance.tsv"))
marker_dna_md <- read_md(matrix_file("marker_dna_feature_metadata.tsv"), colnames(marker_dna), "marker_dna", "marker")
marker_rna <- read_matrix(matrix_file("marker_rna_expression.tsv"))
marker_rna_md <- read_md(matrix_file("marker_rna_feature_metadata.tsv"), colnames(marker_rna), "marker_rna", "marker")

make_removed_report <- function(matrix_name, removed) {
  if (!nrow(removed)) {
    return(data.frame(matrix = character(), removed, check.names = FALSE))
  }
  data.frame(matrix = rep(matrix_name, nrow(removed)), removed, check.names = FALSE)
}

protist_report <- rbind(
  make_removed_report("expanded_taxa_bacteria_fungi_protists_abundance.tsv", taxa_no_virus_filtered$removed),
  make_removed_report("expanded_taxa_bacteria_fungi_protists_virus_abundance.tsv", taxa_virus_filtered$removed)
)
if (nrow(protist_report)) {
  write.table(protist_report, file.path(out_dir, "removed_false_18s_protists.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
} else {
  message("[INFO] No false 18S protists were removed by the in-script filter.")
}

summary_rows <- list()

for (condition_name in conditions) {
  p <- pairs[condition == condition_name]
  condition_dir <- file.path(out_dir, safe_name(condition_name))
  dir.create(condition_dir, recursive = TRUE, showWarnings = FALSE)

  taxa_no_v_c <- map_samples(taxa_no_virus, p, "metagenome_sample")
  taxa_v_c <- map_samples(taxa_virus, p, "metagenome_sample")
  dna_c <- map_samples(marker_dna, p, "metagenome_sample")
  rna_c <- map_samples(marker_rna, p, "metatranscriptome_sample")
  virus_only <- subset_by_node_class(taxa_v_c, taxa_virus_md, "virus")

  common_marker_units <- sort(intersect(rownames(dna_c), rownames(rna_c)))
  dna_rna_mat <- cbind(
    prefix_mat(dna_c[common_marker_units, , drop = FALSE], "marker_DNA"),
    prefix_mat(rna_c[common_marker_units, , drop = FALSE], "marker_RNA")
  )
  dna_rna_md <- rbind(
    prefix_md(marker_dna_md, "marker_DNA", "marker_DNA"),
    prefix_md(marker_rna_md, "marker_RNA", "marker_RNA")
  )

  if (complete_all_edges_only != 1L) {
    summary_rows[[length(summary_rows) + 1L]] <- run_network("microorganisms_no_virus", condition_name, "taxa_only_no_virus", taxa_no_v_c, taxa_no_virus_md, condition_dir)
    summary_rows[[length(summary_rows) + 1L]] <- run_network("microorganisms_with_virus", condition_name, "taxa_only_with_virus", taxa_v_c, taxa_virus_md, condition_dir)
    summary_rows[[length(summary_rows) + 1L]] <- run_network("taxa_virus_cross_layer", condition_name, "taxa_virus", taxa_v_c, taxa_virus_md, condition_dir, edge_filter = "taxa_virus")
    summary_rows[[length(summary_rows) + 1L]] <- run_network("virus_only", condition_name, "virus_only", virus_only$mat, virus_only$md, condition_dir)
    summary_rows[[length(summary_rows) + 1L]] <- run_network("marker_DNA", condition_name, "marker_dna_only", dna_c, marker_dna_md, condition_dir)
    summary_rows[[length(summary_rows) + 1L]] <- run_network("marker_RNA", condition_name, "marker_rna_only", rna_c, marker_rna_md, condition_dir)
    summary_rows[[length(summary_rows) + 1L]] <- run_network("marker_DNA_marker_RNA", condition_name, "marker_dna_rna", dna_rna_mat, dna_rna_md, condition_dir)
  }

  if (include_complete_all_edges == 1L || complete_all_edges_only == 1L) {
    common_no_virus_units <- Reduce(intersect, list(rownames(taxa_no_v_c), rownames(dna_c), rownames(rna_c)))
    common_no_virus_units <- sort(common_no_virus_units)
    complete_no_virus_mat <- cbind(
      taxa_no_v_c[common_no_virus_units, , drop = FALSE],
      prefix_mat(dna_c[common_no_virus_units, , drop = FALSE], "marker_DNA"),
      prefix_mat(rna_c[common_no_virus_units, , drop = FALSE], "marker_RNA")
    )
    complete_no_virus_md <- as.data.frame(data.table::rbindlist(list(
      taxa_no_virus_md,
      prefix_md(marker_dna_md, "marker_DNA", "marker_DNA"),
      prefix_md(marker_rna_md, "marker_RNA", "marker_RNA")
    ), fill = TRUE))
    summary_rows[[length(summary_rows) + 1L]] <- run_network("complete_integrated_no_virus", condition_name, "complete_integrated_no_virus", complete_no_virus_mat, complete_no_virus_md, condition_dir)

    common_virus_units <- Reduce(intersect, list(rownames(taxa_v_c), rownames(dna_c), rownames(rna_c)))
    common_virus_units <- sort(common_virus_units)
    complete_virus_mat <- cbind(
      taxa_v_c[common_virus_units, , drop = FALSE],
      prefix_mat(dna_c[common_virus_units, , drop = FALSE], "marker_DNA"),
      prefix_mat(rna_c[common_virus_units, , drop = FALSE], "marker_RNA")
    )
    complete_virus_md <- as.data.frame(data.table::rbindlist(list(
      taxa_virus_md,
      prefix_md(marker_dna_md, "marker_DNA", "marker_DNA"),
      prefix_md(marker_rna_md, "marker_RNA", "marker_RNA")
    ), fill = TRUE))
    summary_rows[[length(summary_rows) + 1L]] <- run_network("complete_integrated_with_virus", condition_name, "complete_integrated_with_virus", complete_virus_mat, complete_virus_md, condition_dir)
  }
}

summary_all <- do.call(rbind, summary_rows)
write.table(summary_all, file.path(out_dir, "five_network_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message("[INFO] Wrote summary: ", file.path(out_dir, "five_network_summary.tsv"))
