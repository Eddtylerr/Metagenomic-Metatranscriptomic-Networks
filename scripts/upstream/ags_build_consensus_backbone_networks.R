#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) stop("R package 'data.table' is required.")
  if (!requireNamespace("igraph", quietly = TRUE)) stop("R package 'igraph' is required.")
})

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) return(default)
  sub(paste0("^--", name, "="), "", hit[[1]])
}

root <- normalizePath(get_arg("sensitivity-root", Sys.getenv("SENSITIVITY_ROOT", ".")), mustWork = TRUE)
out_dir <- get_arg("out-dir", Sys.getenv("CONSENSUS_OUTDIR", file.path(dirname(root), "consensus_backbone_networks_normalized")))
reference_id <- get_arg("reference-id", Sys.getenv("SENSITIVITY_REFERENCE_ID", "cor0.7_prev2"))
min_edge_configs <- as.integer(get_arg("min-edge-configurations", Sys.getenv("MIN_EDGE_CONFIGURATIONS", "5")))
min_hub_configs <- as.integer(get_arg("min-hub-configurations", Sys.getenv("MIN_HUB_CONFIGURATIONS", "4")))
catalog_path <- normalizePath(get_arg("marker-catalog", Sys.getenv("MARKER_CATALOG", "")), mustWork = TRUE)
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

message("[INFO] SENSITIVITY_ROOT: ", root)
message("[INFO] OUT_DIR: ", out_dir)
message("[INFO] REFERENCE_ID: ", reference_id)
message("[INFO] MIN_EDGE_CONFIGURATIONS: ", min_edge_configs)
message("[INFO] MIN_HUB_CONFIGURATIONS: ", min_hub_configs)
message("[INFO] MARKER_CATALOG: ", catalog_path)

safe_read <- function(path) as.data.frame(data.table::fread(path), stringsAsFactors = FALSE)

xml_escape <- function(x) {
  x <- ifelse(is.na(x), "", as.character(x))
  x <- gsub("&", "&amp;", x, fixed = TRUE)
  x <- gsub("\"", "&quot;", x, fixed = TRUE)
  x <- gsub("'", "&apos;", x, fixed = TRUE)
  x <- gsub("<", "&lt;", x, fixed = TRUE)
  gsub(">", "&gt;", x, fixed = TRUE)
}

ensure_cols <- function(x, cols) {
  for (col in cols) if (!col %in% names(x)) x[[col]] <- NA
  x
}

class_color <- function(cls) {
  switch(
    as.character(cls),
    marker_RNA = c(255, 191, 111), marker_DNA = c(228, 26, 28),
    bacteria = c(0, 209, 255), fungi = c(210, 175, 120),
    protist = c(235, 255, 0), virus = c(31, 31, 31),
    archaea = c(106, 0, 168), c(120, 120, 120)
  )
}

network_name <- function(config_dir, network_dir) {
  rel <- substring(normalizePath(network_dir), nchar(normalizePath(config_dir)) + 2L)
  gsub("/", "__", rel, fixed = TRUE)
}

config_dirs <- list.dirs(file.path(root, "networks"), recursive = FALSE, full.names = TRUE)
config_dirs <- config_dirs[file.exists(file.path(config_dirs, "five_network_summary.tsv"))]
n_configs <- length(config_dirs)
if (n_configs < min_edge_configs) stop("Only ", n_configs, " completed configurations; need at least ", min_edge_configs)
if (!reference_id %in% basename(config_dirs)) stop("Reference configuration not found: ", reference_id)

top_path <- file.path(root, "summary", "top_betweenness_stability.tsv")
if (!file.exists(top_path)) stop("Missing top-node stability table: ", top_path)
top_stability <- safe_read(top_path)
catalog <- safe_read(catalog_path)
required_catalog_cols <- c("marker_id", "ko_id", "cycle", "process", "direction", "default_include", "rationale", "note")
missing_catalog_cols <- setdiff(required_catalog_cols, names(catalog))
if (length(missing_catalog_cols)) stop("Marker catalog lacks columns: ", paste(missing_catalog_cols, collapse = ", "))
catalog <- catalog[!duplicated(catalog$marker_id), required_catalog_cols, drop = FALSE]

edge_tables <- list()
node_tables <- list()
for (config_dir in config_dirs) {
  config_id <- basename(config_dir)
  edge_paths <- list.files(config_dir, pattern = "^edges\\.tsv$", recursive = TRUE, full.names = TRUE)
  for (edge_path in edge_paths) {
    network_dir <- dirname(edge_path)
    node_path <- file.path(network_dir, "nodes.tsv")
    if (!file.exists(node_path)) next
    name <- network_name(config_dir, network_dir)
    edges <- safe_read(edge_path)
    if (!nrow(edges)) next
    edges$source <- as.character(edges$source)
    edges$target <- as.character(edges$target)
    edges$rho <- if ("rho" %in% names(edges)) suppressWarnings(as.numeric(edges$rho)) else NA_real_
    if (!"sign" %in% names(edges)) edges$sign <- ifelse(edges$rho >= 0, "positive", "negative")
    edges$sign <- as.character(edges$sign)
    missing_rho <- !is.finite(edges$rho)
    if (any(missing_rho) && "weight" %in% names(edges)) {
      w <- suppressWarnings(as.numeric(edges$weight))
      edges$rho[missing_rho] <- ifelse(edges$sign[missing_rho] == "negative", -abs(w[missing_rho]), abs(w[missing_rho]))
    }
    a <- pmin(edges$source, edges$target)
    b <- pmax(edges$source, edges$target)
    edge_tables[[length(edge_tables) + 1L]] <- data.frame(
      network = name, config_id = config_id, edge_key = paste(a, b, sep = "||"),
      source = a, target = b, rho = edges$rho, sign = edges$sign,
      stringsAsFactors = FALSE
    )

    nodes <- safe_read(node_path)
    nodes$feature_id <- as.character(nodes$feature_id)
    nodes$network <- name
    nodes$config_id <- config_id
    node_tables[[length(node_tables) + 1L]] <- nodes
  }
}

all_edges <- data.table::rbindlist(edge_tables, fill = TRUE)
all_nodes <- data.table::rbindlist(node_tables, fill = TRUE)
if (!nrow(all_edges)) stop("No sensitivity edges were loaded.")

edge_support <- all_edges[, .(
  configurations_present = data.table::uniqueN(config_id),
  fraction_configurations_present = data.table::uniqueN(config_id) / n_configs,
  sign_consistent = data.table::uniqueN(sign) == 1L,
  sign = if (data.table::uniqueN(sign) == 1L) sign[[1]] else "mixed",
  median_rho = stats::median(rho, na.rm = TRUE),
  min_abs_rho = min(abs(rho), na.rm = TRUE),
  max_abs_rho = max(abs(rho), na.rm = TRUE)
), by = .(network, edge_key, source, target)]
edge_support <- edge_support[configurations_present >= min_edge_configs & sign_consistent]
if (!nrow(edge_support)) stop("No consensus edges passed the requested support criteria.")

add_topology <- function(nodes, edges) {
  nodes <- nodes[, c("feature_id", setdiff(names(nodes), "feature_id")), drop = FALSE]
  g <- igraph::graph_from_data_frame(edges[, c("source", "target", "weight", "sign")], directed = FALSE, vertices = nodes)
  nodes$degree <- as.integer(igraph::degree(g)[nodes$feature_id])
  nodes$betweenness <- as.numeric(igraph::betweenness(g, directed = FALSE, weights = NA, normalized = TRUE)[nodes$feature_id])
  cl <- igraph::cluster_louvain(g, weights = igraph::E(g)$weight)
  membership <- igraph::membership(cl)
  nodes$module <- paste0("M", as.integer(membership[nodes$feature_id]))
  nodes
}

prepare_labels <- function(nodes) {
  nodes <- ensure_cols(nodes, c("feature_id", "display_label", "label", "original_feature_id", "lineage", "marker", "marker_name",
                                "ko", "cycle", "process", "direction", "default_include", "rationale", "note", "function_name",
                                "omics_layer", "feature_type", "taxon_group", "node_class"))
  nodes$display_label <- ifelse(is.na(nodes$display_label) | nodes$display_label == "",
                                ifelse(is.na(nodes$label) | nodes$label == "", nodes$feature_id, nodes$label), nodes$display_label)
  nodes$marker_name <- ifelse(is.na(nodes$marker_name) | nodes$marker_name == "",
                              ifelse(is.na(nodes$marker) | nodes$marker == "", nodes$display_label, nodes$marker), nodes$marker_name)
  nodes$gephi_label <- nodes$display_label
  nodes$taxonomic_label <- ifelse(nodes$node_class %in% c("bacteria", "fungi", "protist", "virus", "archaea"), nodes$display_label, "")
  nodes$functional_label <- ifelse(nodes$node_class %in% c("marker_DNA", "marker_RNA"), nodes$marker_name, "")
  nodes
}

annotate_functional_markers <- function(nodes) {
  marker_nodes <- nodes$node_class %in% c("marker_DNA", "marker_RNA")
  marker_id <- sub("^marker_(DNA|RNA)__", "", nodes$feature_id)
  idx <- match(marker_id, catalog$marker_id)
  matched <- marker_nodes & !is.na(idx)
  nodes$marker_name[matched] <- catalog$marker_id[idx[matched]]
  nodes$marker[matched] <- catalog$marker_id[idx[matched]]
  nodes$ko[matched] <- catalog$ko_id[idx[matched]]
  nodes$cycle[matched] <- catalog$cycle[idx[matched]]
  nodes$process[matched] <- catalog$process[idx[matched]]
  nodes$direction[matched] <- catalog$direction[idx[matched]]
  nodes$default_include[matched] <- catalog$default_include[idx[matched]]
  nodes$rationale[matched] <- catalog$rationale[idx[matched]]
  nodes$note[matched] <- catalog$note[idx[matched]]
  nodes$function_name[matched] <- catalog$process[idx[matched]]
  nodes
}

write_gexf <- function(nodes, edges, path) {
  attrs <- c("display_label", "gephi_label", "taxonomic_label", "functional_label", "node_class", "taxon_group", "omics_layer",
             "lineage", "marker_name", "ko", "cycle", "process", "direction", "default_include", "rationale", "note",
             "function_name", "degree", "betweenness", "module",
             "parameter_stable_top20", "consensus_top20", "robust_hub", "consensus_betweenness_rank",
             "top20_configurations", "top20_fraction")
  nodes <- ensure_cols(nodes, attrs)
  ids <- setNames(seq_len(nrow(nodes)) - 1L, nodes$feature_id)
  con <- file(path, "w", encoding = "UTF-8")
  on.exit(close(con), add = TRUE)
  writeLines('<?xml version="1.0" encoding="UTF-8"?>', con)
  writeLines('<gexf xmlns="http://www.gexf.net/1.2draft" xmlns:viz="http://www.gexf.net/1.2draft/viz" version="1.2">', con)
  writeLines('<graph mode="static" defaultedgetype="undirected"><attributes class="node">', con)
  for (attr in attrs) {
    type <- if (attr %in% c("degree", "top20_configurations", "consensus_betweenness_rank")) "integer" else if (attr %in% c("betweenness", "top20_fraction")) "double" else "string"
    writeLines(sprintf('<attribute id="n_%s" title="%s" type="%s" />', attr, attr, type), con)
  }
  writeLines('</attributes><attributes class="edge">', con)
  for (attr in c("rho", "weight", "support_fraction", "min_abs_rho", "max_abs_rho")) writeLines(sprintf('<attribute id="e_%s" title="%s" type="double" />', attr, attr), con)
  writeLines('<attribute id="e_support" title="configurations_present" type="integer" /><attribute id="e_sign" title="sign" type="string" />', con)
  writeLines('</attributes><nodes>', con)
  for (i in seq_len(nrow(nodes))) {
    rgb <- class_color(nodes$node_class[i])
    size <- 6 + 28 * ifelse(is.finite(nodes$betweenness[i]), nodes$betweenness[i], 0)
    writeLines(sprintf('<node id="%s" label="%s"><attvalues>', ids[[nodes$feature_id[i]]], xml_escape(nodes$display_label[i])), con)
    for (attr in attrs) writeLines(sprintf('<attvalue for="n_%s" value="%s" />', attr, xml_escape(nodes[[attr]][i])), con)
    writeLines(sprintf('</attvalues><viz:color r="%d" g="%d" b="%d" a="1.0" /><viz:size value="%.4f" /></node>', rgb[1], rgb[2], rgb[3], size), con)
  }
  writeLines('</nodes><edges>', con)
  for (i in seq_len(nrow(edges))) {
    rgb <- if (edges$rho[i] >= 0) c(57, 181, 74) else c(222, 64, 91)
    writeLines(sprintf('<edge id="%d" source="%s" target="%s" weight="%.8f"><attvalues>', i - 1L, ids[[edges$source[i]]], ids[[edges$target[i]]], edges$weight[i]), con)
    values <- list(rho = edges$rho[i], weight = edges$weight[i], support_fraction = edges$fraction_configurations_present[i],
                   min_abs_rho = edges$min_abs_rho[i], max_abs_rho = edges$max_abs_rho[i], support = edges$configurations_present[i], sign = edges$sign[i])
    for (attr in names(values)) writeLines(sprintf('<attvalue for="e_%s" value="%s" />', attr, xml_escape(values[[attr]])), con)
    writeLines(sprintf('</attvalues><viz:color r="%d" g="%d" b="%d" a="0.35" /></edge>', rgb[1], rgb[2], rgb[3]), con)
  }
  writeLines('</edges></graph></gexf>', con)
}

write_graphml <- function(nodes, edges, path) {
  nodes <- nodes[, c("feature_id", setdiff(names(nodes), "feature_id")), drop = FALSE]
  edges <- edges[, c("source", "target", setdiff(names(edges), c("source", "target"))), drop = FALSE]
  g <- igraph::graph_from_data_frame(edges, directed = FALSE, vertices = nodes)
  igraph::write_graph(g, path, format = "graphml")
}

summary_rows <- list()
robust_hub_rows <- list()
for (name in sort(unique(edge_support$network))) {
  condition <- sub("__.*$", "", name)
  assay <- sub("^[^_]+__", "", name)
  network_dir <- file.path(out_dir, condition, assay)
  dir.create(network_dir, recursive = TRUE, showWarnings = FALSE)

  e <- as.data.frame(edge_support[network == name])
  e$rho <- e$median_rho
  e$weight <- abs(e$rho)
  e$pvalue <- NA_real_
  e$fdr <- NA_real_
  used <- sort(unique(c(e$source, e$target)))

  ref_nodes <- as.data.frame(all_nodes[network == name & config_id == reference_id])
  fallback_nodes <- as.data.frame(all_nodes[network == name])
  fallback_nodes <- fallback_nodes[!duplicated(fallback_nodes$feature_id), , drop = FALSE]
  nodes <- ref_nodes[match(used, ref_nodes$feature_id), , drop = FALSE]
  missing <- is.na(nodes$feature_id)
  if (any(missing)) nodes[missing, ] <- fallback_nodes[match(used[missing], fallback_nodes$feature_id), names(nodes), drop = FALSE]
  nodes$feature_id <- used
  nodes$config_id <- NULL
  nodes$network <- NULL
  nodes <- prepare_labels(nodes)
  nodes <- annotate_functional_markers(nodes)

  hubs <- top_stability[top_stability$network == name, , drop = FALSE]
  hub_count <- setNames(as.integer(hubs$configurations_top20), hubs$feature_id)
  nodes$top20_configurations <- ifelse(nodes$feature_id %in% names(hub_count), hub_count[nodes$feature_id], 0L)
  nodes$top20_configurations[is.na(nodes$top20_configurations)] <- 0L
  nodes$top20_fraction <- nodes$top20_configurations / n_configs
  nodes$parameter_stable_top20 <- nodes$top20_configurations >= min_hub_configs
  nodes <- add_topology(nodes, e)
  nodes$consensus_betweenness_rank <- as.integer(rank(-nodes$betweenness, ties.method = "min", na.last = "keep"))
  nodes$consensus_top20 <- nodes$consensus_betweenness_rank <= min(20L, nrow(nodes))
  nodes$consensus_top20[is.na(nodes$consensus_top20)] <- FALSE
  nodes$robust_hub <- nodes$parameter_stable_top20 & nodes$consensus_top20

  if (any(nodes$robust_hub)) {
    keep_cols <- c("feature_id", "display_label", "node_class", "taxon_group", "lineage", "marker_name", "ko", "process",
                   "module", "degree", "betweenness", "consensus_betweenness_rank", "top20_configurations", "top20_fraction")
    hub_rows <- nodes[nodes$robust_hub, intersect(keep_cols, names(nodes)), drop = FALSE]
    hub_rows$network <- name
    robust_hub_rows[[length(robust_hub_rows) + 1L]] <- hub_rows[, c("network", setdiff(names(hub_rows), "network")), drop = FALSE]
  }

  write.table(nodes, file.path(network_dir, "nodes.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write.table(e, file.path(network_dir, "edges.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
  write_gexf(nodes, e, file.path(network_dir, "network.gexf"))
  write_graphml(nodes, e, file.path(network_dir, "network.graphml"))

  pos <- sum(e$sign == "positive")
  neg <- sum(e$sign == "negative")
  summary_rows[[length(summary_rows) + 1L]] <- data.frame(
    network = name, condition = condition, assay = assay, configurations = n_configs,
    minimum_edge_configurations = min_edge_configs, minimum_hub_configurations = min_hub_configs,
    nodes = nrow(nodes), edges = nrow(e), positive_edges = pos, negative_edges = neg,
    positive_percent = 100 * pos / nrow(e), negative_percent = 100 * neg / nrow(e),
    modules = length(unique(nodes$module)), robust_hubs = sum(nodes$robust_hub),
    stringsAsFactors = FALSE
  )
  message("[INFO] Consensus ", name, ": nodes=", nrow(nodes), " edges=", nrow(e), " robust_hubs=", sum(nodes$robust_hub))
}

summary <- do.call(rbind, summary_rows)
write.table(summary, file.path(out_dir, "consensus_network_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
write.table(as.data.frame(edge_support), file.path(out_dir, "consensus_edge_support.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
stable_candidates <- top_stability[top_stability$configurations_top20 >= min_hub_configs, , drop = FALSE]
write.table(stable_candidates, file.path(out_dir, "parameter_stable_top20_candidates.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
robust_hubs <- if (length(robust_hub_rows)) as.data.frame(data.table::rbindlist(robust_hub_rows, fill = TRUE)) else data.frame()
write.table(robust_hubs, file.path(out_dir, "robust_consensus_hubs.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
message("[OK] Consensus backbone networks written to ", out_dir)
