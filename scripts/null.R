#!/usr/bin/env Rscript

suppressPackageStartupMessages({
  if (!requireNamespace("data.table", quietly = TRUE)) stop("R package 'data.table' is required.")
  if (!requireNamespace("igraph", quietly = TRUE)) stop("R package 'igraph' is required.")
})

dt <- data.table::fread

args <- commandArgs(trailingOnly = TRUE)
get_arg <- function(name, default = NULL) {
  hit <- grep(paste0("^--", name, "="), args, value = TRUE)
  if (!length(hit)) return(default)
  sub(paste0("^--", name, "="), "", hit[[1]])
}

data_root <- normalizePath(get_arg("data-root", Sys.getenv("DATA_ROOT", ".")), mustWork = TRUE)
network_root <- normalizePath(get_arg("network-root", Sys.getenv("NETWORK_ROOT", file.path(data_root, "cluster_scripts", "results", "complete_all_edges_sparcc_gephi_safe_networks_normalized"))), mustWork = TRUE)
out_dir <- get_arg("out-dir", Sys.getenv("NULL_MODEL_OUTDIR", file.path(data_root, "cluster_scripts", "results", "network_null_models")))
n_perm <- as.integer(get_arg("n-perm", Sys.getenv("N_NULL_PERMUTATIONS", "999")))
seed <- as.integer(get_arg("seed", Sys.getenv("NULL_MODEL_SEED", "20260616")))

dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
set.seed(seed)

message("[INFO] DATA_ROOT: ", data_root)
message("[INFO] NETWORK_ROOT: ", network_root)
message("[INFO] OUT_DIR: ", out_dir)
message("[INFO] N_NULL_PERMUTATIONS: ", n_perm)

safe_read <- function(path) as.data.frame(dt(path), stringsAsFactors = FALSE)
escape_regex <- function(x) gsub("([][{}()+*^$|\\\\?.])", "\\\\\\1", x, perl = TRUE)

safe_rbind <- function(rows) {
  if (!length(rows)) return(data.frame())
  all_names <- unique(unlist(lapply(rows, names), use.names = FALSE))
  rows <- lapply(rows, function(x) {
    missing <- setdiff(all_names, names(x))
    for (m in missing) x[[m]] <- NA
    x[, all_names, drop = FALSE]
  })
  do.call(rbind, rows)
}

network_dirs <- unique(dirname(list.files(network_root, pattern = "^edges\\.tsv$", recursive = TRUE, full.names = TRUE)))
network_dirs <- network_dirs[file.exists(file.path(network_dirs, "nodes.tsv"))]
if (!length(network_dirs)) stop("No network directories with nodes.tsv and edges.tsv found under: ", network_root)

infer_name <- function(path) {
  rel <- sub(paste0("^", escape_regex(network_root), "/?"), "", path)
  gsub("/", "__", rel)
}

make_graph <- function(nodes, edges) {
  nodes$feature_id <- as.character(nodes$feature_id)
  edges$source <- as.character(edges$source)
  edges$target <- as.character(edges$target)
  stopifnot(all(edges$source %in% nodes$feature_id), all(edges$target %in% nodes$feature_id))
  edges <- edges[,c("source","target","weight","sign"),drop=FALSE]
  igraph::graph_from_data_frame(edges, directed = FALSE, vertices = nodes)
}

metrics_from_graph <- function(g, label = "observed") {
  if (igraph::ecount(g) == 0 || igraph::vcount(g) < 2) {
    return(data.frame(
      null_type = label, nodes = igraph::vcount(g), edges = igraph::ecount(g),
      density = NA_real_, modularity = NA_real_, modules = NA_integer_,
      assortativity_node_class = NA_real_, positive_percent = NA_real_,
      mean_degree = NA_real_, max_betweenness = NA_real_
    ))
  }
  e_sign <- igraph::E(g)$sign
  if (is.null(e_sign)) e_sign <- rep(NA_character_, igraph::ecount(g))
  cl <- igraph::cluster_louvain(g, weights = if ("weight" %in% igraph::edge_attr_names(g)) igraph::E(g)$weight else NULL)
  node_class <- igraph::V(g)$node_class
  if (is.null(node_class)) node_class <- igraph::V(g)$taxon_group
  if (is.null(node_class)) node_class <- rep("unknown", igraph::vcount(g))
  class_num <- as.integer(factor(node_class))
  bet <- igraph::betweenness(g, directed = FALSE, weights = NA, normalized = TRUE)
  data.frame(
    null_type = label,
    nodes = igraph::vcount(g),
    edges = igraph::ecount(g),
    density = igraph::edge_density(g, loops = FALSE),
    modularity = igraph::modularity(cl),
    modules = length(unique(igraph::membership(cl))),
    assortativity_node_class = suppressWarnings(igraph::assortativity_nominal(g, class_num, directed = FALSE)),
    positive_percent = mean(e_sign == "positive", na.rm = TRUE) * 100,
    mean_degree = mean(igraph::degree(g)),
    max_betweenness = max(bet, na.rm = TRUE)
  )
}

rewire_by_sign <- function(g, niter_factor = 10) {
  if (igraph::ecount(g) < 2) return(g)
  edges_df <- igraph::as_data_frame(g, what = "edges")
  verts <- igraph::as_data_frame(g, what = "vertices")
  sign_col <- if ("sign" %in% names(edges_df)) edges_df$sign else rep("all", nrow(edges_df))
  out_edges <- list()
  for (sgn in unique(sign_col)) {
    sub_edges <- edges_df[sign_col == sgn, , drop = FALSE]
    if (nrow(sub_edges) < 2) {
      out_edges[[sgn]] <- sub_edges
      next
    }
    sub_g <- igraph::graph_from_data_frame(sub_edges, directed = FALSE, vertices = verts)
    niter <- max(1, nrow(sub_edges) * niter_factor)
    rewired <- suppressWarnings(igraph::rewire(sub_g, igraph::keeping_degseq(niter = niter)))
    rw <- igraph::as_data_frame(rewired, what = "edges")
    for (col in setdiff(names(sub_edges), names(rw))) rw[[col]] <- sub_edges[[col]][1]
    rw$sign <- sgn
    out_edges[[sgn]] <- rw[, names(sub_edges), drop = FALSE]
  }
  igraph::graph_from_data_frame(do.call(rbind, out_edges), directed = FALSE, vertices = verts)
}

label_permutation_metrics <- function(g) {
  node_class <- igraph::V(g)$node_class
  module <- igraph::V(g)$module
  if (is.null(node_class) || is.null(module)) {
    return(data.frame(max_module_class_fraction = NA_real_, mean_module_class_fraction = NA_real_))
  }
  tab <- table(module, node_class)
  frac <- apply(tab, 1, function(x) max(x) / sum(x))
  data.frame(max_module_class_fraction = max(frac), mean_module_class_fraction = mean(frac))
}

observed_rows <- list()
null_rows <- list()
label_rows <- list()

for (dir in network_dirs) {
  name <- infer_name(dir)
  nodes <- safe_read(file.path(dir, "nodes.tsv"))
  edges <- safe_read(file.path(dir, "edges.tsv"))
  if (!nrow(edges) || !nrow(nodes)) next
  g <- make_graph(nodes, edges)
  obs <- metrics_from_graph(g, "observed")
  obs$network <- name
  observed_rows[[length(observed_rows) + 1L]] <- obs

  obs_label <- label_permutation_metrics(g)
  obs_label$network <- name
  obs_label$null_type <- "observed_labels"
  obs_label$iteration <- NA_integer_
  label_rows[[length(label_rows) + 1L]] <- obs_label

  for (i in seq_len(n_perm)) {
    rg <- rewire_by_sign(g)
    nm <- metrics_from_graph(rg, "degree_sign_rewire")
    nm$network <- name
    nm$iteration <- i
    null_rows[[length(null_rows) + 1L]] <- nm

    perm_g <- g
    igraph::V(perm_g)$node_class <- sample(igraph::V(g)$node_class)
    lm <- label_permutation_metrics(perm_g)
    lm$network <- name
    lm$null_type <- "label_permutation"
    lm$iteration <- i
    label_rows[[length(label_rows) + 1L]] <- lm
  }
  message("[INFO] Null models completed for ", name)
}

observed <- safe_rbind(observed_rows)
nulls <- safe_rbind(null_rows)
labels <- safe_rbind(label_rows)

summarize_null <- function(observed, nulls, metric) {
  out <- lapply(split(observed, observed$network), function(obs) {
    n <- nulls[nulls$network == obs$network[1], , drop = FALSE]
    vals <- n[[metric]]
    vals <- vals[is.finite(vals)]
    obs_val <- obs[[metric]][1]
    if (!length(vals) || !is.finite(obs_val)) {
      return(data.frame(network = obs$network[1], metric = metric, observed = obs_val, null_mean = NA, null_sd = NA, z = NA, empirical_p_two_sided = NA))
    }
    p_hi <- (sum(vals >= obs_val) + 1) / (length(vals) + 1)
    p_lo <- (sum(vals <= obs_val) + 1) / (length(vals) + 1)
    data.frame(
      network = obs$network[1],
      metric = metric,
      observed = obs_val,
      null_mean = mean(vals),
      null_sd = stats::sd(vals),
      z = ifelse(stats::sd(vals) > 0, (obs_val - mean(vals)) / stats::sd(vals), NA_real_),
      empirical_p_two_sided = min(1, 2 * min(p_hi, p_lo))
    )
  })
  do.call(rbind, out)
}

metrics <- c("density", "modularity", "modules", "assortativity_node_class", "positive_percent", "mean_degree", "max_betweenness")
summary <- do.call(rbind, lapply(metrics, function(m) summarize_null(observed, nulls, m)))

label_summary_rows <- lapply(c("max_module_class_fraction", "mean_module_class_fraction"), function(metric) {
  obs <- labels[labels$null_type == "observed_labels", , drop = FALSE]
  nul <- labels[labels$null_type == "label_permutation", , drop = FALSE]
  per_network <- lapply(split(obs, obs$network), function(o) {
    n <- nul[nul$network == o$network[1], , drop = FALSE]
    vals <- n[[metric]]
    vals <- vals[is.finite(vals)]
    obs_val <- o[[metric]][1]
    if (!length(vals) || !is.finite(obs_val)) {
      return(data.frame(
        network = o$network[1],
        metric = metric,
        observed = obs_val,
        null_mean = NA_real_,
        null_sd = NA_real_,
        z = NA_real_,
        empirical_p_two_sided = NA_real_
      ))
    }
    p_hi <- (sum(vals >= obs_val) + 1) / (length(vals) + 1)
    p_lo <- (sum(vals <= obs_val) + 1) / (length(vals) + 1)
    data.frame(
      network = o$network[1],
      metric = metric,
      observed = obs_val,
      null_mean = mean(vals),
      null_sd = stats::sd(vals),
      z = ifelse(stats::sd(vals) > 0, (obs_val - mean(vals)) / stats::sd(vals), NA_real_),
      empirical_p_two_sided = min(1, 2 * min(p_hi, p_lo))
    )
  })
  do.call(rbind, per_network)
})
label_summary <- do.call(rbind, label_summary_rows)

data.table::fwrite(observed, file.path(out_dir, "observed_network_metrics.tsv"), sep = "\t")
data.table::fwrite(nulls, file.path(out_dir, "degree_sign_rewire_null_metrics.tsv"), sep = "\t")
data.table::fwrite(labels, file.path(out_dir, "label_permutation_null_metrics.tsv"), sep = "\t")
data.table::fwrite(summary, file.path(out_dir, "degree_sign_rewire_null_summary.tsv"), sep = "\t")
data.table::fwrite(label_summary, file.path(out_dir, "label_permutation_null_summary.tsv"), sep = "\t")

message("[INFO] Wrote null model outputs to ", out_dir)
