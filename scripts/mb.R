suppressPackageStartupMessages(library(SpiecEasi))

args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1L) args[[1L]] else "."
out <- file.path(root, "build", "analysis")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
results <- file.path(root,"data")
input <- file.path(results,"inputs")
consensus <- file.path(results,"consensus")
read_tsv <- function(file) read.delim(file, check.names = FALSE, stringsAsFactors = FALSE)
write_tsv <- function(x, file) write.table(x, file, sep = "\t", row.names = FALSE, quote = FALSE)
key <- function(a, b) paste(pmin(a, b), pmax(a, b), sep = "||")

pairs <- read_tsv(file.path(results,"pairs.tsv"))
conditions <- c("Influent", "Effluent")
network_dir <- function(condition) file.path(consensus, tolower(condition))
original_nodes <- lapply(conditions, function(c) read_tsv(file.path(network_dir(c), "nodes.tsv")))
names(original_nodes) <- conditions
common <- intersect(original_nodes[[1]]$feature_id, original_nodes[[2]]$feature_id)

read_matrix <- function(name, samples, row_ids, prefix = "") {
  x <- read_tsv(file.path(input, name))
  stopifnot(!anyDuplicated(x$sample_id), all(samples %in% x$sample_id))
  m <- as.matrix(x[match(samples, x$sample_id), -1, drop = FALSE])
  stopifnot(is.numeric(m), all(is.finite(m)), all(m >= 0), !anyDuplicated(colnames(m)))
  rownames(m) <- row_ids
  colnames(m) <- paste0(prefix, colnames(m))
  m
}

make_input <- function(condition, ids) {
  p <- pairs[pairs$condition == condition & pairs$use_for_balanced_illumina_network == "yes", ]
  p <- p[order(p$replicate), ]
  stopifnot(nrow(p) == 3L, !anyDuplicated(p$replicate))
  rows <- paste(p$condition, p$replicate, sep = "_")
  taxa <- read_matrix("expanded_taxa_bacteria_fungi_protists_virus_abundance.tsv",
                      p$metagenome_sample, rows)
  raw <- list(taxones_ADN = taxa[, !startsWith(colnames(taxa), "vmag__"), drop = FALSE],
              vMAG_ADN = taxa[, startsWith(colnames(taxa), "vmag__"), drop = FALSE],
              marcadores_ADN = read_matrix("marker_dna_abundance.tsv",
                                           p$metagenome_sample, rows, "marker_DNA__"),
              marcadores_ARN = read_matrix("marker_rna_expression.tsv",
                                           p$metatranscriptome_sample, rows, "marker_RNA__"))
  blocks <- list(DNA=cbind(taxa,raw$marcadores_ADN),RNA=raw$marcadores_ARN)
  blocks <- lapply(blocks,function(m) {
    m <- m[,intersect(ids,colnames(m)),drop=FALSE]
    stopifnot(all(m>0))
    m
  })
  stopifnot(setequal(unlist(lapply(blocks, colnames), use.names = FALSE), ids))
  list(blocks = blocks, pairs = p)
}

edges_from <- function(path) {
  which(upper.tri(path) & path != 0, arr.ind = TRUE)
}

fit_one <- function(panel, condition, ids) {
  dat <- make_input(condition, ids)
  blocks <- dat$blocks
  ids <- unlist(lapply(blocks, colnames), use.names = FALSE)
  layer <- rep(names(blocks), vapply(blocks, ncol, integer(1)))
  message(panel, " ", condition, " n=", nrow(blocks[[1L]]), " p=", length(ids))
  dir <- file.path(out, panel, tolower(condition))
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  notes <- character()
  fit <- withCallingHandlers(
    multi.spiec.easi(blocks, method = "mb", nlambda = 24L,
                    lambda.min.ratio = .05, pulsar.select = FALSE, verbose = FALSE),
    warning = function(w) {
      notes <<- c(notes, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  nlambda <- length(fit$lambda)
  relative <- fit$lambda / fit$lambda[[1L]]
  fixed <- which.min(abs(log(relative) - log(.5)))
  norm <- fit$est$data
  stopifnot(identical(colnames(norm), ids), length(fit$est$path) == nlambda)
  stopifnot(all(is.finite(norm)), all(apply(norm, 2, var) > 0))

  # These are the only three distinct two-sample subsets. Analyze them on the
  # same normalized matrix and penalty grid, without treating them as new data.
  subsets <- combn(nrow(norm), 2L, simplify = FALSE)
  subset_errors <- character()
  subset_paths <- lapply(subsets, function(keep) {
    tryCatch(SpiecEasi::sparseiCov(norm[keep, , drop = FALSE], lambda = fit$lambda,
                                                method = "mb")$path,
             error = function(e) {
               subset_errors <<- c(subset_errors, conditionMessage(e))
               NULL
             })
  })
  available <- sum(!vapply(subset_paths, is.null, logical(1)))

  selected <- NA_integer_
  stability <- selection_frequency <- NULL
  if (available == length(subsets)) {
    selection_frequency <- lapply(seq_len(nlambda), function(k) {
      Reduce(`+`, lapply(subset_paths, function(y) as.matrix(y[[k]]) != 0)) / available
    })
    instability <- vapply(selection_frequency, function(F) {
      P <- F[upper.tri(F)]
      mean(4 * P * (1 - P))
    }, numeric(1))
    stability <- cummax(instability)
    threshold_crossings <- which(stability >= .05)
    if (length(threshold_crossings)) {
      selected <- max(1L, threshold_crossings[[1L]] - 1L)
    } else {
      selected <- nlambda
      notes <- c(notes, "StARS did not cross 0.05; selected the smallest lambda on the supplied path.")
    }
  }

  nodes <- original_nodes[[condition]][match(ids, original_nodes[[condition]]$feature_id),
                                       c("feature_id", "label", "node_class")]
  nodes$layer <- layer
  write_tsv(nodes, file.path(dir, "nodos.tsv"))
  write_tsv(dat$pairs, file.path(dir, "muestras_pareadas.tsv"))
  original_edges <- read_tsv(file.path(network_dir(condition), "edges.tsv"))
  original_keys <- key(original_edges$source, original_edges$target)
  original_sign <- sign(original_edges$rho)
  row_for <- function(k) {
    A <- as.matrix(fit$est$path[[k]])
    ij <- edges_from(A)
    if (!nrow(ij)) ij <- matrix(integer(), ncol = 2L)
    count <- function(m) sum(m[upper.tri(m)] != 0)
    subset_counts <- vapply(subset_paths, function(y) {
      if (is.null(y)) NA_integer_ else as.integer(count(as.matrix(y[[k]])))
    }, integer(1))
    frequency <- if (!is.null(selection_frequency)) as.matrix(selection_frequency[[k]]) else NULL
    data.frame(indice = k, lambda = fit$lambda[[k]], lambda_relativa = relative[[k]],
               aristas = nrow(ij), aristas_entre_bloques = sum(layer[ij[, 1]] != layer[ij[, 2]]),
               nodos_con_aristas = length(unique(c(ij))),
               inestabilidad_StARS = if (is.null(stability)) NA_real_ else stability[[k]],
               frecuencias_StARS_intermedias = if (is.null(frequency)) NA_integer_ else
                 sum(frequency[upper.tri(frequency)] > 0 & frequency[upper.tri(frequency)] < 1),
               aristas_submuestra_12 = subset_counts[[1L]],
               aristas_submuestra_13 = subset_counts[[2L]],
               aristas_submuestra_23 = subset_counts[[3L]],
               elegido_StARS = !is.na(selected) && k == selected, penalizacion_fija = k == fixed)
  }
  path <- do.call(rbind, lapply(seq_len(nlambda), row_for))
  write_tsv(path, file.path(dir, "ruta_lambda.tsv"))
  export <- function(k, variant) {
    A <- as.matrix(fit$est$path[[k]])
    B <- as.matrix(fit$est$beta[[k]])
    ij <- edges_from(A)
    index <- cbind(ij[, 2], ij[, 1])
    beta <- (B[ij] + B[index]) / 2
    ky <- key(ids[ij[, 1]], ids[ij[, 2]])
    orig <- match(ky, original_keys)
    subset_support <- rep(NA_real_, nrow(ij))
    if (available) {
      contributions <- lapply(Filter(Negate(is.null), subset_paths),
                               function(y) as.matrix(y[[k]])[ij] != 0)
      subset_support <- Reduce(`+`, contributions) / available
    }
    e <- data.frame(source = ids[ij[, 1]], target = ids[ij[, 2]],
                    capa_origen = layer[ij[, 1]], capa_destino = layer[ij[, 2]],
                    beta_simetrizado = beta, peso = abs(beta), signo_original_sparcc = original_sign[orig],
                    presente_consenso_original = !is.na(orig), apoyo_submuestras_de_dos = subset_support)
    write_tsv(e, file.path(dir, paste0("aristas_",variant,".tsv")))
    vertices <- data.frame(name = nodes$feature_id, label = nodes$label,
                           node_class = nodes$node_class, layer = nodes$layer)
    graph <- igraph::graph_from_data_frame(e, directed = FALSE, vertices = vertices)
    igraph::write_graph(graph, file.path(dir, paste0("red_",variant,".graphml")), format = "graphml")
    stopifnot(igraph::vcount(graph) == length(ids), igraph::ecount(graph) == nrow(e),
              !anyDuplicated(ky))
    data.frame(panel = panel, condicion = condition, variante = variant, muestras = nrow(norm),
               nodos = length(ids), taxones_ADN = sum(!grepl("^(marker_DNA__|vmag__|marker_RNA__)",ids)),
               vMAG_ADN = sum(startsWith(ids,"vmag__")), marcadores_ADN = sum(startsWith(ids,"marker_DNA__")),
               marcadores_ARN = sum(startsWith(ids,"marker_RNA__")),
               path[k, , drop = FALSE], solapamiento_con_consenso = sum(!is.na(orig)),
               solapamiento_mismo_signo = sum(sign(beta) == original_sign[orig], na.rm = TRUE),
               subconjuntos_distintos_de_dos_evaluados = available,
               avisos = paste(unique(c(notes, subset_errors)), collapse = " | "),
               row.names = NULL)
  }
  ans <- export(fixed, "penalizacion_fija")
  if (!is.na(selected)) ans <- rbind(ans, export(selected, "StARS"))
  ans
}

set.seed(20261217)
ans <- lapply(conditions,function(cc) fit_one("MB",cc,original_nodes[[cc]]$feature_id))
write_tsv(do.call(rbind,ans),file.path(out,"MB_summary.tsv"))
writeLines(capture.output(sessionInfo()),file.path(out,"session.txt"))
