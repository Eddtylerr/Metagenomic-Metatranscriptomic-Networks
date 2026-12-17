args <- commandArgs(trailingOnly = TRUE)
root <- if (length(args) >= 1) args[[1]] else "."
out <- file.path(root, "build", "analysis")
dir.create(out, recursive = TRUE, showWarnings = FALSE)
results <- file.path(root,"data")
input <- file.path(results,"inputs")
consensus <- file.path(results,"consensus")
read_tsv <- function(file) read.delim(file, check.names = FALSE, stringsAsFactors = FALSE)
pairs <- read_tsv(file.path(results,"pairs.tsv"))
viral_audit <- read_tsv(file.path(results,"recruitment.tsv"))
viral_md <- read_tsv(file.path(input, "expanded_taxa_bacteria_fungi_protists_virus_feature_metadata.tsv"))
matrix_of <- function(name, samples, prefix = "") {
  x <- read_tsv(file.path(input, name))
  stopifnot(!anyDuplicated(x$sample_id), all(samples %in% x$sample_id))
  m <- as.matrix(x[match(samples, x$sample_id), -1, drop = FALSE])
  stopifnot(is.numeric(m), all(is.finite(m)), all(m >= 0), !anyDuplicated(colnames(m)))
  colnames(m) <- paste0(prefix, colnames(m))
  m
}
canonical <- function(a, b) paste(pmin(a, b), pmax(a, b), sep = "||")
cmat <- function(x) sweep(log(x), 1, rowMeans(log(x)))
close <- function(x) sweep(x, 1, rowSums(x), "/") * 1e6
sparcc <- function(x, ids, seed = 20261207L) {
  set.seed(seed)
  C <- SpiecEasi::sparcc(x)$Cor
  dimnames(C) <- list(colnames(x), colnames(x))
  C[ids, ids, drop = FALSE]
}
jaccard <- function(x, y) sum(x & y) / sum(x | y)
top20 <- function(pass, endpoints, ids) {
  n <- tabulate(c(endpoints[pass, 1], endpoints[pass, 2]), nbins = length(ids))
  ids[head(order(-n, ids), 20)]
}

run <- function(condition) {
  p <- pairs[pairs$condition == condition & pairs$use_for_balanced_illumina_network == "yes", ]
  stopifnot(nrow(p) == 3, !anyDuplicated(p$replicate))
  p <- p[order(p$replicate), ]
  taxa <- matrix_of("expanded_taxa_bacteria_fungi_protists_virus_abundance.tsv", p$metagenome_sample)
  taxa_no <- matrix_of("expanded_taxa_bacteria_fungi_protists_abundance.tsv", p$metagenome_sample)
  X <- cbind(taxa,
             matrix_of("marker_dna_abundance.tsv", p$metagenome_sample, "marker_DNA__"),
             matrix_of("marker_rna_expression.tsv", p$metatranscriptome_sample, "marker_RNA__"))
  rownames(X) <- paste(condition, p$replicate, sep = "_")
  directory <- file.path(consensus, tolower(condition))
  nodes <- read_tsv(file.path(directory, "nodes.tsv"))
  published <- read_tsv(file.path(directory, "edges.tsv"))
  ids <- nodes$feature_id
  parts <- ifelse(ids %in% colnames(taxa_no), "Taxa_ADN",
                  ifelse(startsWith(ids, "vmag__"), "vMAG_ADN",
                         ifelse(startsWith(ids, "marker_DNA__"), "Marcadores_ADN", "Marcadores_ARN")))
  stopifnot(all(ids %in% colnames(X)), all(X[, ids] > 0),
            all(ids %in% c(colnames(taxa_no), grep("^(vmag|marker_DNA|marker_RNA)__", ids, value = TRUE))))
  # There are no protist-class features in this normalized inventory. Check the
  # reconstructed widths below against the September run metrics before fitting.
  stopifnot(!any(grepl("protist", viral_md$taxon_group, ignore.case = TRUE)))
  classes <- setNames(viral_md$taxon_group, viral_md$feature_id)[colnames(X)]
  classes[startsWith(colnames(X), "marker_DNA__")] <- "marker_DNA"
  classes[startsWith(colnames(X), "marker_RNA__")] <- "marker_RNA"
  caps <- c(bacteria = 300, fungi = 200, virus = 300, archaea = 80,
            marker_DNA = 200, marker_RNA = 200)
  stopifnot(all(classes %in% names(caps)))
  select <- function(prevalence) {
    keep <- colSums(X > 0) >= prevalence & apply(X, 2, var) > 0
    score <- colMeans(X)
    unlist(lapply(names(caps), function(group) {
      names(head(sort(score[keep & classes == group], decreasing = TRUE), caps[[group]]))
    }), use.names = FALSE)
  }
  prev2 <- select(2)
  prev3 <- select(3)
  hist <- read_tsv(file.path(results,"parameter_network_metrics.tsv"))
  widths <- function(config) hist$input_features[hist$condition == condition &
             hist$assay == "complete_integrated_with_virus" & hist$config_id == config]
  stopifnot(length(prev2) == widths("cor0.7_prev2"), length(prev3) == widths("cor0.7_prev3"))
  censored <- viral_audit$sample_id %in% p$metagenome_sample & viral_audit$mapped_alignments > 0 &
    tolower(viral_audit$breadth_pass) == "false"
  dropped <- paste0("vmag__", viral_audit$vmag_id[censored])
  no_censored <- setdiff(prev2, dropped)
  stopifnot(all(ids %in% no_censored), all(ids %in% prev3))
  message(condition, ": ", length(prev2), " / ", length(no_censored), " / ", length(prev3),
          " variables de ajuste; ", length(ids), " nodos comparados")
  fixed <- X[, ids, drop = FALSE]
  adjusted <- fixed
  nonviral_ids <- ids[parts == "Taxa_ADN"]
  adjusted[, nonviral_ids] <- taxa_no[, nonviral_ids]
  viral_ids <- ids[parts == "vMAG_ADN"]
  adjusted[, viral_ids] <- close(taxa[, startsWith(colnames(taxa), "vmag__"), drop = FALSE])[, viral_ids]
  joint_clr <- cmat(fixed)
  block_clr <- fixed
  for (part in unique(parts)) block_clr[, parts == part] <- cmat(fixed[, parts == part, drop = FALSE])

  Cm <- list(
    SparCC_prev2 = sparcc(X[, prev2], ids),
    SparCC_prev2_otra_semilla = sparcc(X[, prev2], ids, 20261208L),
    SparCC_prev2_sin_vMAG_censurado = sparcc(X[, no_censored], ids),
    SparCC_prev3 = sparcc(X[, prev3], ids),
    SparCC_solo_consenso = sparcc(fixed, ids),
    SparCC_consenso_virus_reescalado = sparcc(adjusted, ids),
    Pearson_CLR_conjunto = cor(joint_clr),
    Pearson_CLR_por_bloque = cor(block_clr)
  )
  refs <- c(rep("SparCC_prev2", 4), "SparCC_solo_consenso", "Pearson_CLR_conjunto")
  changes <- names(Cm)[c(2:6, 8)]
  widths_used <- c(length(prev2), length(prev2), length(no_censored), length(prev3), rep(length(ids), 4))
  names(widths_used) <- names(Cm)
  end <- which(upper.tri(Cm[[1]]), arr.ind = TRUE)
  pair_keys <- canonical(ids[end[, 1]], ids[end[, 2]])
  historic <- match(pair_keys, canonical(published$source, published$target))
  historic_mask <- !is.na(historic)
  historic_sign <- sign(published$rho[historic])
  pair_type <- canonical(parts[end[, 1]], parts[end[, 2]])
  volatility <- list()
  for (j in seq_len(nrow(block_clr))) {
    C2 <- suppressWarnings(cor(block_clr[-j, , drop = FALSE]))[end]
    valid <- is.finite(C2)
    volatility[[j]] <- data.frame(condicion = condition, replica_omitida = rownames(X)[j],
        n = nrow(block_clr)-1L, pares_finitos = sum(valid), pares_no_finitos = sum(!valid),
        pct_abs_rho_uno = 100 * mean(abs(abs(C2[valid]) - 1) < 1e-10))
  }

  by_pair <- list()
  for (j in seq_along(changes)) {
    a <- Cm[[refs[j]]][end]; b <- Cm[[changes[j]]][end]
    pass_a <- is.finite(a) & abs(a) >= .7
    pass_b <- is.finite(b) & abs(b) >= .7
    diag <- function(use, label) {
      both <- use & pass_a & pass_b
      shared <- historic_mask & use & pass_b
      n_hist <- sum(historic_mask & use)
      data.frame(condicion = condition, referencia = refs[j], ensayo = changes[j], grupo = label,
                 n_muestras = nrow(X), nodos_comparados = length(ids),
                 variables_ajuste_ref = widths_used[[refs[j]]], variables_ajuste_ensayo = widths_used[[changes[j]]],
                 aristas_ref = sum(pass_a & use), aristas_ensayo = sum(pass_b & use),
                 aristas_comunes = sum(both), jaccard = jaccard(pass_a & use, pass_b & use),
                 signos_cambiados_en_comunes = sum(sign(a[both]) != sign(b[both])),
                 aristas_consenso_original = n_hist, aristas_consenso_retenidas_mismo_signo =
                   sum(sign(b[shared]) == historic_sign[shared]),
                 top20_grado_comunes = if (label == "todas") length(intersect(top20(pass_a, end, ids),
                                                                                  top20(pass_b, end, ids))) else NA_integer_)
    }
    by_pair[[j]] <- do.call(rbind, c(list(diag(rep(TRUE, nrow(end)), "todas")),
                  lapply(sort(unique(pair_type)), function(type) diag(pair_type == type, type))))
  }
  list(comparacion = do.call(rbind, by_pair), omision = do.call(rbind, volatility))
}

answer <- lapply(c("Influent", "Effluent"), run)
for (name in names(answer[[1]])) {
  x <- do.call(rbind, lapply(answer, "[[", name))
  write.table(x, file.path(out, paste0(name, ".tsv")), sep = "\t", row.names = FALSE, quote = FALSE)
}
writeLines(capture.output(sessionInfo()), file.path(out, "entorno_R.txt"))
