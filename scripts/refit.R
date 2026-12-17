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

  # New seeded sensitivity run. Historical support is checked independently.
  scores <- lapply(list(prev2,prev3), function(cols) sparcc(X[,cols,drop=FALSE],cols,20261217L))
  ii <- intersect(prev2,prev3)
  ij <- which(upper.tri(scores[[2]][ii,ii]),arr.ind=TRUE)
  a <- scores[[1]][ii,ii][ij]
  b <- scores[[2]][ii,ii][ij]
  stopifnot(all(is.finite(a)), all(is.finite(b)))
  votes <- sapply(c(.6,.7,.8),function(t)(abs(a)>=t)+(abs(b)>=t))
  n <- rowSums(votes)
  e <- data.frame(source=ii[ij[,1]],target=ii[ij[,2]],rho2=a,rho3=b,support=n)
  e <- e[n>=5 & sign(a)==sign(b),]
  key <- canonical(e$source,e$target)
  old <- canonical(published$source,published$target)
  message(condition,": ",length(key)," refit edges. Jaccard with archived graph = ",length(intersect(key,old))/length(union(key,old)))
  write.table(e,file.path(out,paste0(condition,"_new_joint.tsv")),sep="\t",row.names=FALSE,quote=FALSE)
}
for (cc in c("Influent","Effluent")) run(cc)
