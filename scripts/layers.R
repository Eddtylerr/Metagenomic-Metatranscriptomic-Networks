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

  for (layer in c("DNA","RNA","JointFixed","DNAfixed","RNAfixed")){
    use<-function(z) if(startsWith(layer,"DNA")) z[!startsWith(z,"marker_RNA__")] else if(startsWith(layer,"RNA")) z[startsWith(z,"marker_RNA__")] else z
    ii<-use(ids)
    inputs<-if(grepl("fixed",layer,ignore.case=TRUE))list(ii,ii) else list(use(prev2),use(prev3))
    cors<-lapply(inputs,function(cols)sparcc(X[,cols,drop=FALSE],ii,20261217L))
    ix<-which(upper.tri(cors[[1]]),arr.ind=TRUE)
    a<-cors[[1]][ix]; b<-cors[[2]][ix]
    stopifnot(all(is.finite(a)),all(is.finite(b)))
    if(identical(inputs[[1]],inputs[[2]]))stopifnot(identical(a,b))
    votes<-do.call(cbind,lapply(c(.6,.7,.8),function(t)cbind(ifelse(abs(a)>=t,sign(a),0),ifelse(abs(b)>=t,sign(b),0))))
    keep<-abs(rowSums(votes))>=5
    e<-data.frame(source=ii[ix[,1]],target=ii[ix[,2]],rho2=a,rho3=b,support=abs(rowSums(votes)),rho=ifelse(abs(a)<.6,b,ifelse(abs(b)<.6,a,ifelse(abs(a)<.8,b,ifelse(abs(b)<.8,a,(a+b)/2)))))
    message(condition," ",layer," ",paste(lengths(inputs),collapse="/")," ",length(ii)," ",sum(keep))
    write.table(e[keep,],file.path(out,paste0(condition,"_",layer,".tsv")),sep="\t",row.names=FALSE,quote=FALSE)
  }
}
for (cc in c("Influent","Effluent"))run(cc)
