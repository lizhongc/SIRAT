# loadDroplets(): the droplet matrix that simCells() takes from a pool of cells, by simulating the
# loading. Each loaded cell lands in a uniformly random droplet, so the cells per droplet are Poisson
# with mean cells.loaded / droplets: droplets with two or more cells are multiplets (their molecules
# are the sum of their cells'), droplets with none are empties. Every droplet also receives ambient
# molecules, drawn from the pooled profile of the input, so that they are a given share of all
# molecules. Each droplet draws its barcode at random,
# from a whitelist when given, so that two droplets can share a barcode and merge. The truth table
# lists, per barcode, the cells and the ambient molecules.

loadDroplets <- function(molecules, cells.loaded=nrow(molecules), droplets=62500, ambient.fraction=0.05, barcodes=NULL, barcode.length=16L, labels=NULL)
# molecules: pool of cells, cells x transcripts (dense or sparse) with cell ids as row names;
# cells.loaded: cells put into the droplets (sampled with replacement beyond the pool); droplets:
# number of droplets; ambient.fraction: expected share of ambient molecules among all molecules;
# barcodes: NULL (random barcodes of barcode.length bases) or the whitelist to draw from;
# labels: optional cell labels (one per row of molecules, or named by cell id) for the truth table
{
  if(is.null(rownames(molecules))) stop("molecules must have cell ids as row names.")
  molecules <- methods::as(Matrix::Matrix(molecules, sparse=TRUE), "CsparseMatrix")
  if(anyNA(molecules@x)) stop("molecules must have no missing values.")
  if(any(molecules@x < 0) || any(molecules@x != round(molecules@x))) stop("molecules must hold non-negative integer counts.")
  n <- nrow(molecules)
  cells.loaded <- .checkNumber(cells.loaded, "cells.loaded", 1, 1e8, integer=TRUE)
  droplets <- .checkNumber(droplets, "droplets", 1, 1e9, integer=TRUE)
  ambient.fraction <- .checkNumber(ambient.fraction, "ambient.fraction", 0, 0.99)
  barcode.length <- .checkNumber(barcode.length, "barcode.length", 4, 32, integer=TRUE)
  if(!is.null(barcodes) && (!is.character(barcodes) || anyNA(barcodes) || any(!grepl("^[ACGT]+$", barcodes)) || length(unique(nchar(barcodes))) != 1L)) stop("barcodes must be a character vector of barcodes of one length (A, C, G, T).")
  if(!is.null(labels)){
    if(!is.null(names(labels))) labels <- labels[rownames(molecules)]
    if(length(labels) != n || anyNA(labels)) stop("labels must give one label per cell of molecules (or be named by cell id).")
    labels <- as.character(labels)
  }

# Loading: which cells, and the droplet of each
  cell <- if(cells.loaded <= n) sample.int(n, cells.loaded) else sample.int(n, cells.loaded, replace=TRUE)
  drop <- sample.int(droplets, cells.loaded, replace=TRUE)

# Ambient molecules per droplet: Poisson with mean E / droplets, where E = f / (1 - f) times the
# molecules of the loaded cells, so that a share f of all molecules is ambient whatever the loading
# (free mRNA grows with the cells in the suspension); spread over the transcripts with the pooled
# profile of the pool
  prof <- Matrix::colSums(molecules)
  expected <- ambient.fraction / (1 - ambient.fraction) * sum(Matrix::rowSums(molecules)[cell])
  amb <- if(expected > 0) stats::rpois(droplets, expected / droplets) else integer(droplets)

# Barcode of each droplet; occupied droplets and droplets with ambient molecules are kept
  used <- sort(unique(c(drop, which(amb > 0))))
  bc <- if(is.null(barcodes)) .randomBarcodes(length(used), barcode.length) else sample(barcodes, length(used), replace=TRUE)
  names(bc) <- used
  bcd <- bc[as.character(drop)]
  ub <- unique(bc)
  r <- match(bcd, ub)

# Molecules: cells summed by barcode, plus the ambient molecules
  S <- Matrix::sparseMatrix(i=r, j=cell, x=1, dims=c(length(ub), n))
  m <- S %*% molecules
  A <- sum(amb)
  if(A > 0){
    tx <- sample.int(ncol(molecules), A, replace=TRUE, prob=prof)
    ra <- match(bc[as.character(rep(used, amb[used]))], ub)
    m <- m + Matrix::sparseMatrix(i=ra, j=tx, x=1, dims=dim(m))
  }
  m <- methods::as(m, "CsparseMatrix")
  dimnames(m) <- list(ub, colnames(molecules))

# Truth: per barcode, the cells, their labels, the type and the ambient molecules
  ids <- rownames(molecules)[cell]
  cells.of <- split(ids, r)
  ncell <- integer(length(ub))
  ncell[as.integer(names(cells.of))] <- lengths(cells.of)
  cell.ids <- character(length(ub))
  cell.ids[as.integer(names(cells.of))] <- vapply(cells.of, paste, "", collapse=",")
  amb.bc <- tapply(amb[used], match(bc, ub), sum)
  ambient <- integer(length(ub))
  ambient[as.integer(names(amb.bc))] <- as.integer(amb.bc)
  truth <- data.frame(barcode=ub, cells=ncell, cell.ids=cell.ids, type=ifelse(ncell == 0L, "empty", ifelse(ncell == 1L, "singlet", "multiplet")), ambient=ambient, stringsAsFactors=FALSE)
  if(!is.null(labels)){
    lab <- split(labels[cell], r)
    truth$labels <- ""
    truth$labels[as.integer(names(lab))] <- vapply(lab, paste, "", collapse=",")
    truth$heterotypic <- NA
    truth$heterotypic[as.integer(names(lab))] <- vapply(lab, function(x) length(unique(x)) > 1L, NA)
  }
  list(molecules=m, droplets=truth)
}

.randomBarcodes <- function(n, len)
# n distinct random barcodes of len bases
{
  bc <- character(0)
  while(length(bc) < n){
    new <- vapply(seq_len(n - length(bc)), function(i) paste(sample(c("A", "C", "G", "T"), len, TRUE), collapse=""), "")
    bc <- unique(c(bc, new))
  }
  bc
}
