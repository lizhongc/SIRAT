# moleculesFromCounts(): the cells x transcripts matrix that simCells() takes, from a cells x genes
# count matrix (UMIs per cell and gene, as a counting pipeline returns) and a transcript-to-gene map.
# Each gene's molecules go to one of its transcripts: its canonical transcript when given, otherwise
# the first transcript of the gene in the map. Droplet reads sit within a few hundred bases of the
# 3' end, so the choice matters only through where that transcript ends.

moleculesFromCounts <- function(counts, tx2gene, canonical=NULL)
# counts: cells x genes (dense or sparse, gene ids as column names); tx2gene: character vector of
# gene ids named by transcript id; canonical: transcript ids (one per gene) to use when present
{
  if(is.null(colnames(counts)) || is.null(rownames(counts))) stop("counts must have cell barcodes as row names and gene ids as column names.")
  if(!is.character(tx2gene) || is.null(names(tx2gene))) stop("tx2gene must be a character vector of gene ids named by transcript ids.")
  if(!is.null(canonical) && !is.character(canonical)) stop("canonical must be a character vector of transcript ids.")
  nz <- .nonzero(counts, "counts")
  if(any(nz$x < 0) || any(nz$x != round(nz$x))) stop("counts must be non-negative integers.")
# one transcript per gene: the canonical one if it is in the map, else the first of the gene
  tx <- names(tx2gene)
  first <- tx[!duplicated(tx2gene)]
  names(first) <- tx2gene[!duplicated(tx2gene)]
  if(!is.null(canonical)){
    canonical <- canonical[canonical %in% tx]
    g <- tx2gene[canonical]
    first[g] <- canonical
  }
  gene <- colnames(counts)
  chosen <- first[gene]
  if(anyNA(chosen)) stop(sum(is.na(chosen)), " genes of counts are not in tx2gene (first: ", gene[which(is.na(chosen))[1]], ").")
  m <- Matrix::sparseMatrix(i=nz$i, j=nz$j, x=nz$x, dims=dim(counts), dimnames=list(rownames(counts), unname(chosen)))
  methods::as(m, "CsparseMatrix")
}
