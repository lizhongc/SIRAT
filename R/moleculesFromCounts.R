moleculesFromCounts <- function(counts, tx2gene, canonical=NULL)
{
	if(is.null(colnames(counts)) || is.null(rownames(counts))) stop("counts must have cell barcodes as row names and gene ids as column names.")
	if(!is.character(tx2gene) || is.null(names(tx2gene))) stop("tx2gene must be a character vector of gene ids named by transcript ids.")
	if(!is.null(canonical) && !is.character(canonical)) stop("canonical must be a character vector of transcript ids.")
	nz <- .nonzero(counts, "counts")
	if(any(nz$x < 0) || any(nz$x != round(nz$x))) stop("counts must be non-negative integers.")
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
