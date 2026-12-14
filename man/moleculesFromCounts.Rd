\name{moleculesFromCounts}
\alias{moleculesFromCounts}
\title{Molecules per Cell and Transcript from a Count Matrix}
\description{
Builds the cells \eqn{\times} transcripts matrix of captured molecules that \code{\link{simCells}} takes from a cells \eqn{\times} genes count matrix, as a counting pipeline returns it, by placing each gene's molecules on one of its transcripts.
}
\usage{
moleculesFromCounts(counts, tx2gene, canonical = NULL)
}
\arguments{
  \item{counts}{matrix (dense or sparse, of any class of the Matrix package) of UMI counts, one row per cell with the cell barcode as row name and one column per gene with the gene id as column name.}
  \item{tx2gene}{character vector of gene ids named by transcript ids, covering the transcripts of the FASTA file that will be simulated from.}
  \item{canonical}{optional character vector of transcript ids, one per gene (for example the transcripts tagged \code{Ensembl_canonical} in a GENCODE or Ensembl GTF); a gene's molecules go to its canonical transcript when it is in \code{tx2gene}, otherwise to the first transcript of the gene in \code{tx2gene}.}
}
\details{
Droplet reads sit within a few hundred bases of the transcript's 3' end, so which isoform carries a gene's molecules matters only through where that isoform ends; isoforms that share a 3' end give the same reads.
The canonical transcript is the recommended choice: the longest isoform tends to have the longest 3' UTR, whose annotated end often lies beyond the poly(A) site in use.
Genes with several poly(A) sites in use can be given several columns by building the matrix by hand.
}
\value{
A \code{dgCMatrix} with the cells as rows and the chosen transcripts as columns, in the order of the genes of \code{counts}.
}
\seealso{\code{\link{simCells}}}
\examples{
counts <- matrix(c(3, 0, 5, 2), 2, 2, dimnames = list(c("AAAA", "CCCC"), c("G1", "G2")))
tx2gene <- c(T1a = "G1", T1b = "G1", T2 = "G2")
moleculesFromCounts(counts, tx2gene, canonical = "T1b")
}
