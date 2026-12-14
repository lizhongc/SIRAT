\name{loadDroplets}
\alias{loadDroplets}
\title{Load Cells into Droplets: Multiplets, Empties and Ambient Molecules}
\description{
Builds the droplets \eqn{\times} transcripts matrix that \code{\link{simCells}} takes from a pool of cells by simulating the loading of a droplet run: each cell lands in a random droplet, so some droplets hold two or more cells (multiplets) and most hold none (empties); every droplet also receives ambient molecules; and each droplet draws its barcode, so that two droplets can share one. The truth table records, per barcode, the cells and the ambient molecules.
}
\usage{
loadDroplets(molecules, cells.loaded = nrow(molecules), droplets = 62500,
             ambient.fraction = 0.05, barcodes = NULL, barcode.length = 16L,
             labels = NULL)
}
\arguments{
  \item{molecules}{the pool of cells: a cells \eqn{\times} transcripts matrix of molecules (dense or sparse) with cell ids as row names, for example from \code{\link{moleculesFromCounts}}.}
  \item{cells.loaded}{number of cells put into the droplets. Up to \code{nrow(molecules)} cells are drawn without replacement; more are drawn with replacement, so that cells recur.}
  \item{droplets}{number of droplets. The cells per droplet are Poisson with mean \code{cells.loaded / droplets}. The default, 62,500, gives the multiplet rate of the 10x Chromium loading table, about 0.8\% per 1,000 cells recovered.}
  \item{ambient.fraction}{expected share of ambient molecules among all molecules (0 to 0.99). The ambient molecules are \code{ambient.fraction / (1 - ambient.fraction)} times the molecules of the loaded cells, spread over the droplets (a Poisson count per droplet) and following the pooled profile of the pool; the count per droplet therefore grows with \code{cells.loaded}, as the free mRNA of a suspension grows with its cells. The default, 0.05, matches the fraction of reads in cells of real 10x runs; with 10,000 loaded cells of 5,000 molecules in 62,500 droplets it gives about 40 ambient molecules per droplet. 0 gives no ambient molecules and no empty droplets.}
  \item{barcodes}{\code{NULL} for distinct random barcodes of \code{barcode.length} bases, or a whitelist (character vector) from which every droplet draws its barcode at random, so that two droplets may share a barcode and their contents merge. Give the full whitelist of the protocol, not the barcodes of a count matrix, or collisions are far too frequent.}
  \item{barcode.length}{length of the random barcodes when \code{barcodes = NULL}: 16 (the default) for 10x, 12 for Drop-seq (\code{quality.profile = "nextseq-dropseq"} in \code{\link{simCells}}).}
  \item{labels}{optional cell labels (cell types), one per row of \code{molecules} or named by cell id, recorded in the truth table.}
}
\details{
A droplet run cannot count cells before they are encapsulated: a droplet takes whatever cells are in its volume of suspension, so the cells per droplet are Poisson and multiplets come with the loading. With mean \eqn{\lambda} cells per droplet, the multiplet fraction among occupied droplets is about \eqn{\lambda / 2}, and the number of cells recovered about \eqn{\lambda} times the droplets; the multiplet rate therefore rises in proportion to the cells recovered, which is the loading table of 10x Genomics, and the default \code{droplets} reproduces it. Triplets appear at about \eqn{\lambda^2 / 6}.

The molecules of a multiplet are the sum of its cells' molecules, as the UMI counts of doublets in real data show. Which cell types pair is decided by the composition of the pool, as in the run itself; with \code{labels}, the truth table says whether a multiplet is heterotypic.

Ambient molecules are the free mRNA of the suspension, captured by every droplet; empty droplets then hold only ambient molecules, which is what the barcode-rank plot shows below its knee. Their profile is the pooled profile of the cells.

Not simulated: cell aggregates (which make multiplets non-Poisson), unequal capture of the cells in one droplet, and an ambient profile biased towards damaged cell types.
}
\value{
A list with \code{molecules}, a \code{dgCMatrix} with one row per barcode (its row names) and the transcripts of the pool as columns, and \code{droplets}, a data frame with one row per barcode: \code{barcode}, \code{cells} (number of cells), \code{cell.ids} (their ids, comma-separated), \code{type} (\code{"singlet"}, \code{"multiplet"} or \code{"empty"}), \code{ambient} (ambient molecules), and with \code{labels} also \code{labels} and \code{heterotypic}.
}
\seealso{\code{\link{simCells}}, \code{\link{moleculesFromCounts}}}
\examples{
set.seed(1)
pool <- matrix(rpois(200 * 5, 20), 200, 5, dimnames = list(paste0("cell", 1:200), paste0("T", 1:5)))
d <- loadDroplets(pool, droplets = 5000, labels = rep(c("A", "B"), 100))
table(d$droplets$type)
head(d$droplets[d$droplets$type == "multiplet", ])
}
