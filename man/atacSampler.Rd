\name{atacSampler}
\alias{atacSampler}
\title{Tables of an ATAC-Seq Simulation Shared by All Samples}
\description{
\code{atacSampler} prepares the regions of a bulk ATAC-seq simulation on a genome: for every region, the bounds of the Tn5 insertion preference and a Monte Carlo table from which the mean acceptance and the window probabilities of any sample follow. The result is passed to \code{\link{simATAC}}, once per sample.
}
\usage{
atacSampler(genome.file, regions, baseline = NULL, fragment.classes = "gm12878",
            tn5.bias = NULL, window.width = 500L, n.proposals = 1000L, nthreads = 1L)
}
\arguments{
  \item{genome.file}{character string giving the name of a FASTA or gzipped FASTA file of the genome, with one or more chromosomes; record names are cut at the first space, tab or \code{|}. A single chromosome, with or without chrM, is enough. Lower-case bases are read as upper case; bases other than A, C, G and T are treated as N.}
  \item{regions}{data frame with columns \code{chr} (chromosome names of \code{genome.file}) and \code{summit} (1-based summit positions), and optionally \code{id} (unique region names without spaces, \code{:} or \code{;}; default \code{region1}, \code{region2}, ...). The windows \code{summit - window.width/2 + 1} to \code{summit + window.width/2} must not overlap and must lie on their chromosome; regions on chrM are not allowed.}
  \item{baseline}{\code{NULL}, or one value \eqn{\ge 0} per region: the baseline accessibility \eqn{a_i}, from which the log-intensity \eqn{A_i = \log_2(10^6 a_i / \sum a)} of the intensity trend of \code{\link{simATAC}} is computed. Needed only for \code{intensity.trend}.}
  \item{fragment.classes}{the preset of fragment lengths and midpoint offsets; only \code{"gm12878"} (see Details).}
  \item{tn5.bias}{\code{NULL} (the default, no insertion preference) or \code{"gm12878"}: the Tn5 preference at offsets -6 to 6 of both insertions, measured on GM12878 libraries.}
  \item{window.width}{width of the window of a region (even), in which insertions are counted for the window probabilities and the FRiP; 500 by default, as in the presets.}
  \item{n.proposals}{Monte Carlo proposals per region and fragment class for the mean acceptance and the window probabilities. Their relative error is about \eqn{\sqrt{c/n}} with \eqn{c \approx 0.8} with the Tn5 preference and 0 without; the error is the same in all samples with the same GC curve, so it acts as a fixed effect of the region.}
  \item{nthreads}{number of threads; the result does not depend on it.}
}
\details{
A region fragment of length \eqn{L} whose midpoint lies \eqn{D} bases from the summit \eqn{z} has its insertion centres at \eqn{x_L = z + D - \lfloor (L - 8)/2 \rfloor} (0-based) and \eqn{x_R = x_L + L - 9}, and covers bases \eqn{x_L - 4} to \eqn{x_R + 4}, the ATAC-seq read-end shifts of +4 and -5. The preset \code{"gm12878"} gives the lengths (20 to 2000 bp) of fragments whose midpoint lies in a window, in four classes (nucleosome-free up to 146 bp, mono-nucleosomal 147-293, di-nucleosomal 294-440, longer), the midpoint offsets \eqn{D} (-249 to 250) of each class, and the lengths of background fragments; it was measured on five public ENCODE GM12878 libraries.

For each region and each of the four classes, \code{n.proposals} fragments are drawn from the presets, and their Tn5 weights, GC fractions and numbers of insertions in the window are accumulated on the GC grid of \code{gc.bias}. Since GC weights are interpolated linearly, these 4 x 63 numbers per region give the mean acceptance of each class, the mean acceptance \code{Alpha} and the window probabilities \code{P1}, \code{P2} of every sample and every GC curve (\code{\link{simATAC}}); all samples share the same proposals.

The background is the set of runs of A, C, G and T (of at least 20 bases) on every record other than chrM (or MT). The share of background insertions that fall in windows is estimated by Monte Carlo from 100,000 background fragments drawn as \code{\link{simATAC}} draws them (length, run, position and the Tn5 weights of both ends), tabulated by GC content so that \code{simATAC} can apply its \code{gc.bias}; with sequence bias that correlates with the regions, this share differs from the share of the genome that the windows cover.
}
\value{
An object of class \code{atacSampler}, a list with the regions (\code{id}, \code{chr}, \code{summit}), the settings, the Monte Carlo table \code{omega} (regions x 4 classes x 3 x 21; about 2 kB per region), the Tn5 bounds \code{ml} and \code{mr}, the log-intensities \code{A}, the background table \code{bg} (insertions in windows 0, 1, 2 x 21 GC bins) and the share \code{rho} of background insertions in windows without GC bias, the genome records and the length of chrM. It holds no sequence; \code{\link{simATAC}} reads \code{genome.file} again.
}
\author{Lizhong Chen}
\seealso{\code{\link{simATAC}}}
\examples{
# a random genome of two chromosomes and chrM, with 10 regions
set.seed(1)
rs <- function(n) paste(sample(c("A", "C", "G", "T"), n, replace = TRUE), collapse = "")
fa <- file.path(tempdir(), "genome.fa")
writeLines(c(">chr1", rs(60000), ">chr2", rs(60000), ">chrM", rs(16569)), fa)
regions <- data.frame(chr = rep(c("chr1", "chr2"), each = 5),
                      summit = rep(seq(5000, 45000, 10000), 2))
sp <- atacSampler(fa, regions, tn5.bias = "gm12878")
summary(sp$ml)
}
