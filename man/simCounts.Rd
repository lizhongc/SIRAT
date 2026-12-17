\name{simCounts}
\alias{simCounts}
\title{Simulate Bulk RNA-Seq Counts from an Abundance Matrix}
\description{
Expected counts are \eqn{\mu_{gi} = a_{gi} N_i} with abundances \eqn{a_{gi}} (columns summing to 1, usually from
\code{\link{simAbundance}}) and library sizes \eqn{N_i}. Dispersions are
\eqn{\phi_{gi} = T(\mu_{gi})\,e^{m_{c(i)}}\,\delta_g\,k_i}, with \eqn{m_{c(i)}} = \code{params$mean} of the sample's group and
\eqn{\delta_g} the gene-wise shape with log-mean 0 and \eqn{k_i} = \code{params$k} for the samples in \code{params$noisy}, 1 otherwise (see \code{\link{simParams}}). Counts are gamma-Poisson or, if \code{params$duplication.rate} is given, drawn through
Poisson starting molecules, PCR amplification and Poisson reads.
}
\usage{
simCounts(abundance, params = simParams(), library.size = 2e7, group = NULL,
  composition = c("fixnull", "rescale"))
}
\arguments{
\item{abundance}{a \code{\link{simAbundance}} object, or a numeric matrix (genes x samples) whose columns sum to 1.}
\item{params}{a \code{\link{simParams}} object.}
\item{library.size}{library sizes. One value is recycled and a vector of length n is used as given; any other length is an error. To draw sizes from a pool of real library sizes, pass \code{library.size = sample(pool, n, replace = TRUE)}. A simulated count above the largest R integer (2147483647) is an error.}
\item{group}{group labels, one per sample; needed only with a plain \code{abundance} matrix when \code{params$mean}, \code{params$duplication.rate} or \code{params$pcr.*} have one value per group. Taken from a \code{simAbundance} object otherwise.}
\item{composition}{\code{"fixnull"} (default): library sizes are multiplied by the totals \eqn{S_i} of the \code{simAbundance} object, so that non-DE genes keep \eqn{\mu_{gi} = p_g N_i} exactly and the libraries of groups with DE are slightly larger, as in the published code of Law et al. (2014). \code{"rescale"}: every library has its expected size \code{library.size}, so the rescaling of the abundances makes DE genes shift every other gene by \eqn{-\log_2 S_i}, which normalization removes. A plain \code{abundance} matrix carries no \eqn{S_i}, so its library sizes are used as given; requesting \code{"fixnull"} explicitly for a plain matrix is an error.}
}
\details{
With a vector \code{params$mean}, the gene-wise factor \eqn{\delta_g} is drawn once per gene with log-mean 0 and
multiplied by \eqn{e^{\code{mean}_{c(i)}}} in group \eqn{c(i)}: the groups differ in the level of their dispersions but
the same genes are hypervariable in every group. This gives genes with equal means and unequal variances
between groups when combined with \code{de = list(prop = 0)} in \code{\link{simAbundance}}, without PCR (see below).
Likewise \code{duplication.rate}, \code{pcr.cycles} and \code{pcr.efficiency} may be given per group, for groups prepared with different library protocols; a group with \code{duplication.rate = NA} has no library step.

In a sample with PCR, the reads are drawn at rate \eqn{N^{\mu}_i X_{gi}/\sum_h X_{hi}} with
\eqn{N^{\mu}_i = \sum_h \mu_{hi}}: the sequencer reads a fixed number of fragments from the amplified pool, so
each PCR library keeps its expected size, and the sample-level variation of \eqn{\sum_h \lambda_{hi}} is not
passed on. Samples without PCR are Poisson around \eqn{\lambda_{gi}} and keep that variation.
With PCR, \eqn{\mu_{gi}} is therefore the target before amplification: the expected read count
\eqn{E[N^{\mu}_i X_{gi}/\sum_h X_{hi}]} is in general not \eqn{\mu_{gi}}, and it depends on the dispersions, so
groups with equal \eqn{\mu_{gi}} but different dispersions need not have equal mean counts, most visibly when a few
genes take most of the library. A pool without molecules gives zero counts.
}
\value{
A list of class \code{"simCounts"}: \code{counts} (integer genes x samples), \code{mu}, \code{phi}, \code{delta}
(gene-wise shape factors, log-mean 0), \code{samples} (library size, \code{k}, and group and batch when known), \code{lfc},
\code{lfcVsFirst}, \code{deVsFirst}, \code{blfc} and \code{size} (from the \code{simAbundance} object, otherwise \code{NULL}), \code{composition} (the convention
applied: \code{"rescale"} for a plain matrix) and \code{params}.
}
\examples{
a <- simAbundance(rep(c("A", "B"), each = 3), ngenes = 1000)
s <- simCounts(a, params = simParams(trend = "inv-sq"))
}
