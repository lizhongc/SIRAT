\name{simPairCounts}
\alias{simPairCounts}
\title{Simulate Paired Counts with a Differential Ratio}
\description{
Simulates, for every gene and sample, a pair of counts \eqn{(A_1, A_2)} whose total is a bulk RNA-seq count and whose
split between the two classes (two alleles, two isoforms, or any two features sharing a total) can differ between
groups. The totals \eqn{T_{gi}} come from \code{\link{simCounts}}; the log2 ratio of gene \eqn{g} in sample \eqn{i} is
\deqn{\eta_{gi} = \log_2\frac{\pi_{gi}}{1 - \pi_{gi}} = \beta_{g,c(i)} + e_{gi}, \qquad e_{gi} \sim N(0, \sigma_{gi}^2), \qquad \sigma_{gi} = \sigma_{c(i)}\, e^{\tau z_g},}
with \eqn{z_g \sim N(0, 1)}, and \eqn{A_1 \sim \mathrm{Binomial}(T, \pi)}, \eqn{A_2 = T - A_1}.
}
\usage{
simPairCounts(abundance, params = simParams(),
  ratio = list(prop = 0.1, lfc = 1, dist = "null"), sigma = 0.3, tau = 0,
  library.size = 2e7, group = NULL,
  composition = c("fixnull", "rescale"))
}
\arguments{
\item{abundance}{a \code{\link{simAbundance}} object, or a numeric matrix (genes x samples) whose columns sum to 1; passed to \code{\link{simCounts}}.}
\item{params}{a \code{\link{simParams}} object for the totals. Its dispersion level sets the biological coefficient of variation (BCV) of the totals, for example \code{simParams(mean = log(0.6^2))} for a BCV of 0.6.}
\item{ratio}{the differential ratio: \code{list(prop, lfc, dist)}, drawn as \code{de} in \code{\link{simAbundance}}, whose \code{prop} and \code{lfc} may be given per group after the first (\code{dist} is one family for every group), named by level or in level order (as \code{de} in \code{\link{simAbundance}}), or a \code{G x nlevels(group)} matrix of log2-ratio effects \eqn{\beta}.}
\item{sigma}{standard deviation of the sample-to-sample variation of the log2 ratio within a group, \eqn{\ge 0}; one value, or one per group (named by level or in level order).}
\item{tau}{spread of the gene-wise variation of \code{sigma} on the log scale; with \code{tau > 0}, \code{sigma} is the median of the gene-wise values.}
\item{library.size}{library sizes, passed to \code{\link{simCounts}}.}
\item{group}{group labels, one per sample; needed only with a plain \code{abundance} matrix, otherwise taken from the \code{simAbundance} object.}
\item{composition}{passed to \code{\link{simCounts}}.}
}
\details{
The first group is the reference. With \code{ratio} given as a list, its effects are 0, so a gene without a
differential ratio has \eqn{\pi = 1/2} on the \eqn{\eta} scale, and \code{ratioVsFirst} is the log2-ratio change of each
later group. The differential ratio is independent of any differential expression of the totals, which is set in
\code{\link{simAbundance}} (use \code{de = list(prop = 0)} for totals without differential expression).

Given the total \eqn{T}, \eqn{A_1} has mean \eqn{Tm} and variance \eqn{Tm(1 - m)\{1 + (T - 1)\rho\}}, with \eqn{m = E(\pi)}
and \eqn{\rho = \mathrm{var}(\pi)/\{m(1 - m)\}}, so the overdispersion relative to the binomial grows with the total and is
0 if and only if \eqn{\sigma = 0}. With \eqn{\sigma > 0}, \eqn{E(\pi)} is pulled towards 1/2, so the log odds of the
group-mean proportion are attenuated relative to \eqn{\beta}; the truth is defined on the \eqn{\eta} scale.

Random numbers are drawn in the order: \code{simCounts()}, the ratio effects, \eqn{z} (\code{G} values), \eqn{e}
(\code{G x n} values), the binomial split. With the same seed, \code{total} equals the counts of \code{simCounts()} alone.
}
\value{
A list of class \code{"simPairCounts"}: \code{A1}, \code{A2} and \code{total} (integer genes x samples,
\code{A1 + A2 = total}), \code{pi} and \code{eta} (true proportion and log2 ratio per sample), \code{sigma} (the
\eqn{\sigma_{gi}} used, genes x samples), \code{ratio} (genes x groups effects \eqn{\beta}), \code{ratioVsFirst}
(genes x (groups - 1): \eqn{\beta} of each later group minus the first), \code{ratioDEVsFirst} (\code{ratioVsFirst != 0},
the truth for each comparison with the first group), \code{group}, and \code{counts}, the \code{\link{simCounts}} result
for the totals (including their own differential expression truth).
}
\seealso{\code{\link{simAbundance}}, \code{\link{simCounts}}}
\examples{
group <- factor(rep(c("A", "B", "C"), each = 3))
a <- simAbundance(group, ngenes = 1000, de = list(prop = 0))
p <- simPairCounts(a, ratio = list(prop = c(B = 0.1, C = 0.2), lfc = 1),
  sigma = c(A = 0.3, B = 0.3, C = 0.5), library.size = 1e6)
colSums(p$ratioDEVsFirst)
all(p$A1 + p$A2 == p$total)
}
