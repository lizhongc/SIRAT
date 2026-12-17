\name{simParams}
\alias{simParams}
\title{Parameters of the Smyth-Style Simulation}
\description{
Collects the parameters of the biological variation used by \code{\link{simCounts}}, \code{\link{simFrac}}, \code{\link{simPairCounts}} and \code{\link{simTPM}} (where \eqn{g} is a transcript and \eqn{\delta} is drawn per transcript or per gene, \code{unit}), and the PCR of the counts. The dispersion of gene g in sample i is
\eqn{\phi_{gi} = T(\mu_{gi})\,e^{m_{c(i)}}\,\delta_g\,k_i}, where \eqn{T} is the trend factor, \eqn{m_{c(i)}} the
level \code{mean} of the sample's group, \eqn{\delta_g} the gene-wise shape, drawn once per gene with
\eqn{E\log\delta_g = 0} and \eqn{var(\log\delta_g) = } \code{var}, and \eqn{k_i} equals \code{k} for the samples in \code{noisy}
and 1 otherwise. So \code{mean} and \code{var} are the mean and variance of \eqn{\log(e^{m}\delta_g)}, the
gene-wise dispersion at the plateau of the trend.
}
\usage{
simParams(dist = c("invchisq", "lognormal", "PTIII"),
  trend = c("null", "inverse", "inv-sq"), mean = log(0.04), var = trigamma(5),
  skewness = NULL, k = 1, noisy = NULL, unit = c("transcript", "gene"),
  duplication.rate = NULL, pcr.cycles = 12, pcr.efficiency = 0.8)
}
\arguments{
\item{dist}{distribution of \eqn{\delta_g}: \code{"invchisq"} (\eqn{\delta = s\,d/\chi^2_d}, with \eqn{s} chosen so that \eqn{E\log\delta = 0}), \code{"lognormal"} (\eqn{\log\delta \sim N(0, \code{var})}) or \code{"PTIII"} (Pearson type III, a shifted and scaled gamma: \eqn{\log\delta = \mathrm{sign}(s)\sqrt{\code{var}}\,(G - \kappa)/\sqrt{\kappa}}{log delta = sign(s) sqrt(var) (G - kappa) / sqrt(kappa)} with \eqn{G \sim}{G ~} Gamma(\eqn{\kappa}) and \eqn{\kappa = 4/s^2}, so that \eqn{\log\delta} has mean 0, variance \code{var} and skewness \eqn{s} = \code{skewness}).}
\item{trend}{trend factor: \code{"null"} (1), \code{"inverse"} (\eqn{1 + 1/\mu}) or \code{"inv-sq"} (\eqn{(1 + 1/\sqrt{\mu})^2}).}
\item{mean}{log-scale level \eqn{m} of the dispersion, the mean of \eqn{\log(e^{m}\delta_g)}; the default \code{log(0.04)} is a BCV of 0.2. One number, or a vector with one value per group (named by group level, or in level order) for group-specific dispersion; see \code{\link{simCounts}}.}
\item{var}{variance of \eqn{\log\delta_g}; for \code{"invchisq"}, \eqn{d = 2\,\psi_1^{-1}(\code{var})}. \code{var = 0} gives the same dispersion level for all genes.}
\item{skewness}{skewness \eqn{s} of \eqn{\log\delta_g}, used only with \code{dist = "PTIII"}: any finite number, positive for a long upper tail (hypervariable genes), negative for a long lower tail, 0 for the normal limit (the same as \code{"lognormal"}). \code{NULL} (default) uses the skewness of \eqn{\log\delta_g} under \code{"invchisq"} with the same \code{var}, \eqn{-\psi''(a)/\psi'(a)^{3/2}}{-psigamma(a, 2) / trigamma(a)^1.5} with \eqn{\psi'(a) = } \code{var} (about 0.47 for the default \code{var}), so that only the shape beyond the third moment differs from \code{"invchisq"}.}
\item{k}{dispersion multiplier of noisy samples.}
\item{noisy}{indices of the noisy samples, whose dispersions are multiplied by \code{k}; \code{NULL} (default) for none. They must be at most the number of samples simulated.}
\item{unit}{used by \code{\link{simTPM}} only: \code{"transcript"} (default; one \eqn{\delta} per transcript) or \code{"gene"} (one \eqn{\delta} shared by the transcripts of a gene: they share the level of their dispersion, while their gamma draws stay independent, so their fluctuations are not coordinated). In \code{simCounts} every row has its own \eqn{\delta}.}
\item{duplication.rate}{expected fraction of reads that are PCR duplicates, strictly between 0 and 1, as in \code{simBulk}. \code{NULL} (default) means gamma-Poisson counts with no library step; \code{NA} turns PCR off in that group. One value, or one per group as for \code{mean}. See Details. Counts only: \code{simTPM} refuses it, since the PCR of reads is set in \code{\link{simFASTQ}} or \code{\link{simBulk}}.}
\item{pcr.cycles}{number of PCR cycles, used only with a \code{duplication.rate}. One value, or one per group.}
\item{pcr.efficiency}{PCR efficiency in (0, 1], the probability that a copy is duplicated in a cycle. One value, or one per group.}
}
\details{
The PCR arguments follow \code{simBulk}. A sample with PCR has \eqn{M_{gi} \sim}{M_gi ~} Poisson(\eqn{\rho\lambda_{gi}})
starting molecules, which are amplified for \code{pcr.cycles} cycles and then read. \eqn{\rho}, the number of
molecules per expected read (library complexity over library size), is solved from \code{duplication.rate} \eqn{d} with
the formula of \code{simBulk}, \eqn{d = 1 - \rho\,E[1 - \exp\{-X/(\rho\,E X)\}]}, where \eqn{X} is the number of
copies of one molecule. The rate does not depend on the library size. \code{simCounts} returns counts, not reads,
so the rate is the expected duplicate fraction, not one counted in the output.
}
\value{A list of class \code{"simParams"} with the fields above.}
\examples{
p <- simParams("lognormal", "inv-sq", var = 0.5)
p2 <- simParams(mean = c(A = log(0.04), B = log(0.1)), duplication.rate = c(A = NA, B = 0.3))
p3 <- simParams(duplication.rate = 0.3, pcr.cycles = 10, pcr.efficiency = 0.9)
p4 <- simParams(k = 4, noisy = 6)
p5 <- simParams("PTIII", skewness = -1)
p6 <- simParams(mean = log(c(A = 0.04, B = 0.09)), unit = "gene", trend = "inverse")   # for simTPM
}
