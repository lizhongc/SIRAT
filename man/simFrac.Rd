\name{simFrac}
\alias{simFrac}
\title{Simulate Fractions with PCR Amplification}
\description{
Simulates a library sequenced \code{size} times deeper than \code{library.size} and divides its counts by \code{size}.
With duplication rate \eqn{d} in \code{params} (\eqn{d = 0} if \code{duplication.rate} is \code{NULL}), the deeper
library has duplication rate \eqn{1 - (1 - d)/\code{size}}: each unique molecule is read \code{size} times more often.
The fractions are multiples of \code{1/size} with the mean of counts at library size \code{library.size}, and their
technical variance is that of the deeper library divided by \code{size}\eqn{^2} (its variance-to-mean ratio divided
by \code{size}), slightly above Poisson.
}
\usage{
simFrac(abundance, params = simParams(), library.size = 2e7, size = 10, ...)
}
\arguments{
\item{abundance}{a \code{\link{simAbundance}} object, or a numeric matrix (features x samples) whose columns sum to 1.}
\item{params}{a \code{\link{simParams}} object. \code{duplication.rate} may be given per group but must not be \code{NA}.}
\item{library.size}{library sizes of the fractions. One value, or one per sample, as in \code{\link{simCounts}}.}
\item{size}{the depth factor and divisor of the counts. One integer greater than 1.}
\item{...}{further arguments to \code{\link{simCounts}}, such as \code{group} or \code{composition}.}
}
\details{
\code{simCounts} is called with library sizes \code{library.size * size} and \code{duplication.rate}
\eqn{1 - (1 - d)/\code{size}}, the other parameters unchanged. Without PCR in \code{params}, the deeper library has
duplication rate \eqn{1 - 1/\code{size}}, so on average each molecule gives \code{size} reads, one fraction unit.
}
\value{
The \code{"simCounts"} list of \code{\link{simCounts}}, with \code{counts}, \code{mu} and \code{samples$library.size}
divided by \code{size} and \code{params} as given.
}
\seealso{\code{\link{simCounts}}}
\examples{
a <- simAbundance(rep(c("A", "B"), each = 3), ngenes = 10, de = list(prop = 0.2, lfc = 1))
f <- simFrac(a)
round(f$counts, 2)
colSums(f$counts)
}
