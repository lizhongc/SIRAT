% Hand-maintained documentation (SIRAT does not use roxygen2).
\name{makeDesign}
\alias{makeDesign}
\title{Draw the differential design of a simulation}
\usage{
makeDesign(
  baseline,
  group,
  de = list(DTE = list(prop = 0.05), DTU = list(prop = 0.025),
    DTUswap = list(prop = 0.025), DTEDTU = list(prop = 0.05))
)
}
\arguments{
\item{baseline}{Baseline data frame (\code{TranscriptID}, \code{GeneID},
\code{Baseline}), as for \code{\link[=simTPM]{simTPM()}}.}

\item{group}{Factor (or vector) of sample groups; the first level is the reference.}

\item{de}{A list with one element per case, each a list with
\describe{
\item{\code{prop}}{proportion of the genes eligible for the case that take it, in
\eqn{[0, 1]};}
\item{\code{lfc}}{size of the log2 effect (default 1);}
\item{\code{dist}}{distribution of the effect (default \code{"null"}):
\code{"null"} \eqn{\pm}\code{lfc} with equal probability, \code{"uniform"}
\eqn{U(-}\code{lfc}\eqn{,} \code{lfc}\eqn{)}, \code{"normal"}
\eqn{N(0, \mathrm{sd} = \mathrm{lfc})}.}
}
\code{list()} gives an empty design.}
}
\value{
A data frame with one row per differential gene and non-reference level:
\code{GeneID}, \code{level}, \code{case}, \code{lfc}, and \code{isoform} (the
\code{TranscriptID}s the case acts on, joined by \code{";"}; \code{NA} for
\code{DTE}).
}
\description{
Chooses which genes change in each non-reference group, and how. The levels are
drawn independently, as \code{\link{simAbundance}} does, so a gene can
be \code{DTE} in one group and unchanged in another. Within a level, the cases are
filled in the order of \code{names(de)}: \code{round(prop * E)} genes, with \eqn{E}
the number of genes eligible for the case, are drawn from the eligible genes not yet
used in that level. Asking for more genes than are left is an error. A usage case (\code{DTU},
\code{DTUswap}) acts on the reference after the centring of the expression effects of the gene in
the other levels (see \code{\link{simTPM}}); a row that would change nothing there (for example a
\code{DTUswap} of two isoforms made equal) gets another gene, drawn from the eligible genes not
yet used in that level. A design without such rows is unchanged by this step.
}
\details{
With \eqn{B_t} the baseline of the transcripts of a gene and \eqn{l} the log2 effect,
the built-in cases are (\code{caseNames()} lists them)
\describe{
\item{\code{DTE}}{every isoform is multiplied by \eqn{2^l}: the gene changes, the
isoform usage does not. Eligible: an expressed gene.}
\item{\code{DTU}}{for a random expressed isoform \eqn{a} with usage \eqn{u_a}, the odds
of the usage are multiplied by \eqn{2^l},
\eqn{u_a' = u_a 2^l / (1 - u_a + u_a 2^l)}, and the other isoforms are rescaled
to share \eqn{1 - u_a'}: the usage changes, the gene total does not. Eligible: at
least two expressed isoforms.}
\item{\code{DTUswap}}{the two most abundant isoforms \eqn{a} and \eqn{b} swap their
abundances: the usage changes, the gene total does not. The effect is not drawn;
\code{lfc} is the implied \eqn{\log_2(B_b / B_a)}, the change of \eqn{a} (\code{lfc}
and \code{dist} of the spec are ignored), and \code{isoform} is
\code{"<a>;<b>"}. Eligible: the two most abundant isoforms are expressed and differ.
In the default \code{de}, DTU and DTUswap share the DTU proportion (0.025 each).}
\item{\code{DTEDTU}}{a random expressed isoform \eqn{a} is multiplied by \eqn{2^l}:
both the gene total and the usage change. Eligible: at least two expressed isoforms.}
}
Further cases can be added with \code{\link[=registerCase]{registerCase()}}.
}
\examples{
set.seed(1)
b <- data.frame(TranscriptID = paste0("t", 1:300), GeneID = paste0("g", rep(1:100, each = 3)),
                Baseline = rexp(300))
d <- makeDesign(b, group = rep(c("A", "B", "C"), each = 3),
            de = list(DTE = list(prop = 0.1, lfc = 1),
                      DTU = list(prop = 0.1, lfc = 2, dist = "uniform"),
                      DTEDTU = list(prop = 0.05, lfc = 1, dist = "normal")))
table(d$level, d$case)

# with the baseline of salmon quantifications
\dontrun{
b <- makeBaseline("salmon")
d <- makeDesign(b, group = rep(c("A", "B", "C"), each = 3),
            de = list(DTE = list(prop = 0.05, lfc = 1),
                      DTU = list(prop = 0.10, lfc = 2, dist = "uniform"),
                      DTEDTU = list(prop = 0.02, lfc = 1, dist = "normal")))
table(d$level, d$case)
}
}
\seealso{
\code{\link[=simTPM]{simTPM()}}, \code{\link[=registerCase]{registerCase()}}
}
