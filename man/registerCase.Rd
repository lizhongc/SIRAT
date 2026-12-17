% Hand-maintained documentation (SIRAT does not use roxygen2).
\name{registerCase}
\alias{registerCase}
\alias{caseNames}
\title{Register a differential case}
\usage{
registerCase(name, eligible, effect, isoform = NULL, size = NULL, centre = FALSE)

caseNames()
}
\arguments{
\item{name}{Case name (a single string, not \code{"Null"}). Use it in the \code{de}
argument of \code{\link[=makeDesign]{makeDesign()}} and \code{\link[=simTPM]{simTPM()}}.
Registering an existing name replaces it.}

\item{eligible}{Function \code{function(B)} of a gene's baseline vector \code{B} (its
transcripts) returning \code{TRUE} if the gene can take the case.}

\item{effect}{Function \code{function(B, lfc, a)} returning the gene's abundances in
the changed group, given the log2 effect \code{lfc} and the index \code{a} of the
isoform the case acts on (\code{NA} for a whole-gene case).}

\item{isoform}{\code{NULL} for a whole-gene case, or a function \code{function(B)}
returning the indices of the isoforms to act on (one or more; stored in a design as
their \code{TranscriptID}s joined by \code{";"}).}

\item{size}{\code{NULL} (the log2 effect is drawn from the \code{lfc} and \code{dist} of
the spec), or a function \code{function(B, a)} returning the log2 effect implied by the
isoforms \code{a}, for a case whose size is fixed by the baseline (as
\code{"DTUswap"}).}

\item{centre}{\code{TRUE} for an expression case, whose \code{effect(B, lfc, a) / B} is a
factor per transcript: \code{\link[=simTPM]{simTPM()}} centres each transcript's log2
effects on the midpoint of their range across the groups (as \code{"DTE"} and
\code{"DTEDTU"}). \code{FALSE} (the
default) for a usage case: the effect acts on the gene's reference-group abundances (as
\code{"DTU"} and \code{"DTUswap"}).}
}
\value{
\code{registerCase()} returns the name, invisibly. \code{caseNames()}
returns a character vector of the registered case names.
}
\description{
The design of \code{\link[=makeDesign]{makeDesign()}} draws genes for each case of a registry.
Four cases are built in (\code{"DTE"}, \code{"DTU"}, \code{"DTUswap"}, \code{"DTEDTU"});
\code{registerCase()} adds custom ones, which then work anywhere a built-in
does.
}
\examples{
# the most abundant isoform switches off by 2^lfc, the rest are unchanged
registerCase("MAJOR",
  eligible = function(B) sum(B > 0) >= 2,
  isoform = function(B) which.max(B),
  effect = function(B, lfc, a) { B[a] <- B[a] * 2^-abs(lfc); B })
caseNames()
set.seed(1)
b <- data.frame(TranscriptID = paste0("t", 1:300), GeneID = paste0("g", rep(1:100, each = 3)),
                Baseline = rexp(300))
simTPM(b, group = rep(c("A", "B"), each = 3), library.size = 1e6,
       de = list(DTE = list(prop = 0.05), MAJOR = list(prop = 0.05, lfc = 2)))

# with the baseline of salmon quantifications
\dontrun{
simTPM(makeBaseline("salmon"), group = rep(c("A", "B"), each = 3),
       de = list(DTE = list(prop = 0.05), MAJOR = list(prop = 0.05, lfc = 2)))
}
}
\seealso{
\code{\link[=makeDesign]{makeDesign()}}, \code{\link[=simTPM]{simTPM()}}
}
