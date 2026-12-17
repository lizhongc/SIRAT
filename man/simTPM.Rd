% Hand-maintained documentation (SIRAT does not use roxygen2).
\name{simTPM}
\alias{simTPM}
\alias{print.simTPM}
\title{Simulate transcript-level TPM with a DTE / DTU structure}
\usage{
simTPM(
  baseline,
  group,
  de = list(DTE = list(prop = 0.05), DTU = list(prop = 0.025),
    DTUswap = list(prop = 0.025), DTEDTU = list(prop = 0.05)),
  params = simParams(),
  library.size = 5e+07
)

\method{print}{simTPM}(x, ...)
}
\arguments{
\item{baseline}{Data frame with columns \code{TranscriptID}, \code{GeneID},
\code{Baseline} (relative abundance on the TPM scale; normalised to sum to one) and
optionally \code{EffectiveLength}, as returned by
\code{\link[=makeBaseline]{makeBaseline()}}. Its rows are the simulated
transcripts. \code{EffectiveLength} is needed only for a dispersion trend.}

\item{group}{Factor (or vector) of sample groups, one entry per sample. The first
level is the reference group.}

\item{de}{The differential design. Either a list with one element per case,
\code{list(DTE = list(prop, lfc, dist), DTU = ..., DTUswap = ..., DTEDTU = ...)}, from which
\code{\link[=makeDesign]{makeDesign()}} draws a design independently for each non-reference
level; or a design data frame (\code{GeneID}, \code{level}, \code{case}, \code{lfc},
\code{isoform}), for example from \code{makeDesign()} and edited, used as it is.
In a design data frame, factor columns are read from their labels; \code{DTU} and \code{DTEDTU} take one isoform and \code{DTUswap} two
distinct isoforms; and a row that leaves its gene
unchanged against the reference level (for example a \code{DTUswap} of two isoforms that the
centring of the gene's \code{DTE} or \code{DTEDTU} effects makes equal) is an error.
\code{list()} gives no differential expression.}

\item{params}{The biological variation, a list from
\code{\link[=simParams]{simParams()}} (a plain list is completed by it); \code{unit}
sets one gene-wise factor per transcript or per gene. PCR (\code{duplication.rate}) is
not allowed: the PCR of reads is set in \code{\link[=simFASTQ]{simFASTQ()}}.}

\item{library.size}{Library size (read pairs) per sample: one value or one per sample,
each rounding to a whole number from 1 to 999999999.
It gives the expected counts of a dispersion trend and is used by
\code{\link[=simFASTQ]{simFASTQ()}}.}

\item{x}{A \code{simTPM} object.}

\item{...}{Ignored.}
}
\value{
An object of class \code{"simTPM"}, a list with
\describe{
\item{\code{tpm}}{Matrix of TPM, one row per baseline transcript and one column
per sample (named \code{<group>_rep<k>}); every column sums to \eqn{10^6}.}
\item{\code{mean}}{Noise-free TPM per group (one column per level of
\code{group}), each column summing to \eqn{10^6}.}
\item{\code{phi}}{The dispersions, transcripts x samples.}
\item{\code{group}}{The group factor.}
\item{\code{baseline}}{The baseline data frame, \code{Baseline} normalised.}
\item{\code{design}}{The design data frame: one row per differential gene and
non-reference level.}
\item{\code{lfc}}{Log2 effect of each transcript in each group against the baseline
(transcripts x levels, before the rescaling to TPM; 0 for unexpressed transcripts).
Centred across the groups for the expression cases, so the reference column is not 0
for a \code{"DTE"} or \code{"DTEDTU"} gene.}
\item{\code{lfcVsFirst}}{Transcripts x non-reference levels: log2 effect against the
reference group (before the rescaling to TPM; 0 for unexpressed transcripts).}
\item{\code{deVsFirst}}{\code{lfcVsFirst != 0}: \code{TRUE} if the transcript changes
against the reference.}
\item{\code{gene.status}}{Transcripts x non-reference levels: the case of its gene in
that level, or \code{"Null"}.}
\item{\code{size}}{Total abundance of each group before the rescaling to TPM (the
baseline sums to 1).}
\item{\code{library.size}}{Library size per sample.}
\item{\code{params}}{The \code{simParams} used.}
}
}
\description{
Step 2 of the simulation (step 1 is the baseline from
\code{\link[=makeBaseline]{makeBaseline()}}; step 3 is
\code{\link[=simFASTQ]{simFASTQ()}}). The design says which genes change in each
non-reference group and how (see \code{\link[=makeDesign]{makeDesign()}}); the per-group means
are the baseline with these effects applied, and
every sample receives biological variation: a gamma draw around its group mean with
dispersion \eqn{\phi_{ti} = T(\mu_{ti}) \, \delta_{u(t)} \, k_i \, e^{m_{g(i)}}} (see
\code{\link[=simParams]{simParams()}}). Every column is rescaled to \eqn{10^6}.
}
\details{
The log2 effects of the expression cases (\code{"DTE"}, \code{"DTEDTU"}) are centred on
the midpoint of their range across the groups: a transcript changed by \eqn{\beta} in one
group gets \eqn{+\beta/2} there and \eqn{-\beta/2} in every other group (the idea of
\code{\link{simAbundance}(effects = "centred")}, which centres on the mean). The
group totals (\code{size}) then stay close to each other, so the rescaling to TPM hardly
shifts the null transcripts. The usage cases (\code{"DTU"}, \code{"DTUswap"}) are not
centred: they act on the gene's reference-group abundances, so the gene total equals
that of the reference. The effects against the reference (\code{lfcVsFirst}) are those
of the design.

\code{\link[=simBulk]{simBulk()}} adds only technical variation, so the
biological variation between replicates is in \code{tpm}. The TPM is a
per-molecule abundance: \code{simBulk()} gives each transcript reads in
proportion to its TPM times its effective length. For a dispersion trend the
expected count of transcript \eqn{t} in sample \eqn{i} is
\eqn{\mu_{ti} = N_i M_{ti} \ell_t / \sum_s M_{si} \ell_s}, with \eqn{N_i} the
\code{library.size}, \eqn{M} the group mean TPM and \eqn{\ell} the effective length.
}
\examples{
set.seed(1)
b <- data.frame(TranscriptID = paste0("t", 1:300), GeneID = paste0("g", rep(1:100, each = 3)),
                Baseline = rexp(300))
tp <- simTPM(b, group = rep(c("A", "B"), each = 3),
             de = list(DTE = list(prop = 0.05, lfc = 1), DTU = list(prop = 0.05, lfc = 2)),
             library.size = 1e6)
tp

# full control: draw a design, edit it, and use it
d <- makeDesign(b, group = rep(c("A", "B"), each = 3))
d$lfc[d$case == "DTE"] <- 2
tp2 <- simTPM(b, group = rep(c("A", "B"), each = 3), de = d, library.size = 1e6)

# with the baseline of salmon quantifications
\dontrun{
b <- makeBaseline("salmon", dist = "EB")
tp <- simTPM(b, group = rep(c("A", "B"), each = 3),
             de = list(DTE = list(prop = 0.05, lfc = 1),
                       DTU = list(prop = 0.05, lfc = 2, dist = "uniform"),
                       DTEDTU = list(prop = 0.02, lfc = 1)),
             params = simParams(unit = "gene"), library.size = 3e7)
tp

# full control: draw a design, edit it, and use it
d <- makeDesign(b, group = rep(c("A", "B"), each = 3))
d$lfc[d$case == "DTE"] <- 2
tp2 <- simTPM(b, group = rep(c("A", "B"), each = 3), de = d)
}
}
\seealso{
\code{\link[=makeBaseline]{makeBaseline()}}, \code{\link[=simParams]{simParams()}},
\code{\link[=simFASTQ]{simFASTQ()}}, \code{\link[=makeDesign]{makeDesign()}},
\code{\link[=registerCase]{registerCase()}}
}
