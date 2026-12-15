% Hand-maintained documentation (SIRAT does not use roxygen2).
\name{makeBaseline}
\alias{makeBaseline}
\title{Per-transcript baseline from salmon quant.sf files}
\usage{
makeBaseline(
  dir = NULL,
  dist = c("EB", "observed", "GT", "LN2", "Zipf"),
  set = c("all", "protein_coding", "canonical", "MANE"),
  assembly = c("hg38", "mm39"),
  release = NULL,
  fasta = NULL,
  tx2gene = NULL,
  ignore.after.bar = TRUE,
  cache = tools::R_user_dir("SIRAT", "cache")
)
}
\arguments{
\item{dir}{One or more directories, each searched recursively for \code{quant.sf}
files (one per library, salmon's output layout), or paths of \code{quant.sf} files,
so that the libraries of one condition can be picked. All files must share the same
transcripts. \code{NULL} (the default) uses the built-in quantification of
\code{assembly} and \code{release} (see Details).}

\item{dist}{How the gene abundance is estimated (stage 1): \code{"EB"} (empirical
Bayes, the default), \code{"observed"} (the salmon counts as they are), \code{"GT"}
(Simple Good-Turing), \code{"LN2"} (mixture of two log-normals) or \code{"Zipf"}
(power law). See Details.}

\item{set}{Transcripts kept: \code{"all"} (all annotated transcripts, i.e. all
salmon transcripts), \code{"protein_coding"} (transcript biotype),
\code{"canonical"} (GENCODE tag \code{Ensembl_canonical}) or \code{"MANE"}
(\code{MANE_Select}; human only).}

\item{assembly, release}{GENCODE assembly key (\code{"hg38"}, the default, or
\code{"mm39"}) and release (e.g. \code{"50"}, \code{"M39"}). With \code{dir = NULL}
they pick the built-in quantification; \code{release = NULL} then means the newest
built-in release of the assembly (see Details). They also give the annotation GTF,
needed for \code{set = "canonical"} or
\code{"MANE"} and used as a fallback for genes and biotypes. Downloaded and cached
on first use (into \code{cache}). They must match
the annotation of the salmon index: transcripts are matched by ID including the
version. Salmon transcripts missing from the GTF (another release, spike-ins) give a
warning; such a transcript is its own gene, is not protein-coding, not canonical and
not MANE, and genes that lose their canonical (or MANE) transcript this way are
reported. If no salmon transcript is in the GTF, it is an error. Tags can also differ
between releases for the same transcript ID, which cannot be detected.}

\item{fasta}{Transcriptome FASTA, a fallback for genes and biotypes when the salmon
\code{Name} lacks them.}

\item{tx2gene}{Data frame (transcript, gene), a fallback for genes.}

\item{ignore.after.bar}{If \code{TRUE} (default), keep only the transcript ID
before the first \code{"|"} in the \code{Name} column.}

\item{cache}{Directory of the cached GTF and built-in quantifications.}
}
\value{
At least 2 genes with reads are needed; otherwise the function stops.
A data frame with one row per kept transcript and columns \code{TranscriptID},
\code{GeneID}, \code{Baseline} (relative abundance on the TPM scale, summing to
one) and \code{EffectiveLength} (mean over libraries), to pass to
\code{\link[=simTPM]{simTPM()}}.
}
\description{
Two stages. Stage 1 gives each gene a share of reads \eqn{p_g} by \code{dist},
from the gene counts (salmon \code{NumReads} summed by gene and rounded). Stage 2
shares each gene among its kept transcripts in proportion to their reads (libraries
pooled; equally if they have none) and converts to a per-molecule abundance,
\eqn{\tau_t \propto p_g \varphi_t / \ell_t} with \eqn{\ell_t} the effective length,
because \code{\link[=simBulk]{simBulk()}} multiplies the baseline by the
effective length. A transcript with effective length 0 (shorter than any fragment)
gets baseline 0.

The FASTA and the GENCODE GTF are read only when the salmon \code{Name} lacks the
genes or biotypes needed (and the GTF always for \code{set = "canonical"} or
\code{"MANE"}).
}
\details{
The distributions are fitted to the expressed genes (at least one read in any
library); genes never seen get a baseline of zero. With several libraries:
\itemize{
\item \code{"observed"}, \code{"GT"}, \code{"EB"} keep each gene's identity; the
gene shares of the libraries are averaged.
\item \code{"EB"} fits a mixture of two log-normals to the counts of each library as a
Poisson compound (the expected count is log-normal mixture distributed and the
count is Poisson around it) and draws each gene's expected count from its posterior
given its count: well-expressed genes keep their observed abundance, genes with a few
reads are drawn from the model.
\item \code{"LN2"} and \code{"Zipf"} fit the model to each library, average the fits on
the log-proportion scale and draw one value per gene, assigned to the genes at
random. A Zipf law fitted to all expressed genes is much too heavy at the top; it is
kept for comparison.
}
A gene keeps its stage-1 share whatever \code{set} is; only the split among its
transcripts changes.
}
\section{Built-in quantification}{
With \code{dir = NULL} the baseline comes from a built-in salmon quantification,
chosen by \code{assembly} and \code{release}:
\itemize{
\item \code{"hg38"}, releases \code{"48"}, \code{"49"} and \code{"50"} (the default):
the H1975 lung adenocarcinoma cell line of GEO series GSE172421 (libraries
SRR14286057, SRR14286058 and SRR14286059; paired-end, reverse stranded, about 30
million fragments each), salmon 2.3.1. The quality profile
\code{"nextseq500-81"} was estimated from libraries of the same series.
\item \code{"mm39"}, releases \code{"M38"} and \code{"M39"} (the default): the basal
mammary epithelial cells of GEO series GSE227748 (libraries SRR23919851, SRR23919852
and SRR23919853; paired-end, unstranded, about 65 million fragments each), salmon
2.3.4.
}
The quantifications are not installed with the package: the one chosen is downloaded
on first use from the folder \code{data-raw/baselines} of
\url{https://github.com/lizhongc/SIRAT}
(1.5 to 2.6 MB each) into \code{cache}, its md5 checksum is checked, and later calls
read it from there.
Each is the same libraries quantified against the GENCODE transcriptome of that
release, and holds the transcripts with at least one read in any library (e.g.
181,852 of 517,038 for human release 49), with their reads in each library and their
mean effective length. A simulation from it needs the transcript FASTA of the same
release (e.g. \code{gencode.v50.transcripts.fa.gz}) for
\code{\link[=simFASTQ]{simFASTQ()}}; for \code{set = "canonical"} or \code{"MANE"} the GTF
of the same release is used.
}
\examples{
\dontrun{
b <- makeBaseline()                                   # built-in, GSE172421 H1975, GENCODE 50
b <- makeBaseline(release = "49", set = "MANE")       # GENCODE 49, with its GTF
b <- makeBaseline(assembly = "mm39")                  # GSE227748 Basal, GENCODE M39
b <- makeBaseline("salmon", dist = "EB", set = "protein_coding")
b <- makeBaseline(c("salmon/ctrl1", "salmon/ctrl2"))  # the libraries of one condition
}
}
\seealso{
\code{\link[=simTPM]{simTPM()}}
}
