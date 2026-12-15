\name{estimateQualityProfile}
\alias{estimateQualityProfile}
\alias{getQualityProfile}
\alias{print.qualityProfile}
\title{Quality Profiles: Built-in or Estimated from Paired FASTQ Files}
\description{
\code{estimateQualityProfile} estimates a quality profile, as used by \code{\link{simBulk}}, from the quality strings of real paired-end reads.
\code{getQualityProfile} returns a built-in profile as an object.
}
\usage{
estimateQualityProfile(fastq1, fastq2, n = 1e6, name = "custom", adapter = NULL)
getQualityProfile(name = "novaseqx-150")
}
\arguments{
  \item{fastq1, fastq2}{character strings giving the R1 and R2 FASTQ files (gzipped or not), with the read pairs in the same order.}
  \item{n}{number of read pairs used, a whole number of at least 100, drawn uniformly from the whole files by reservoir sampling with R's random number generator (see \code{\link{set.seed}}).}
  \item{name}{name of the profile; for \code{getQualityProfile}, one of the bulk profiles \code{"novaseqx-150"}, \code{"novaseqx-150-nextera"}, \code{"novaseqx-100"}, \code{"novaseq6000-100"}, \code{"nextseq2000-66"} and \code{"nextseq500-81"}, or the droplet profiles \code{"novaseq-10x"}, \code{"novaseq-10x-v2"}, \code{"novaseq-10x-nuclei"} and \code{"nextseq-dropseq"} (see \code{\link{simCells}}).}
  \item{adapter}{the adapter of the library: \code{"nextera"}, \code{"truseq"} or a list of two read-through templates (see \code{\link{simBulk}}). If \code{NULL}, it is detected from the sampled R1 reads: the adapter whose first 12 bases occur in more reads; \code{"nextera"}, with a message, if neither occurs, as in adapter-trimmed reads.}
}
\details{
Each read is put in a class by quantiles of its mean quality (1, 2.5, 5, 10, 20, 35, 50 and 75 percent), separately for R1 and R2, so that each class holds reads of similar quality; the joint table of the R1 and R2 classes keeps the dependence between mates.
Within each class, the quality values along R1 and along R2 are counted as first-order Markov chains: the distribution at the first cycle and the transitions from each cycle to the next, with a pseudo-count of 0.5.
The quality values become the states of the chains, in increasing order of quality; binned qualities, as on recent Illumina instruments, give few states.
The profile has nominal error rates \eqn{10^{-Q/10}} and uniform substitutions; the built-in profiles of \code{simBulk} were calibrated against the genome instead.
The read length of the profile is the longest read in the sample; \code{simBulk} writes reads of this length.
A profile fixes the read length and the adapter of the simulated reads; its \code{adapter} element can be changed, for example to simulate a TruSeq library with the NovaSeq X profile.
A profile changed by hand is checked when it is used: its class probabilities, initial distributions, transitions and substitutions must be non-negative and sum to 1, its error rates must be from 0 to 1, and its quality values whole numbers from 0 to 93.
Empty lines at the end of a FASTQ file are ignored.
}
\value{
An object of class \code{qualityProfile}, a list with the symbols and quality values of the states, the read length, the class probabilities, the initial distributions and transition matrices of R1 and R2 for each class, the error rates per cycle and state, the substitution matrices and the adapter.
}
\seealso{\code{\link{simBulk}}}
\examples{
d <- tempfile()
dir.create(d)
set.seed(1)
pr <- c(0.01, 0.04, 0.1, 0.85)
q <- vapply(1:200, function(i)
  paste(sample(c("#", "-", "9", "I"), 50, TRUE, prob = pr), collapse = ""), "")
fq <- file.path(d, c("x_R1.fastq", "x_R2.fastq"))
for (f in fq) writeLines(paste0("@r", 1:200, "\n", strrep("A", 50), "\n+\n", q), f)
prof <- estimateQualityProfile(fq[1], fq[2], n = 100, adapter = "truseq")
prof
p <- getQualityProfile("novaseqx-150")
p$adapter <- "truseq"
p
}
