\name{simATAC}
\alias{simATAC}
\title{Generate Simulated Paired-End Bulk ATAC-Seq Reads}
\description{
\code{simATAC} generates the paired-end reads of one bulk ATAC-seq sample, in two gzipped FASTQ files (R1 and R2), from the regions of an \code{\link{atacSampler}} and their accessibilities in the sample. Library molecules, PCR, duplicates, quality profiles, sequencing errors, read-through, read names and output are those of \code{\link{simBulk}}.
}
\usage{
simATAC(sampler, accessibility, output.prefix, library.size = 1e5, frip = 0.3,
        mito.fraction = 0, gc.bias = NULL, intensity.trend = NULL,
        quality.profile = "novaseqx-150-nextera", simulate.sequencing.error = TRUE,
        duplication.rate = NULL, pcr.cycles = 12L, pcr.efficiency = 0.8,
        pcr.efficiency.sd = 0, pcr.error.rate = 0, optical.duplication.rate = 0,
        adapter.dimer.rate = 0, read.names = c("simple", "illumina"),
        illumina.header = list(), truth.in.read.names = FALSE,
        read.order = c("chunk", "global"), molecule.table = FALSE,
        compress.level = 1L, nthreads = 1L)
}
\arguments{
  \item{sampler}{the result of \code{\link{atacSampler}}.}
  \item{accessibility}{numeric vector, one value \eqn{a_{ij} \ge 0} per region of \code{sampler}: the accessibility of the regions in this sample, including its biological variation; \code{simATAC} adds only technical variation. Missing values are set to zero.}
  \item{output.prefix}{directory and start of the names of the output files, as in \code{\link{simBulk}}.}
  \item{library.size}{number of read pairs, at most 999,999,999.}
  \item{frip}{expected fraction of the nuclear insertions that fall in the windows of the regions (FRiP); it sets the share of region fragments among the nuclear fragments. It must lie between the FRiP of background alone and of regions alone (see Details); GM12878 libraries had 0.35 to 0.51.}
  \item{mito.fraction}{fraction of fragments from chrM (0 by default; GM12878 libraries had 0.10 to 0.14). Must be 0 if the genome has no chrM (or MT) record.}
  \item{gc.bias}{\code{NULL} (the default, no GC effect), \code{"gm12878"}, or 21 positive weights for fragments with GC content 0, 0.05, ..., 1, interpolated linearly; only their ratios matter. The preset was measured on GM12878 background fragments relative to the Tn5 preference, so it is meant to be used with \code{tn5.bias = "gm12878"} in \code{\link{atacSampler}}.}
  \item{intensity.trend}{\code{NULL} (the default), or a slope \eqn{s}: the regions are weighted by \eqn{2^{s (A_i - \bar A)}}, with \eqn{A_i} the log-intensity of the \code{baseline} of \code{\link{atacSampler}}. Per-sample slopes in published data sets had standard deviations of 0.008 (technical replicates) to 0.16.}
  \item{quality.profile}{a bulk quality profile with the Nextera adapter; \code{"novaseqx-150-nextera"} by default.}
  \item{simulate.sequencing.error, duplication.rate, pcr.cycles, pcr.efficiency, pcr.efficiency.sd, pcr.error.rate, optical.duplication.rate, adapter.dimer.rate, read.names, illumina.header, read.order, molecule.table, compress.level, nthreads}{as in \code{\link{simBulk}}. ATAC-seq libraries are unstranded and have no UMIs.}
  \item{truth.in.read.names}{logical; if \code{TRUE}, the chromosome, positions, fragment length, source (the region id, \code{background} or \code{chrM}) and class (1 nucleosome-free, 2 mono-, 3 di-nucleosomal, 4 longer) of each read are written into its name: \code{@R<number>:<chr>:<p1>:<p2>:<length>:<source>:<class>}, or \code{src=} and \code{cls=} fields in Illumina names.}
}
\details{
Each fragment comes from chrM with probability \code{mito.fraction}; otherwise from a region with probability \eqn{\pi^{sig}}, else from the background. A region is chosen with probability proportional to \eqn{a_{ij} 2^{s(A_i - \bar A)} \bar\alpha_{ij}}; its fragment has a class, a length of that class and a midpoint offset from the presets of the sampler. Acceptance (below) favours some classes, for example GC-rich nucleosome-free fragments at the summit, so the classes are proposed with shares that undo this: the accepted region fragments have the class shares of the preset for every GC curve and accessibility, up to the Monte Carlo error of the tables of \code{\link{atacSampler}} (see \code{n.proposals}). Background and chrM fragments have a background length and a uniform position. A fragment is then kept with probability proportional to its Tn5 weight at both ends (with \code{tn5.bias}) and its GC weight (with \code{gc.bias}), and otherwise redrawn within the same source, so the sources keep their shares.

\eqn{\bar\alpha_{ij}} (\code{Alpha}) is the mean acceptance of region \eqn{i} in this sample, and \eqn{P_1}, \eqn{P_2} are the probabilities that an accepted fragment of the region places one or two insertions in its window. With \eqn{\bar k} the mean of \eqn{P_1 + 2P_2} over the regions and \eqn{\rho} the share of background insertions in windows (estimated by \code{\link{atacSampler}} from background fragments drawn as here, so with the Tn5 and GC acceptance of this sample), the expected FRiP is \eqn{\pi^{sig} \bar k/2 + (1 - \pi^{sig})\rho}, which gives \eqn{\pi^{sig}} from \code{frip}. A fragment can also reach the window of a neighbouring region, so the FRiP of the library is slightly larger when regions are close.

The insertion counts of region \eqn{i} are then compound Poisson with counting unit \eqn{c = (P_1 + 4P_2)/(P_1 + 2P_2)} for a given accessibility, before duplicates, when the number of read pairs is Poisson. At the fixed \code{library.size}, with \eqn{q} the probability that a read pair comes from region \eqn{i} and \eqn{m = P_1 + 2P_2}, the variance-to-mean ratio is \eqn{c - qm}, close to \eqn{c} for a region with a small share of the library; insertions from the background and from neighbouring regions come on top.
}
\value{
A data frame with one row per region: \code{RegionID}, \code{NFragments} (read pairs from the region, duplicates and optical copies included), \code{Accessibility}, \code{Alpha}, \code{P1}, \code{P2} and \code{c}, and \code{NOptical}, \code{NMolecules} and \code{NObserved} as in \code{\link{simBulk}} when optical duplicates or library molecules are simulated. Attributes: \code{background} and \code{chrM} (read pairs from these sources), \code{adapter.dimers}, \code{pi.sig} and, with molecules, \code{library.complexity}. The molecule table has two more columns, \code{source} and \code{class}.
}
\author{Lizhong Chen}
\seealso{\code{\link{atacSampler}}, \code{\link{simBulk}}}
\examples{
set.seed(1)
rs <- function(n) paste(sample(c("A", "C", "G", "T"), n, replace = TRUE), collapse = "")
fa <- file.path(tempdir(), "genome.fa")
writeLines(c(">chr1", rs(60000), ">chr2", rs(60000), ">chrM", rs(16569)), fa)
regions <- data.frame(chr = rep(c("chr1", "chr2"), each = 5),
                      summit = rep(seq(5000, 45000, 10000), 2))
sp <- atacSampler(fa, regions, tn5.bias = "gm12878")
res <- simATAC(sp, accessibility = rgamma(10, 2), output.prefix = file.path(tempdir(), "atac"),
               library.size = 5000, frip = 0.4, mito.fraction = 0.1, gc.bias = "gm12878",
               truth.in.read.names = TRUE)
head(res)
attr(res, "pi.sig")
readLines(file.path(tempdir(), "atac_R1.fastq.gz"), n = 4)
}
