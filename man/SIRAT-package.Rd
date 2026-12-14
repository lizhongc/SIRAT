\name{SIRAT-package}
\alias{SIRAT-package}
\alias{SIRAT}
\docType{package}
\title{Simulation of Sequencing Data as Counts and FASTQ Files}
\description{
SIRAT simulates sequencing data from a known truth, either as count matrices or as gzipped FASTQ files.
A simulation has three layers: the expected abundance of every gene or transcript with its known effects, the biological variation between samples, and the output, either counts (sampling and PCR as a count model) or reads (fragments, PCR, sequencing errors and read layouts simulated read by read).
The read engine samples fragments in C with the xoshiro256** generator and generates and compresses the reads in parallel with OpenMP; its output is reproducible for a given seed and does not depend on the number of threads.
}
\section{Expected abundance and known effects}{
\describe{
  \item{\code{\link{simAbundance}}}{gene abundances of a group design, with differential expression and batch effects, from a built-in or given baseline.}
  \item{\code{\link{makeBaseline}}, \code{\link{makeDesign}}}{transcript baseline from salmon quantifications, and a design of differential transcript expression and usage; \code{\link{registerCase}} and \code{\link{caseNames}} manage the kinds of change.}
}
}
\section{Biological variation}{
\describe{
  \item{\code{\link{simParams}}}{gene-wise dispersions (inverse chi-square, log-normal or Pearson type III), mean-dispersion trend, noisy samples; \code{simParams} also sets PCR for the counts.}
}
}
\section{Counts}{
\describe{
  \item{\code{\link{simCounts}}, \code{\link{simFrac}}, \code{\link{simPairCounts}}}{gene counts, fractional counts and paired counts (two classes of reads per gene).}
}
}
\section{Reads (FASTQ)}{
\describe{
  \item{\code{\link{simTPM}}, \code{\link{simFASTQ}}}{transcripts per million of every sample of a transcript-level design, and their bulk RNA-seq reads with the truth tables.}
  \item{\code{\link{simBulk}}}{one bulk paired-end library from expression levels.}
  \item{\code{\link{simCells}}}{a droplet single-cell library (10x Chromium 3' v3 or v2, Drop-seq) from molecules per cell and transcript; \code{\link{moleculesFromCounts}} makes them from a cells x genes count matrix and \code{\link{loadDroplets}} loads cells into droplets (multiplets, empty droplets, ambient molecules).}
  \item{\code{\link{atacSampler}}, \code{\link{simATAC}}}{the regions of a bulk ATAC-seq design on a genome, and the library of one sample from its accessibilities.}
  \item{\code{\link{scanFasta}}, \code{\link{estimateQualityProfile}}, \code{\link{getQualityProfile}}, \code{\link{backgroundSequences}}}{summary of a FASTA file, quality profiles from real reads and the built-in ones, and the background sequences (pre-mRNA, intergenic, rRNA) of a genome.}
}
}
\author{Lizhong Chen <chen.l@wehi.edu.au>}
\keyword{package}
