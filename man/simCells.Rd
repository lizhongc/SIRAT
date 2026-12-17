\name{simCells}
\alias{simCells}
\title{Simulate a Droplet Single-Cell RNA-seq Library}
\description{
\code{simCells} simulates the reads of a droplet 3' single-cell library (10x Chromium 3' v3 or v2, or Drop-seq) from a matrix of captured molecules per cell and transcript: a barcode and UMI read (R1), a 3'-anchored cDNA read (R2) and, for 10x, a sample index read (I1), written as gzipped FASTQ files per lane in the 10x naming convention.
}
\usage{
simCells(transcript.file, molecules, output.prefix, library.size = 1e6,
         quality.profile = "novaseq-10x", simulate.sequencing.error = TRUE,
         pcr.cycles = 12L, pcr.efficiency = 0.8, pcr.efficiency.sd = 0.15,
         pcr.error.rate = 0, optical.duplication.rate = 0, illumina.header = list(),
         truth.in.read.names = FALSE, simplify.transcript.names = FALSE,
         read.order = c("chunk", "global"), molecule.table = FALSE,
         compress.level = 1L, nthreads = 1L)
}
\arguments{
  \item{transcript.file}{FASTA or gzipped FASTA file of transcript sequences, as for \code{\link{simBulk}}; each transcript ends at its poly(A) site.}
  \item{molecules}{matrix (dense, or sparse of any class of the Matrix package) of captured molecules: one row per cell, with the cell barcode as row name (16 bases for 10x, 12 for Drop-seq, as the profile's protocol requires), and one column per transcript, with the transcript name as column name. These are the biological truth; cell types and their expression are prepared upstream, and \code{\link{loadDroplets}} adds what the droplet run adds to a pool of cells: multiplets, empty droplets and ambient molecules, with a truth table.}
  \item{output.prefix}{directory and sample name of the output files: \code{<output.prefix>_S1_L00<lane>_R1_001.fastq.gz}, \code{_R2_}, and \code{_I1_} for 10x, one set per lane, plus \code{<output.prefix>_molecules.tsv.gz} when \code{molecule.table = TRUE}. Existing files are overwritten. The files are written as \code{<name>.<pid>.part} (\code{<pid>}: the process id) and renamed one by one when the run is complete, so a run that fails or is interrupted leaves earlier files of the same names unchanged; only a failure of the renaming itself (for example a file locked by another program) can leave some files replaced and others not. Do not run two simulations with the same output names at the same time.}
  \item{library.size}{number of reads. Sequencing saturation follows from the reads per molecule.}
  \item{quality.profile}{name of a built-in droplet profile. The profile is the library: it fixes the protocol (the layout of read 1 and the index read), the lengths of both reads, the quality strings and sequencing errors (R1 and I1 use its first-mate chain, R2 its second), the rate of TSO reads and the distribution of the read-2 start from the transcript's 3' end, all measured on one public run. There are no other library parameters, and estimated or modified profiles are not accepted.
    \tabular{llll}{
      \code{"novaseq-10x"} (default) \tab 10x 3' v3: 16-base barcode, 12-base UMI, I1 \tab R1 28, R2 91 \tab NovaSeq 6000, 10x PBMC 1k v3; TSO 3.6\% (7.7\% of them at the 5' end), start median 234 \cr
      \code{"novaseq-10x-v2"} \tab 10x 3' v2: 16-base barcode, 10-base UMI, I1 \tab R1 28, R2 91 \tab the 10x PBMC 1k v2 library of the same run; TSO 2.7\% (12.5\% at the 5' end), start median 214 \cr
      \code{"novaseq-10x-nuclei"} \tab 10x 3' v3 layout (v3.1 chemistry), I1 \tab R1 28, R2 90 \tab NovaSeq 6000, 10x 1k mouse kidney nuclei; TSO 6.3\% (7.5\% at the 5' end), start median 271 \cr
      \code{"nextseq-dropseq"} \tab Drop-seq: 12-base barcode, 8-base UMI, no index read \tab R1 20, R2 50 \tab NextSeq 500, Macosko et al. (2015); no TSO reads, nominal error rates
    }
    Read 1 is the barcode, the UMI and poly-T up to the profile's read-1 length (two bases for v2 on a 28-cycle read). The start medians are for transcripts of 500--1000 bases. Read 1 cannot be aligned to the genome, so the error rates of a droplet run cannot be measured on it: the three 10x profiles take the calibrated error rates and substitutions of the bulk profile \code{"novaseq6000-100"} (see \code{\link{simBulk}}), from the same instrument with the same quality values.}
  \item{simulate.sequencing.error}{logical; if \code{FALSE}, every quality is \code{H} and there are no errors.}
  \item{pcr.cycles, pcr.efficiency, pcr.efficiency.sd}{PCR amplification of each molecule, as in \code{\link{simBulk}}. The efficiency varies between molecules with a standard deviation of 0.15 by default, the value at which the reads per molecule of the single-stage model match Cell Ranger's molecule files of a PBMC run and a nuclei run (the share of molecules with a single read in particular); the real workflow amplifies twice, before and after fragmentation, and the wider spread of one stage stands in for the two.}
  \item{pcr.error.rate}{probability that a base is substituted when a copy is made in PCR, as in \code{\link{simBulk}}: errors are inherited by later copies, in the UMI and in the cDNA, so that reads of one molecule can carry different UMIs and different cDNA bases. Substitutions are drawn over the UMI and the part of the cDNA that reads can show (the 3' bases from which read 2 can start, as far as the read-2 start distribution of the profile reaches, and, with TSO reads, the 5' bases that read 2 shows), which is exact for the output and keeps the work per molecule bounded; rates above about 0.001 make many copies distinct and need memory in proportion.}
  \item{optical.duplication.rate}{expected fraction of reads that are optical duplicates (0 to 0.5), as in \code{\link{simBulk}}: each read after the first of a chunk is, with this probability, a copy of the read just before it, the same molecule, PCR sequence type, start and TSO flag with new qualities and errors, written right after its source so that its Illumina name is the neighbouring well of the same tile.}
  \item{illumina.header}{list with \code{instrument}, \code{run}, \code{flowcell}, \code{index} (the sample index: the 8 bases of the I1 read, \code{"ACGTACGT"} if not given; anything else is an error) and \code{lanes}, as in \code{\link{simBulk}}. Read names are always Illumina names.}
  \item{truth.in.read.names}{logical; if \code{TRUE}, the comment of every read name carries \code{cb=<barcode>;umi=<UMI>;tx=<transcript>;s=<distance>;m=<molecule>}, with \code{;tso=1} after the distance for a TSO read and \code{;opt=1} at the end for an optical copy.}
  \item{simplify.transcript.names}{logical; cut transcript names at the first space, tab or \code{|} before matching the column names.}
  \item{read.order}{\code{"chunk"} (default) shuffles the reads within chunks of molecules, which keeps the reads of a molecule close together in the files; \code{"global"} shuffles all reads through temporary files in \code{tempdir()}, so that any part of the files (the first lane, the head of a file) is a random subsample of the library, as in \code{\link{simBulk}}. Both give the same reads.}
  \item{molecule.table}{logical; write one row per molecule: molecule, cell, transcript, UMI, efficiency, copies and reads (and, with optical copies, their number).}
  \item{compress.level, nthreads}{as in \code{\link{simBulk}}.}
}
\details{
Every molecule of \code{molecules} is captured at the 3' end of its transcript and amplified by PCR; the reads are drawn from the pool of copies, so reads of one molecule are duplicates, as sequencing saturation and UMI counting assume.
The cDNA is amplified before it is fragmented, so each read has its own position: R2 starts \code{s} bases before the transcript's end, with \code{s} drawn from the profile's \code{start.dist} truncated at the transcript length, reads the sense strand towards the poly(A) tail and continues in A past the end; with the profile's \code{tso.rate}, a read is instead a TSO read: the template-switch oligo and GGG, then the transcript from a start drawn in the same way, since template switching happens mostly where reverse transcription stopped early, on short cDNA; the profile's \code{tso.5prime} of the TSO reads come from full-length cDNA and start at the 5' end of the transcript (\code{s} equal to its length). Both shares were measured on the run of the profile, from the reads that begin with the oligo.
R1 is the barcode followed by the UMI, then poly-T to the profile's first read length (none for v3 and Drop-seq, two bases for v2 on this run); barcode and UMI are sequenced with the quality and error model of the profile, which gives the barcode and UMI errors that correction and deduplication tools handle; with \code{pcr.error.rate > 0} the UMI also carries the substitutions of its PCR lineage, which sequencing does not see as low-quality bases.
Reads are written in random order within chunks of molecules (or in global random order) and spread over the lanes in order, in parts that differ by at most one read; the output does not depend on \code{nthreads}.
Not simulated: reads from outside the transcripts given, antisense reads, 5' assays. Multiplets, empty droplets and ambient molecules come from \code{\link{loadDroplets}}. Intronic reads of nuclei or unspliced RNA come from internal priming at A-rich stretches of the pre-mRNA, which the simulator reproduces when each priming site is given as a transcript ending at the site (the gene sequence upstream of an A-rich window) with its molecules.
}
\value{
A list with \code{cells} (barcode, molecules, molecules observed in at least one read, reads, and with \code{optical.duplication.rate > 0} the reads that are optical copies), \code{transcripts} (the same per transcript), \code{protocol} (the protocol of the profile), \code{library.size} and \code{duplication}, the fraction of reads that are not the first read of their molecule.
}
\author{Lizhong Chen}
\seealso{\code{\link{simBulk}}, \code{\link{loadDroplets}}, \code{\link{moleculesFromCounts}}, \code{\link{estimateQualityProfile}}}
\examples{
fa <- system.file("extdata", "toy-transcripts.fa", package = "SIRAT")
tx <- scanFasta(fa)$TranscriptID
set.seed(1)
bcs <- vapply(1:20, function(i) paste(sample(c("A", "C", "G", "T"), 16, TRUE), collapse = ""), "")
m <- matrix(rpois(20 * length(tx), 5), 20, length(tx), dimnames = list(bcs, tx))
out <- file.path(tempdir(), "cells")
res <- simCells(fa, m, out, library.size = 5000, truth.in.read.names = TRUE)
head(res$cells)
list.files(tempdir(), pattern = "^cells_")
}
