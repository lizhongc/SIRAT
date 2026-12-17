% Hand-maintained documentation (SIRAT does not use roxygen2).
\name{simFASTQ}
\alias{simFASTQ}
\title{Simulate paired-end FASTQ files from a simulated TPM matrix}
\usage{
simFASTQ(
  x,
  transcript.file,
  output.dir,
  quality.profile = "novaseqx-150",
  nthreads = 1,
  ...
)
}
\arguments{
\item{x}{A \code{simTPM} object from \code{\link[=simTPM]{simTPM()}}.}

\item{transcript.file}{Transcriptome FASTA (GENCODE-style headers) that contains every
simulated transcript; the reads are drawn from its sequences.}

\item{output.dir}{Output directory for the FASTQ files and the metadata TSVs (created if
needed). A folder holds a complete run exactly when it has \code{targets.tsv.gz}.}

\item{quality.profile}{Quality profile passed to \code{\link[=simBulk]{simBulk()}}: a
built-in name (\code{"novaseqx-150"}, \code{"novaseqx-150-nextera"}, \code{"novaseqx-100"},
\code{"novaseq6000-100"}, \code{"nextseq2000-66"}, \code{"nextseq500-81"}) or a
profile object from \code{\link[=getQualityProfile]{getQualityProfile()}} or
\code{\link[=estimateQualityProfile]{estimateQualityProfile()}}. The profile fixes
the read length and adapter; fragment lengths follow the \code{simBulk()} defaults.}

\item{nthreads}{Number of threads for \code{simBulk()}. The output does not depend
on it.}

\item{...}{Further arguments passed to \code{\link[=simBulk]{simBulk()}}, e.g.
\code{degradation.rate}, \code{gc.bias}, \code{duplication.rate},
\code{optical.duplication.rate}, \code{strandedness}, \code{umi.length} or
\code{background} (a background file from \code{\link[=backgroundSequences]{backgroundSequences()}}).
\code{simFASTQ()} sets \code{expression.levels}, \code{output.prefix}, \code{library.size}
and \code{simplify.transcript.names} itself; passing any of them is an error.}
}
\value{
Invisibly, the named vector of output file paths (the eight files plus any extra
column files and \code{background}).
}
\description{
Step 3 of the simulation: each column of \code{x$tpm}, placed in FASTA order
(FASTA transcripts that are not simulated get 0), is passed to
\code{\link[=simBulk]{simBulk()}} as the expression levels of one library
with library size \code{x$library.size}, which writes \code{<sample>_R1.fastq.gz} and
\code{<sample>_R2.fastq.gz} to \code{output.dir}. The sample names (\code{<group>_rep<k>})
become file names, so they must not be empty, contain \code{/} or \code{\\}, or be
\code{.} or \code{..}.
}
\details{
Eight gzip TSV files are written to \code{output.dir}: \code{counts} (read pairs per
transcript and library, from \code{simBulk()}), \code{tpm} (the TPM given to
\code{simBulk()}), \code{lfc} (\code{x$lfcVsFirst}), \code{transcript.status}
(\code{x$deVsFirst} as 0 / 1) and
\code{gene.status} (one column per non-reference level; one row per gene for
\code{gene.status}), \code{design} (\code{x$design}), \code{settings} (\code{setting}
and \code{value}: the quality profile, the library sizes and every
argument passed on to \code{simBulk()}, as R code, or as an MD5 checksum for long values such as a
profile object), and
\code{targets} (one row per sample: \code{sample}, \code{R1}, \code{R2}, \code{I1} when
this run puts UMIs in an index read, as file names in \code{output.dir}, so that the folder can be moved, and \code{simBulk()}'s \code{adapter.dimers} and, when
molecules are simulated, \code{library.complexity}).

Every further per-transcript column that \code{simBulk()} returns, such as
\code{EffectiveLength} (with \code{degradation.rate} or \code{gc.bias}), \code{NOptical}
(with \code{optical.duplication.rate}), and \code{NMolecules} and \code{NObserved} (when
molecules are simulated), is written as \code{<column>.tsv.gz} in lower case, laid
out like \code{counts}. With \code{background} (intronic, intergenic and rRNA reads),
\code{background.tsv.gz} holds the background read pairs per record and library
(\code{ID}, \code{source}, \code{Length}, one column per sample); \code{counts} keeps the
transcript reads only. Every call simulates the reads again. The run is written to a hidden
staging folder in \code{output.dir} and moved in only when it is complete, so a run that fails or
is interrupted leaves \code{output.dir} as it was. Moving it in replaces the earlier run: its
\code{targets.tsv.gz} goes first, then SIRAT's own files of that run that the new run does not
write (the FASTQ files listed in its \code{targets}, such as \code{I1} files, and the optional
tables above), and \code{targets.tsv.gz} comes last. Other files in \code{output.dir} are left
alone.
}
\examples{
# six transcripts of three genes, written as a FASTA file
set.seed(1)
fa <- file.path(tempdir(), "toy-tx.fa")
ids <- paste0("t", 1:6)
genes <- paste0("g", rep(1:3, each = 2))
sq <- vapply(1:6, function(i) paste(sample(c("A", "C", "G", "T"), 800, TRUE), collapse = ""), "")
writeLines(paste0(">", ids, "|", genes, "\n", sq), fa)
b <- data.frame(TranscriptID = ids, GeneID = genes, Baseline = rexp(6))
tp <- simTPM(b, group = c("A", "A", "B", "B"), de = list(DTE = list(prop = 0.5)),
             library.size = 2000)
files <- simFASTQ(tp, transcript.file = fa, output.dir = file.path(tempdir(), "sim"))
head(read.delim(files["counts"]))

# with the baseline of salmon quantifications and a GENCODE transcript FASTA
\dontrun{
b <- makeBaseline("salmon", dist = "EB")
tp <- simTPM(b, group = rep(c("A", "B"), each = 3), library.size = 3e7)
set.seed(1)
simFASTQ(tp, transcript.file = "gencode.v48.transcripts.fa.gz", output.dir = "sim", nthreads = 8)
}
}
\seealso{
\code{\link[=simTPM]{simTPM()}}
}
