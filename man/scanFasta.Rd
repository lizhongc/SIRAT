\name{scanFasta}
\alias{scanFasta}
\title{Summarise the Sequences in a FASTA File}
\description{
\code{scanFasta} returns the names and lengths of the sequences in a FASTA or gzipped FASTA file, and flags sequences that repeat an earlier one.
}
\usage{
scanFasta(transcript.file, simplify.transcript.names = FALSE)
}
\arguments{
  \item{transcript.file}{character string giving the name of a FASTA or gzipped FASTA file.}
  \item{simplify.transcript.names}{logical; if \code{TRUE}, names are cut at the first space, tab or \code{|}. Trailing spaces and tabs are always removed from names, and a header starting with \code{#} is an ordinary record.}
}
\details{
Sequences are read as by \code{\link{simBulk}} (upper case, \code{U} as \code{T}, other letters than A, C, G, T, N as \code{N}, characters that are not letters dropped) before they are compared, so sequences that differ only in case are duplicates.
Carriage returns, blank lines and a missing final newline are accepted, and lines may have any length.
\code{\link{simBulk}} uses the same reader.
A message reports the number of repeated sequences; \code{suppressMessages} silences it.
}
\value{
A data frame with one row per sequence and columns
\tabular{lll}{
  \code{TranscriptID} \tab character \tab sequence name\cr
  \code{Length} \tab integer \tab sequence length\cr
  \code{Occurrence} \tab integer \tab number of sequences in the file identical to this one, including itself\cr
  \code{Duplicated} \tab logical \tab is the sequence a repeat of an earlier one?
}
Selecting rows with \code{Duplicated == FALSE} keeps one copy of every distinct sequence.
}
\author{Lizhong Chen}
\seealso{\code{\link{simBulk}}}
\examples{
fa <- system.file("extdata", "toy-transcripts.fa", package = "SIRAT")
scanFasta(fa)
}
