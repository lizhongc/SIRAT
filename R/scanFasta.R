scanFasta <- function(transcript.file, simplify.transcript.names=FALSE)
{
	transcript.file <- .checkFile(transcript.file, "transcript.file")
	.checkFlag(simplify.transcript.names, "simplify.transcript.names")
	s <- .Call(C_scanFasta, transcript.file, simplify.transcript.names)

	occ <- as.vector(table(s$first)[as.character(s$first)])
	dup <- s$first != seq_along(s$first)
	if(any(dup)) message(sum(dup), " sequences are repeats of earlier sequences; see the Duplicated column.")
	data.frame(TranscriptID=s$name, Length=s$length, Occurrence=occ, Duplicated=dup, stringsAsFactors=FALSE)
}
