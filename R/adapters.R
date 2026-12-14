# Adapter read-through: the bases a read sequences after the end of an insert shorter than the read.

# Built-in read-through templates, before and after the index. Nextera: the consensus of short-insert
# reads of five NovaSeq X libraries (R1: adapter, i7 adapter, i7, ATCT; R2: adapter, i5 adapter, i5,
# P5 adapter, AAAAA); TruSeq: the consensus of GSE172421 reads (single index) and Illumina's adapter
# sequences. After the template, two-colour instruments read G (no signal).
.adapterTemplates <- list(
  nextera=list(r1=c("CTGTCTCTTATACACATCTCCGAGCCCACGAGAC", "ATCT"),
               r2=c("CTGTCTCTTATACACATCTGACGCTGCCGACGA", "GTGTAGATCTCGGTGGTCGCCGTATCATTAAAAA"),
               r2.single="CTGTCTCTTATACACATCTGACGCTGCCGACGAGTGTAGATCTCGGTGGTCGCCGTATCATTAAAAA",
               i7="GAACTGAGCG", i5="CGCTCCACGA"),
  truseq=list(r1=c("AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC", "ATCTCGTATGCCGTCTTCTGCTTG"),
              r2=c("AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT", "GTGTAGATCTCGGTGGTCGCCGTATCATT"),
              r2.single="AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT",
              i7="GTCCGCAC", i5=""))

.readThrough <- function(adapter, index=NULL)
# The read-through of R1 and R2: a built-in adapter ("nextera" or "truseq") or a list of two
# templates r1 and r2 with {i7} and {i5} placeholders, with the indexes of illumina.header$index
# when it is given as sequences ("<i7>" or "<i7>+<i5>"), otherwise example indexes.
{
  i7 <- NULL
  i5 <- NULL
  if(is.character(index) && length(index) == 1L) index <- toupper(index)
  if(is.character(index) && length(index) == 1L && grepl("^[ACGTN]+(\\+[ACGTN]+)?$", index)){
    parts <- strsplit(index, "+", fixed=TRUE)[[1]]
    i7 <- parts[1]
    i5 <- if(length(parts) > 1L) parts[2] else ""
  }
  if(is.character(adapter) && length(adapter) == 1L){
    if(!adapter %in% names(.adapterTemplates)) stop("adapter must be \"nextera\", \"truseq\" or a list of two read-through templates r1 and r2.")
    a <- .adapterTemplates[[adapter]]
    if(is.null(i7)){
      i7 <- a$i7
      i5 <- a$i5
    }
    r1 <- paste0(a$r1[1], i7, a$r1[2])
    r2 <- if(nzchar(i5)) paste0(a$r2[1], i5, a$r2[2]) else a$r2.single
  } else if(is.list(adapter) && all(c("r1", "r2") %in% names(adapter)) && is.character(adapter$r1) && is.character(adapter$r2) && length(adapter$r1) == 1L && length(adapter$r2) == 1L){
    if(is.null(i7)){
      i7 <- ""
      i5 <- ""
    }
    fill <- function(tmpl) gsub("{i5}", i5, gsub("{i7}", i7, tmpl, fixed=TRUE), fixed=TRUE)
    r1 <- fill(adapter$r1)
    r2 <- fill(adapter$r2)
  } else stop("adapter must be \"nextera\", \"truseq\" or a list of two read-through templates r1 and r2.")
  r <- toupper(c(r1, r2))
  if(any(!grepl("^[ACGTN]*$", r))) stop("adapter templates may contain only A, C, G, T, N and the placeholders {i7} and {i5}.")
  r
}
