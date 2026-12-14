# Reference: transcriptome FASTA parsing and GTF/GENCODE transcript sets (base R).

# Pull field `i` out of pipe-delimited GENCODE headers (NA if absent).
.headerField <- function(x, i) {
  parts <- strsplit(x, "|", fixed = TRUE)
  vapply(parts, function(p) if (length(p) >= i) p[i] else NA_character_, character(1))
}

# .readFasta: scan a transcriptome FASTA (GENCODE-style pipe-delimited
# headers) and return the scanFasta data frame with TranscriptID (field 1), GeneID
# (field 2) and TranscriptType (field 8).
.readFasta <- function(fasta) {
  contigs <- suppressMessages(scanFasta(fasta))
  header <- contigs$TranscriptID
  contigs$TranscriptID <- .headerField(header, 1)
  contigs$GeneID <- .headerField(header, 2)
  contigs$TranscriptType <- .headerField(header, 8)
  contigs
}

# .parseGTFtable: TranscriptID + TranscriptType + GeneID, and the tags
# Ensembl_canonical and MANE_Select (logical columns canonical, MANE), for every
# transcript row of a GENCODE GTF (no biotype filter). Base R, handles plain or .gz.
# Only the `\ttranscript\t` (column-3) rows are processed -- a fraction of the file --
# so the heavy strsplit over all rows is avoided.
.parseGTFtable <- function(gtf) {
  con <- if (grepl("\\.gz$", gtf)) gzfile(gtf) else file(gtf)
  on.exit(close(con))
  lines <- readLines(con)
  tx.lines <- grep("\ttranscript\t", lines, value = TRUE, fixed = TRUE)
  data.frame(
    TranscriptID   = sub('.*transcript_id "([^"]+)".*',   "\\1", tx.lines),
    TranscriptType = sub('.*transcript_type "([^"]+)".*', "\\1", tx.lines),
    GeneID         = sub('.*gene_id "([^"]+)".*',         "\\1", tx.lines),
    canonical      = grepl('tag "Ensembl_canonical"', tx.lines, fixed = TRUE),
    MANE           = grepl('tag "MANE_Select"', tx.lines, fixed = TRUE),
    stringsAsFactors = FALSE)
}

# Assembly key -> GENCODE species directory. Add a species by extending this map.
.gencode.assembly <- c(mm39 = "Gencode_mouse", hg38 = "Gencode_human")

# .gencodeURL: build the GENCODE annotation GTF URL for an assembly + release
# (release e.g. "M36" for mouse, "47" for human).
.gencodeURL <- function(assembly, release) {
  sprintf(paste0("https://ftp.ebi.ac.uk/pub/databases/gencode/%s/",
                 "release_%s/gencode.v%s.annotation.gtf.gz"),
          .gencode.assembly[[assembly]], release, release)
}

# .requireRelease: a GENCODE release string is mandatory (no default) so the
# (versioned) transcript ids line up with the user's data.
.requireRelease <- function(release) {
  if (is.null(release))
    stop("specify the GENCODE 'release' (e.g. release = \"M39\" for mm39, ",
         "release = \"47\" for hg38)")
}

# .gencodeGTF: local path to the GENCODE annotation GTF for an assembly + release,
# downloading it to `cache` on first use and reusing it afterwards. Shared by
# makeBaseline() (through .gencodeTable) and backgroundSequences().
.gencodeGTF <- function(assembly, release, cache) {
  .requireRelease(release)
  url <- .gencodeURL(assembly, release)
  dir.create(cache, showWarnings = FALSE, recursive = TRUE)
  gtf <- file.path(cache, basename(url))
  if (!file.exists(gtf)) {
    message("Downloading ", url, " ...")
    utils::download.file(url, gtf, mode = "wb")
  }
  gtf
}

# .gencodeTable: parsed transcript table (TranscriptID, TranscriptType, GeneID,
# canonical, MANE) for a GENCODE assembly + release, cached as one .rds alongside the
# GTF so repeat calls skip the parse. Used by makeBaseline(). A cache written before a column was added lacks it, so it is
# re-parsed and overwritten.
.gencodeTable <- function(assembly, release, cache) {
  rds <- file.path(cache, sub("\\.gtf\\.gz$", ".txids.rds",
                              basename(.gencodeURL(assembly, release))))
  if (file.exists(rds)) {
    tbl <- readRDS(rds)
    if (all(c("GeneID", "canonical", "MANE") %in% names(tbl))) return(tbl)
  }
  tbl <- .parseGTFtable(.gencodeGTF(assembly, release, cache))
  saveRDS(tbl, rds)
  tbl
}
