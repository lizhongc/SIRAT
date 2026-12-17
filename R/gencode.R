.headerField <- function(x, i) {
	parts <- strsplit(x, "|", fixed = TRUE)
	vapply(parts, function(p) if (length(p) >= i) p[i] else NA_character_, character(1))
}

.readFasta <- function(fasta) {
	contigs <- suppressMessages(scanFasta(fasta))
	header <- contigs$TranscriptID
	contigs$TranscriptID <- .headerField(header, 1)
	contigs$GeneID <- .headerField(header, 2)
	contigs$TranscriptType <- .headerField(header, 8)
	contigs
}

.parseGTFtable <- function(gtf) {
	con <- if (grepl("\\.gz$", gtf)) gzfile(gtf) else file(gtf)
	on.exit(close(con))
	lines <- readLines(con)
	tx.lines <- grep("\ttranscript\t", lines, value = TRUE, fixed = TRUE)
	data.frame(TranscriptID   = sub('.*transcript_id "([^"]+)".*',   "\\1", tx.lines), TranscriptType = sub('.*transcript_type "([^"]+)".*', "\\1", tx.lines), GeneID         = sub('.*gene_id "([^"]+)".*',         "\\1", tx.lines), canonical      = grepl('tag "Ensembl_canonical"', tx.lines, fixed = TRUE), MANE           = grepl('tag "MANE_Select"', tx.lines, fixed = TRUE), stringsAsFactors = FALSE)
}

.gencode.assembly <- c(mm39 = "Gencode_mouse", hg38 = "Gencode_human")

.gencodeURL <- function(assembly, release) {
	sprintf(paste0("https://ftp.ebi.ac.uk/pub/databases/gencode/%s/", "release_%s/gencode.v%s.annotation.gtf.gz"), .gencode.assembly[[assembly]], release, release)
}

.requireRelease <- function(release) {
	if (is.null(release))
		stop("specify the GENCODE 'release' (e.g. release = \"M39\" for mm39, ", "release = \"47\" for hg38)")
}

.gencodeGTF <- function(assembly, release, cache) {
	.requireRelease(release)
	url <- .gencodeURL(assembly, release)
	dir.create(cache, showWarnings = FALSE, recursive = TRUE)
	gtf <- file.path(cache, basename(url))
	if (!file.exists(gtf)) {
		message("Downloading ", url, " ...")
		.download(url, gtf, quiet = FALSE)
	}
	gtf
}

.download <- function(url, dest, quiet = TRUE) {
	part <- paste0(dest, ".part")
	on.exit(unlink(part))
	ok <- tryCatch(utils::download.file(url, part, mode = "wb", quiet = quiet) == 0L, error = conditionMessage, warning = conditionMessage)
	if (!isTRUE(ok))
		stop("cannot download ", url, if (is.character(ok)) paste0(" (", ok, ")"), "; check the internet connection or try again later")
	if (!file.rename(part, dest)) stop("cannot save the download as '", dest, "'")
	invisible(dest)
}

.gencodeTable <- function(assembly, release, cache) {
	rds <- file.path(cache, sub("\\.gtf\\.gz$", ".txids.rds", basename(.gencodeURL(assembly, release))))
	if (file.exists(rds)) {
		tbl <- readRDS(rds)
		if (all(c("GeneID", "canonical", "MANE") %in% names(tbl))) return(tbl)
	}
	tbl <- .parseGTFtable(.gencodeGTF(assembly, release, cache))
	saveRDS(tbl, rds)
	tbl
}
