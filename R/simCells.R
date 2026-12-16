simCells <- function(transcript.file, molecules, output.prefix, library.size=1e6, quality.profile="novaseq-10x", simulate.sequencing.error=TRUE, pcr.cycles=12L, pcr.efficiency=0.8, pcr.efficiency.sd=0.15, pcr.error.rate=0, optical.duplication.rate=0, illumina.header=list(), truth.in.read.names=FALSE, simplify.transcript.names=FALSE, read.order=c("chunk", "global"), molecule.table=FALSE, compress.level=1L, nthreads=1L)
{
	sd.default <- missing(pcr.efficiency.sd)
	read.order <- match.arg(read.order)
	transcript.file <- .checkFile(transcript.file, "transcript.file")
	output.prefix <- .checkPrefix(output.prefix)
	library.size <- .checkNumber(library.size, "library.size", 1, 999999999, integer=TRUE)
	for(a in c("simulate.sequencing.error", "truth.in.read.names", "simplify.transcript.names", "molecule.table")) .checkFlag(get(a), a)

	droplet <- names(.qualityProfiles)[vapply(.qualityProfiles, function(p) !is.null(p$protocol), NA)]
	if(!is.character(quality.profile) || length(quality.profile) != 1L || !quality.profile %in% droplet) stop("quality.profile must be one of the built-in droplet profiles: ", paste(sQuote(droplet), collapse=", "), ".")
	qp <- .qualityProfiles[[quality.profile]]
	protocol <- qp$protocol
	lay <- switch(protocol, "10x-v3"=list(bc=16L, umi=12L, index=8L), "10x-v2"=list(bc=16L, umi=10L, index=8L), "dropseq"=list(bc=12L, umi=8L, index=0L))
	read1.length <- as.integer(qp$length1)
	read2.length <- as.integer(qp$length2)
	qprof <- if(simulate.sequencing.error) .profileForC(qp) else NULL
	startcum <- cumsum(as.double(qp$start.dist))
	tso.rate <- qp$tso.rate
	tso.5prime <- if(is.null(qp$tso.5prime)) 0 else qp$tso.5prime

	pcr.cycles <- .checkNumber(pcr.cycles, "pcr.cycles", 0, 30, integer=TRUE)
	pcr.efficiency <- .checkNumber(pcr.efficiency, "pcr.efficiency", 0, 1)
	if(pcr.efficiency == 0) stop("pcr.efficiency must be positive.")
	pcr.efficiency.sd <- .checkNumber(pcr.efficiency.sd, "pcr.efficiency.sd", 0, 1)
	pcr.error.rate <- .checkNumber(pcr.error.rate, "pcr.error.rate", 0, 0.1)
	optical.duplication.rate <- .checkNumber(optical.duplication.rate, "optical.duplication.rate", 0, 0.5)
	eta <- .pcrBeta(pcr.efficiency, pcr.efficiency.sd, if(sd.default) "pcr.efficiency.sd (default 0.15)" else "pcr.efficiency.sd")

	illum <- .illuminaHeader(illumina.header, library.size)
	if(lay$index > 0L){
		if(is.null(illumina.header$index)) illum$index <- "ACGTACGT"
		else if(nchar(illum$index) != lay$index || !grepl("^[ACGT]+$", illum$index)) stop("illumina.header$index must be the ", lay$index, " bases (A, C, G, T) of the I1 read for quality.profile ", sQuote(quality.profile), ".")
	}

	nthreads <- .checkNumber(nthreads, "nthreads", 1, 1024, integer=TRUE)
	compress.level <- .checkNumber(compress.level, "compress.level", 0, 9, integer=TRUE)

	if(is.null(colnames(molecules)) || is.null(rownames(molecules))) stop("molecules must have cell barcodes as row names and transcript names as column names.")
	barcodes <- rownames(molecules)
	if(!is.character(barcodes) || any(nchar(barcodes) != lay$bc) || any(!grepl("^[ACGT]+$", barcodes))) stop("the row names of molecules must be cell barcodes of ", lay$bc, " bases (A, C, G, T) for quality.profile ", sQuote(quality.profile), " (protocol ", protocol, ").")
	if(anyDuplicated(barcodes)) stop("cell barcodes must be unique.")
	nz <- .nonzero(molecules, "molecules")
	if(any(nz$x < 0) || any(nz$x != round(nz$x))) stop("molecules must hold non-negative integer counts.")
	cnt <- as.integer(nz$x)
	keep <- cnt > 0L
	if(!any(keep)) stop("molecules has no molecules.")
	if(sum(as.double(cnt[keep])) > 2^31 - 1) stop("too many molecules.")
	tx <- suppressMessages(scanFasta(transcript.file, simplify.transcript.names))$TranscriptID
	j <- match(colnames(molecules), tx)
	if(anyNA(j)) stop(sum(is.na(j)), " column names of molecules are not transcripts of transcript.file (first: ", colnames(molecules)[which(is.na(j))[1]], ").")
	mcell <- rep(as.integer(nz$i[keep] - 1L), cnt[keep])
	mtx <- rep(as.integer(j[nz$j[keep]] - 1L), cnt[keep])
	seed <- floor(stats::runif(2L) * 2^32)

	tmpdir <- ""
	if(read.order == "global"){
		tmpdir <- .bucketDir()
		on.exit(unlink(tmpdir, recursive=TRUE), add=TRUE)
	}
	s <- .Call(C_simCells, list(file=transcript.file, prefix=output.prefix, qprof=qprof, nreads=library.size, nthreads=nthreads, level=compress.level, bc.len=lay$bc, umi.len=lay$umi, r1.len=read1.length, r2.len=read2.length, index.len=lay$index, cycles=pcr.cycles, eta=pcr.efficiency, eta.a=eta[1], eta.b=eta[2], pcr.err=pcr.error.rate, optical=optical.duplication.rate, tso.rate=tso.rate, tso.5prime=tso.5prime, barcodes=barcodes, mcell=mcell, mtx=mtx, startcum=startcum, tso="AAGCAGTGGTATCAACGCAGAGTACAT", truth=truth.in.read.names, table=molecule.table, global=read.order == "global", tmpdir=tmpdir, simplify=simplify.transcript.names, seed=seed, illum=illum))

	nm.cell <- tabulate(mcell + 1L, length(barcodes))
	nm.tx <- tabulate(mtx + 1L, length(tx))
	cells <- data.frame(barcode=barcodes, molecules=nm.cell, observed=s$obs.cell, reads=s$reads.cell, stringsAsFactors=FALSE)
	transcripts <- data.frame(TranscriptID=tx, molecules=nm.tx, observed=s$obs.tx, reads=s$reads.tx, stringsAsFactors=FALSE)
	if(optical.duplication.rate > 0){
		cells$optical <- s$opt.cell
		transcripts$optical <- s$opt.tx
	}
	list(cells=cells, transcripts=transcripts, protocol=protocol, library.size=library.size, duplication=1 - sum(s$obs.cell) / library.size)
}
