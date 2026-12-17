nthr <- function(n)
{
	lim <- Sys.getenv("_R_CHECK_LIMIT_CORES_", "")
	if (nzchar(lim) && !identical(toupper(lim), "FALSE")) pmin(n, 2) else n
}

tmpdir <- function()
{
	d <- tempfile("sirat")
	dir.create(d)
	d
}

randomSeqs <- function(lengths, seed=20261005)
{
	set.seed(seed)
	s <- vapply(lengths, function(n) paste(sample(c("A", "C", "G", "T"), n, replace=TRUE), collapse=""), "")
	names(s) <- paste0("Tx", seq_along(s))
	s
}

writeFasta <- function(seqs, file, width=60, headers=names(seqs))
{
	if (is.null(headers)) headers <- paste0("Tx", seq_along(seqs))
	wrap <- function(s) {
		if (is.infinite(width)) return(s)
		st <- seq(1, nchar(s), width)
		paste(substring(s, st, pmin(st + width - 1, nchar(s))), collapse="\n")
	}
	writeLines(paste0(">", headers, "\n", vapply(seqs, wrap, "")), file)
	file
}

readFastq <- function(file)
{
	x <- readLines(file)
	i <- seq(1, length(x), 4)
	list(id=x[i], seq=x[i + 1], qual=x[i + 3])
}

revcomp <- function(s)
{
	vapply(strsplit(chartr("ACGT", "TGCA", s), ""), function(b) paste(rev(b), collapse=""), "")
}

runSim <- function(seed, prefix, ...)
{
	set.seed(seed)
	res <- simBulk(output.prefix=prefix, ...)
	list(res=res, r1=readLines(paste0(prefix, "_R1.fastq.gz")), r2=readLines(paste0(prefix, "_R2.fastq.gz")))
}

parseTruth <- function(id)
{
	h <- do.call(rbind, lapply(strsplit(sub("_.*", "", sub("^@", "", id)), ":"), `[`, 1:6))
	p1 <- as.integer(h[, 3])
	p2 <- as.integer(h[, 4])
	data.frame(tx=h[, 2], p1=p1, p2=p2, start=pmin(p1, p2), flen=as.integer(h[, 5]), mol=as.integer(sub("^m", "", h[, 6])), stringsAsFactors=FALSE)
}

lenWeights <- function(m=20, M=500, mu=170, sd=50, realised=TRUE, family="lognormal")
{
	if (realised) {
		p <- SIRAT:::.realisedParams(family, mu, sd, m, M)
		mu <- p[["mean"]]
		sd <- p[["sd"]]
	}
	SIRAT:::.fragWeights(family, mu, sd, m, M)
}

effLen <- function(L, m=20, M=500, mu=170, sd=50, realised=TRUE, family="lognormal")
{
	f <- m:M
	w <- lenWeights(m, M, mu, sd, realised, family)
	cm <- cumsum(w * f) / cumsum(w)
	pmax(L - cm[pmax(pmin(L, M) - m + 1, 1)] + 1, 0)
}

.randomBarcodesForTest <- function(n) unique(vapply(seq_len(n), function(i) paste(sample(c("A", "C", "G", "T"), 16, TRUE), collapse=""), ""))
