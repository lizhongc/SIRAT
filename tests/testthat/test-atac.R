atacToy <- function(d, mito=TRUE, seed=20261104) {
	set.seed(seed)
	rs <- function(n) paste(sample(c("A", "C", "G", "T"), n, replace=TRUE), collapse="")
	c1 <- rs(120000)
	substr(c1, 60001, 62000) <- strrep("N", 2000)
	seqs <- c(chr1=c1, chr2=rs(120000))
	if (mito) seqs <- c(seqs, chrM=rs(16569))
	fa <- writeFasta(seqs, file.path(d, "genome.fa"))
	s <- seq(5000, 113000, by=12000)
	list(fa=fa, seq=seqs, regions=data.frame(chr=c(rep("chr1", 11), rep("chr2", 10)), summit=c(s, 59500, s)))
}

atacTruth <- function(prefix) {
	x <- readLines(paste0(prefix, "_R1.fastq.gz"))
	h <- strsplit(sub("^@", "", x[seq(1, length(x), 4)]), ":", fixed=TRUE)
	f <- function(k) vapply(h, `[`, "", k)
	data.frame(chr=f(2), p1=as.integer(f(3)), p2=as.integer(f(4)), len=as.integer(f(5)), src=f(6), cls=as.integer(f(7)), seq=x[seq(2, length(x), 4)], stringsAsFactors=FALSE)
}

revcomp <- function(s) chartr("ACGT", "TGCA", vapply(strsplit(s, ""), function(b) paste(rev(b), collapse=""), ""))

test_that("atacSampler and simATAC check their arguments", {
	d <- tmpdir()
	g <- atacToy(d)
	expect_error(atacSampler(g$fa, g$regions["chr"]), "columns chr and summit")
	expect_error(atacSampler(g$fa, data.frame(chr="chr2", summit=c(5000, 5300))), "overlap")
	expect_error(atacSampler(g$fa, data.frame(chr=c("chr2", "chr9"), summit=5000)), "not in genome.file: chr9")
	expect_error(atacSampler(g$fa, data.frame(chr="chr2", summit=100)), "does not fit on chr2")
	expect_error(atacSampler(g$fa, data.frame(chr="chrM", summit=5000)), "nuclear")
	expect_error(atacSampler(g$fa, g$regions, tn5.bias="x"), "tn5.bias")
	sp <- atacSampler(g$fa, g$regions)
	a <- rep(1, nrow(g$regions))
	expect_error(simATAC(sp, a[-1], file.path(d, "x")), "one number per region")
	expect_error(simATAC(sp, a, file.path(d, "x"), quality.profile="novaseqx-150"), "Nextera")
	expect_error(simATAC(sp, a, file.path(d, "x"), frip=0.99), "frip must be")
	expect_error(simATAC(sp, a, file.path(d, "x"), intensity.trend=0.1), "baseline")
	g2 <- atacToy(tmpdir(), mito=FALSE)
	sp2 <- atacSampler(g2$fa, g2$regions)
	expect_error(simATAC(sp2, a, file.path(d, "x"), mito.fraction=0.1), "no chrM")
	set.seed(1)
	r <- simATAC(sp2, a, file.path(d, "nomt"), library.size=2000)
	expect_identical(attr(r, "chrM"), 0L)
})

test_that("tables and reads are reproducible and do not depend on the number of threads", {
	d <- tmpdir()
	g <- atacToy(d)
	set.seed(3)
	s1 <- atacSampler(g$fa, g$regions, tn5.bias="gm12878", nthreads=1)
	set.seed(3)
	s3 <- atacSampler(g$fa, g$regions, tn5.bias="gm12878", nthreads=nthr(3))
	expect_identical(s3, s1)
	a <- seq_len(nrow(g$regions))
	run <- function(name, nt) {
		set.seed(4)
		r <- simATAC(s1, a, file.path(d, name), library.size=40000, mito.fraction=0.1, gc.bias="gm12878", truth.in.read.names=TRUE, nthreads=nt)
		list(r=r, r1=readLines(file.path(d, paste0(name, "_R1.fastq.gz"))), r2=readLines(file.path(d, paste0(name, "_R2.fastq.gz"))))
	}
	x <- run("a", 1)
	expect_identical(run("b", 1), x)
	expect_identical(run("c", 3), x)
})

test_that("sources, region counts, FRiP and lengths follow the model", {
	d <- tmpdir()
	g <- atacToy(d)
	K <- nrow(g$regions)
	set.seed(5)
	sp <- atacSampler(g$fa, g$regions)
	a <- rgamma(K, 2, 0.2)
	N <- 60000
	r <- simATAC(sp, a, file.path(d, "x"), library.size=N, frip=0.4, mito.fraction=0.1, truth.in.read.names=TRUE)
	h <- atacTruth(file.path(d, "x"))
	src <- ifelse(h$src %in% c("background", "chrM"), h$src, "region")
	pis <- attr(r, "pi.sig")
	expect_identical(sum(src == "chrM"), attr(r, "chrM"))
	expect_identical(sum(src == "background"), attr(r, "background"))
	expect_identical(as.vector(table(factor(h$src[src == "region"], levels=r$RegionID))), r$NFragments)
	n <- table(factor(src, levels=c("chrM", "region", "background")))
	p <- c(0.1, 0.9 * pis, 0.9 * (1 - pis))
	expect_gt(stats::chisq.test(n, p=p)$p.value, 1e-3)
	expect_gt(stats::chisq.test(r$NFragments, p=a * r$Alpha / sum(a * r$Alpha))$p.value, 1e-3)
	nuc <- h[src != "chrM", ]
	st <- pmin(nuc$p1, nuc$p2)
	pos <- c(st + 4, st + nuc$len - 6)
	cc <- c(nuc$chr, nuc$chr)
	inw <- logical(length(pos))
	for (i in seq_len(K)) inw <- inw | (cc == g$regions$chr[i] & pos >= g$regions$summit[i] - 249 & pos <= g$regions$summit[i] + 250)
	expect_lt(abs(mean(inw) - 0.4), 0.015)
	pre <- SIRAT:::.atacPresets$gm12878
	L <- h$len[src == "region"]
	expect_lt(abs(mean(L) / sum(seq_along(pre$region.length) * pre$region.length) - 1), 0.02)
	expect_identical(h$cls[src == "region"], findInterval(L, c(147, 294, 441)) + 1L)
})

test_that("reads, truth and fragment geometry agree with the genome", {
	d <- tmpdir()
	g <- atacToy(d)
	set.seed(6)
	sp <- atacSampler(g$fa, g$regions, tn5.bias="gm12878")
	r <- simATAC(sp, rep(1, nrow(g$regions)), file.path(d, "x"), library.size=5000, frip=0.5, mito.fraction=0.1, gc.bias="gm12878", truth.in.read.names=TRUE, simulate.sequencing.error=FALSE)
	h <- atacTruth(file.path(d, "x"))
	rl <- nchar(h$seq[1])
	ins <- pmin(h$len, rl)
	st <- pmin(h$p1, h$p2)
	fwd <- substring(g$seq[h$chr], h$p1, h$p1 + ins - 1)
	ok <- substr(h$seq, 1, ins) == fwd | substr(h$seq, 1, ins) == revcomp(fwd)
	expect_true(all(ok))
	expect_true(all(st >= 3 & st + h$len <= nchar(g$seq[h$chr])))
	expect_false(any(grepl("N", substring(g$seq[h$chr], st - 2, st + h$len))))
	k <- match(h$src, r$RegionID)
	rg <- !is.na(k)
	off <- (st[rg] + 4 + st[rg] + h$len[rg] - 6) %/% 2 - g$regions$summit[k[rg]]
	expect_true(all(off >= -249 & off <= 250))
	expect_identical(h$chr[rg], g$regions$chr[k[rg]])
})

test_that("without biases Alpha is 1 and P1, P2 match the presets", {
	d <- tmpdir()
	g <- atacToy(d)
	set.seed(7)
	sp <- atacSampler(g$fa, g$regions[c(2, 3, 13), ], n.proposals=40000)
	r <- simATAC(sp, c(1, 1, 1), file.path(d, "x"), library.size=100)
	expect_equal(r$Alpha, c(1, 1, 1))
	pre <- SIRAT:::.atacPresets$gm12878
	L <- 20:2000
	D <- -249:250
	m <- findInterval(L, c(147, 294, 441)) + 1L
	pw <- outer(pre$region.length[L], rep(1, 500)) * t(pre$offset[-1, ])[m, ]
	xl <- outer(-(L - 8) %/% 2, D, `+`)
	xr <- xl + L - 9
	kappa <- (xl + 1 >= -249 & xl + 1 <= 250) + (xr >= -249 & xr <= 250)
	expect_equal(r$P1, rep(sum(pw[kappa == 1]), 3), tolerance=0.02)
	expect_equal(r$P2, rep(sum(pw[kappa == 2]), 3), tolerance=0.02)
})

test_that("the Tn5 preference appears at the insertion sites", {
	d <- tmpdir()
	g <- atacToy(d, mito=FALSE)
	set.seed(8)
	sp <- atacSampler(g$fa, g$regions, tn5.bias="gm12878")
	simATAC(sp, rep(1, nrow(g$regions)), file.path(d, "x"), library.size=30000, frip=0.2, truth.in.read.names=TRUE)
	h <- atacTruth(file.path(d, "x"))
	st <- pmin(h$p1, h$p2)
	ctx <- substring(g$seq[h$chr], st - 2, st + 10)
	b <- matrix(match(unlist(strsplit(ctx, "")), c("A", "C", "G", "T")), ncol=13, byrow=TRUE)
	obs <- sapply(1:13, function(j) tabulate(b[, j], 4) / nrow(b))
	r2 <- 2^SIRAT:::.atacPresets$gm12878$tn5
	ex <- sweep(r2, 2, colSums(r2), "/")
	expect_gt(stats::cor(as.vector(log2(obs)), as.vector(log2(ex))), 0.95)
})

test_that("library molecules: duplicates, molecule table and per-region counts", {
	d <- tmpdir()
	g <- atacToy(d)
	set.seed(9)
	sp <- atacSampler(g$fa, g$regions)
	N <- 20000
	r <- simATAC(sp, rep(1, nrow(g$regions)), file.path(d, "x"), library.size=N, mito.fraction=0.1, duplication.rate=0.3, molecule.table=TRUE, truth.in.read.names=TRUE)
	expect_true(all(c("NMolecules", "NObserved") %in% names(r)))
	expect_identical(sum(r$NFragments) + attr(r, "background") + attr(r, "chrM"), as.integer(N))
	m <- utils::read.delim(file.path(d, "x_molecules.tsv.gz"), stringsAsFactors=FALSE)
	expect_true(all(c("source", "class") %in% names(m)))
	expect_identical(as.vector(table(factor(m$source, levels=r$RegionID))), r$NMolecules)
	dup <- 1 - (sum(r$NObserved) + sum(m$reads[m$source %in% c("background", "chrM")] > 0)) / N
	expect_lt(abs(dup - 0.3), 0.03)
})

test_that("accepted class shares equal the preset even when acceptance favours a class", {
	d <- tmpdir()
	g <- atacToy(d, mito=FALSE)
	set.seed(10)
	sp <- atacSampler(g$fa, g$regions)
	gc <- c(rep(0.01, 8), 0.05, 0.3, 1, 0.3, 0.05, rep(0.01, 8))
	r <- simATAC(sp, rep(1, nrow(g$regions)), file.path(d, "x"), library.size=30000, frip=0.6, gc.bias=gc, truth.in.read.names=TRUE)
	h <- atacTruth(file.path(d, "x"))
	cls <- h$cls[!h$src %in% c("background", "chrM")]
	pre <- SIRAT:::.atacClassShares(SIRAT:::.atacPresets$gm12878)
	n <- tabulate(cls, 4)
	expect_gt(stats::chisq.test(n, p=pre)$p.value, 1e-3)
	expect_lt(max(abs(n / sum(n) - pre)), 0.015)
})

test_that("simATAC works with a single region", {
	d <- tmpdir()
	g <- atacToy(d)
	sp <- atacSampler(g$fa, g$regions[1, ], n.proposals=20)
	set.seed(5)
	r <- simATAC(sp, 1, file.path(d, "one"), library.size=500, frip=0.2)
	expect_identical(nrow(r), 1L)
	expect_identical(sum(r$NFragments) + attr(r, "background") + attr(r, "chrM"), 500L)
})

test_that("a chrM or background too short for the shortest fragment is an error, not an endless draw", {
	d <- tmpdir()
	set.seed(3)
	rs <- function(n) paste(sample(c("A", "C", "G", "T"), n, replace=TRUE), collapse="")
	fa <- writeFasta(c(chr1=rs(20000), chrM=rs(21)), file.path(d, "short.fa"))
	sp <- atacSampler(fa, data.frame(chr="chr1", summit=10000), n.proposals=20)
	expect_error(simATAC(sp, 1, file.path(d, "x"), library.size=100, mito.fraction=0.1), "no chrM \\(or MT\\) run of at least")
	r <- simATAC(sp, 1, file.path(d, "y"), library.size=100)
	expect_identical(attr(r, "chrM"), 0L)
})

test_that("FRiP meets its target when GC bias favours the regions over the background", {
	d <- tmpdir()
	fa <- writeFasta(c(chr1=strrep("G", 10000), chr2=strrep("A", 10000)), file.path(d, "ga.fa"))
	set.seed(1)
	sp <- atacSampler(fa, data.frame(chr="chr1", summit=c(2500, 7500)))
	gc <- c(rep(1, 20), 100)
	expect_error(simATAC(sp, c(1, 1), file.path(d, "x"), library.size=1000, frip=0.1, gc.bias=gc), "frip must be above 0.1")
	r <- simATAC(sp, c(1, 1), file.path(d, "x"), library.size=20000, frip=0.2, gc.bias=gc, truth.in.read.names=TRUE)
	h <- atacTruth(file.path(d, "x"))
	st <- pmin(h$p1, h$p2)
	pos <- c(st + 4, st + h$len - 6)
	inw <- rep(h$chr == "chr1", 2) & ((pos - 1) %% 5000 + 1) %in% 2251:2750
	expect_lt(abs(mean(inw) - 0.2), 0.01)
	expect_lt(abs(mean(inw[rep(h$src == "background", 2)]) - SIRAT:::.atacRho(sp$bg, gc / max(gc))), 0.01)
})
