# Statistical properties of the simBulk model, checked against exact expectations.
# Tests that compare read sequences with the transcripts use inserts of at least 150 bp.

test_that("reads follow the strand rules and the truth in their names", {
  d <- tmpdir()
  s <- randomSeqs(c(800, 1500))
  fa <- writeFasta(s, file.path(d, "toy.fa"))
  for (ss in c(0, 1, -1)) {
    set.seed(ss + 1)
    prefix <- file.path(d, paste0("pe", ss + 1))
    simBulk(fa, c(1, 1), prefix, library.size=2000, truth.in.read.names=TRUE, simulate.sequencing.error=FALSE, strandedness=ss, fragment.length.min=150, fragment.length.mean=300, fragment.length.sd=60)
    r1 <- readFastq(paste0(prefix, "_R1.fastq.gz"))
    r2 <- readFastq(paste0(prefix, "_R2.fastq.gz"))
    h <- parseTruth(r1$id)
    fwd1 <- r1$seq == substring(s[h$tx], h$p1, h$p1 + 149)
    rc1 <- r1$seq == revcomp(substring(s[h$tx], h$p1, h$p1 + 149))
    rc2 <- r2$seq == revcomp(substring(s[h$tx], h$p2, h$p2 + 149))
    fwd2 <- r2$seq == substring(s[h$tx], h$p2, h$p2 + 149)
    expect_true(all((fwd1 & rc2) | (rc1 & fwd2)))
    if (ss == 1) expect_true(all(fwd1))
    if (ss == -1) expect_true(all(rc1))
    if (ss == 0) expect_lt(abs(mean(fwd1) - 0.5), 0.05)
    expect_true(all(r1$qual == strrep("H", 150)))
    expect_identical(sub(":.*", "", sub("^@", "", r1$id)), sprintf("R%09d", 0:1999))
  }
})

test_that("R1 is sense with probability (1 + strandedness) / 2", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(800, 1500)), file.path(d, "toy.fa"))
  n <- 20000
  # inserts longer than the 66-bp reads, so that a sense pair has p1 < p2
  for (ss in c(-0.9, -0.5, 0.5, 0.9)) {
    set.seed(3)
    simBulk(fa, c(1, 1), file.path(d, "x"), library.size=n, truth.in.read.names=TRUE, simulate.sequencing.error=FALSE, strandedness=ss, fragment.length.min=100, quality.profile="nextseq2000-66")
    h <- parseTruth(readFastq(file.path(d, "x_R1.fastq.gz"))$id)
    p <- (1 + ss) / 2
    expect_lt(abs(mean(h$p1 < h$p2) - p) / sqrt(p * (1 - p) / n), 4)
  }
})

test_that("fragment counts are multinomial and match the read names", {
  d <- tmpdir()
  L <- c(15, 300, 1000, 3000)
  fa <- writeFasta(randomSeqs(L), file.path(d, "toy.fa"))
  set.seed(5)
  res <- simBulk(fa, c(5, 1, 2, NA), file.path(d, "x"), library.size=50000, simulate.sequencing.error=FALSE, truth.in.read.names=TRUE)
  # Tx1 is shorter than fragment.length.min, Tx4 has expression NA
  expect_identical(res$NReads[c(1, 4)], c(0L, 0L))
  p <- c(5, 1, 2, 0) * effLen(L)
  p <- p / sum(p)
  k <- p > 0
  expect_gt(chisq.test(res$NReads[k], p=p[k])$p.value, 1e-4)
  tx <- sub("^@R[0-9]+:([^:]+):.*", "\\1", readFastq(file.path(d, "x_R1.fastq.gz"))$id)
  expect_identical(as.vector(table(factor(tx, levels=paste0("Tx", 1:4)))), res$NReads)
  expect_identical(names(res), c("TranscriptID", "Length", "NReads"))
})

test_that("counts divided by the effective length recover the expression levels", {
  d <- tmpdir()
  L <- c(120, 200, 400, 1000, 3000, 8000)
  e <- c(1, 2, 1, 3, 1, 2)
  fa <- writeFasta(randomSeqs(L), file.path(d, "toy.fa"))
  set.seed(11)
  res <- simBulk(fa, e, file.path(d, "x"), library.size=400000, simulate.sequencing.error=FALSE, quality.profile="nextseq2000-66", fragment.length.mean=170, fragment.length.sd=50, fragment.length.max=500L, nthreads=2)
  est <- res$NReads / effLen(L)
  expect_lt(max(abs(est / sum(est) / (e / sum(e)) - 1)), 0.05)
})

test_that("fragment lengths follow the truncated log-normal, also for short transcripts", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(3000, 250)), file.path(d, "toy.fa"))
  set.seed(6)
  simBulk(fa, c(1, 20), file.path(d, "x"), library.size=60000, simulate.sequencing.error=FALSE, truth.in.read.names=TRUE, fragment.length.mean=170, fragment.length.sd=50, fragment.length.max=500L)
  h <- parseTruth(readFastq(file.path(d, "x_R1.fastq.gz"))$id)
  g <- lenWeights()
  bins <- c(19, 120, 150, 170, 190, 220, 260, 500)
  long <- h$flen[h$tx == "Tx1"]
  expect_true(all(long >= 20 & long <= 500))
  pg <- diff(c(0, cumsum(g)[bins[-1] - 19]))
  expect_gt(chisq.test(tabulate(cut(long, bins), length(pg)), p=pg)$p.value, 1e-4)
  short <- h$flen[h$tx == "Tx2"]
  expect_true(all(short >= 20 & short <= 250))
  gs <- g[1:231] / sum(g[1:231])
  sbins <- c(19, 120, 150, 170, 190, 210, 250)
  ps <- diff(c(0, cumsum(gs)[sbins[-1] - 19]))
  expect_gt(chisq.test(tabulate(cut(short, sbins), length(ps)), p=ps)$p.value, 1e-4)
})

test_that("start positions are uniform, including the first and last", {
  d <- tmpdir()
  L <- 600
  fa <- writeFasta(randomSeqs(L), file.path(d, "toy.fa"))
  set.seed(7)
  simBulk(fa, 1, file.path(d, "x"), library.size=200000, simulate.sequencing.error=FALSE, truth.in.read.names=TRUE, quality.profile="nextseq2000-66", fragment.length.mean=170, fragment.length.sd=50, fragment.length.max=500L)
  h <- parseTruth(readFastq(file.path(d, "x_R1.fastq.gz"))$id)
  g <- lenWeights()
  D <- L - (20:500)
  each <- sum(g / (D + 1))
  n <- nrow(h)
  expect_lt(abs(mean(h$start == 1) - each) / sqrt(each / n), 5)
  expect_lt(abs(mean(h$start == 2) - each) / sqrt(each / n), 5)
  expect_lt(abs(mean(h$start == L - h$flen + 1) - each) / sqrt(each / n), 5)
  # a short transcript: for each fragment length, every start is equally likely
  fa2 <- writeFasta(randomSeqs(140), file.path(d, "short.fa"))
  set.seed(8)
  simBulk(fa2, 1, file.path(d, "y"), library.size=60000, simulate.sequencing.error=FALSE, truth.in.read.names=TRUE)
  h2 <- parseTruth(readFastq(file.path(d, "y_R1.fastq.gz"))$id)
  for (f in c(110, 125, 135)) {
    st <- h2$start[h2$flen == f]
    expect_gt(chisq.test(tabulate(st, 140 - f + 1))$p.value, 1e-4)
  }
})

test_that("the substitution rate follows the error table of the quality profile", {
  d <- tmpdir()
  s <- randomSeqs(c(1000, 2000))
  fa <- writeFasta(s, file.path(d, "toy.fa"))
  # a 150-bp profile with Q2 (#) and Q40 (I) and nominal error rates 10^(-Q/10)
  set.seed(1)
  q <- vapply(1:2000, function(i) paste(sample(c("#", "I"), 150, TRUE, prob=c(0.2, 0.8)), collapse=""), "")
  prof <- SIRAT:::.profileFromCounts(SIRAT:::.qualityCounts(q, q))
  prof$adapter <- "nextera"
  set.seed(8)
  simBulk(fa, c(1, 1), file.path(d, "x"), library.size=20000, truth.in.read.names=TRUE, strandedness=1, quality.profile=prof, fragment.length.min=150, fragment.length.max=500L, fragment.length.mean=300, fragment.length.sd=60)
  r <- readFastq(file.path(d, "x_R1.fastq.gz"))
  h <- parseTruth(r$id)
  truth <- substring(s[h$tx], h$p1, h$p1 + 149)
  mism <- unlist(strsplit(r$seq, "")) != unlist(strsplit(truth, ""))
  Q <- utf8ToInt(paste(r$qual, collapse="")) - 33
  expect_lt(abs(mean(mism[Q == 2]) - 10^-0.2), 0.02)
  expect_lt(mean(mism[Q >= 30]), 0.002)
})

test_that("reads are in random order: the first reads are a random subsample", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(500, 800, 1200, 2000, 3000)), file.path(d, "toy.fa"))
  N <- 20000
  n <- 2000
  chi <- numeric(20)
  for (k in 1:20) {
    set.seed(100 + k)
    res <- simBulk(fa, rep(1, 5), file.path(d, "o"), library.size=N, simulate.sequencing.error=FALSE, truth.in.read.names=TRUE, quality.profile="nextseq2000-66")
    id <- readLines(file.path(d, "o_R1.fastq.gz"), n=4 * n)[seq(1, 4 * n, 4)]
    tx <- sub("^@R[0-9]+:([^:]+):.*", "\\1", id)
    ex <- n * res$NReads / N
    chi[k] <- sum((table(factor(tx, levels=paste0("Tx", 1:5))) - ex)^2 / ex)
  }
  expect_lt(abs(mean(chi) - 4 * (N - n) / (N - 1)), 2.5)
})

test_that("the same seed gives the same output and a different seed does not", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(500, 700)), file.path(d, "toy.fa"))
  a <- runSim(9, file.path(d, "a"), fa, c(1, 1), library.size=500)
  b <- runSim(9, file.path(d, "b"), fa, c(1, 1), library.size=500)
  e <- runSim(10, file.path(d, "e"), fa, c(1, 1), library.size=500)
  expect_identical(a, b)
  expect_false(identical(a$r1, e$r1))
})

test_that("simBulk works with long lines, an estimated quality profile and duplicated sequences", {
  d <- tmpdir()
  s <- randomSeqs(c(5000, 3000))
  fa <- writeFasta(c(s, s[1]), file.path(d, "long.fa"), width=Inf, headers=paste0("Tx", 1:3))
  # a 50-bp profile estimated from FASTQ files written here
  set.seed(6)
  q <- vapply(1:500, function(i) paste(sample(c("#", "-", "9", "I"), 50, TRUE, prob=c(0.01, 0.04, 0.1, 0.85)), collapse=""), "")
  fq <- file.path(d, c("q_R1.fastq", "q_R2.fastq"))
  for (f in fq) writeLines(paste0("@r", 1:500, "\n", strrep("A", 50), "\n+\n", q), f)
  prof <- estimateQualityProfile(fq[1], fq[2], n=300, adapter="nextera")
  expect_identical(prof$length, 50L)
  set.seed(7)
  expect_warning(res <- simBulk(fa, c(1, 1, 1), file.path(d, "x"), library.size=100, quality.profile=prof, fragment.length.mean=170, fragment.length.sd=50, fragment.length.max=500L), "same sequence")
  expect_identical(sum(res$NReads), 100L)
  expect_true(all(nchar(readFastq(file.path(d, "x_R1.fastq.gz"))$qual) == 50L))
})

test_that("output is always paired-end", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(500, 700)), file.path(d, "toy.fa"))
  set.seed(12)
  simBulk(fa, c(1, 1), file.path(d, "x"), library.size=300, truth.in.read.names=TRUE)
  r1 <- readFastq(file.path(d, "x_R1.fastq.gz"))
  r2 <- readFastq(file.path(d, "x_R2.fastq.gz"))
  expect_identical(length(r1$id), 300L)
  expect_identical(r1$id, r2$id)
  expect_true(all(lengths(strsplit(r1$id, ":")) == 5L))
  expect_error(simBulk(fa, c(1, 1), file.path(d, "y"), paired.end=FALSE), "unused argument")
})

test_that("simBulk checks its arguments", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(500, 700)), file.path(d, "toy.fa"))
  expect_error(simBulk(fa, c(1, -1), file.path(d, "x")), "not negative")
  expect_error(simBulk(fa, c(0, 0), file.path(d, "x")), "all zero")
  expect_error(simBulk(fa, c(1, 1, 1), file.path(d, "x")), "has 3 values but the FASTA file has 2 transcripts")
  expect_error(simBulk(fa, c(1, 1), file.path(d, "nodir", "x")), "directory of output.prefix does not exist")
  expect_error(simBulk(fa, c(1, 1), file.path(d, c("x", "y"))), "single character string")
  expect_error(simBulk(fa, c(1, 1), file.path(d, "x"), strandedness=1.5), "strandedness")
  expect_error(simBulk(fa, c(1, 1), file.path(d, "x"), strandedness=NA), "strandedness")
  expect_error(simBulk(fa, c(1, 1), file.path(d, "x"), strandedness=c(0, 1)), "strandedness")
  expect_error(simBulk(fa, c(1, 1), file.path(d, "x"), strandSpecific=1))
  expect_error(simBulk(fa, c(1, 1), file.path(d, "x"), fragment.length.min=0), "fragment.length.min")
  expect_error(simBulk(fa, c(1, 1), file.path(d, "x"), nthreads=0), "nthreads")
  expect_error(simBulk(fa, c(1, 1), file.path(d, "x"), fragment.length.min=800, fragment.length.max=900, fragment.length.mean=850, fragment.length.sd=20), "no transcript can produce reads")
  expect_error(simBulk(fa, c(1, 1), file.path(d, "x"), fragment.length.min=800, fragment.length.max=900), "strictly between")
})
