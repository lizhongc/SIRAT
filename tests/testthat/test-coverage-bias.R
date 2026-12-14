# Coverage bias: degradation (exponential in the distance to the 3' end) and GC weights.

# All fragments of length f in the calling test (for fixed-length checks): simBulk() has no way to ask for this, so
# the log-normal weights it hands to the C sampler are replaced.
oneLength <- function(f, env=parent.frame()) {
  local_mocked_bindings(.realisedParams=function(...) c(mean=f, sd=1), .fragWeights=function(family, mu, sd, m, M) replace(numeric(M - m + 1), f - m + 1, 1), .package="SIRAT", .env=env)
}

# GC weight at GC fraction x, as in the C code: linear interpolation at 0, 0.05, ..., 1.
gcWeight <- function(w, x) approx(seq(0, 1, 0.05), w / max(w), x)$y

# GC fraction of every fragment of length f on sequence s (one per 1-based start).
fragGC <- function(s, f) {
  g <- c(0, cumsum(strsplit(s, "")[[1]] %in% c("G", "C")))
  n <- nchar(s)
  (g[(f + 1):(n + 1)] - g[1:(n - f + 1)]) / f
}

test_that("with degradation the distance to the 3' end is truncated geometric", {
  d <- tmpdir()
  L <- 1500
  fa <- writeFasta(randomSeqs(L), file.path(d, "t.fa"))
  oneLength(200)
  set.seed(1)
  r <- simBulk(fa, 1, file.path(d, "x"), library.size=50000, simulate.sequencing.error=FALSE, truth.in.read.names=TRUE, fragment.length.min=100, fragment.length.max=300, degradation.rate=2)
  h <- parseTruth(readFastq(file.path(d, "x_R1.fastq.gz"))$id)
  expect_true(all(h$flen == 200))
  delta <- 2 / 1000
  dist <- L - h$start + 1
  br <- seq(200, 1500, 100)
  p <- diff(-exp(-delta * br)) / (exp(-delta * 200) - exp(-delta * 1501))
  p[length(p)] <- 1 - sum(p[-length(p)])
  o <- table(cut(dist, c(br[-length(br)], 1501), right=FALSE))
  expect_gt(chisq.test(as.vector(o), p=p)$p.value, 1e-4)
  expect_equal(r$EffectiveLength, sum(exp(-delta * (200:L))))
})

test_that("with degradation read counts follow e_i times the biased effective length", {
  d <- tmpdir()
  L <- c(800, 2000, 5000)
  fa <- writeFasta(randomSeqs(L), file.path(d, "t.fa"))
  oneLength(200)
  set.seed(2)
  r <- simBulk(fa, c(1, 1, 1), file.path(d, "x"), library.size=60000, simulate.sequencing.error=FALSE, fragment.length.min=100, fragment.length.max=300, degradation.rate=0.5)
  ell <- sapply(L, function(l) sum(exp(-0.0005 * (200:l))))
  expect_equal(r$EffectiveLength, ell)
  expect_gt(chisq.test(r$NReads, p=ell / sum(ell))$p.value, 1e-4)
  # long transcripts get fewer reads per base than without degradation
  expect_lt(ell[3] / ell[1], (5000 - 199) / (800 - 199))
})

test_that("GC weights give the expected start distribution and effective length", {
  d <- tmpdir()
  set.seed(3)
  blocks <- c(sample(c("A", "T", "G", "C"), 600, TRUE, prob=c(0.4, 0.4, 0.1, 0.1)), sample(c("A", "T", "G", "C"), 600, TRUE, prob=c(0.1, 0.1, 0.4, 0.4)), sample(c("A", "T", "G", "C"), 600, TRUE))
  s <- paste(blocks, collapse="")
  fa <- writeFasta(s, file.path(d, "t.fa"))
  w <- exp(-((seq(0, 1, 0.05) - 0.3)^2) / (2 * 0.1^2)) + 0.01
  oneLength(200)
  for (rate in c(0, 1)) {
    set.seed(4)
    r <- simBulk(fa, 1, file.path(d, "x"), library.size=40000, simulate.sequencing.error=FALSE, truth.in.read.names=TRUE, fragment.length.min=100, fragment.length.max=300, gc.bias=w, degradation.rate=rate)
    h <- parseTruth(readFastq(file.path(d, "x_R1.fastq.gz"))$id)
    ws <- gcWeight(w, fragGC(s, 200)) * exp(-rate / 1000 * (1800 - seq_len(1601) + 1))
    br <- seq(0, 1600, 100)
    p <- tapply(ws, cut(seq_len(1601) - 1, br, include.lowest=TRUE, right=FALSE), sum)
    o <- table(cut(h$start - 1, br, include.lowest=TRUE, right=FALSE))
    expect_gt(chisq.test(as.vector(o), p=as.vector(p) / sum(p))$p.value, 1e-4)
    # the effective length is computed at the middle length of a block of 10 lengths
    expect_lt(abs(r$EffectiveLength / sum(ws) - 1), 0.02)
  }
})

test_that("the biased effective length is accurate with a log-normal fragment-length distribution", {
  d <- tmpdir()
  s <- randomSeqs(1200)
  fa <- writeFasta(s, file.path(d, "t.fa"))
  w <- c(0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9, 1, 1, 1, 0.95, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1)
  set.seed(5)
  r <- simBulk(fa, 1, file.path(d, "x"), library.size=10, gc.bias=w, degradation.rate=0.3, fragment.length.mean=170, fragment.length.sd=50, fragment.length.max=500L)
  f <- 20:500
  g <- lenWeights()
  ex <- sum(g * sapply(f, function(ff) sum(gcWeight(w, fragGC(s, ff)) * exp(-0.0003 * (1200 - seq_len(1200 - ff + 1) + 1)))))
  expect_lt(abs(r$EffectiveLength / ex - 1), 0.002)
})

test_that("the bias works with library molecules, threads and global order", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "t.fa"))
  w <- c(0.5, 0.6, 0.7, 0.8, 0.9, 1, 1, 1, 1, 1, 1, 1, 0.9, 0.8, 0.7, 0.6, 0.5, 0.4, 0.3, 0.2, 0.1)
  run <- function(order, nt, tag) {
    set.seed(6)
    r <- simBulk(fa, c(1, 2, 1), file.path(d, tag), library.size=20001, truth.in.read.names=TRUE, duplication.rate=0.3, degradation.rate=1, gc.bias=w, read.order=order, quality.profile="nextseq2000-66", nthreads=nt)
    list(res=r, r1=readFastq(file.path(d, paste0(tag, "_R1.fastq.gz"))))
  }
  c1 <- run("chunk", 1, "c1")
  c3 <- run("chunk", 3, "c3")
  g3 <- run("global", 3, "g3")
  expect_identical(c3, c1)
  expect_identical(sort(paste(sub("^@R[0-9]+", "", g3$r1$id), g3$r1$seq)), sort(paste(sub("^@R[0-9]+", "", c1$r1$id), c1$r1$seq)))
  expect_true(all(c("NMolecules", "EffectiveLength") %in% names(c1$res)))
})

test_that("coverage-bias options are checked", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(500, 700)), file.path(d, "t.fa"))
  x <- file.path(d, "x")
  expect_error(simBulk(fa, c(1, 1), x, degradation.rate=-1), "degradation.rate")
  expect_error(simBulk(fa, c(1, 1), x, degradation.rate=c(1, 2)), "degradation.rate")
  expect_error(simBulk(fa, c(1, 1), x, gc.bias=rep(1, 20)), "gc.bias")
  expect_error(simBulk(fa, c(1, 1), x, gc.bias=c(0, rep(1, 20))), "gc.bias")
  expect_error(simBulk(fa, c(1, 1), x, gc.bias=c(NA, rep(1, 20))), "gc.bias")
  expect_error(simBulk(fa, c(1, 1), x, gc.bias="moderate"), "gc.bias")
})

test_that("the GC presets are the measured curves and give the output of their weights", {
  mild <- c(rep(0.47, 6), 0.74, 0.81, 0.91, 0.92, 0.92, 0.97, 1, 0.92, 0.83, 0.77, rep(0.61, 5))
  strong <- c(rep(0.12, 6), 0.25, 0.54, 0.9, 0.99, 1, 0.94, 0.81, 0.62, 0.41, 0.27, 0.21, rep(0.06, 4))
  expect_identical(SIRAT:::.gcPresets, list(mild=mild, strong=strong))
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "t.fa"))
  for (k in c("mild", "strong")) {
    a <- runSim(41, file.path(d, "a"), fa, c(1, 2, 1), library.size=3000, truth.in.read.names=TRUE, gc.bias=k)
    b <- runSim(41, file.path(d, "b"), fa, c(1, 2, 1), library.size=3000, truth.in.read.names=TRUE, gc.bias=SIRAT:::.gcPresets[[k]])
    expect_identical(a, b)
    expect_true("EffectiveLength" %in% names(a$res))
  }
})

test_that("a very long transcript keeps its effective length under strong degradation with a GC curve", {
  # the GC-weighted start sum used to start from exp(-delta L), which underflows to 0 for delta L > 745
  d <- tmpdir()
  set.seed(31)
  s <- randomSeqs(c(3000, 300000))
  fa <- writeFasta(s, file.path(d, "long.fa"))
  set.seed(32)
  r <- simBulk(fa, c(1, 1), file.path(d, "x"), library.size=4000, degradation.rate=3, gc.bias=seq(0.8, 1.2, length.out=21))
  expect_true(all(r$EffectiveLength > 0))
  # both are much longer than 1 / delta, so their effective lengths and reads are about equal
  expect_lt(abs(r$EffectiveLength[2] / r$EffectiveLength[1] - 1), 0.05)
  expect_gt(r$NReads[2], 1500)
})
