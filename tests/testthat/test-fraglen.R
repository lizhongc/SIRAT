# Fragment-length options: realised-moment fit, both families, presets.

fragLengths <- function(prefix) parseTruth(readFastq(paste0(prefix, "_R1.fastq.gz"))$id)$flen

test_that("by default the simulated lengths have the requested mean and sd", {
  for (fam in c("lognormal", "gamma")) {
    g <- SIRAT:::.realisedParams(fam, 200, 70, 100L, 500L)
    expect_equal(unname(SIRAT:::.truncMoments(fam, g[["mean"]], g[["sd"]], 100L, 500L)), c(200, 70), tolerance=1e-4)
  }
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(3000, 5000)), file.path(d, "toy.fa"))
  set.seed(25)
  simBulk(fa, c(1, 1), file.path(d, "x"), library.size=60000, truth.in.read.names=TRUE, simulate.sequencing.error=FALSE, fragment.length.min=100, fragment.length.max=500, fragment.length.mean=200, fragment.length.sd=70, nthreads=2)
  f <- fragLengths(file.path(d, "x"))
  expect_lt(abs(mean(f) - 200), 1)
  expect_lt(abs(sd(f) - 70), 1)
  expect_error(simBulk(fa, c(1, 1), file.path(d, "z"), fragment.length.min=100, fragment.length.max=500, fragment.length.mean=150, fragment.length.sd=80), "No log-normal distribution.*closest is mean")
  expect_error(simBulk(fa, c(1, 1), file.path(d, "z"), fragment.length.min=100, fragment.length.max=500, fragment.length.mean=150, fragment.length.sd=80, fragment.length.family="gamma"), "No gamma distribution.*closest is mean")
  expect_error(simBulk(fa, c(1, 1), file.path(d, "z"), fragment.length.min=100, fragment.length.max=500, fragment.length.mean=600), "strictly between")
})

test_that("both families give their own shape: log-normal by default, gamma on request", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(4000, 6000)), file.path(d, "toy.fa"))
  bins <- c(99, 130, 150, 170, 190, 220, 260, 320, 500)
  for (fam in c("lognormal", "gamma")) {
    set.seed(26)
    simBulk(fa, c(1, 1), file.path(d, fam), library.size=80000, truth.in.read.names=TRUE, simulate.sequencing.error=FALSE, fragment.length.min=100, fragment.length.max=500, fragment.length.mean=190, fragment.length.sd=70, fragment.length.family=fam, nthreads=2)
    f <- fragLengths(file.path(d, fam))
    for (other in c("lognormal", "gamma")) {
      w <- lenWeights(100, 500, 190, 70, family=other)
      pb <- diff(c(0, cumsum(w)[bins[-1] - 99]))
      pv <- chisq.test(tabulate(cut(f, bins), length(pb)), p=pb)$p.value
      if (other == fam) expect_gt(pv, 1e-4) else expect_lt(pv, 1e-6)
    }
  }
  expect_error(simBulk(fa, c(1, 1), file.path(d, "z"), fragment.length.family="weibull"), "should be one of")
})


test_that("fragment.length presets set the mean, sd and maximum; given values override them", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "toy.fa"))
  run <- function(tag, ...) runSim(31, file.path(d, tag), fa, c(1, 2, 1), library.size=3000, truth.in.read.names=TRUE, ...)
  pre <- list(short=c(180, 70, 500), medium=c(250, 85, 1000), long=c(300, 105, 1000))
  for (k in names(pre)) {
    v <- pre[[k]]
    expect_identical(run(paste0("a", k), fragment.length=k), run(paste0("b", k), fragment.length.mean=v[1], fragment.length.sd=v[2], fragment.length.max=v[3]))
  }
  # short is the default, whatever the quality profile
  expect_identical(run("d1", quality.profile="nextseq2000-66"), run("d2", quality.profile="nextseq2000-66", fragment.length="short"))
  # long fragments reach beyond 500 bases
  x <- run("long", fragment.length="long")
  expect_gt(max(parseTruth(x$r1[seq(1, length(x$r1), 4)])$flen), 500)
  # a given value replaces only its own part of the preset
  expect_identical(run("c", fragment.length="medium", fragment.length.mean=200), run("e", fragment.length.mean=200, fragment.length.sd=85, fragment.length.max=1000))
  expect_error(run("f", fragment.length="huge"), "should be one of")
})

test_that("an estimated profile needs no fragment lengths", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "toy.fa"))
  p <- getQualityProfile("nextseq2000-66")
  p$name <- "custom"
  expect_null(p$fragment.mean)
  set.seed(1)
  r <- simBulk(fa, c(1, 1, 1), file.path(d, "x"), library.size=100, quality.profile=p)
  expect_identical(sum(r$NReads), 100L)
})

test_that("the removed fragment-length and complexity arguments are rejected", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(2000, 3000)), file.path(d, "toy.fa"))
  x <- file.path(d, "x")
  expect_error(simBulk(fa, c(1, 1), x, fragment.length.dist=rep(1, 300)), "unused argument")
  expect_error(simBulk(fa, c(1, 1), x, realised.moments=FALSE), "unused argument")
  expect_error(simBulk(fa, c(1, 1), x, library.complexity=1000), "unused argument")
  expect_false("readSalmonFLD" %in% getNamespaceExports("SIRAT"))
})

test_that("narrow fragment-length distributions on a wide range do not overflow", {
  # the log weights were centred on their mean, so exp() overflowed for a narrow sd on a wide range
  expect_true(all(is.finite(SIRAT:::.fragWeights("lognormal", 200, 5, 20, 1000))))
  expect_true(all(is.finite(SIRAT:::.fragWeights("gamma", 200, 20, 20, 5000))))
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(6000, 7000)), file.path(d, "toy.fa"))
  for (fam in c("lognormal", "gamma")) {
    set.seed(3)
    simBulk(fa, c(1, 1), file.path(d, fam), library.size=3000, truth.in.read.names=TRUE, fragment.length.family=fam, fragment.length.min=20, fragment.length.max=if (fam == "gamma") 5000 else 1000, fragment.length.mean=200, fragment.length.sd=if (fam == "gamma") 20 else 5)
    h <- parseTruth(readFastq(file.path(d, paste0(fam, "_R1.fastq.gz")))$id)
    expect_lt(abs(mean(h$flen) - 200), 2)
  }
})
