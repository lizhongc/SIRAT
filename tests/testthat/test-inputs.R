# Argument checks of the exported functions: what is accepted, and what is an error.

test_that("transcript names stay as written", {
  d <- tmpdir()
  s <- randomSeqs(c(800, 900, 1000))
  fa <- writeFasta(s, file.path(d, "t.fa"), headers=c("007", "1e3", "NA"))
  expect_identical(scanFasta(fa)$TranscriptID, c("007", "1e3", "NA"))
  set.seed(1)
  r <- simBulk(fa, c(1, 1, 1), file.path(d, "x"), library.size=100)
  expect_identical(r$TranscriptID, c("007", "1e3", "NA"))
  bcs <- c("ACGTACGTACGTACGT", "TTTTACGTACGTACGT")
  m <- matrix(5L, 2, 3, dimnames=list(bcs, c("007", "1e3", "NA")))
  set.seed(1)
  r <- simCells(fa, m, file.path(d, "c"), library.size=100)
  expect_identical(r$transcripts$TranscriptID, c("007", "1e3", "NA"))
})

test_that("named expression levels are matched to the FASTA names", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(800, 900, 1000)), file.path(d, "t.fa"))
  set.seed(2)
  a <- simBulk(fa, c(Tx1=1, Tx2=0, Tx3=3), file.path(d, "a"), library.size=500)
  set.seed(2)
  b <- simBulk(fa, c(Tx3=3, Tx1=1, Tx2=0), file.path(d, "b"), library.size=500)
  expect_identical(b, a)
  expect_identical(a$NReads[2], 0L)
  expect_error(simBulk(fa, c(Tx1=1, Tx2=1, Tx9=1), file.path(d, "c")), "names of expression.levels")
})

test_that("sparse matrices of any class are used as they are", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(800, 900, 1000)), file.path(d, "t.fa"))
  set.seed(3)
  bcs <- vapply(1:20, function(i) paste(sample(c("A", "C", "G", "T"), 16, TRUE), collapse=""), "")
  m <- matrix(rpois(60, 3), 20, 3, dimnames=list(bcs, names(randomSeqs(c(800, 900, 1000)))))
  run <- function(x, tag) {
    set.seed(4)
    simCells(fa, x, file.path(d, tag), library.size=2000)
    unname(tools::md5sum(file.path(d, paste0(tag, "_S1_L001_R2_001.fastq.gz"))))
  }
  expect_identical(run(methods::as(Matrix::Matrix(m, sparse=TRUE), "TsparseMatrix"), "t"), run(m, "m"))
  tx2gene <- setNames(paste0("g", 1:3), paste0("t", 1:3))
  g <- m
  colnames(g) <- paste0("g", 1:3)
  r <- moleculesFromCounts(methods::as(Matrix::Matrix(g, sparse=TRUE), "TsparseMatrix"), tx2gene)
  expect_s4_class(r, "dgCMatrix")
  expect_identical(r, moleculesFromCounts(g, tx2gene))
})

test_that("missing counts are an error", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(800, 900, 1000)), file.path(d, "t.fa"))
  m <- matrix(2, 2, 3, dimnames=list(c("ACGTACGTACGTACGT", "TTTTACGTACGTACGT"), paste0("Tx", 1:3)))
  m[1, 2] <- NA
  expect_error(simCells(fa, m, file.path(d, "x")), "no missing")
  expect_error(simCells(fa, Matrix::Matrix(m, sparse=TRUE), file.path(d, "x")), "no missing")
  expect_error(moleculesFromCounts(m, setNames(paste0("Tx", 1:3), paste0("Tx", 1:3))), "no missing")
  expect_error(loadDroplets(m), "no missing")
})

test_that("the sample index of simCells must fit the I1 read", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(800, 900, 1000)), file.path(d, "t.fa"))
  m <- matrix(2L, 2, 3, dimnames=list(c("ACGTACGTACGTACGT", "TTTTACGTACGTACGT"), paste0("Tx", 1:3)))
  expect_error(simCells(fa, m, file.path(d, "x"), illumina.header=list(index="TTGCAAGC+ACGTACGT")), "index")
  expect_error(simCells(fa, m, file.path(d, "x"), illumina.header=list(index="1")), "index")
  expect_identical(SIRAT:::.readThrough("nextera", "ttgcaagc"), SIRAT:::.readThrough("nextera", "TTGCAAGC"))
})

test_that("arguments are checked before the FASTA file is read", {
  d <- tmpdir()
  m <- matrix(2L, 2, 3, dimnames=list(c("ACGTACGTACGTACGT", "TTTTACGTACGTACGT"), paste0("Tx", 1:3)))
  bad <- file.path(d, "bad.fa")
  writeLines(c("ACGT", ">b", "GGCC"), bad)
  expect_error(simCells(bad, m, file.path(d, "x"), pcr.cycles=100), "pcr.cycles")
  expect_error(simCells(bad, m, file.path(d, "x"), quality.profile="novaseqx-150"), "droplet")
})

test_that("logical arguments must be TRUE or FALSE", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(800, 900, 1000)), file.path(d, "t.fa"))
  m <- matrix(2L, 2, 3, dimnames=list(c("ACGTACGTACGTACGT", "TTTTACGTACGTACGT"), paste0("Tx", 1:3)))
  expect_error(simBulk(fa, c(1, 1, 1), file.path(d, "x"), simulate.sequencing.error=NA), "simulate.sequencing.error")
  expect_error(simBulk(fa, c(1, 1, 1), file.path(d, "x"), molecule.table="yes"), "molecule.table")
  expect_error(simCells(fa, m, file.path(d, "x"), truth.in.read.names=NA), "truth.in.read.names")
  expect_error(scanFasta(fa, simplify.transcript.names=NA), "simplify.transcript.names")
})

test_that("simBulk rejects unusable values with clear messages", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(800, 900, 1000)), file.path(d, "t.fa"))
  x <- file.path(d, "x")
  expect_error(simBulk(fa, c(1, 1, 1), x, degradation.rate=1000), "degradation.rate")
  expect_error(simBulk(fa, c(1, 1, 1), x, pcr.cycles=-5), "pcr.cycles")
  expect_error(simBulk(fa, c(1, 1, 1), x, pcr.efficiency=NA), "pcr.efficiency")
  expect_error(simBulk(fa, c(1, 1, 1), x, umi.spacer="ACGT"), "umi.spacer")
  expect_error(simBulk(fa, c(1, 1, 1), paste0(d, "/")), "output.prefix")
  m <- matrix(2L, 2, 3, dimnames=list(c("ACGTACGTACGTACGT", "TTTTACGTACGTACGT"), paste0("Tx", 1:3)))
  expect_error(simCells(fa, m, paste0(d, "/")), "output.prefix")
  expect_error(simCells(fa, m, x, pcr.efficiency=0.99), "default 0.15")
})

test_that("estimateQualityProfile uses every sampled read and checks its input", {
  d <- tmpdir()
  n <- 3000
  fq <- function(file, q) writeLines(c(rbind(paste0("@r", seq_along(q)), strrep("A", nchar(q)), "+", q)), file)
  q <- rep(strrep("F", 20), n)
  q[n] <- paste0("#", strrep("F", 19))
  fq(file.path(d, "a_1.fq"), q)
  fq(file.path(d, "a_2.fq"), rep(strrep("F", 20), n))
  set.seed(5)
  p <- suppressMessages(estimateQualityProfile(file.path(d, "a_1.fq"), file.path(d, "a_2.fq"), n=n))
  expect_true("#" %in% p$symbols)
  expect_error(estimateQualityProfile(file.path(d, "none.fq"), file.path(d, "a_2.fq")), "does not exist")
  expect_error(estimateQualityProfile(file.path(d, "a_1.fq"), file.path(d, "a_2.fq"), n=1e10), "n must")
  fq(file.path(d, "b_1.fq"), rep("F", 200))
  fq(file.path(d, "b_2.fq"), rep("F", 200))
  expect_error(suppressMessages(estimateQualityProfile(file.path(d, "b_1.fq"), file.path(d, "b_2.fq"), n=200)), "at least 2")
  expect_error(getQualityProfile("x"), "name must be one of")
})

test_that("a degradation that leaves no fragment is refused with a clear message", {
  # before, the effective lengths underflowed to 0 and the error blamed short transcripts
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(20000, 9000), seed=13), file.path(d, "t.fa"))
  expect_error(simBulk(fa, c(1, 1), file.path(d, "x"), library.size=100, degradation.rate=100, fragment.length="long", fragment.length.min=7400L, fragment.length.max=15000L, fragment.length.mean=9500, fragment.length.sd=1500), "degradation.rate x fragment.length.min")
  r <- simBulk(fa, c(1, 1), file.path(d, "y"), library.size=100, degradation.rate=100, fragment.length="long", fragment.length.min=6900L, fragment.length.max=15000L, fragment.length.mean=9500, fragment.length.sd=1500)
  expect_true(all(r$EffectiveLength > 0))
})
