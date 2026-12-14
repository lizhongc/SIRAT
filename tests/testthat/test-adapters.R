# Short inserts with adapter read-through, and adapter dimers.

# expected read-through of n bases (n may be a vector): the template, then G
rtFill <- function(rt, n) vapply(n, function(k) substr(paste0(rt, strrep("G", max(k, 0))), 1, k), "")

test_that("reads of short inserts continue with the adapter read-through and poly-G", {
  d <- tmpdir()
  s <- randomSeqs(c(1500, 2500, 4000))
  fa <- writeFasta(s, file.path(d, "t.fa"))
  expect_identical(SIRAT:::.readThrough("nextera")[1], "CTGTCTCTTATACACATCTCCGAGCCCACGAGACGAACTGAGCGATCT")
  # the read-through of the default profile's adapter
  rt <- SIRAT:::.readThrough(getQualityProfile()$adapter)
  set.seed(1)
  simBulk(fa, c(1, 2, 1), file.path(d, "x"), library.size=4000, truth.in.read.names=TRUE, simulate.sequencing.error=FALSE)
  r1 <- readFastq(file.path(d, "x_R1.fastq.gz"))
  r2 <- readFastq(file.path(d, "x_R2.fastq.gz"))
  h <- parseTruth(r1$id)
  k <- which(h$flen < 150)
  frag <- substring(s[h$tx[k]], h$start[k], h$start[k] + h$flen[k] - 1)
  sense <- h$p1[k] == h$start[k] & r1$seq[k] == paste0(frag, rtFill(rt[1], 150 - h$flen[k]))
  anti <- r1$seq[k] == paste0(revcomp(frag), rtFill(rt[1], 150 - h$flen[k]))
  expect_true(all(sense | anti))
  r2e <- ifelse(sense, paste0(revcomp(frag), rtFill(rt[2], 150 - h$flen[k])), paste0(frag, rtFill(rt[2], 150 - h$flen[k])))
  expect_identical(r2$seq[k], r2e)
  # full-length inserts are unchanged: no adapter in the reads
  expect_false(any(grepl(substr(rt[1], 1, 19), r1$seq[h$flen >= 150 + 19], fixed=TRUE)))
})

test_that("adapters and indexes can be chosen", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "t.fa"))
  rt <- SIRAT:::.readThrough("truseq")
  expect_identical(rt[2], "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTAGATCTCGGTGGTCGCCGTATCATT")
  rt2 <- SIRAT:::.readThrough("truseq", "ACGTACGT+TTGCAAGC")
  expect_identical(rt2, c("AGATCGGAAGAGCACACGTCTGAACTCCAGTCACACGTACGTATCTCGTATGCCGTCTTCTGCTTG", "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGTTTGCAAGCGTGTAGATCTCGGTGGTCGCCGTATCATT"))
  expect_identical(SIRAT:::.readThrough(list(r1="AAA{i7}", r2="CC{i5}T"), "GG+TT"), c("AAAGG", "CCTTT"))
  p <- getQualityProfile("novaseqx-150")
  p$adapter <- "truseq"
  set.seed(2)
  simBulk(fa, c(1, 1, 1), file.path(d, "x"), library.size=500, simulate.sequencing.error=FALSE, read.names="illumina", illumina.header=list(index="ACGTACGT+TTGCAAGC"), quality.profile=p, adapter.dimer.rate=0.2)
  r1 <- readFastq(file.path(d, "x_R1.fastq.gz"))
  expect_true(all(grepl(" 1:N:0:ACGTACGT\\+TTGCAAGC$", r1$id)))
  expect_true(any(r1$seq == rtFill(rt2[1], 150)))
  x <- file.path(d, "y")
  p$adapter <- "other"
  expect_error(simBulk(fa, c(1, 1, 1), x, quality.profile=p), "adapter must be")
  p$adapter <- list(r1="AXA", r2="C")
  expect_error(simBulk(fa, c(1, 1, 1), x, quality.profile=p), "may contain only")
  expect_error(simBulk(fa, c(1, 1, 1), x, adapter.dimer.rate=0.9), "adapter.dimer.rate")
})

test_that("the adapter argument replaces the adapter of the profile", {
  d <- tmpdir()
  s <- randomSeqs(c(1500, 2500, 4000))
  fa <- writeFasta(s, file.path(d, "t.fa"))
  # "profile" (the default) keeps the profile's adapter; "truseq" / "nextera" give the output of a profile object
  # whose adapter was set, for a built-in and an estimated profile
  for (nm in c("novaseqx-150", "novaseqx-150-nextera")) {
    p <- getQualityProfile(nm)
    for (a in c("truseq", "nextera")) {
      q <- p
      q$adapter <- a
      args <- list(fa, c(1, 2, 1), library.size=3000, truth.in.read.names=TRUE, adapter.dimer.rate=0.05, fragment.length="short")
      x <- do.call(runSim, c(list(7, file.path(d, "a")), args, list(quality.profile=nm, adapter=a)))
      y <- do.call(runSim, c(list(7, file.path(d, "b")), args, list(quality.profile=q)))
      expect_identical(x, y)
    }
    x <- runSim(8, file.path(d, "c"), fa, c(1, 2, 1), library.size=2000, quality.profile=nm)
    y <- runSim(8, file.path(d, "e"), fa, c(1, 2, 1), library.size=2000, quality.profile=nm, adapter="profile")
    expect_identical(x, y)
  }
  # read-through and dimers carry the chosen adapter
  set.seed(9)
  simBulk(fa, c(1, 2, 1), file.path(d, "n"), library.size=4000, truth.in.read.names=TRUE, simulate.sequencing.error=FALSE, fragment.length="short", adapter.dimer.rate=0.05, adapter="nextera")
  r1 <- readFastq(file.path(d, "n_R1.fastq.gz"))
  h <- parseTruth(r1$id)
  rt <- SIRAT:::.readThrough("nextera")
  k <- which(h$tx != "dimer" & h$flen < 130)
  expect_true(length(k) > 50)
  expect_true(all(substr(r1$seq[k], h$flen[k] + 1, h$flen[k] + 20) == substr(rt[1], 1, 20)))
  expect_true(all(r1$seq[h$tx == "dimer"] == rtFill(rt[1], 150)))
  est <- getQualityProfile("nextseq2000-66")
  est$name <- "custom"
  expect_no_error(simBulk(fa, c(1, 1, 1), file.path(d, "z"), library.size=100, quality.profile=est, adapter="nextera"))
  expect_error(simBulk(fa, c(1, 1, 1), file.path(d, "z"), adapter="other"), "should be one of")
})

test_that("adapter dimers have the requested rate, without and with molecules", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "t.fa"))
  n <- 20000
  w <- 0.02
  set.seed(3)
  r <- simBulk(fa, c(1, 2, 1), file.path(d, "x"), library.size=n, truth.in.read.names=TRUE, simulate.sequencing.error=FALSE, adapter.dimer.rate=w)
  r1 <- readFastq(file.path(d, "x_R1.fastq.gz"))
  dim <- grepl(":dimer:", r1$id)
  expect_identical(sum(dim), as.integer(attr(r, "adapter.dimers")))
  expect_identical(sum(r$NReads) + sum(dim), as.integer(n))
  expect_lt(abs(mean(dim) - w) / sqrt(w * (1 - w) / n), 4)
  expect_true(all(r1$seq[dim] == rtFill(SIRAT:::.readThrough(getQualityProfile()$adapter)[1], 150)))
  set.seed(4)
  r <- simBulk(fa, c(1, 2, 1), file.path(d, "m"), library.size=n, truth.in.read.names=TRUE, simulate.sequencing.error=FALSE, duplication.rate=0.3, umi.length=8, molecule.table=TRUE, adapter.dimer.rate=w)
  mt <- read.delim(file.path(d, "m_molecules.tsv.gz"))
  r1 <- readFastq(file.path(d, "m_R1.fastq.gz"))
  dim <- grepl(":dimer:", r1$id)
  expect_identical(sum(mt$reads) + sum(dim), as.integer(n))
  expect_identical(sum(dim), as.integer(attr(r, "adapter.dimers")))
  expect_lt(abs(mean(dim) - w) / sqrt(w * (1 - w) / n), 4)
})

test_that("inline UMIs come before a short insert, and output does not depend on threads or order", {
  d <- tmpdir()
  s <- randomSeqs(c(1500, 2500, 4000))
  fa <- writeFasta(s, file.path(d, "t.fa"))
  set.seed(5)
  simBulk(fa, c(1, 1, 1), file.path(d, "u"), library.size=3000, truth.in.read.names=TRUE, simulate.sequencing.error=FALSE, duplication.rate=0.3, umi.length=8, umi.location="R1", umi.spacer="TATA", molecule.table=TRUE, strandedness=1)
  r1 <- readFastq(file.path(d, "u_R1.fastq.gz"))
  h <- parseTruth(r1$id)
  mt <- read.delim(file.path(d, "u_molecules.tsv.gz"), colClasses=c(umi="character"))
  umi <- mt$umi[match(h$mol, mt$molecule)]
  k <- which(h$flen < 138)
  frag <- substring(s[h$tx[k]], h$start[k], h$start[k] + h$flen[k] - 1)
  expect_identical(r1$seq[k], paste0(umi[k], "TATA", frag, rtFill(SIRAT:::.readThrough(getQualityProfile()$adapter)[1], 138 - h$flen[k])))
  run <- function(order, nt, tag) {
    set.seed(6)
    simBulk(fa, c(1, 2, 1), file.path(d, tag), library.size=10001, truth.in.read.names=TRUE, duplication.rate=0.3, read.order=order, adapter.dimer.rate=0.03, optical.duplication.rate=0.05, nthreads=nt)
    lapply(file.path(d, paste0(tag, c("_R1.fastq.gz", "_R2.fastq.gz"))), readFastq)
  }
  c1 <- run("chunk", 1, "c1")
  c3 <- run("chunk", 3, "c3")
  g3 <- run("global", 3, "g3")
  expect_identical(c3, c1)
  key <- function(x) sort(paste(sub("^@R[0-9]+", "", x[[1]]$id), x[[1]]$seq, x[[2]]$seq))
  expect_identical(key(g3), key(c1))
})
