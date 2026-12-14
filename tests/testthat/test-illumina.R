# Illumina (Casava 1.8) read names.

# Split Illumina headers into the name fields and the comment.
splitHeader <- function(id) {
  nm <- sub(" .*", "", sub("^@", "", id))
  f <- do.call(rbind, strsplit(sub("_.*", "", nm), ":"))
  data.frame(name=nm, instrument=f[, 1], run=f[, 2], flowcell=f[, 3], lane=as.integer(f[, 4]), tile=as.integer(f[, 5]), x=as.integer(f[, 6]), y=as.integer(f[, 7]), comment=sub("^[^ ]* ", "", id), stringsAsFactors=FALSE)
}

test_that("Illumina names have the Casava 1.8 format and are unique", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "t.fa"))
  set.seed(1)
  simBulk(fa, c(1, 2, 1), file.path(d, "x"), library.size=30000, read.names="illumina", illumina.header=list(instrument="A00123", run=7, flowcell="HXXXXDSXX", index="ACGTACGT", lanes=2), quality.profile="nextseq2000-66")
  r1 <- readFastq(file.path(d, "x_R1.fastq.gz"))
  r2 <- readFastq(file.path(d, "x_R2.fastq.gz"))
  expect_true(all(grepl("^@A00123:7:HXXXXDSXX:[12]:[12][1-4][0-9]{2}:[0-9]+:[0-9]+ 1:N:0:ACGTACGT$", r1$id)))
  expect_true(all(grepl(" 2:N:0:ACGTACGT$", r2$id)))
  h <- splitHeader(r1$id)
  expect_identical(h$name, splitHeader(r2$id)$name)
  expect_false(anyDuplicated(h$name) > 0)
  # lanes and tiles in file order, coordinates within the NovaSeq-like range
  expect_identical(h$lane, sort(h$lane))
  expect_true(all(tapply(h$tile, h$lane, function(t) !is.unsorted(t))))
  expect_true(all(h$x >= 1000 & h$x <= 32000 & h$y >= 1000 & h$y <= 37000))
  expect_identical(as.vector(table(h$lane)), c(15000L, 15000L))
  expect_true(all(table(h$lane, h$tile) >= 1000 | table(h$lane, h$tile) == 0))
})

test_that("Illumina names change only the headers, and carry the truth in the comment", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "t.fa"))
  for (mol in c(FALSE, TRUE)) {
    run <- function(rn, tag) {
      set.seed(2)
      args <- list(fa, c(1, 2, 1), file.path(d, tag), library.size=5000, truth.in.read.names=TRUE, read.names=rn)
      if (mol) args <- c(args, list(duplication.rate=0.3, umi.length=6))
      do.call(simBulk, args)
      f <- file.path(d, paste0(tag, c("_R1.fastq.gz", "_R2.fastq.gz")))
      list(r1=readFastq(f[1]), r2=readFastq(f[2]))
    }
    s <- run("simple", "s")
    i <- run("illumina", "i")
    expect_identical(i$r1$seq, s$r1$seq)
    expect_identical(i$r2$qual, s$r2$qual)
    tr <- sub("^tx=([^;]*);p1=([0-9]+);p2=([0-9]+);f=([0-9]+)(;m=([0-9]+))?$", "\\1:\\2:\\3:\\4\\5", sub("^[^ ]* [^ ]* ", "", i$r1$id))
    tr <- sub(";m=", ":m", tr)
    expect_identical(tr, sub("^@R[0-9]+:", "", s$r1$id))
  }
})

test_that("Illumina names work with the global order, the I1 read and threads", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "t.fa"))
  run <- function(order, nt, tag) {
    set.seed(3)
    simBulk(fa, c(1, 2, 1), file.path(d, tag), library.size=20001, truth.in.read.names=TRUE, duplication.rate=0.3, umi.length=8, read.order=order, read.names="illumina", quality.profile="nextseq2000-66", nthreads=nt)
    f <- file.path(d, paste0(tag, c("_R1.fastq.gz", "_R2.fastq.gz", "_I1.fastq.gz")))
    lapply(f, readFastq)
  }
  c1 <- run("chunk", 1, "c1")
  c3 <- run("chunk", 3, "c3")
  g1 <- run("global", 1, "g1")
  g3 <- run("global", 3, "g3")
  expect_identical(c3, c1)
  expect_identical(g3, g1)
  for (x in list(c1, g1)) {
    h <- splitHeader(x[[1]]$id)
    expect_false(anyDuplicated(h$name) > 0)
    expect_identical(sub(" .*", "", x[[3]]$id), sub(" .*", "", x[[1]]$id))
    expect_true(all(grepl(" 3:N:0:1( |$)", x[[3]]$id)))
  }
  # the same read pairs in both orders, and the same coordinates position by position
  key <- function(x) sort(paste(sub("^[^ ]* [^ ]* ", "", x[[1]]$id), x[[1]]$seq, x[[2]]$seq))
  expect_identical(key(g1), key(c1))
  expect_identical(sub(" .*", "", g1[[1]]$id), sub(" .*", "", c1[[1]]$id))
})

test_that("Illumina header settings are checked", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "t.fa"))
  x <- file.path(d, "x")
  expect_error(simBulk(fa, c(1, 1, 1), x, read.names="illumina", illumina.header=list(instrument="A B")), "instrument")
  expect_error(simBulk(fa, c(1, 1, 1), x, read.names="illumina", illumina.header=list(lane=2)), "illumina.header")
  expect_error(simBulk(fa, c(1, 1, 1), x, read.names="illumina", illumina.header=list(lanes=9)), "lanes")
  expect_error(simBulk(fa, c(1, 1, 1), x, read.names="illumina", illumina.header=list(index="AC:GT")), "index")
  expect_error(simBulk(fa, c(1, 1, 1), x, read.names="illumina", illumina.header=list(run=0)), "run")
  expect_error(simBulk(fa, c(1, 1, 1), x, read.names="other"), "should be one of")
})

test_that("lanes get near-equal shares of the reads", {
  d <- tmpdir()
  s <- randomSeqs(c(1500, 2500))
  fa <- writeFasta(s, file.path(d, "t.fa"))
# 8 lanes, 10 read pairs: every lane is used, with 1 or 2 read pairs, in order
  x <- file.path(d, "x")
  simBulk(fa, c(1, 1), x, library.size=10, read.names="illumina", illumina.header=list(lanes=8), quality.profile="nextseq2000-66")
  lane <- as.integer(vapply(strsplit(readFastq(paste0(x, "_R1.fastq.gz"))$id, ":"), `[`, "", 4))
  expect_identical(lane, c(1L, 1L, 2L, 3L, 4L, 5L, 5L, 6L, 7L, 8L))
# droplet lane files: 3 lanes of 1000 reads hold 333 or 334 reads each
  set.seed(1)
  bcs <- vapply(1:5, function(i) paste(sample(c("A", "C", "G", "T"), 16, TRUE), collapse=""), "")
  m <- matrix(20L, 5, 2, dimnames=list(bcs, names(s)))
  for (ord in c("chunk", "global")) {
    p <- file.path(d, ord)
    simCells(fa, m, p, library.size=1000, illumina.header=list(lanes=3), read.order=ord)
    n <- vapply(1:3, function(l) length(readFastq(sprintf("%s_S1_L%03d_R1_001.fastq.gz", p, l))$id), 0L)
    expect_identical(n, c(334L, 333L, 333L))
  }
})
