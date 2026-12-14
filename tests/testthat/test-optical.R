# Optical duplicates: copies of the previous cluster in the neighbouring well.

# Name fields and truth comment of Illumina headers with truth.
parseOptical <- function(id) {
  nm <- sub(" .*", "", sub("^@", "", id))
  f <- do.call(rbind, strsplit(sub("_.*", "", nm), ":"))
  cm <- sub("^[^ ]* [^ ]* ", "", id)
  data.frame(tile=paste(f[, 4], f[, 5]), x=as.integer(f[, 6]), y=as.integer(f[, 7]),
             tx=sub("^tx=([^;]*);.*", "\\1", cm), p1=sub(".*;p1=([0-9]+).*", "\\1", cm), p2=sub(".*;p2=([0-9]+).*", "\\1", cm),
             mol=ifelse(grepl(";m=", cm), sub(".*;m=([0-9]+).*", "\\1", cm), NA), opt=grepl(";opt=1", cm), stringsAsFactors=FALSE)
}

checkCopies <- function(h, seq) {
  k <- which(h$opt)
  expect_true(all(k > 1))
  # a copy repeats the template of the read pair before it (a copy may follow a copy)
  expect_identical(h$tx[k], h$tx[k - 1])
  expect_identical(h$p1[k], h$p1[k - 1])
  expect_identical(h$p2[k], h$p2[k - 1])
  expect_identical(h$mol[k], h$mol[k - 1])
  expect_identical(seq[k], seq[k - 1])
  # same tile, neighbouring well (within Picard's distance for patterned flow cells), except at tile ends
  same <- h$tile[k] == h$tile[k - 1]
  expect_gt(mean(same), 0.99)
  d <- sqrt((h$x[k] - h$x[k - 1])^2 + (h$y[k] - h$y[k - 1])^2)
  expect_true(all(d[same] < 2500))
}

test_that("optical copies have the requested rate and sit next to their source", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "t.fa"))
  n <- 40000
  w <- 0.05
  set.seed(1)
  r <- simBulk(fa, c(1, 2, 1), file.path(d, "x"), library.size=n, truth.in.read.names=TRUE, simulate.sequencing.error=FALSE, read.names="illumina", optical.duplication.rate=w)
  r1 <- readFastq(file.path(d, "x_R1.fastq.gz"))
  h <- parseOptical(r1$id)
  expect_identical(sum(r$NReads), as.integer(n))
  expect_identical(sum(r$NOptical), sum(h$opt))
  expect_lt(abs(mean(h$opt) - w) / sqrt(w * (1 - w) / n), 4)
  checkCopies(h, r1$seq)
  expect_identical(as.vector(table(factor(h$tx[h$opt], levels=r$TranscriptID))), r$NOptical)
})

test_that("optical copies work with molecules, the global order and threads", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "t.fa"))
  run <- function(order, nt, tag) {
    set.seed(2)
    r <- simBulk(fa, c(1, 2, 1), file.path(d, tag), library.size=30001, truth.in.read.names=TRUE, simulate.sequencing.error=FALSE, duplication.rate=0.3, umi.length=8, strandedness=0, read.order=order, read.names="illumina", molecule.table=TRUE, optical.duplication.rate=0.1, nthreads=nt)
    f <- file.path(d, paste0(tag, c("_R1.fastq.gz", "_R2.fastq.gz", "_molecules.tsv.gz")))
    list(res=r, r1=readFastq(f[1]), r2=readFastq(f[2]), mt=read.delim(f[3]))
  }
  c1 <- run("chunk", 1, "c1")
  c3 <- run("chunk", 3, "c3")
  g1 <- run("global", 1, "g1")
  g3 <- run("global", 3, "g3")
  expect_identical(c3, c1)
  expect_identical(g3, g1)
  for (x in list(c1, g1)) {
    h <- parseOptical(x$r1$id)
    checkCopies(h, x$r1$seq)
    # strandedness 0: unmarked molecules, but a copy keeps the orientation of its source
    k <- which(h$opt)
    expect_identical(x$r2$seq[k], x$r2$seq[k - 1])
    expect_true("optical" %in% names(x$mt))
    expect_identical(sum(x$mt$optical), sum(h$opt))
    expect_identical(sum(x$mt$reads), 30001L)
    expect_identical(as.integer(table(factor(h$mol, levels=x$mt$molecule))), x$mt$reads)
    expect_identical(sum(x$res$NOptical), sum(h$opt))
  }
  # the same read pairs in both orders
  key <- function(x) sort(paste(sub("^[^ ]* [^ ]* ", "", x$r1$id), x$r1$seq, x$r2$seq))
  expect_identical(key(g1), key(c1))
})

test_that("optical.duplication.rate is checked", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "t.fa"))
  x <- file.path(d, "x")
  expect_error(simBulk(fa, c(1, 1, 1), x, optical.duplication.rate=0.8), "optical.duplication.rate")
  expect_error(simBulk(fa, c(1, 1, 1), x, optical.duplication.rate=-0.1), "optical.duplication.rate")
})
