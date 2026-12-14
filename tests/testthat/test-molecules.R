# Library molecules, PCR amplification, duplicates, UMIs and read order.

test_that("PCR copy numbers and duplicates follow the model", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "toy.fa"))
  N <- 100000
  set.seed(2)
  r <- simBulk(fa, c(1, 2, 1), file.path(d, "x"), library.size=N, truth.in.read.names=TRUE, simulate.sequencing.error=FALSE, duplication.rate=0.3, molecule.table=TRUE, quality.profile="nextseq2000-66", nthreads=2)
  C <- attr(r, "library.complexity")
  expect_identical(sum(r$NReads), as.integer(N))
  expect_identical(sum(r$NMolecules), as.integer(C))
  mt <- read.delim(file.path(d, "x_molecules.tsv.gz"))
  expect_identical(names(mt), c("molecule", "transcript", "start", "length", "strand", "umi", "efficiency", "copies", "types", "reads"))
  a <- 1.8
  expect_lt(abs(mean(mt$copies) / a^12 - 1), 0.01)
  expect_lt(abs(var(mt$copies) / mean(mt$copies)^2 / (0.2 * (1 - a^-12) / a) - 1), 0.05)
  x <- mt$copies / sum(mt$copies)
  pred <- 1 - sum(1 - (1 - x)^N) / N
  expect_lt(abs((1 - sum(r$NObserved) / N) - pred), 0.005)
  h <- parseTruth(readFastq(file.path(d, "x_R1.fastq.gz"))$id)
  tab <- table(h$mol)
  expect_identical(as.integer(tab[as.character(mt$molecule[mt$reads > 0])]), mt$reads[mt$reads > 0])
  expect_identical(sum(mt$reads > 0), sum(r$NObserved))
})

test_that("duplication.rate gives the requested duplication", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "toy.fa"))
  set.seed(3)
  r <- simBulk(fa, c(1, 2, 1), file.path(d, "x"), library.size=100000, simulate.sequencing.error=FALSE, duplication.rate=0.3, quality.profile="nextseq2000-66", nthreads=2)
  expect_lt(abs((1 - sum(r$NObserved) / 1e5) - 0.3), 0.01)
  expect_true(attr(r, "library.complexity") > 0)
})

test_that("variable PCR efficiency has the requested moments and needs more molecules for the same duplication", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "toy.fa"))
  dup <- function(sd) {
    set.seed(4)
    r <- simBulk(fa, c(1, 1, 1), file.path(d, "x"), library.size=60000, simulate.sequencing.error=FALSE, duplication.rate=0.3, pcr.efficiency.sd=sd, molecule.table=TRUE, quality.profile="nextseq2000-66", nthreads=2)
    mt <- read.delim(file.path(d, "x_molecules.tsv.gz"))
    c(dup=1 - sum(r$NObserved) / 6e4, C=attr(r, "library.complexity"), m=mean(mt$efficiency), s=sd(mt$efficiency))
  }
  a <- dup(0)
  b <- dup(0.1)
  expect_identical(unname(a[c("m", "s")]), c(0.8, 0))
  expect_lt(abs(b[["m"]] - 0.8), 0.003)
  expect_lt(abs(b[["s"]] - 0.1), 0.003)
  expect_lt(abs(a[["dup"]] - 0.3), 0.01)
  expect_lt(abs(b[["dup"]] - 0.3), 0.01)
  expect_gt(b[["C"]], 1.1 * a[["C"]])
})

test_that("PCR errors reach the expected fraction of read bases", {
  d <- tmpdir()
  s <- randomSeqs(c(1500, 2500, 4000))
  fa <- writeFasta(s, file.path(d, "toy.fa"))
  eps <- 1e-3
  set.seed(5)
  simBulk(fa, c(1, 1, 1), file.path(d, "x"), library.size=30000, truth.in.read.names=TRUE, simulate.sequencing.error=FALSE, duplication.rate=0.3, pcr.error.rate=eps, strandedness=1, fragment.length.min=150, fragment.length.mean=300, fragment.length.sd=60, nthreads=2)
  r1 <- readFastq(file.path(d, "x_R1.fastq.gz"))
  h <- parseTruth(r1$id)
  mm <- unlist(strsplit(r1$seq, "")) != unlist(strsplit(substring(s[h$tx], h$p1, h$p1 + 149), ""))
  hc <- 1 - (1 - 0.8 * eps / 1.8)^12
  expect_lt(abs(mean(mm) / hc - 1), 0.1)
})

test_that("PCR errors keep their rate on long templates with a high error rate", {
  # (1 - eps)^len underflows for eps = 0.1 and len > ~7070; the substitution count must stay Bin(len, eps)
  d <- tmpdir()
  s <- randomSeqs(c(8000, 8200))
  fa <- writeFasta(s, file.path(d, "toy.fa"))
  eps <- 0.1
  set.seed(8)
  simBulk(fa, c(1, 1), file.path(d, "x"), library.size=3000, truth.in.read.names=TRUE, simulate.sequencing.error=FALSE, duplication.rate=0.3, pcr.cycles=2L, pcr.error.rate=eps, strandedness=1, fragment.length.min=7200, fragment.length.max=7900, fragment.length.mean=7500, fragment.length.sd=150)
  r1 <- readFastq(file.path(d, "x_R1.fastq.gz"))
  h <- parseTruth(r1$id)
  mm <- unlist(strsplit(r1$seq, "")) != unlist(strsplit(substring(s[h$tx], h$p1, h$p1 + 149), ""))
  hc <- 1 - (1 - 0.8 * eps / 1.8)^2
  expect_lt(abs(mean(mm) / hc - 1), 0.15)
})

test_that("UMIs are placed as requested and collide as expected", {
  d <- tmpdir()
  s <- randomSeqs(c(1500, 2500, 4000))
  fa <- writeFasta(s, file.path(d, "toy.fa"))
  for (loc in c("I1", "R1", "R2", "header")) {
    set.seed(6)
    simBulk(fa, c(1, 1, 1), file.path(d, loc), library.size=1500, truth.in.read.names=TRUE, simulate.sequencing.error=FALSE, duplication.rate=0.3, umi.length=10, umi.location=loc, umi.spacer=if (loc %in% c("R1", "R2")) "TATA" else "", molecule.table=TRUE, strandedness=1, fragment.length.min=150, fragment.length.mean=300, fragment.length.sd=60)
    mt <- read.delim(file.path(d, paste0(loc, "_molecules.tsv.gz")), colClasses=c(umi="character"))
    r1 <- readFastq(file.path(d, paste0(loc, "_R1.fastq.gz")))
    r2 <- readFastq(file.path(d, paste0(loc, "_R2.fastq.gz")))
    h <- parseTruth(r1$id)
    umi <- mt$umi[match(h$mol, mt$molecule)]
    if (loc == "I1") {
      i1 <- readFastq(file.path(d, "I1_I1.fastq.gz"))
      expect_identical(i1$seq, umi)
      expect_identical(i1$id, r1$id)
    }
    if (loc == "R1") {
      expect_true(all(substr(r1$seq, 1, 14) == paste0(umi, "TATA")))
      expect_true(all(substring(r1$seq, 15, 150) == substring(s[h$tx], h$p1, h$p1 + 135)))
    }
    if (loc == "R2") {
      expect_true(all(substr(r2$seq, 1, 14) == paste0(umi, "TATA")))
      expect_true(all(substring(r2$seq, 15, 150) == revcomp(substring(s[h$tx], h$p2, h$p2 + 135))))
    }
    if (loc == "header") {
      expect_identical(sub(".*_", "", r1$id), umi)
    }
    expect_false(file.exists(file.path(d, paste0(loc, "_I1.fastq.gz"))) && loc != "I1")
  }
  set.seed(7)
  simBulk(fa, c(1, 1, 1), file.path(d, "c"), library.size=1000, simulate.sequencing.error=FALSE, umi.length=4, molecule.table=TRUE)
  mt <- read.delim(file.path(d, "c_molecules.tsv.gz"), colClasses=c(umi="character"))
  expect_lt(abs(length(unique(mt$umi)) - 256 * (1 - (1 - 1/256)^1000)), 6)
})

test_that("strand marking follows the mixture model", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "toy.fa"))
  # inserts longer than the 66-bp reads, so that a sense pair has p1 < p2
  for (ss in c(-0.8, 0)) {
    set.seed(9)
    simBulk(fa, c(1, 2, 1), file.path(d, "x"), library.size=40000, truth.in.read.names=TRUE, simulate.sequencing.error=FALSE, duplication.rate=0.3, molecule.table=TRUE, strandedness=ss, fragment.length.min=100, quality.profile="nextseq2000-66", nthreads=2)
    mt <- read.delim(file.path(d, "x_molecules.tsv.gz"))
    h <- parseTruth(readFastq(file.path(d, "x_R1.fastq.gz"))$id)
    h$sense <- h$p1 < h$p2
    h$mark <- mt$strand[match(h$mol, mt$molecule)]
    # share of strand-marked molecules is |s|, all marked with the sign of s
    expect_false(any(mt$strand == "+"))
    if (ss == 0) expect_true(all(mt$strand == "."))
    else expect_lt(abs(mean(mt$strand == "-") - 0.8) / sqrt(0.16 / nrow(mt)), 4)
    # marked molecules: every read antisense; unmarked: each read sense with probability 1/2
    expect_true(all(!h$sense[h$mark == "-"]))
    u <- h[h$mark == ".", ]
    expect_lt(abs(mean(u$sense) - 0.5) / sqrt(0.25 / nrow(u)), 4)
    # unmarked molecule with r reads: all reads in one orientation with probability 2^(1 - r)
    r <- table(u$mol)
    same <- tapply(u$sense, u$mol, function(x) length(unique(x)) == 1)[names(r)]
    k <- r >= 2
    e <- 2^(1 - as.integer(r[k]))
    expect_lt(abs(sum(same[k]) - sum(e)) / sqrt(sum(e * (1 - e))), 4)
  }
})

test_that("output does not depend on threads, and global order only reorders the reads", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "toy.fa"))
  run <- function(order, nt, tag) {
    set.seed(8)
    r <- simBulk(fa, c(1, 2, 1), file.path(d, tag), library.size=40001, truth.in.read.names=TRUE, duplication.rate=0.3, umi.length=8, pcr.error.rate=1e-4, pcr.efficiency.sd=0.05, read.order=order, molecule.table=TRUE, strandedness=-0.9, quality.profile="nextseq2000-66", nthreads=nt)
    f <- file.path(d, paste0(tag, c("_R1.fastq.gz", "_R2.fastq.gz", "_I1.fastq.gz")))
    list(res=r, r1=readFastq(f[1]), r2=readFastq(f[2]), i1=readFastq(f[3]), mt=readLines(file.path(d, paste0(tag, "_molecules.tsv.gz"))))
  }
  c1 <- run("chunk", 1, "c1")
  c3 <- run("chunk", 3, "c3")
  g1 <- run("global", 1, "g1")
  g3 <- run("global", 3, "g3")
  expect_identical(c3, c1)
  expect_identical(g3, g1)
  key <- function(x) sort(paste(sub("^@R[0-9]+", "", x$r1$id), x$r1$seq, x$r2$seq, x$i1$seq, x$r1$qual))
  expect_identical(key(g1), key(c1))
  expect_identical(g1$res, c1$res)
  expect_identical(sub(":.*", "", g1$r1$id), sprintf("@R%09d", 0:40000))
  expect_length(list.files(tempdir(), pattern="^sirat_bucket"), 0)
})

test_that("molecule options are checked", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "toy.fa"))
  x <- file.path(d, "x")
  expect_error(simBulk(fa, c(1, 1, 1), x, umi.length=40), "umi.length")
  expect_error(simBulk(fa, c(1, 1, 1), x, umi.length=32, umi.location="R1", umi.spacer=strrep("T", 34), quality.profile="nextseq2000-66"), "too short")
  expect_error(simBulk(fa, c(1, 1, 1), x, umi.length=8, umi.spacer="AXT"), "umi.spacer")
  expect_error(simBulk(fa, c(1, 1, 1), x, duplication.rate=0.3, pcr.efficiency.sd=0.5), "pcr.efficiency.sd")
  expect_error(simBulk(fa, c(1, 1, 1), x, duplication.rate=0.3, pcr.cycles=40), "pcr.cycles")
  expect_error(simBulk(fa, c(1, 1, 1), x, duplication.rate=1.2), "duplication.rate")
  expect_error(simBulk(fa, c(1, 1, 1), x, umi.location="I2"), "should be one of")
})

test_that("runs in forked processes keep their temporary files apart", {
  skip_on_os("windows")
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "toy.fa"))
  run <- function(i) {
    set.seed(i)
    simBulk(fa, c(1, i, 1), file.path(d, paste0("f", i)), library.size=1e5, read.order="global", quality.profile="nextseq2000-66")
    unname(tools::md5sum(file.path(d, paste0("f", i, c("_R1.fastq.gz", "_R2.fastq.gz")))))
  }
  forked <- parallel::mclapply(1:2, function(i) tryCatch(run(i), error=conditionMessage), mc.cores=2)
  expect_identical(forked, lapply(1:2, run))
  expect_length(list.files(tempdir(), pattern="^siratbk"), 0)
})

test_that("an extreme PCR efficiency sd does not stall the binomial sampler", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "toy.fa"))
  set.seed(9)
  r <- simBulk(fa, c(1, 1, 1), file.path(d, "y"), library.size=1e4, duplication.rate=0.3, pcr.efficiency=0.5, pcr.efficiency.sd=0.4999, quality.profile="nextseq2000-66")
  expect_identical(sum(r$NReads), 10000L)
})

test_that("a duplication rate needing more molecules than an R integer is refused early", {
  # per-source molecule counts are C integers: more than 2^31 - 1 molecules would overflow
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500)), file.path(d, "toy.fa"))
  expect_error(SIRAT:::.complexityForDuplication(0.01, 999999999, 12L, 0.8, 0, 0), "more than the 2147483647 supported")
  expect_error(simBulk(fa, c(1, 1), file.path(d, "x"), library.size=999999999, duplication.rate=0.01), "more than the 2147483647 supported")
  expect_false(file.exists(file.path(d, "x_R1.fastq.gz")))
})
