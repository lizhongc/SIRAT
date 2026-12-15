# Quality profiles: built-in profiles, simulation from the chains, estimation, and the defaults.

# Marginal distribution of the quality state at each cycle of one mate under a profile.
profileMarginal <- function(p, mate=1) {
  init <- p[[paste0("init", mate)]]
  tr <- p[[paste0("trans", mate)]]
  K <- length(p$symbols)
  # class probabilities of the mate: margins of the joint table of R1 and R2 classes
  w <- if (mate == 1) rowSums(p$classprob) else colSums(p$classprob)
  out <- matrix(0, p$length, K)
  for (c in seq_along(w)) {
    v <- init[c, ]
    out[1, ] <- out[1, ] + w[c] * v
    for (t in seq_len(p$length - 1)) {
      v <- as.vector(v %*% tr[, , t, c])
      out[t + 1, ] <- out[t + 1, ] + w[c] * v
    }
  }
  out
}

test_that("built-in quality profiles are valid and fix the read length and the adapter", {
  for (nm in c("novaseqx-150", "novaseqx-150-nextera", "novaseqx-100", "novaseq6000-100", "nextseq500-81", "nextseq2000-66")) {
    p <- SIRAT:::.getQualityProfile(nm)
    expect_s3_class(p, "qualityProfile")
    expect_true(p$calibrated)
    expect_equal(sum(p$classprob), 1)
    expect_equal(apply(p$trans1, c(1, 3, 4), sum), array(1, dim(p$trans1)[c(1, 3, 4)]))
    expect_equal(rowSums(p$init2), rep(1, nrow(p$init2)))
    expect_identical(dim(p$classprob), c(nrow(p$init1), nrow(p$init1)))
    expect_true(all(p$error1 >= 0 & p$error1 <= 0.75))
    expect_equal(unname(rowSums(p$subst2)), rep(1, 4))
    expect_true(all(diag(p$subst1) == 0))
  }
  expect_identical(SIRAT:::.getQualityProfile("nextseq500-81")$length, 81L)
  expect_identical(SIRAT:::.getQualityProfile("nextseq2000-66")$length, 66L)
  expect_identical(SIRAT:::.getQualityProfile("novaseqx-100")$length, 100L)
  expect_identical(SIRAT:::.getQualityProfile("novaseq6000-100")$length, 100L)
  expect_identical(SIRAT:::.getQualityProfile("novaseqx-150-nextera")$length, 150L)
  expect_identical(getQualityProfile("novaseqx-150-nextera")$symbols, getQualityProfile("novaseqx-150")$symbols)
  expect_identical(getQualityProfile("novaseqx-100")$symbols, getQualityProfile("novaseqx-150")$symbols)
  expect_identical(getQualityProfile("novaseq6000-100")$symbols, c("#", ",", ":", "F"))
  expect_identical(vapply(c("novaseqx-150", "novaseqx-150-nextera", "novaseqx-100", "novaseq6000-100", "nextseq500-81", "nextseq2000-66"), function(nm) getQualityProfile(nm)$adapter, ""), c("novaseqx-150"="truseq", "novaseqx-150-nextera"="nextera", "novaseqx-100"="truseq", "novaseq6000-100"="truseq", "nextseq500-81"="truseq", "nextseq2000-66"="truseq"))
  expect_identical(getQualityProfile(), SIRAT:::.getQualityProfile("novaseqx-150"))
  expect_output(print(getQualityProfile()), "novaseqx-150")
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(500, 700)), file.path(d, "toy.fa"))
  expect_error(simBulk(fa, c(1, 1), file.path(d, "x"), quality.profile="hiseq"), "must be one of")
  expect_error(simBulk(fa, c(1, 1), file.path(d, "x"), quality.profile=list(a=1)), "built-in profile")
  expect_error(simBulk(fa, c(1, 1), file.path(d, "x"), read.length=100), "unused argument")
  expect_error(simBulk(fa, c(1, 1), file.path(d, "x"), adapter="TruSeq"), "should be one of")
  p <- getQualityProfile("nextseq500-81")
  p$adapter <- NULL
  expect_error(simBulk(fa, c(1, 1), file.path(d, "x"), quality.profile=p), "has no adapter")
  set.seed(1)
  simBulk(fa, c(1, 1), file.path(d, "x"), library.size=50, quality.profile="nextseq2000-66")
  expect_true(all(nchar(readFastq(file.path(d, "x_R2.fastq.gz"))$seq) == 66L))
})

test_that("simulated qualities follow the profile, cycle by cycle, with correlated mates", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500)), file.path(d, "toy.fa"))
  n <- 20000
  for (nm in c("novaseqx-150", "novaseqx-150-nextera", "novaseqx-100", "novaseq6000-100", "nextseq500-81", "nextseq2000-66")) {
    p <- SIRAT:::.getQualityProfile(nm)
    rl <- p$length
    set.seed(3)
    simBulk(fa, c(1, 1), file.path(d, "x"), library.size=n, quality.profile=nm, nthreads=2)
    q1 <- readFastq(file.path(d, "x_R1.fastq.gz"))$qual
    q2 <- readFastq(file.path(d, "x_R2.fastq.gz"))$qual
    st <- matrix(match(strsplit(paste(q1, collapse=""), "")[[1]], p$symbols), ncol=rl, byrow=TRUE)
    mg <- profileMarginal(p, 1)
    for (t in c(1, rl %/% 2, rl)) {
      o <- tabulate(st[, t], length(p$symbols))
      e <- n * mg[t, ]
      ok <- e >= 5
      expect_gt(pchisq(sum((o[ok] - e[ok])^2 / e[ok]), sum(ok) - 1, lower.tail=FALSE), 1e-4)
    }
    m1 <- rowMeans(matrix(p$quality[st], ncol=rl))
    s2 <- matrix(match(strsplit(paste(q2, collapse=""), "")[[1]], p$symbols), ncol=rl, byrow=TRUE)
    m2 <- rowMeans(matrix(p$quality[s2], ncol=rl))
    # the joint class table correlates the mates as in the data (0.70 on NovaSeq X, 0.76 on NextSeq)
    expect_gt(cor(m1, m2), 0.4)
  }
})

test_that("a profile estimated from FASTQ files reproduces their qualities", {
  d <- tmpdir()
  set.seed(4)
  n <- 3000
  # a degrading quality along the read, worse in some reads
  bad <- runif(n) < 0.1
  q <- vapply(seq_len(n), function(i) {
    pr <- if (bad[i]) c(0.2, 0.3, 0.3, 0.2) else c(0.01, 0.04, 0.15, 0.8)
    paste(c(sample(c("#", "-", "9", "I"), 40, TRUE, prob=pr), sample(c("#", "-", "9", "I"), 20, TRUE, prob=rev(pr))), collapse="")
  }, "")
  fq <- file.path(d, c("q_R1.fastq.gz", "q_R2.fastq.gz"))
  for (f in fq) { con <- gzfile(f, "w"); writeLines(paste0("@r", seq_len(n), "\n", strrep("A", 60), "\n+\n", q), con); close(con) }
  expect_message(prof <- estimateQualityProfile(fq[1], fq[2], n=2000), "No adapter found")
  expect_identical(prof$adapter, "nextera")
  expect_identical(prof$symbols, c("#", "-", "9", "I"))
  expect_identical(prof$quality, c(2L, 12L, 24L, 40L))
  expect_false(prof$calibrated)
  fa <- writeFasta(randomSeqs(2000), file.path(d, "t.fa"))
  set.seed(5)
  simBulk(fa, 1, file.path(d, "x"), library.size=5000, quality.profile=prof, fragment.length.mean=170, fragment.length.sd=50, fragment.length.max=500L)
  sq <- readFastq(file.path(d, "x_R1.fastq.gz"))$qual
  qm <- function(s) colMeans(matrix(utf8ToInt(paste(s, collapse="")) - 33L, ncol=60, byrow=TRUE))
  expect_lt(max(abs(qm(sq) - qm(q))), 1.5)
  expect_error(estimateQualityProfile(fq[1], fq[2], n=10), "at least 100")
  expect_error(estimateQualityProfile(fq[1], fq[2], adapter="other"), "adapter must be")
  # the adapter is detected from the reads, or given
  sq <- ifelse(runif(n) < 0.05, paste0(strrep("A", 30), substr("AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC", 1, 30)), strrep("A", 60))
  for (f in fq) { con <- gzfile(f, "w"); writeLines(paste0("@r", seq_len(n), "\n", sq, "\n+\n", q), con); close(con) }
  expect_identical(estimateQualityProfile(fq[1], fq[2], n=2000)$adapter, "truseq")
  expect_identical(estimateQualityProfile(fq[1], fq[2], n=2000, adapter="nextera")$adapter, "nextera")
})

test_that("quality profiles do not depend on threads and work with molecules", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500, 4000)), file.path(d, "t.fa"))
  run <- function(nt, tag) {
    set.seed(6)
    simBulk(fa, c(1, 2, 1), file.path(d, tag), library.size=10001, duplication.rate=0.3, umi.length=8, quality.profile="nextseq500-81", nthreads=nt)
    lapply(file.path(d, paste0(tag, c("_R1.fastq.gz", "_R2.fastq.gz", "_I1.fastq.gz"))), readFastq)
  }
  a <- run(1, "a")
  b <- run(3, "b")
  expect_identical(a, b)
  expect_true(all(nchar(a[[1]]$seq) == 81L))
  expect_true(all(grepl("^[#/6<AE]+$", a[[3]]$qual)))
})

test_that("the defaults simulate 2 x 150 bp reads with the NovaSeq X profile and short inserts", {
  d <- tmpdir()
  fa <- writeFasta(randomSeqs(c(1500, 2500)), file.path(d, "t.fa"))
  set.seed(9)
  simBulk(fa, c(1, 1), file.path(d, "x"), library.size=2000, truth.in.read.names=TRUE)
  r1 <- readFastq(file.path(d, "x_R1.fastq.gz"))
  expect_true(all(nchar(r1$seq) == 150L))
  expect_true(all(grepl("^[#9I-]+$", r1$qual)))
  h <- parseTruth(r1$id)
  # fragment lengths: the short preset, log-normal with mean 180 and sd 70 on 20..500; about 40% shorter than the reads
  expect_true(all(h$flen >= 20 & h$flen <= 500))
  expect_lt(abs(mean(h$flen) - 180), 5)
  expect_lt(abs(sd(h$flen) - 70), 5)
  expect_lt(abs(mean(h$flen < 150) - sum(lenWeights(mu=180, sd=70)[1:130])), 0.04)
})

test_that("a profile from mates of different lengths keeps the shorter mate's qualities past its end", {
  # the cycles past the shorter mate's length had pseudocounts only, so its qualities became uniform there
  d <- tmpdir()
  set.seed(6)
  n <- 2000
  q1 <- rep(strrep("I", 30), n)
  q2 <- vapply(seq_len(n), function(i) paste(sample(c("#", "-", "9", "I"), 60, TRUE), collapse=""), "")
  fq <- file.path(d, c("u_R1.fastq.gz", "u_R2.fastq.gz"))
  con <- gzfile(fq[1], "w"); writeLines(paste0("@r", seq_len(n), "\n", strrep("A", 30), "\n+\n", q1), con); close(con)
  con <- gzfile(fq[2], "w"); writeLines(paste0("@r", seq_len(n), "\n", strrep("A", 60), "\n+\n", q2), con); close(con)
  prof <- suppressMessages(estimateQualityProfile(fq[1], fq[2], n=n))
  expect_identical(prof$length, 60L)
  expect_identical(dimnames(prof$subst1)[[1]], c("A", "C", "G", "T"))
  fa <- writeFasta(randomSeqs(2000), file.path(d, "t.fa"))
  set.seed(7)
  simBulk(fa, 1, file.path(d, "x"), library.size=2000, quality.profile=prof, fragment.length.mean=170, fragment.length.sd=50, fragment.length.max=500L)
  sq <- readFastq(file.path(d, "x_R1.fastq.gz"))$qual
  expect_gt(mean(strsplit(paste(substring(sq, 31, 60), collapse=""), "")[[1]] == "I"), 0.95)
})

test_that("a quality profile with missing, negative or unnormalised values is refused", {
  p0 <- getQualityProfile("novaseqx-150")
  refused <- function(p, what) expect_error(SIRAT:::.getQualityProfile(p), what)
  p <- p0; p$init1[] <- NA; refused(p, "init1")
  p <- p0; p$classprob[] <- 0; refused(p, "classprob")
  p <- p0; p$trans2[1, 1, 1, 1] <- -0.1; p$trans2[1, 2, 1, 1] <- p$trans2[1, 2, 1, 1] + 0.1; refused(p, "trans2")
  p <- p0; p$subst1 <- 2 * p$subst1; refused(p, "subst1")
  p <- p0; p$error1[] <- 5; refused(p, "error rates")
  p <- p0; p$quality <- as.numeric(p$quality) + 0.7; refused(p, "quality values")
  expect_s3_class(SIRAT:::.getQualityProfile(p0), "qualityProfile")
})

test_that("profile estimation ignores a trailing blank line and wants a whole number of reads", {
  d <- tmpdir()
  set.seed(6)
  n <- 300
  q <- vapply(seq_len(n), function(i) paste(sample(c("#", "9", "I"), 30, TRUE), collapse=""), "")
  fq <- file.path(d, c("b_R1.fastq", "b_R2.fastq"))
  writeLines(paste0("@r", seq_len(n), "\n", strrep("A", 30), "\n+\n", q), fq[1])
  writeLines(c(paste0("@r", seq_len(n), "\n", strrep("A", 30), "\n+\n", q), ""), fq[2])
  expect_message(prof <- estimateQualityProfile(fq[1], fq[2], n=200), "No adapter found")
  expect_identical(prof$nreads, 200L)
  expect_error(estimateQualityProfile(fq[1], fq[2], n=200.5), "whole number")
  writeLines(c(paste0("@r", seq_len(n), "\n", strrep("A", 30), "\n+\n", q), "@extra"), fq[2])
  expect_error(estimateQualityProfile(fq[1], fq[2], n=200), "four lines per read")
})
