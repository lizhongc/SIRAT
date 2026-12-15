# Background reads (intronic, intergenic, rRNA) from a background FASTA: shares, weights, strand and truth.

# transcripts T1 (gene G1) and T2 (gene G2); background: the pre-mRNA of G1 and G2 (listing their transcripts), one
# intergenic segment and one rRNA, with the shares in the first header line
bgSetup <- function(d, shares="intronic=0.2 intergenic=0.1 rRNA=0.05", seed=1) {
  s <- randomSeqs(c(1500, 2500, 6000, 9000, 8000, 4000), seed)
  fa <- writeFasta(s[1:2], file.path(d, "tx.fa"), headers=c("T1.1|G1|x|x|T1-201|g1|1500|pc|", "T2.1|G2|x|x|T2-201|g2|2500|pc|"))
  bg <- file.path(d, "bg.fa.gz")
  con <- gzfile(bg, "w")
  writeLines(c(paste0(">#shares ", shares),
    ">intronic.G1 g1 chr1:1001-7000:+ T1.1", s[3],
    ">intronic.G2 g2 chr2:1-9000:- T2.1", s[4],
    ">intergenic.chr3.1 chr3:1-8000", s[5],
    ">rRNA.R1 45S", s[6]), con)
  close(con)
  list(fa=fa, bg=bg, seq=s)
}
bgTruth <- function(prefix) {
  x <- readLines(paste0(prefix, "_R1.fastq.gz"))
  h <- parseTruth(x[seq(1, length(x), 4)])
  h$src <- ifelse(grepl("^intronic\\.", h$tx), "intronic", ifelse(grepl("^intergenic\\.", h$tx), "intergenic", ifelse(grepl("^rRNA\\.", h$tx), "rRNA", "transcript")))
  h$seq <- x[seq(2, length(x), 4)]
  h
}

test_that("without a background the output is unchanged", {
  d <- tmpdir()
  b <- bgSetup(d)
  a1 <- runSim(1, file.path(d, "a"), b$fa, c(1, 1), library.size=3000, truth.in.read.names=TRUE)
  a2 <- runSim(1, file.path(d, "b"), b$fa, c(1, 1), library.size=3000, truth.in.read.names=TRUE, background=NULL)
  expect_identical(a2, a1)
})

test_that("the background sources take their shares of the library", {
  d <- tmpdir()
  b <- bgSetup(d)
  set.seed(2)
  r <- simBulk(b$fa, c(1, 1), file.path(d, "x"), library.size=40000, truth.in.read.names=TRUE, simulate.sequencing.error=FALSE, background=b$bg)
  h <- bgTruth(file.path(d, "x"))
  sh <- table(factor(h$src, c("transcript", "intronic", "intergenic", "rRNA"))) / nrow(h)
  expect_lt(max(abs(sh - c(0.65, 0.2, 0.1, 0.05))), 0.01)
  # the transcript table holds the transcripts only; the background reads are in an attribute
  expect_identical(r$TranscriptID, c("T1.1|G1|x|x|T1-201|g1|1500|pc|", "T2.1|G2|x|x|T2-201|g2|2500|pc|"))
  bgr <- attr(r, "background")
  expect_identical(bgr$ID, c("intronic.G1", "intronic.G2", "intergenic.chr3.1", "rRNA.R1"))
  expect_identical(bgr$source, c("intronic", "intronic", "intergenic", "rRNA"))
  expect_identical(sum(r$NReads) + sum(bgr$NReads), 40000L)
  # a background read is the sequence of its record at the truth positions
  s <- setNames(unname(b$seq[3:6]), c("intronic.G1", "intronic.G2", "intergenic.chr3.1", "rRNA.R1"))
  k <- which(h$src != "transcript" & h$flen >= 150 & h$p1 < h$p2)[1:200]
  expect_identical(h$seq[k], unname(substr(s[h$tx[k]], h$p1[k], h$p1[k] + 149)))
})

test_that("intronic reads follow the expression of the listed transcripts and the record length", {
  d <- tmpdir()
  b <- bgSetup(d, "intronic=0.4 intergenic=0 rRNA=0")
  set.seed(3)
  r <- simBulk(b$fa, c(3, 1), file.path(d, "x"), library.size=40000, simulate.sequencing.error=FALSE, background=b$bg)
  bgr <- attr(r, "background")
  n <- bgr$NReads[bgr$source == "intronic"]
  w <- c(3, 1) * c(6000, 9000)          # expression of the listed transcript x length (approximately the effective length)
  expect_lt(abs(n[1] / sum(n) - w[1] / sum(w)), 0.02)
  expect_identical(bgr$NReads[bgr$source != "intronic"], c(0L, 0L))
  # a gene whose transcripts are not expressed gets no intronic reads
  set.seed(4)
  r <- simBulk(b$fa, c(1, 0), file.path(d, "y"), library.size=5000, simulate.sequencing.error=FALSE, background=b$bg)
  expect_identical(attr(r, "background")$NReads[2], 0L)
})

test_that("intronic and rRNA reads follow strandedness; intergenic reads take both strands", {
  d <- tmpdir()
  b <- bgSetup(d, "intronic=0.3 intergenic=0.3 rRNA=0.3")
  for (mol in c(FALSE, TRUE)) {
    set.seed(5)
    args <- list(b$fa, c(1, 1), file.path(d, "x"), library.size=30000, truth.in.read.names=TRUE, simulate.sequencing.error=FALSE, strandedness=1, background=b$bg)
    if (mol) args$duplication.rate <- 0.2
    do.call(simBulk, args)
    h <- bgTruth(file.path(d, "x"))
    h <- h[h$flen > 150, ]
    sense <- c(tapply(h$p1 < h$p2, h$src, mean))
    expect_equal(unname(sense[c("intronic", "rRNA", "transcript")]), c(1, 1, 1))
    expect_lt(abs(sense[["intergenic"]] - 0.5), 0.03)
  }
})

test_that("background output is thread-invariant, also with molecules and the global order", {
  d <- tmpdir()
  b <- bgSetup(d)
  a <- runSim(6, file.path(d, "a"), b$fa, c(1, 2), library.size=30001, truth.in.read.names=TRUE, background=b$bg, nthreads=1)
  c4 <- runSim(6, file.path(d, "c"), b$fa, c(1, 2), library.size=30001, truth.in.read.names=TRUE, background=b$bg, nthreads=4)
  expect_identical(c4, a)
  g1 <- runSim(7, file.path(d, "g1"), b$fa, c(1, 2), library.size=30001, background=b$bg, duplication.rate=0.3, umi.length=8, read.order="global", nthreads=1)
  g3 <- runSim(7, file.path(d, "g3"), b$fa, c(1, 2), library.size=30001, background=b$bg, duplication.rate=0.3, umi.length=8, read.order="global", nthreads=3)
  expect_identical(g3, g1)
})

test_that("the background file is checked", {
  d <- tmpdir()
  b <- bgSetup(d)
  expect_error(simBulk(b$fa, c(1, 1), file.path(d, "x"), background=file.path(d, "none.fa.gz")), "background")
  bad <- function(lines) { f <- tempfile(tmpdir=d, fileext=".fa"); writeLines(lines, f); f }
  expect_error(simBulk(b$fa, c(1, 1), file.path(d, "x"), background=bad(c(">intronic.G1 g1 chr1:1-10:+ T1.1", "ACGT"))), "shares")
  expect_error(simBulk(b$fa, c(1, 1), file.path(d, "x"), background=bad(c(">#shares intronic=0.6 intergenic=0.3 rRNA=0.2", ">rRNA.R1", strrep("ACGT", 100)))), "less than 1")
  expect_error(simBulk(b$fa, c(1, 1), file.path(d, "x"), background=bad(c(">#shares intronic=0.1 intergenic=0 rRNA=0", ">exon.X1", strrep("ACGT", 100)))), "intronic, intergenic or rRNA")
  expect_error(simBulk(b$fa, c(1, 1), file.path(d, "x"), background=bad(c(">#shares intronic=0.1 intergenic=0 rRNA=0", ">intronic.G9 g9 chr1:1-400:+ T9.1", strrep("ACGT", 100)))), "no transcript")
})

test_that("a '>#' header is an ordinary record, so intronic weights follow the right transcripts", {
  # before, scanFasta and simBulk skipped a '>#' record, while the intronic weights were matched against
  # all headers, so every transcript after it took the expression of its neighbour
  d <- tmpdir()
  b <- bgSetup(d)
  s <- randomSeqs(c(800, 1500, 2500), seed=3)
  fa <- writeFasta(s, file.path(d, "tx2.fa"), headers=c("#x.1|G0|x|x|X-201|g0|800|pc|", "T1.1|G1|x|x|T1-201|g1|1500|pc|", "T2.1|G2|x|x|T2-201|g2|2500|pc|"))
  expect_identical(scanFasta(fa, simplify.transcript.names=TRUE)$TranscriptID, c("#x.1", "T1.1", "T2.1"))
  w <- SIRAT:::.readBackground(b$bg, fa, c(5, 1, 9))
  expect_identical(w$weight, c(1, 9, 1, 1))
  set.seed(3)
  r <- simBulk(fa, c(5, 1, 9), file.path(d, "x"), library.size=2000, simplify.transcript.names=TRUE, background=b$bg)
  expect_identical(r$TranscriptID, c("#x.1", "T1.1", "T2.1"))
})
