# Droplet single-cell libraries: simCells() with the 10x 3' v3 and Drop-seq layouts.

cellSetup <- function(d, ncell=40, seed=1) {
  s <- randomSeqs(c(500, 1200, 3000, 150), seed)
  fa <- writeFasta(s, file.path(d, "t.fa"))
  set.seed(seed)
  bcs <- vapply(seq_len(ncell), function(i) paste(sample(c("A", "C", "G", "T"), 16, TRUE), collapse=""), "")
  m <- matrix(rpois(ncell * 4, 20), ncell, 4, dimnames=list(bcs, names(s)))
  list(fa=fa, seq=s, m=m)
}

truthOf <- function(x) {
  cm <- sub(".* cb=", "", x[seq(1, length(x), 4)])
  data.frame(cb=sub(";.*", "", cm), umi=sub(".*;umi=([^;]*);.*", "\\1", cm), tx=sub(".*;tx=([^;]*);.*", "\\1", cm), s=sub(".*;s=([^;]*);.*", "\\1", cm), tso=grepl(";tso=1;", cm, fixed=TRUE), m=as.integer(sub(".*;m=([0-9]+).*", "\\1", cm)), seq=x[seq(2, length(x), 4)], stringsAsFactors=FALSE)
}

test_that("a 10x library has the right files, reads and truth", {
  d <- tmpdir()
  cs <- cellSetup(d)
  set.seed(2)
  r <- simCells(cs$fa, cs$m, file.path(d, "x"), library.size=20000, truth.in.read.names=TRUE, molecule.table=TRUE, illumina.header=list(lanes=2, index="ACGTACGT"), nthreads=2)
  expect_setequal(list.files(d, pattern="^x_"), c(paste0("x_S1_L00", rep(1:2, each=3), "_", c("R1", "R2", "I1"), "_001.fastq.gz"), "x_molecules.tsv.gz"))
  expect_identical(r$cells$molecules, as.integer(rowSums(cs$m)))
  expect_identical(r$transcripts$molecules, as.integer(colSums(cs$m)))
  expect_identical(sum(r$cells$reads), 20000L)
  expect_identical(sum(r$transcripts$reads), 20000L)
  expect_identical(sum(r$cells$observed), sum(r$transcripts$observed))
  r1 <- readLines(file.path(d, "x_S1_L001_R1_001.fastq.gz"))
  r2 <- readLines(file.path(d, "x_S1_L001_R2_001.fastq.gz"))
  i1 <- readLines(file.path(d, "x_S1_L001_I1_001.fastq.gz"))
  expect_identical(length(r1) / 4, 10000)
  expect_true(all(nchar(r1[seq(2, length(r1), 4)]) == 28L))
  expect_true(all(nchar(r2[seq(2, length(r2), 4)]) == 91L))
  expect_true(all(nchar(i1[seq(2, length(i1), 4)]) == 8L))
  expect_true(all(grepl("^@SIRAT:1:FC00001:1:", r1[seq(1, length(r1), 4)])))
  expect_identical(sub(" .*", "", r1[seq(1, length(r1), 4)]), sub(" .*", "", r2[seq(1, length(r2), 4)]))
  t1 <- truthOf(r1)
  t2 <- truthOf(r2)
  expect_identical(t1[, 1:5], t2[, 1:5])
  # R1 = barcode + UMI, up to sequencing errors; R2 = the transcript from s bases before its end, poly-A past it
  expect_gt(mean(substr(t1$seq, 1, 16) == t1$cb), 0.9)
  expect_gt(mean(substr(t1$seq, 17, 28) == t1$umi), 0.9)
  k <- which(!t2$tso)[1:300]
  L <- nchar(cs$seq)[match(t2$tx[k], names(cs$seq))]
  st <- L - as.integer(t2$s[k]) + 1
  ref <- vapply(seq_along(k), function(i) { x <- substr(cs$seq[t2$tx[k[i]]], st[i], st[i] + 90); paste0(x, strrep("A", 91 - nchar(x))) }, "")
  match <- mapply(function(a, b) mean(strsplit(a, "")[[1]] == strsplit(b, "")[[1]]), t2$seq[k], ref)
  expect_gt(mean(match), 0.99)
  expect_true(all(as.integer(t2$s) <= nchar(cs$seq)[match(t2$tx, names(cs$seq))]))
  tso <- t2$tso
  expect_lt(abs(mean(tso) - 0.036), 0.01)
  expect_gt(mean(startsWith(t2$seq[tso], "AAGCAGTGGTATCAACGCAGAGTACATGGG")), 0.85)
  expect_gt(mean(substr(t2$seq[tso], 1, 27) == "AAGCAGTGGTATCAACGCAGAGTACAT"), 0.9)
  # molecule table and duplicates
  mt <- read.delim(file.path(d, "x_molecules.tsv.gz"), colClasses=c(umi="character"))
  expect_identical(nrow(mt), sum(cs$m))
  expect_identical(sum(mt$reads), 20000L)
  expect_identical(sum(mt$reads > 0), sum(r$cells$observed))
  expect_identical(r$duplication, 1 - sum(mt$reads > 0) / 20000)
  # mean copies E[(1 + eta)^12] with eta ~ Beta of mean 0.8 and sd 0.15 (the default spread)
  k <- 0.8 * 0.2 / 0.15^2 - 1
  expect_lt(abs(mean(mt$copies) / mean((1 + rbeta(2e5, 0.8 * k, 0.2 * k))^12) - 1), 0.05)
  t1b <- truthOf(readLines(file.path(d, "x_S1_L002_R1_001.fastq.gz")))
  expect_identical(sort(unique(c(t1$m, t1b$m))), sort(mt$molecule[mt$reads > 0]))
  expect_identical(as.integer(table(factor(c(t1$m, t1b$m), levels=mt$molecule))), mt$reads)
})

test_that("Drop-seq layout, no index read, sparse input, and thread independence", {
  d <- tmpdir()
  cs <- cellSetup(d)
  bcs <- substr(rownames(cs$m), 1, 12)
  rownames(cs$m) <- bcs
  sm <- Matrix::Matrix(cs$m, sparse=TRUE)
  set.seed(3)
  r <- simCells(cs$fa, sm, file.path(d, "d"), library.size=5000, quality.profile="nextseq-dropseq", nthreads=1)
  expect_identical(list.files(d, pattern="^d_"), c("d_S1_L001_R1_001.fastq.gz", "d_S1_L001_R2_001.fastq.gz"))
  r1 <- readLines(file.path(d, "d_S1_L001_R1_001.fastq.gz"))
  r2 <- readLines(file.path(d, "d_S1_L001_R2_001.fastq.gz"))
  expect_true(all(nchar(r1[seq(2, length(r1), 4)]) == 20L))
  expect_true(all(nchar(r2[seq(2, length(r2), 4)]) == 50L))
  expect_true(all(strsplit(paste(r2[seq(4, length(r2), 4)][1:200], collapse=""), "")[[1]] %in% getQualityProfile("nextseq-dropseq")$symbols))
  expect_identical(r$cells$molecules, as.integer(rowSums(cs$m)))
  set.seed(3)
  simCells(cs$fa, cs$m, file.path(d, "e"), library.size=5000, quality.profile="nextseq-dropseq", nthreads=4)
  files <- c("_S1_L001_R1_001.fastq.gz", "_S1_L001_R2_001.fastq.gz")
  expect_identical(unname(tools::md5sum(file.path(d, paste0("e", files)))), unname(tools::md5sum(file.path(d, paste0("d", files)))))
})

test_that("simCells checks its input", {
  d <- tmpdir()
  cs <- cellSetup(d)
  expect_error(simCells(cs$fa, unname(cs$m), file.path(d, "x")), "row names")
  m2 <- cs$m
  colnames(m2)[1] <- "nope"
  expect_error(simCells(cs$fa, m2, file.path(d, "x")), "not transcripts")
  m3 <- cs$m
  rownames(m3)[1] <- "ACGT"
  expect_error(simCells(cs$fa, m3, file.path(d, "x")), "16 bases")
  expect_error(simCells(cs$fa, cs$m, file.path(d, "x"), read2.length=200), "unused argument")
  expect_error(simCells(cs$fa, cs$m, file.path(d, "x"), start.dist=1:10), "unused argument")
  expect_error(simCells(cs$fa, cs$m, file.path(d, "s"), library.size=1000, quality.profile="nextseq500-81"), "built-in droplet profiles")

  # only the built-in droplet profiles: no profile objects, no other protocol argument
  expect_error(simCells(cs$fa, cs$m, file.path(d, "x"), quality.profile=getQualityProfile("novaseq-10x")), "built-in droplet profiles")
  expect_error(simCells(cs$fa, cs$m, file.path(d, "x"), quality.profile="indrop"), "built-in droplet profiles")
  expect_error(simCells(cs$fa, cs$m, file.path(d, "x"), protocol="dropseq"), "unused argument")
  expect_error(simBulk(cs$fa, c(1, 1, 1, 1), file.path(d, "x"), quality.profile="novaseq-10x"), "droplet profile")
})

test_that("moleculesFromCounts places each gene on one transcript", {
  counts <- matrix(c(3, 0, 5, 2, 0, 1), 2, 3, dimnames=list(c("AAAA", "CCCC"), c("G1", "G2", "G3")))
  tx2gene <- c(T1a="G1", T1b="G1", T2="G2", T3="G3")
  m <- moleculesFromCounts(counts, tx2gene)
  expect_s4_class(m, "dgCMatrix")
  expect_identical(colnames(m), c("T1a", "T2", "T3"))
  expected <- counts
  dimnames(expected) <- list(c("AAAA", "CCCC"), c("T1a", "T2", "T3"))
  expect_identical(as.matrix(m), expected)
  m2 <- moleculesFromCounts(Matrix::Matrix(counts, sparse=TRUE), tx2gene, canonical=c("T1b", "T9"))
  expect_identical(colnames(m2), c("T1b", "T2", "T3"))
  expect_identical(sum(m2), sum(counts))
  expect_error(moleculesFromCounts(counts, c(T1a="G1")), "not in tx2gene")
  expect_error(moleculesFromCounts(unname(counts), tx2gene), "row names")
})

test_that("the global read order writes the same reads in a global shuffle", {
  d <- tmpdir()
  cs <- cellSetup(d)
  set.seed(7)
  simCells(cs$fa, cs$m, file.path(d, "c"), library.size=20000, truth.in.read.names=TRUE, illumina.header=list(lanes=2), nthreads=2)
  set.seed(7)
  r <- simCells(cs$fa, cs$m, file.path(d, "g"), library.size=20000, truth.in.read.names=TRUE, illumina.header=list(lanes=2), read.order="global", nthreads=2)
  set.seed(7)
  simCells(cs$fa, cs$m, file.path(d, "h"), library.size=20000, truth.in.read.names=TRUE, illumina.header=list(lanes=2), read.order="global", nthreads=1)
  files <- paste0("_S1_L00", rep(1:2, each=3), "_", c("R1", "R2", "I1"), "_001.fastq.gz")
  expect_identical(unname(tools::md5sum(file.path(d, paste0("g", files)))), unname(tools::md5sum(file.path(d, paste0("h", files)))))
  expect_length(list.files(tempdir(), pattern="sirat_bucket"), 0L)
  readLanes <- function(p, mate) do.call(rbind, lapply(1:2, function(l) truthOf(readLines(file.path(d, paste0(p, "_S1_L00", l, "_", mate, "_001.fastq.gz"))))))
  c1 <- readLanes("c", "R1")
  g1 <- readLanes("g", "R1")
  c2 <- readLanes("c", "R2")
  g2 <- readLanes("g", "R2")
  expect_identical(nrow(g1), 20000L)
  key <- function(a, b) sort(paste(a$m, a$s, a$seq, b$seq))
  expect_identical(key(c1, c2), key(g1, g2))
  expect_false(identical(g2$seq, c2$seq))
  # the head of the files is a random sample of the molecules in the global order only
  nm1 <- max(c1$m[1:2000])
  expect_lt(nm1, sum(cs$m))
  expect_true(all(c1$m[1:2000] <= nm1))
  expect_gt(mean(g1$m[1:2000] > nm1), 0.1)
  # Illumina names: consecutive wells, the lane of the file
  n1 <- readLines(file.path(d, "g_S1_L002_R1_001.fastq.gz"))[seq(1, 40000, 4)]
  expect_true(all(grepl("^@SIRAT:1:FC00001:2:", n1)))
  expect_identical(sum(r$cells$reads), 20000L)
})

test_that("PCR errors are inherited by the reads of a molecule", {
  d <- tmpdir()
  cs <- cellSetup(d)
  set.seed(8)
  simCells(cs$fa, cs$m, file.path(d, "p"), library.size=20000, simulate.sequencing.error=FALSE, truth.in.read.names=TRUE)
  t0 <- truthOf(readLines(file.path(d, "p_S1_L001_R1_001.fastq.gz")))
  expect_true(all(substr(t0$seq, 17, 28) == t0$umi))
  set.seed(8)
  simCells(cs$fa, cs$m, file.path(d, "q"), library.size=20000, simulate.sequencing.error=FALSE, truth.in.read.names=TRUE, pcr.error.rate=0.001, molecule.table=TRUE)
  t1 <- truthOf(readLines(file.path(d, "q_S1_L001_R1_001.fastq.gz")))
  t2 <- truthOf(readLines(file.path(d, "q_S1_L001_R2_001.fastq.gz")))
  umi <- substr(t1$seq, 17, 28)
  bad <- umi != t1$umi
  expect_gt(mean(bad), 0.02)
  expect_lt(mean(bad), 0.5)
  expect_true(all(nchar(umi) == 12L))
  # a substitution, never a shift: most differing UMIs differ in one or two bases
  nd <- mapply(function(a, b) sum(strsplit(a, "")[[1]] != strsplit(b, "")[[1]]), umi[bad][1:300], t1$umi[bad][1:300])
  expect_gt(mean(nd <= 2), 0.9)
  # reads of one molecule share a lineage: the same wrong UMI recurs within a molecule more often than between
  byMol <- split(umi[bad], t1$m[bad])
  byMol <- byMol[lengths(byMol) > 1]
  expect_gt(mean(vapply(byMol, function(u) any(duplicated(u)), NA)), 0.3)
  # cDNA bases: a small fraction of mismatches to the reference, none without PCR errors
  k <- which(!t2$tso)[1:500]
  L <- nchar(cs$seq)[match(t2$tx[k], names(cs$seq))]
  st <- L - as.integer(t2$s[k]) + 1
  ref <- vapply(seq_along(k), function(i) { x <- substr(cs$seq[t2$tx[k[i]]], st[i], st[i] + 90); paste0(x, strrep("A", 91 - nchar(x))) }, "")
  mm <- mapply(function(a, b) sum(strsplit(a, "")[[1]] != strsplit(b, "")[[1]]), t2$seq[k], ref)
  expect_gt(sum(mm), 0)
  expect_lt(mean(mm) / 91, 0.05)
  expect_error(simCells(cs$fa, cs$m, file.path(d, "x"), pcr.error.rate=0.5), "pcr.error.rate")
  expect_error(simCells(cs$fa, cs$m, file.path(d, "x"), read.order="random"), "should be one of")
})

test_that("the profile fixes the protocol: v2 writes barcode, UMI and poly-T in read 1; nuclei a 90-base read 2", {
  d <- tmpdir()
  cs <- cellSetup(d)
  set.seed(9)
  r <- simCells(cs$fa, cs$m, file.path(d, "v"), library.size=6000, quality.profile="novaseq-10x-v2", truth.in.read.names=TRUE, simulate.sequencing.error=FALSE)
  expect_setequal(list.files(d, pattern="^v_"), paste0("v_S1_L001_", c("R1", "R2", "I1"), "_001.fastq.gz"))
  r1 <- readLines(file.path(d, "v_S1_L001_R1_001.fastq.gz"))
  r2 <- readLines(file.path(d, "v_S1_L001_R2_001.fastq.gz"))
  t1 <- truthOf(r1)
  expect_true(all(nchar(t1$seq) == 28L))
  expect_true(all(nchar(t1$umi) == 10L))
  expect_true(all(substr(t1$seq, 1, 16) == t1$cb))
  expect_true(all(substr(t1$seq, 17, 26) == t1$umi))
  expect_true(all(substr(t1$seq, 27, 28) == "TT"))
  expect_true(all(nchar(r2[seq(2, length(r2), 4)]) == 91L))
  t2 <- truthOf(r2)
  expect_lt(abs(mean(t2$tso) - 0.027), 0.01)
  p <- getQualityProfile("novaseq-10x-v2")
  expect_identical(c(p$length1, p$length2), c(28L, 91L))
  expect_length(p$start.dist, 1000L)
  expect_identical(r$protocol, "10x-v2")
  # the nuclei profile: protocol 10x-v3, a 90-base read 2
  set.seed(10)
  r3 <- simCells(cs$fa, cs$m, file.path(d, "n"), library.size=2000, quality.profile="novaseq-10x-nuclei")
  expect_identical(r3$protocol, "10x-v3")
  x <- readLines(file.path(d, "n_S1_L001_R2_001.fastq.gz"), n=2)
  expect_identical(nchar(x[2]), 90L)
})

test_that("loadDroplets gives Poisson multiplets, empties with ambient molecules, collisions and a truth table", {
  set.seed(11)
  pool <- matrix(rpois(2000 * 20, 30), 2000, 20, dimnames=list(paste0("c", 1:2000), paste0("T", 1:20)))
  lab <- rep(c("A", "B"), 1000)
  d <- loadDroplets(pool, droplets=20000, ambient.fraction=0.02, labels=lab)
  tr <- d$droplets
  expect_s4_class(d$molecules, "dgCMatrix")
  expect_identical(rownames(d$molecules), tr$barcode)
  expect_identical(colnames(d$molecules), colnames(pool))
  expect_true(all(nchar(tr$barcode) == 16L))
  expect_false(anyDuplicated(tr$barcode) > 0)
  expect_identical(sum(tr$cells), 2000L)
  # multiplet rate about lambda / 2 = 0.05 among occupied droplets; empties carry ambient only
  occ <- tr[tr$cells > 0, ]
  expect_lt(abs(mean(occ$type == "multiplet") - 0.05), 0.02)
  expect_true(all(tr$type[tr$cells == 0] == "empty"))
  expect_true(all(tr$ambient[tr$type == "empty"] > 0))
  expect_lt(abs(sum(tr$ambient) / sum(d$molecules) - 0.02), 0.002)
  # molecules of a barcode = its cells' rows + ambient
  k <- which(tr$type == "multiplet")[1]
  ids <- strsplit(tr$cell.ids[k], ",")[[1]]
  expect_identical(as.integer(sum(d$molecules[k, ])), as.integer(sum(pool[ids, ]) + tr$ambient[k]))
  s <- which(tr$type == "singlet")[1]
  expect_identical(as.integer(sum(d$molecules[s, ])), as.integer(sum(pool[tr$cell.ids[s], ]) + tr$ambient[s]))
  expect_identical(tr$heterotypic[k], length(unique(lab[match(ids, rownames(pool))])) > 1L)
  expect_true(all(is.na(tr$heterotypic[tr$cells == 0])))
  expect_equal(sum(d$molecules), sum(pool) + sum(tr$ambient))
  # no ambient: no empties; sampling with replacement beyond the pool
  d0 <- loadDroplets(pool, cells.loaded=3000, droplets=20000, ambient.fraction=0)
  expect_true(all(d0$droplets$type != "empty"))
  expect_identical(sum(d0$droplets$cells), 3000L)
  expect_identical(sum(d0$droplets$ambient), 0L)
  # a small whitelist forces collisions: barcodes unique, cells merged
  dw <- loadDroplets(pool, droplets=20000, ambient.fraction=0, barcodes=.randomBarcodesForTest(300))
  expect_false(anyDuplicated(dw$droplets$barcode) > 0)
  expect_identical(sum(dw$droplets$cells), 2000L)
  expect_gt(max(dw$droplets$cells), 2L)
  expect_error(loadDroplets(unname(pool)), "row names")
  expect_error(loadDroplets(pool, labels=lab[1:10]), "labels")
  expect_error(loadDroplets(pool, barcodes=c("ACGT", "ACGTA")), "one length")
  # the matrix feeds simCells
  set.seed(12)
  dd <- loadDroplets(pool[1:40, ], droplets=400, ambient.fraction=0.01)
  d <- tmpdir()
  cs <- cellSetup(d)
  colnames(dd$molecules) <- rep(colnames(cs$m), 5)[1:20]
  m2 <- as.matrix(dd$molecules)[, 1:4]
  r <- simCells(cs$fa, m2, file.path(d, "ld"), library.size=3000)
  expect_identical(r$cells$barcode, dd$droplets$barcode)
})

test_that("optical copies in simCells repeat the previous read and sit next to it", {
  d <- tmpdir()
  cs <- cellSetup(d)
  for (order in c("chunk", "global")) {
    set.seed(13)
    r <- simCells(cs$fa, cs$m, file.path(d, order), library.size=10000, optical.duplication.rate=0.1, truth.in.read.names=TRUE, molecule.table=TRUE, read.order=order, illumina.header=list(lanes=2))
    expect_true(all(c("optical") %in% names(r$cells)))
    expect_identical(sum(r$cells$optical), sum(r$transcripts$optical))
    expect_lt(abs(sum(r$cells$optical) / 10000 - 0.1), 0.02)
    r2 <- readLines(file.path(d, paste0(order, "_S1_L001_R2_001.fastq.gz")))
    t2 <- truthOf(r2)
    nm <- r2[seq(1, length(r2), 4)]
    opt <- grepl(";opt=1", nm)
    k <- which(opt)
    k <- k[k > 1]                      # the first read of the lane-2 file may be a copy of the last read of lane 1
    mol <- as.integer(sub(".*;m=([0-9]+).*", "\\1", nm))
    expect_true(all(mol[k] == mol[k - 1] & t2$s[k] == t2$s[k - 1] & t2$tx[k] == t2$tx[k - 1]))
    # neighbouring well: same tile and row, the next well in x (wells are filled in snake order)
    tile <- function(x) sub("^@[^:]+:[0-9]+:[^:]+:[0-9]+:([0-9]+):.*", "\\1", x)
    xx <- function(x) as.integer(sub("^@[^:]+:[0-9]+:[^:]+:[0-9]+:[0-9]+:([0-9]+):.*", "\\1", x))
    yy <- function(x) as.integer(sub("^@[^:]+:[0-9]+:[^:]+:[0-9]+:[0-9]+:[0-9]+:([0-9]+) .*", "\\1", x))
    same <- tile(nm[k]) == tile(nm[k - 1]) & yy(nm[k]) == yy(nm[k - 1]) & abs(xx(nm[k]) - xx(nm[k - 1])) < 2000
    expect_gt(mean(same), 0.95)
    mt <- read.delim(file.path(d, paste0(order, "_molecules.tsv.gz")), colClasses=c(umi="character"))
    expect_true("optical" %in% names(mt))
    expect_identical(sum(mt$optical), sum(r$cells$optical))
    expect_identical(sum(mt$reads), 10000L)
  }
  expect_error(simCells(cs$fa, cs$m, file.path(d, "x"), optical.duplication.rate=0.6), "optical.duplication.rate")
})

test_that("simCells survives an extreme PCR efficiency sd and keeps forked runs apart", {
  d <- tmpdir()
  cs <- cellSetup(d)
  set.seed(4)
  r <- simCells(cs$fa, cs$m, file.path(d, "x"), library.size=5000, pcr.efficiency=0.5, pcr.efficiency.sd=0.4999)
  expect_identical(sum(r$cells$reads), 5000L)
  skip_on_os("windows")
  run <- function(i) {
    set.seed(i)
    simCells(cs$fa, cs$m, file.path(d, paste0("f", i)), library.size=1e5, read.order="global")
    unname(tools::md5sum(file.path(d, paste0("f", i, "_S1_L001_R2_001.fastq.gz"))))
  }
  forked <- parallel::mclapply(1:2, function(i) tryCatch(run(i), error=conditionMessage), mc.cores=2)
  expect_identical(forked, lapply(1:2, run))
})

test_that("loadDroplets keeps the ambient share at any loading and makes barcodes of the given length", {
  set.seed(13)
  pool <- matrix(rpois(1000 * 20, 30), 1000, 20, dimnames=list(paste0("c", 1:1000), paste0("T", 1:20)))
  for (nc in c(1000, 5000, 10000)) {
    d <- loadDroplets(pool, cells.loaded=nc, ambient.fraction=0.05)
    expect_lt(abs(sum(d$droplets$ambient) / sum(d$molecules) - 0.05), 0.005)
  }
  expect_error(loadDroplets(pool, ambient.fraction=1), "ambient.fraction")
  expect_error(loadDroplets(pool, barcode.length=40), "barcode.length")
  set.seed(14)
  dd <- loadDroplets(pool[1:40, ], droplets=400, barcode.length=12)
  expect_true(all(nchar(dd$droplets$barcode) == 12L))
  d <- tmpdir()
  cs <- cellSetup(d)
  colnames(dd$molecules) <- rep(colnames(cs$m), 5)[1:20]
  r <- simCells(cs$fa, as.matrix(dd$molecules)[, 1:4], file.path(d, "ds"), library.size=2000, quality.profile="nextseq-dropseq")
  expect_identical(r$cells$barcode, dd$droplets$barcode)
})

test_that("simCells is reproducible: the same seed gives the same files, another seed other files", {
  d <- tmpdir()
  cs <- cellSetup(d)
  run <- function(seed, tag, nt) {
    set.seed(seed)
    r <- simCells(cs$fa, cs$m, file.path(d, tag), library.size=20000, molecule.table=TRUE, truth.in.read.names=TRUE, pcr.error.rate=1e-4, optical.duplication.rate=0.05, nthreads=nt)
    list(res=r, md5=unname(tools::md5sum(file.path(d, paste0(tag, c("_S1_L001_R1_001.fastq.gz", "_S1_L001_R2_001.fastq.gz", "_S1_L001_I1_001.fastq.gz", "_molecules.tsv.gz"))))))
  }
  a <- run(21, "a", 1)
  expect_identical(run(21, "b", 2), a)
  b <- run(22, "c", 1)
  expect_false(any(b$md5[1:2] == a$md5[1:2]))
})

test_that("simplified transcript names and gzipped FASTA files work in simBulk and simCells", {
  d <- tmpdir()
  s <- randomSeqs(c(800, 900, 1000))
  fa <- writeFasta(s, file.path(d, "t.fa"), headers=paste0(names(s), "|gene", 1:3, " extra"))
  set.seed(23)
  r <- simBulk(fa, c(1, 2, 1), file.path(d, "b"), library.size=500, simplify.transcript.names=TRUE, truth.in.read.names=TRUE)
  expect_identical(r$TranscriptID, names(s))
  expect_true(all(sub("^@R[0-9]+:([^:]+):.*", "\\1", readFastq(file.path(d, "b_R1.fastq.gz"))$id) %in% names(s)))
  m <- matrix(5L, 2, 3, dimnames=list(c("ACGTACGTACGTACGT", "TTTTACGTACGTACGT"), names(s)))
  set.seed(23)
  r <- simCells(fa, m, file.path(d, "c"), library.size=500, simplify.transcript.names=TRUE)
  expect_identical(r$transcripts$TranscriptID, names(s))
  expect_error(simCells(fa, m, file.path(d, "c"), library.size=500), "not transcripts")
  # gzip
  plain <- writeFasta(s, file.path(d, "p.fa"))
  gz <- gzfile(file.path(d, "p.fa.gz"), "w")
  writeLines(readLines(plain), gz)
  close(gz)
  a <- runSim(24, file.path(d, "pl"), plain, c(1, 2, 1), library.size=2000)
  b <- runSim(24, file.path(d, "gz"), file.path(d, "p.fa.gz"), c(1, 2, 1), library.size=2000)
  expect_identical(b, a)
})

test_that("TSO reads start like the other reads, except the profile's share at the 5' end", {
  d <- tmpdir()
  s <- randomSeqs(c(3000, 4000), 5)   # longer than the start distribution (1000), so only 5' TSO reads have s = L
  fa <- writeFasta(s, file.path(d, "t.fa"))
  set.seed(5)
  bcs <- vapply(1:20, function(i) paste(sample(c("A", "C", "G", "T"), 16, TRUE), collapse=""), "")
  m <- matrix(200L, 20, 2, dimnames=list(bcs, names(s)))
  set.seed(6)
  simCells(fa, m, file.path(d, "x"), library.size=40000, truth.in.read.names=TRUE, simulate.sequencing.error=FALSE)
  t2 <- truthOf(readLines(file.path(d, "x_S1_L001_R2_001.fastq.gz")))
  L <- nchar(s)[match(t2$tx, names(s))]
  st <- as.integer(t2$s)
  five <- t2$tso & st == L
  f5 <- getQualityProfile("novaseq-10x")$tso.5prime
  expect_lt(abs(mean(five[t2$tso]) - f5), 0.03)
  expect_true(all(st[!t2$tso] <= 1000))
  # the other TSO reads take their start from the same distribution as the anchored reads
  expect_gt(suppressWarnings(ks.test(st[t2$tso & !five], st[!t2$tso])$p.value), 1e-4)
  # read 2 of a TSO read: oligo, GGG, then the transcript from position L - s + 1 (A past the end)
  k <- which(t2$tso)[1:200]
  ref <- vapply(k, function(i) { x <- substr(s[t2$tx[i]], L[i] - st[i] + 1, L[i] - st[i] + 61); paste0(x, strrep("A", 61 - nchar(x))) }, "")
  expect_true(all(substr(t2$seq[k], 1, 30) == "AAGCAGTGGTATCAACGCAGAGTACATGGG"))
  expect_identical(substr(t2$seq[k], 31, 91), ref)
})
