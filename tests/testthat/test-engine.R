test_that("output does not depend on the number of threads", {
	d <- tmpdir()
	fa <- writeFasta(randomSeqs(c(150, 300, 800, 2000, 5000)), file.path(d, "toy.fa"))
	a <- runSim(3, file.path(d, "a"), fa, c(1, 1, 2, 1, 1), library.size=50001, truth.in.read.names=TRUE, quality.profile="nextseq2000-66", nthreads=1)
	expect_identical(length(a$r2), length(a$r1))
	for (nt in unique(nthr(c(2, 4, 7)))) {
		b <- runSim(3, file.path(d, paste0("b", nt)), fa, c(1, 1, 2, 1, 1), library.size=50001, truth.in.read.names=TRUE, quality.profile="nextseq2000-66", nthreads=nt)
		expect_identical(b, a)
	}
})

test_that("chunk boundaries and thread counts at the edges work", {
	d <- tmpdir()
	fa <- writeFasta(randomSeqs(c(600, 900)), file.path(d, "toy.fa"))
	for (N in c(1, 16383, 16384, 16385)) {
		a <- runSim(4, file.path(d, "a"), fa, c(1, 1), library.size=N, quality.profile="nextseq2000-66", nthreads=1)
		b <- runSim(4, file.path(d, "b"), fa, c(1, 1), library.size=N, quality.profile="nextseq2000-66", nthreads=nthr(64))
		expect_identical(b, a)
		expect_identical(length(a$r1), as.integer(4 * N))
		expect_identical(sum(a$res$NReads), as.integer(N))
	}
})

test_that("the output is a valid gzip file for external tools", {
	skip_if(Sys.which("gzip") == "" || Sys.which("sh") == "" || .Platform$OS.type == "windows")
	d <- tmpdir()
	fa <- writeFasta(randomSeqs(c(600, 900)), file.path(d, "toy.fa"))
	set.seed(5)
	simBulk(fa, c(1, 1), file.path(d, "x"), library.size=40000, quality.profile="nextseq2000-66", nthreads=2)
	f <- file.path(d, "x_R1.fastq.gz")
	expect_identical(system2("gzip", c("-t", shQuote(f))), 0L)
	n <- as.integer(system2("sh", c("-c", shQuote(paste("gzip -dc", shQuote(f), "| wc -l"))), stdout=TRUE))
	expect_identical(n, 4L * 40000L)
})

test_that("the compression level changes the file size but not the reads", {
	d <- tmpdir()
	fa <- writeFasta(randomSeqs(c(600, 900)), file.path(d, "toy.fa"))
	a <- runSim(6, file.path(d, "a"), fa, c(1, 1), library.size=5000, quality.profile="nextseq2000-66", compress.level=1)
	for (lv in c(0, 6, 9)) {
		b <- runSim(6, file.path(d, paste0("b", lv)), fa, c(1, 1), library.size=5000, quality.profile="nextseq2000-66", compress.level=lv)
		expect_identical(b, a)
	}
	expect_gt(file.size(file.path(d, "b0_R1.fastq.gz")), file.size(file.path(d, "b9_R1.fastq.gz")))
	expect_error(simBulk(fa, c(1, 1), file.path(d, "x"), compress.level=10), "compress.level")
	expect_error(simBulk(fa, c(1, 1), file.path(d, "x"), compress.level=NA), "compress.level")
})

test_that("a failed run keeps the earlier output files and leaves no partial files", {
	d <- tmpdir()
	s <- randomSeqs(c(600, 900))
	fa <- writeFasta(s, file.path(d, "toy.fa"))
	for (mol in c(FALSE, TRUE)) {
		p <- file.path(d, if (mol) "m" else "b")
		writeLines("old R1", paste0(p, "_R1.fastq.gz"))
		dir.create(paste0(p, "_R2.fastq.gz"))
		expect_error(simBulk(fa, c(1, 1), p, library.size=1000, quality.profile="nextseq2000-66", duplication.rate=if (mol) 0.2 else NULL), "cannot create the output file")
		expect_identical(readLines(paste0(p, "_R1.fastq.gz")), "old R1")
	}
	set.seed(1)
	bcs <- vapply(1:5, function(i) paste(sample(c("A", "C", "G", "T"), 16, TRUE), collapse=""), "")
	m <- matrix(5L, 5, 2, dimnames=list(bcs, names(s)))
	p <- file.path(d, "c")
	writeLines("old R1", paste0(p, "_S1_L001_R1_001.fastq.gz"))
	dir.create(paste0(p, "_S1_L001_R2_001.fastq.gz"))
	expect_error(simCells(fa, m, p, library.size=1000), "cannot create the output file")
	expect_identical(readLines(paste0(p, "_S1_L001_R1_001.fastq.gz")), "old R1")
	p <- file.path(d, "t")
	writeLines("old R1", paste0(p, "_R1.fastq.gz"))
	dir.create(paste0(p, "_molecules.tsv.gz"))
	expect_error(simBulk(fa, c(1, 1), p, library.size=1000, duplication.rate=0.2, molecule.table=TRUE), "cannot create the output file")
	expect_identical(readLines(paste0(p, "_R1.fastq.gz")), "old R1")
	expect_length(list.files(d, "\\.part$"), 0L)
	simBulk(fa, c(1, 1), file.path(d, "b2"), library.size=1000)
	writeLines("old R1", file.path(d, "b2_R1.fastq.gz"))
	simBulk(fa, c(1, 1), file.path(d, "b2"), library.size=1000)
	expect_length(readLines(file.path(d, "b2_R1.fastq.gz")), 4000L)
	expect_length(list.files(d, "\\.part$"), 0L)
	writeLines("mine", file.path(d, "b2_R1.fastq.gz.part"))
	simBulk(fa, c(1, 1), file.path(d, "b2"), library.size=1000)
	expect_identical(readLines(file.path(d, "b2_R1.fastq.gz.part")), "mine")
	expect_identical(list.files(d, "\\.part$"), "b2_R1.fastq.gz.part")
})
