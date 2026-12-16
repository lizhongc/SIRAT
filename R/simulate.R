.checkBaseline <- function(b) {
	b <- as.data.frame(b, stringsAsFactors = FALSE)
	need <- c("TranscriptID", "GeneID", "Baseline")
	if (!all(need %in% names(b)))
		stop("baseline must be a data frame with columns ", paste(need, collapse = ", "), " (see makeBaseline())")
	if (anyDuplicated(b$TranscriptID))
		stop("baseline has duplicated TranscriptID values")
	if (!is.numeric(b$Baseline) || anyNA(b$Baseline) || any(b$Baseline < 0) || sum(b$Baseline) <= 0)
		stop("'Baseline' values must be non-negative with a positive sum")
	b$Baseline <- b$Baseline / sum(b$Baseline)
	rownames(b) <- NULL
	b
}

simTPM <- function(baseline, group, de = list(DTE = list(prop = 0.05), DTU = list(prop = 0.025), DTUswap = list(prop = 0.025), DTEDTU = list(prop = 0.05)), params = simParams(), library.size = 5e7) {
	if (anyNA(group)) stop("group must not contain NA")
	group <- as.factor(group)
	if (nlevels(group) < 2L) stop("group must have at least two levels")
	n <- length(group)
	b <- .checkBaseline(baseline)
	if (!inherits(params, "simParams")) params <- do.call(simParams, as.list(params))
	if (!is.null(params$duplication.rate))
		stop("params$duplication.rate must be NULL: the PCR of reads is set in simFASTQ() or simBulk()")
	if (any(params$noisy > n)) stop("params$noisy must index samples 1..", n)
	if (!is.numeric(library.size) || any(!is.finite(library.size)) || any(library.size <= 0))
		stop("library.size must be positive and finite")
	if (length(library.size) == 1L) library.size <- rep(library.size, n)
	if (length(library.size) != n) stop("library.size must have one value or one per sample")
	if (any(round(library.size) < 1 | round(library.size) > 999999999))
		stop("library.size must round to a whole number of read pairs from 1 to 999999999")

	rows <- .geneRows(b)
	design <- if (is.data.frame(de)) .checkDesign(de, b, group, rows) else makeDesign(b, group, de)
	app <- .applyDesign(b, group, design, rows)
	m <- app$m
	design <- app$design

	levs <- levels(group)
	lfc <- log2(m / b$Baseline)
	lfc[!is.finite(lfc)] <- 0
	dimnames(lfc) <- list(b$TranscriptID, levs)
	lfcVs <- log2(m[, -1L, drop = FALSE] / m[, 1L])
	lfcVs[!is.finite(lfcVs)] <- 0
	dimnames(lfcVs) <- list(b$TranscriptID, levs[-1L])
	size <- setNames(colSums(m), levs)
	gstat <- matrix("Null", nrow(b), length(levs) - 1L, dimnames = list(b$TranscriptID, levs[-1L]))
	gi <- rows[match(design$GeneID, names(rows))]
	gstat[cbind(unlist(gi), rep(match(design$level, levs[-1L]), lengths(gi)))] <- rep(design$case, lengths(gi))

	mean <- .perMillion(m)
	M <- mean[, as.integer(group), drop = FALSE]
	phi <- .dispersion(M, b$EffectiveLength, library.size, group, b$GeneID, params)
	tpm <- .drawTPM(M, phi)

	reps <- ave(seq_along(group), group, FUN = seq_along)
	samples <- paste(group, paste0("rep", reps), sep = "_")
	dimnames(tpm) <- dimnames(phi) <- list(b$TranscriptID, samples)
	dimnames(mean) <- list(b$TranscriptID, levels(group))
	structure(list(tpm = tpm, mean = mean, phi = phi, group = group, baseline = b, design = design, lfc = lfc, lfcVsFirst = lfcVs, deVsFirst = lfcVs != 0, gene.status = gstat, size = size, library.size = library.size, params = params), class = "simTPM")
}

print.simTPM <- function(x, ...) {
	cat("simTPM: ", nrow(x$tpm), " transcripts x ", ncol(x$tpm), " samples\n", sep = "")
	cat("groups: ", paste0(levels(x$group), " (", tabulate(x$group), ")", collapse = ", "), "\n", sep = "")
	ng <- length(unique(x$baseline$GeneID))
	for (lev in levels(x$group)[-1L]) {
		st <- table(x$design$case[x$design$level == lev])
		cat(lev, " vs ", levels(x$group)[1L], ": ", paste(c(paste(names(st), st, sep = " = "), paste("Null =", ng - sum(st))), collapse = ", "), " genes\n", sep = "")
	}
	invisible(x)
}

simFASTQ <- function(x, transcript.file, output.dir, quality.profile = "novaseqx-150", nthreads = 1, ...) {
	if (!inherits(x, "simTPM")) stop("x must be made by simTPM()")
	set <- intersect(names(list(...)), c("expression.levels", "output.prefix", "library.size", "simplify.transcript.names"))
	if (length(set))
		stop("simFASTQ() sets ", paste(set, collapse = ", "), " itself (from x and output.dir); do not pass ", if (length(set) > 1L) "them" else "it", " in ...")
	n <- ncol(x$tpm)
	sn <- colnames(x$tpm)
	if (any(!nzchar(sn) | grepl("[/\\]", sn) | sn %in% c(".", "..")))
		stop("sample names become file names: they must not be empty, contain '/' or '\\', or be '.' or '..'")

	dir.create(output.dir, showWarnings = FALSE, recursive = TRUE)
	output.dir <- normalizePath(output.dir)

	out.files <- .outputPaths(output.dir)
	settings <- .runSettings(x, quality.profile, list(...))
	done <- .finishedRun(x, out.files, settings)
	if (!is.null(done)) {
		message("Reads already simulated!")
		return(invisible(done))
	}

	contigs <- .readFasta(transcript.file)
	k <- match(rownames(x$tpm), contigs$TranscriptID)
	if (anyNA(k))
		stop(sum(is.na(k)), " simulated transcript(s) are absent from the FASTA")
	info <- contigs[, c("TranscriptID", "Length", "GeneID")]
	rownames(info) <- NULL
	inFasta <- function(x, fill) {
		out <- matrix(fill, nrow(info), ncol(x), dimnames = list(NULL, colnames(x)))
		out[k, ] <- x
		out
	}
	tpm <- inFasta(x$tpm, 0)

	message("Simulating reads...")
	samples <- colnames(tpm)
	prefix <- file.path(output.dir, samples)
	transcript.file <- normalizePath(transcript.file)
	per.tx <- list()
	bg <- NULL
	targets <- data.frame(sample = samples, R1 = paste0(samples, "_R1.fastq.gz"), R2 = paste0(samples, "_R2.fastq.gz"), stringsAsFactors = FALSE)
	for (i in seq_len(n)) {
		res <- simBulk(transcript.file = transcript.file, expression.levels = tpm[, i], output.prefix = prefix[i], library.size = round(x$library.size[i]), quality.profile = quality.profile, simplify.transcript.names = TRUE, nthreads = nthreads, ...)
		for (col in setdiff(names(res), c("TranscriptID", "Length"))) {
			if (is.null(per.tx[[col]]))
				per.tx[[col]] <- matrix(NA, nrow(info), n, dimnames = list(NULL, samples))
			per.tx[[col]][, i] <- res[[col]]
		}
		for (a in c("adapter.dimers", "library.complexity")) {
			if (!is.null(attr(res, a))) targets[i, a] <- attr(res, a)
		}
		b <- attr(res, "background")
		if (!is.null(b)) {
			if (is.null(bg)) bg <- b[c("ID", "source", "Length")]
			bg[[samples[i]]] <- b$NReads
		}
	}
	dots <- list(...)
	if (!is.null(dots$umi.length) && dots$umi.length > 0 && (is.null(dots$umi.location) || match.arg(dots$umi.location, c("I1", "R1", "R2", "header")) == "I1"))
		targets$I1 <- basename(paste0(prefix, "_I1.fastq.gz"))

	message("Saving metadata...")
	genes <- unique(info$GeneID)
	gene <- data.frame(GeneID = genes, stringsAsFactors = FALSE)
	for (lev in colnames(x$gene.status)) {
		st <- ifelse(genes %in% x$baseline$GeneID, "Null", NA)
		d <- x$design[x$design$level == lev, ]
		st[match(d$GeneID, genes)] <- d$case
		gene[[lev]] <- st
	}
	.writeTSV(cbind(info, per.tx$NReads), out.files["counts"])
	.writeTSV(cbind(info, tpm), out.files["tpm"])
	.writeTSV(cbind(info, inFasta(x$lfcVsFirst, NA)), out.files["lfc"])
	.writeTSV(data.frame(TranscriptID = info$TranscriptID, inFasta(x$deVsFirst + 0L, NA), check.names = FALSE), out.files["transcript"])
	.writeTSV(gene, out.files["gene"])
	.writeTSV(x$design, out.files["design"])
	.writeTSV(settings, out.files["settings"])
	if (!is.null(bg)) {
		out.files["background"] <- file.path(output.dir, "background.tsv.gz")
		.writeTSV(bg, out.files["background"])
	}
	for (col in setdiff(names(per.tx), "NReads")) {
		f <- file.path(output.dir, paste0(tolower(col), ".tsv.gz"))
		.writeTSV(cbind(info, per.tx[[col]]), f)
		out.files[tolower(col)] <- f
	}
	.writeTSV(targets, out.files["targets"])
	invisible(out.files)
}

.finishedRun <- function(x, out.files, settings) {
	if (!all(file.exists(out.files))) return(NULL)
	rd <- function(f) utils::read.delim(f, quote = "", comment.char = "", check.names = FALSE, stringsAsFactors = FALSE)
	tg <- utils::read.delim(out.files["targets"], quote = "", comment.char = "", colClasses = "character")
	sn <- colnames(x$tpm)
	if (!all(file.exists(file.path(dirname(out.files[1]), c(tg$R1, tg$R2))))) return(NULL)
	st <- utils::read.delim(out.files["settings"], quote = "", comment.char = "", colClasses = "character")
	same <- identical(tg$sample, sn) && identical(st$setting, settings$setting) && identical(st$value, settings$value)
	if (same) {
		tp <- rd(out.files["tpm"])
		m <- match(rownames(x$tpm), tp$TranscriptID)
		same <- !anyNA(m) && all(sn %in% names(tp)) && isTRUE(all.equal(unname(as.matrix(tp[m, sn])), unname(x$tpm), check.attributes = FALSE))
	}
	if (!same) {
		message("output.dir holds the reads of another simulation; simulating again.")
		return(NULL)
	}
	extra <- c("background", "effectivelength", "noptical", "nmolecules", "nobserved")
	ef <- file.path(dirname(out.files[1]), paste0(extra, ".tsv.gz"))
	names(ef) <- extra
	c(out.files, ef[file.exists(ef)])
}

.runSettings <- function(x, quality.profile, dots) {
	v <- c(list(quality.profile = quality.profile, library.size = round(as.numeric(x$library.size))), dots)
	txt <- vapply(v, function(a) {
		d <- paste(deparse(a, width.cutoff = 500L), collapse = " ")
		if (nchar(d) <= 200L) return(d)
		f <- tempfile()
		on.exit(unlink(f))
		saveRDS(a, f, compress = FALSE)
		paste0("md5:", unname(tools::md5sum(f)))
	}, "")
	data.frame(setting = names(v), value = unname(txt), stringsAsFactors = FALSE)
}

.outputPaths <- function(dest) {
	files <- file.path(dest, c("counts.tsv.gz", "targets.tsv.gz", "tpm.tsv.gz", "transcript.status.tsv.gz", "gene.status.tsv.gz", "lfc.tsv.gz", "design.tsv.gz", "settings.tsv.gz"))
	names(files) <- c("counts", "targets", "tpm", "transcript", "gene", "lfc", "design", "settings")
	files
}

.writeTSV <- function(x, file) {
	con <- gzfile(file, "w")
	on.exit(close(con))
	write.table(x, con, sep = "\t", quote = FALSE, row.names = FALSE, col.names = TRUE)
	invisible(file)
}
