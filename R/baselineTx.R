.readQuant <- function(dir, ignore.after.bar = TRUE) {
	if (!is.character(dir) || !length(dir)) stop("'dir' must be directories or quant.sf files")
	files <- unlist(lapply(dir, function(d) {
		if (dir.exists(d)) return(list.files(d, pattern = "^quant\\.sf$", recursive = TRUE, full.names = TRUE))
		if (file.exists(d)) return(d)
		stop("'", d, "' does not exist")
	}))
	if (!length(files))
		stop("no 'quant.sf' files found under ", paste0("'", dir, "'", collapse = ", "))
	message("Found ", length(files), " quant.sf file(s)")

	cols <- c("Name", "EffectiveLength", "NumReads")
	read_one <- function(f) {
		q <- read.delim(f, stringsAsFactors = FALSE)
		if (!all(cols %in% names(q)))
			stop("'", f, "' is not a salmon quant.sf (needs ", paste(cols, collapse = ", "), ")")
		id <- if (isTRUE(ignore.after.bar)) sub("\\|.*$", "", q$Name) else q$Name
		if (anyDuplicated(id))
			stop("duplicated transcript IDs in '", f, "'")
		if (!(sum(q$NumReads) > 0))
			stop("'", f, "' has no reads (all NumReads zero)")
		list(id = id, name = q$Name, reads = q$NumReads, efflen = q$EffectiveLength)
	}

	parts <- lapply(files, read_one)
	ids <- parts[[1L]]$id
	pick <- function(what) {
		m <- vapply(parts, function(p) {
			if (!setequal(p$id, ids))
				stop("quant.sf files do not share the same transcript set")
			p[[what]][match(ids, p$id)]
		}, numeric(length(ids)))
		matrix(m, length(ids), dimnames = list(ids, NULL))
	}
	list(transcript = ids, name = parts[[1L]]$name, reads = pick("reads"), efflen = pick("efflen"))
}

.builtin <- data.frame(assembly = c("hg38", "hg38", "hg38", "mm39", "mm39"), release = c("48", "49", "50", "M38", "M39"), file = c("GSE172421-H1975-gencode48.rds", "GSE172421-H1975-gencode49.rds", "GSE172421-H1975-gencode50.rds", "GSE227748-Basal-gencodeM38.rds", "GSE227748-Basal-gencodeM39.rds"), md5 = c("0d68d66d7fd8facf2dcf66a6ee231fef", "f0d6e6dbb5b178ed8136344a953109ad", "7fe61d31553228a78bff178de60475c9", "847e69a54b78ba28a930b0de1356c6e8", "8315e4bbd3109424f57b2505af90fe94"), stringsAsFactors = FALSE)

.baselineURL <- "https://raw.githubusercontent.com/lizhongc/SIRAT/main/data-raw/baselines"

.cachedBaseline <- function(file, md5, cache) {
	path <- file.path(cache, file)
	if (file.exists(path) && unname(tools::md5sum(path)) == md5) return(path)
	dir.create(cache, showWarnings = FALSE, recursive = TRUE)
	url <- paste0(getOption("SIRAT.baselineURL", .baselineURL), "/", file)
	message("Downloading ", url, " ...")
	utils::download.file(url, path, mode = "wb", quiet = TRUE)
	if (unname(tools::md5sum(path)) != md5) {
		unlink(path)
		stop("the download of ", url, " is damaged (md5 mismatch); try again")
	}
	path
}

.builtinQuant <- function(assembly, release, cache) {
	b <- .builtin[.builtin$assembly == assembly, , drop = FALSE]
	if (is.null(release)) release <- b$release[nrow(b)]
	release <- as.character(release)
	if (!release %in% b$release)
		stop("no built-in quantification for ", assembly, " release \"", release, "\"; available: ", paste(b$release, collapse = ", "), " (or give 'dir')")
	k <- b$release == release
	x <- readRDS(.cachedBaseline(b$file[k], b$md5[k], cache))
	message("Using the built-in salmon quantification: ", x$source)
	n <- length(x$TranscriptID)
	list(transcript = x$TranscriptID, name = x$TranscriptID, gene = x$GeneID, type = x$TranscriptType, release = release, reads = matrix(x$NumReads, n, dimnames = list(x$TranscriptID, NULL)), efflen = matrix(x$EffectiveLength, n, ncol(x$NumReads), dimnames = list(x$TranscriptID, NULL)))
}

.annotateTx <- function(q, set, fasta, tx2gene, assembly, release, cache) {
	needGTF <- set %in% c("canonical", "MANE")
	if (needGTF && is.null(release))
		stop("set = \"", set, "\" needs 'assembly' and 'release' (GENCODE GTF tags)")
	gtf <- NULL
	getGTF <- function() {
		if (is.null(gtf) && !is.null(release)) {
			tbl <- .gencodeTable(assembly, release, cache)
			gtf <<- tbl[match(q$transcript, tbl$TranscriptID), , drop = FALSE]
			miss <- is.na(gtf$TranscriptID)
			src <- paste("GENCODE", assembly, "release", release)
			if (all(miss))
				stop("none of the ", length(miss), " salmon transcripts are in ", src, ": check that 'assembly' and 'release' match the salmon index")
			if (any(miss))
				warning(sum(miss), " of ", length(miss), " salmon transcripts are not in ", src, " (e.g. ", paste(head(q$transcript[miss], 3), collapse = ", "), "); check that 'release' matches the salmon index", call. = FALSE)
		}
		gtf
	}
	contigs <- NULL
	fromFasta <- function(col) {
		if (is.null(contigs))
			contigs <<- .readFasta(fasta)[, c("TranscriptID", "GeneID", "TranscriptType")]
		idx <- match(q$transcript, contigs$TranscriptID)
		if (anyNA(idx))
			stop(sum(is.na(idx)), " salmon transcript(s) are absent from the FASTA")
		contigs[[col]][idx]
	}

	gene <- if (is.null(q$gene)) .headerField(q$name, 2) else q$gene
	if (anyNA(gene)) {
		if (!is.null(fasta)) {
			gene <- fromFasta("GeneID")
		} else if (!is.null(tx2gene)) {
			tx2gene <- as.data.frame(tx2gene, stringsAsFactors = FALSE)
			idx <- match(q$transcript, tx2gene[[1L]])
			if (anyNA(idx))
				stop(sum(is.na(idx)), " salmon transcript(s) are absent from 'tx2gene'")
			gene <- tx2gene[[2L]][idx]
		} else if (!is.null(getGTF())) {
			gene <- getGTF()$GeneID
			gene[is.na(gene)] <- q$transcript[is.na(gene)]
		} else {
			stop("cannot map transcripts to genes: the salmon 'Name' has no gene field; ", "provide 'fasta', 'tx2gene' or 'assembly' and 'release'")
		}
	}

	keep <- switch(set, all = rep(TRUE, length(gene)), protein_coding = {
			type <- if (is.null(q$type)) .headerField(q$name, 8) else q$type
			if (anyNA(type) && !is.null(fasta)) type <- fromFasta("TranscriptType")
			if (anyNA(type) && !is.null(getGTF())) type <- getGTF()$TranscriptType
			else if (anyNA(type))
				stop("set = \"protein_coding\" needs transcript biotypes: GENCODE salmon names, ", "'fasta', or 'assembly' and 'release'")
			!is.na(type) & type == "protein_coding"
		}, canonical = !is.na(getGTF()$canonical) & getGTF()$canonical, MANE = !is.na(getGTF()$MANE) & getGTF()$MANE)
	if (needGTF) {
		lost <- setdiff(gene[is.na(getGTF()$TranscriptID)], gene[keep])
		if (length(lost))
			warning(length(lost), " gene(s) have no '", set, "' transcript among the salmon ", "transcripts found in the GTF and are left out", call. = FALSE)
	}
	data.frame(GeneID = gene, keep = keep, stringsAsFactors = FALSE)
}

.geneShares <- function(K, dist) {
	colShare <- function(m) t(t(m) / colSums(m))
	switch(dist, observed = rowMeans(colShare(K)), GT = rowMeans(colShare(.goodTuringProportions(K))), EB = rowMeans(apply(K, 2L, function(x) {
			lam <- .abPost(.abFit("LN2", x), x)
			lam / sum(lam)
		})), {
			fits <- lapply(seq_len(ncol(K)), function(i) .abShift(.abFit(dist, K[, i])))
			fit <- fits[[1L]]
			fit$par <- rowMeans(vapply(fits, function(f) f$par, numeric(length(fit$par))))
			y <- .abDraw(fit, nrow(K))
			p <- exp(y - max(y))
			p / sum(p)
		})
}

makeBaseline <- function(dir = NULL, dist = c("EB", "observed", "GT", "LN2", "Zipf"), set = c("all", "protein_coding", "canonical", "MANE"), assembly = c("hg38", "mm39"), release = NULL, fasta = NULL, tx2gene = NULL, ignore.after.bar = TRUE, cache = tools::R_user_dir("SIRAT", "cache")) {
	dist <- match.arg(dist)
	set <- match.arg(set)
	assembly <- match.arg(assembly)
	if (is.null(dir)) {
		q <- .builtinQuant(assembly, release, cache)
		release <- q$release
	} else {
		q <- .readQuant(dir, ignore.after.bar)
	}
	ann <- .annotateTx(q, set, fasta, tx2gene, assembly, release, cache)
	if (!any(ann$keep))
		stop("no transcripts in set '", set, "'")

	K <- round(rowsum(q$reads, ann$GeneID))
	seen <- rowSums(K) > 0
	if (sum(seen) < 2)
		stop("at least 2 genes with reads are needed to estimate a baseline; the quantification has ", sum(seen))
	pg <- setNames(numeric(nrow(K)), rownames(K))
	pg[seen] <- .geneShares(K[seen, , drop = FALSE], dist)

	gene <- ann$GeneID[ann$keep]
	r <- rowSums(q$reads)[ann$keep]
	tot <- tapply(r, gene, sum)[gene]
	ntx <- tabulate(match(gene, unique(gene)))[match(gene, unique(gene))]
	phi <- ifelse(tot > 0, r / tot, 1 / ntx)
	el <- rowMeans(q$efflen)[ann$keep]
	tau <- ifelse(el > 0, pg[gene] * phi / el, 0)
	data.frame(TranscriptID = q$transcript[ann$keep], GeneID = gene, Baseline = unname(tau / sum(tau)), EffectiveLength = unname(el), stringsAsFactors = FALSE)
}
