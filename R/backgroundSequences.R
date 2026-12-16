.rDNA <- list(hg38 = list(id = "U13369.1", from = 1L, to = 13314L, name = "RNA45S"), mm39 = list(id = "BK000964.3", from = 1L, to = 13403L, name = "Rn45s"))

backgroundSequences <- function(genome.file, output.file, assembly = c("hg38", "mm39"), release = NULL, intronic = 0.05, intergenic = 0.002, rRNA = 0.004, gene.types = "protein_coding", segments = 2000L, segment.length = 50000L, cache = tools::R_user_dir("SIRAT", "cache")) {
	assembly <- match.arg(assembly)
	sh <- c(intronic = intronic, intergenic = intergenic, rRNA = rRNA)
	if (!is.numeric(sh) || length(sh) != 3L || anyNA(sh) || any(sh < 0) || sum(sh) >= 1)
		stop("the shares intronic, intergenic and rRNA must be single numbers >= 0 that add up to less than 1")
	if (!file.exists(genome.file)) stop("genome.file not found: ", genome.file)
	a <- .gtfGenes(.gencodeGTF(assembly, release, cache))
	g <- a$genes
	g <- g[g$type %in% gene.types, ]
	g$header <- paste0("intronic.", g$id, " ", g$name, " ", g$chr, ":", g$start, "-", g$end, ":", g$strand, " ", a$tx[g$id])
	seg <- .intergenicSegments(a$genes, segments, segment.length)
	r <- .rDNA[[assembly]]
	rdna <- .rDNA45S(r, cache)

	out <- gzfile(output.file, "w")
	on.exit(close(out))
	writeLines(paste0(">#shares ", paste0(names(sh), "=", sh, collapse = " ")), out)
	n <- c(intronic = 0, intergenic = 0, dropped = 0)
	.eachSequence(genome.file, unique(c(g$chr, seg$chr)), function(chr, s) {
		cut <- function(from, to) if (length(from)) substring(s, from, to) else character(0)
		k <- g$chr == chr
		x <- cut(g$start[k], g$end[k])
		m <- g$strand[k] == "-"
		x[m] <- vapply(x[m], .revComp, "")
		ys <- seg$start[seg$chr == chr]
		y <- cut(ys, ys + segment.length - 1L)
		ok <- !grepl("[^ACGT]", y)
		ys <- ys[ok]
		ih <- sprintf("intergenic.%s.%d %s:%d-%d", chr, ys, chr, ys, ys + segment.length - 1L)
		writeLines(rbind(paste0(">", c(g$header[k], ih)), c(x, y[ok])), out)
		n <<- n + c(sum(nchar(x)), sum(ok) * segment.length, sum(!ok))
	})
	writeLines(c(sprintf(">rRNA.%s %s %s:%d-%d:+", r$id, r$name, r$id, r$from, r$to), rdna), out)
	message(sprintf("Background: intronic %.1f Mb, intergenic %.1f Mb (%d segments with N dropped), rRNA %.1f kb", n[["intronic"]] / 1e6, n[["intergenic"]] / 1e6, n[["dropped"]], nchar(rdna) / 1e3))
	invisible(output.file)
}

.gtfGenes <- function(gtf) {
	con <- gzfile(gtf, "r")
	on.exit(close(con))
	gl <- tl <- character(0)
	repeat {
		x <- readLines(con, 500000L)
		if (!length(x)) break
		gl <- c(gl, x[grepl("\tgene\t", x, fixed = TRUE)])
		tl <- c(tl, x[grepl("\ttranscript\t", x, fixed = TRUE)])
	}
	f <- do.call(rbind, lapply(strsplit(gl, "\t", fixed = TRUE), `[`, c(1L, 4L, 5L, 7L)))
	attr1 <- function(lines, key) sub(sprintf('.*%s "([^"]+)".*', key), "\\1", lines)
	genes <- data.frame(id = attr1(gl, "gene_id"), name = attr1(gl, "gene_name"), type = attr1(gl, "gene_type"), chr = f[, 1], start = as.integer(f[, 2]), end = as.integer(f[, 3]), strand = f[, 4], stringsAsFactors = FALSE)
	tx <- tapply(attr1(tl, "transcript_id"), factor(attr1(tl, "gene_id"), unique(attr1(tl, "gene_id"))), paste, collapse = ",")
	list(genes = genes, tx = c(tx))
}

.intergenicSegments <- function(genes, segments, len) {
	genes <- genes[grepl("^chr([0-9]+|X|Y)$", genes$chr), ]
	gaps <- do.call(rbind, lapply(split(genes, factor(genes$chr, unique(genes$chr))), function(x) {
		x <- x[order(x$start), ]
		reach <- cummax(x$end)
		s <- reach[-nrow(x)] + 1L
		e <- x$start[-1L] - 1L
		data.frame(chr = x$chr[1], s = s, n = e - s - len + 2L, stringsAsFactors = FALSE)[e - s + 1L >= len, ]
	}))
	cum <- cumsum(as.numeric(gaps$n))
	p <- floor((seq_len(segments) - 0.5) * cum[length(cum)] / segments)
	i <- findInterval(p, c(0, cum), rightmost.closed = TRUE)
	data.frame(chr = gaps$chr[i], start = gaps$s[i] + as.integer(p - c(0, cum)[i]), stringsAsFactors = FALSE)
}

.eachSequence <- function(path, keep, fun) {
	con <- gzfile(path, "r")
	on.exit(close(con))
	name <- NULL
	buf <- list()
	done <- function() if (!is.null(name) && name %in% keep) fun(name, toupper(paste(unlist(buf), collapse = "")))
	repeat {
		x <- readLines(con, 1000000L)
		if (!length(x)) break
		h <- startsWith(x, ">")
		for (y in split(x, cumsum(h))) {
			if (startsWith(y[1], ">")) {
				done()
				name <- sub("^>(\\S+).*", "\\1", y[1])
				buf <- list()
				y <- y[-1L]
			}
			if (!is.null(name) && name %in% keep) buf[[length(buf) + 1L]] <- y
		}
	}
	done()
}

.revComp <- function(x) intToUtf8(rev(utf8ToInt(chartr("ACGT", "TGCA", x))))

.rDNA45S <- function(r, cache) {
	f <- file.path(cache, sprintf("%s_%d-%d.fa", r$id, r$from, r$to))
	if (!file.exists(f)) {
		url <- sprintf(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=%s", "&rettype=fasta&seq_start=%d&seq_stop=%d"), r$id, r$from, r$to)
		dir.create(cache, showWarnings = FALSE, recursive = TRUE)
		message("Downloading ", url, " ...")
		utils::download.file(url, f, mode = "wb", quiet = TRUE)
	}
	x <- readLines(f)
	toupper(paste(x[!startsWith(x, ">")], collapse = ""))
}
