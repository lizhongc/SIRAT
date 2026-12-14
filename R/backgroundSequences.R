# Background sequences for simBulk(background = ): one .fa.gz with the pre-mRNA (gene spans) of the chosen
# genes, a sample of intergenic segments and the 45S rRNA unit, after a first line with the shares of library.size each
# source takes. The record names and headers follow the format simBulk() reads:
#   >#shares intronic=<f> intergenic=<f> rRNA=<f>
#   >intronic.<gene_id> <gene_name> <chr>:<start>-<end>:<strand> <tx1>,<tx2>,...
#   >intergenic.<chr>.<start> <chr>:<start>-<end>
#   >rRNA.<accession> <name> <accession>:<start>-<end>:+
# Intronic sequences are on the gene's strand; intergenic segments on the forward strand (simBulk draws their fragments
# from both strands). The other rRNAs (5S, 5.8S, mitochondrial 12S and 16S) are transcripts of the transcriptome, so
# their reads come with the expression levels.
# The default shares (about 5.6% of the read pairs; Salmon maps about 95% of a library) keep the mix of the median
# source shares of 30 public libraries (intronic 0.13, intergenic 0.005, 45S 0.010), scaled down: the aim is some
# realistic noise, not to reproduce a library.

# The 45S pre-rRNA unit (18S, 5.8S and 28S with their spacers) per assembly: GenBank record and range. The rDNA repeats
# are not in the primary assemblies, so the unit is fetched from NCBI once and cached.
.rDNA <- list(hg38 = list(id = "U13369.1", from = 1L, to = 13314L, name = "RNA45S"),
              mm39 = list(id = "BK000964.3", from = 1L, to = 13403L, name = "Rn45s"))

# backgroundSequences: write the background .fa.gz for a genome and its GENCODE annotation.
#   genome.file     genome FASTA (plain or gzipped), e.g. GENCODE's primary assembly; read one sequence at a time.
#   output.file     the .fa.gz to write.
#   assembly        "hg38" or "mm39": the GENCODE annotation and the 45S unit.
#   release         GENCODE release of the annotation (as for makeBaseline()); it should match the transcriptome
#                   given to simBulk(), whose transcripts the intronic records list.
#   intronic, intergenic, rRNA
#                   shares of library.size for the three sources (written in the first line); they add up to < 1.
#   gene.types      gene types whose gene spans make the intronic records.
#   segments, segment.length
#                   number and length of the intergenic segments, evenly spaced over the gaps between genes (any type)
#                   of the primary chromosomes; segments with an N (or another non-ACGT letter) are dropped.
#   cache           directory of the downloaded annotation and 45S unit.
# Returns output.file, invisibly.
backgroundSequences <- function(genome.file, output.file, assembly = c("hg38", "mm39"), release = NULL,
                                intronic = 0.05, intergenic = 0.002, rRNA = 0.004,
                                gene.types = "protein_coding", segments = 2000L, segment.length = 50000L,
                                cache = tools::R_user_dir("SIRAT", "cache")) {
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
  message(sprintf("Background: intronic %.1f Mb, intergenic %.1f Mb (%d segments with N dropped), rRNA %.1f kb",
                  n[["intronic"]] / 1e6, n[["intergenic"]] / 1e6, n[["dropped"]],
                  nchar(rdna) / 1e3))
  invisible(output.file)
}

# .gtfGenes: from a GENCODE GTF (plain or gzipped), read in chunks, the genes (id, name, type, chr, start, end,
# strand; data frame in file order) and, per gene id, its comma-joined transcript ids (named character vector `tx`).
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
  genes <- data.frame(id = attr1(gl, "gene_id"), name = attr1(gl, "gene_name"), type = attr1(gl, "gene_type"),
                      chr = f[, 1], start = as.integer(f[, 2]), end = as.integer(f[, 3]), strand = f[, 4],
                      stringsAsFactors = FALSE)
  tx <- tapply(attr1(tl, "transcript_id"), factor(attr1(tl, "gene_id"), unique(attr1(tl, "gene_id"))), paste,
               collapse = ",")
  list(genes = genes, tx = c(tx))
}

# .intergenicSegments: start positions (data frame chr, start) of `segments` segments of length `len`, evenly spaced
# over all possible starts in the gaps between genes (any strand, any type) of the primary chromosomes (chr1, chr2,
# ..., chrX, chrY). A gap lies between the first and the last gene of a chromosome; no RNG is used.
.intergenicSegments <- function(genes, segments, len) {
  genes <- genes[grepl("^chr([0-9]+|X|Y)$", genes$chr), ]
  gaps <- do.call(rbind, lapply(split(genes, factor(genes$chr, unique(genes$chr))), function(x) {
    x <- x[order(x$start), ]
    reach <- cummax(x$end)                       # end of the genes so far (overlapping genes merged)
    s <- reach[-nrow(x)] + 1L
    e <- x$start[-1L] - 1L
    data.frame(chr = x$chr[1], s = s, n = e - s - len + 2L, stringsAsFactors = FALSE)[e - s + 1L >= len, ]
  }))
  cum <- cumsum(as.numeric(gaps$n))
  p <- floor((seq_len(segments) - 0.5) * cum[length(cum)] / segments)        # 0-based positions among all starts
  i <- findInterval(p, c(0, cum), rightmost.closed = TRUE)
  data.frame(chr = gaps$chr[i], start = gaps$s[i] + as.integer(p - c(0, cum)[i]), stringsAsFactors = FALSE)
}

# .eachSequence: stream a FASTA (plain or gzipped) and call fun(name, sequence) for each sequence named in `keep`, the
# sequence pasted into one upper-case string; one sequence is held in memory at a time.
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

# .revComp: reverse complement of one upper-case DNA string (letters other than ACGT kept).
.revComp <- function(x) intToUtf8(rev(utf8ToInt(chartr("ACGT", "TGCA", x))))

# .rDNA45S: the sequence of a 45S unit (.rDNA entry) in upper case, fetched from NCBI efetch to `cache` on first use.
.rDNA45S <- function(r, cache) {
  f <- file.path(cache, sprintf("%s_%d-%d.fa", r$id, r$from, r$to))
  if (!file.exists(f)) {
    url <- sprintf(paste0("https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=%s",
                          "&rettype=fasta&seq_start=%d&seq_stop=%d"), r$id, r$from, r$to)
    dir.create(cache, showWarnings = FALSE, recursive = TRUE)
    message("Downloading ", url, " ...")
    utils::download.file(url, f, mode = "wb", quiet = TRUE)
  }
  x <- readLines(f)
  toupper(paste(x[!startsWith(x, ">")], collapse = ""))
}
