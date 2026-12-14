# Helpers: a fresh temporary directory, toy FASTA and FASTQ files, reproducible runs, the truth in
# read names, and the fragment-length model with the simBulk defaults.

tmpdir <- function()
{
  d <- tempfile("sirat")
  dir.create(d)
  d
}

# Random transcripts named Tx1, Tx2, ...
randomSeqs <- function(lengths, seed=20261005)
{
  set.seed(seed)
  s <- vapply(lengths, function(n) paste(sample(c("A", "C", "G", "T"), n, replace=TRUE), collapse=""), "")
  names(s) <- paste0("Tx", seq_along(s))
  s
}

writeFasta <- function(seqs, file, width=60, headers=names(seqs))
{
  if (is.null(headers)) headers <- paste0("Tx", seq_along(seqs))
  wrap <- function(s) {
    if (is.infinite(width)) return(s)
    st <- seq(1, nchar(s), width)
    paste(substring(s, st, pmin(st + width - 1, nchar(s))), collapse="\n")
  }
  writeLines(paste0(">", headers, "\n", vapply(seqs, wrap, "")), file)
  file
}

readFastq <- function(file)
{
  x <- readLines(file)
  i <- seq(1, length(x), 4)
  list(id=x[i], seq=x[i + 1], qual=x[i + 3])
}

revcomp <- function(s)
{
  vapply(strsplit(chartr("ACGT", "TGCA", s), ""), function(b) paste(rev(b), collapse=""), "")
}

# simBulk with a fixed seed: the returned data frame and the text of the two FASTQ files.
runSim <- function(seed, prefix, ...)
{
  set.seed(seed)
  res <- simBulk(output.prefix=prefix, ...)
  list(res=res, r1=readLines(paste0(prefix, "_R1.fastq.gz")), r2=readLines(paste0(prefix, "_R2.fastq.gz")))
}

# Truth fields of read names (@R<n>:<tx>:<R1 pos>:<R2 pos>:<fragment length>[:m<molecule>][_<UMI>]):
# transcript, R1 and R2 positions, fragment start and length, molecule (NA without molecules).
parseTruth <- function(id)
{
  h <- do.call(rbind, lapply(strsplit(sub("_.*", "", sub("^@", "", id)), ":"), `[`, 1:6))
  p1 <- as.integer(h[, 3])
  p2 <- as.integer(h[, 4])
  data.frame(tx=h[, 2], p1=p1, p2=p2, start=pmin(p1, p2), flen=as.integer(h[, 5]), mol=as.integer(sub("^m", "", h[, 6])), stringsAsFactors=FALSE)
}

# Fragment-length weights of the model on m..M (normalised): log-normal (default) or gamma, with
# mean and sd of the simulated lengths (realised = TRUE, the default) or before truncation.
# The defaults (170 and 50 on 20..500) are the values the model tests pass to simBulk explicitly.
lenWeights <- function(m=20, M=500, mu=170, sd=50, realised=TRUE, family="lognormal")
{
  if (realised) {
    p <- SIRAT:::.realisedParams(family, mu, sd, m, M)
    mu <- p[["mean"]]
    sd <- p[["sd"]]
  }
  SIRAT:::.fragWeights(family, mu, sd, m, M)
}

# Effective length of the model: L - E[F | F <= min(L, M)] + 1 (0 if negative).
effLen <- function(L, m=20, M=500, mu=170, sd=50, realised=TRUE, family="lognormal")
{
  f <- m:M
  w <- lenWeights(m, M, mu, sd, realised, family)
  cm <- cumsum(w * f) / cumsum(w)
  pmax(L - cm[pmax(pmin(L, M) - m + 1, 1)] + 1, 0)
}

# distinct random 16-base barcodes for the whitelist of loadDroplets()
.randomBarcodesForTest <- function(n) unique(vapply(seq_len(n), function(i) paste(sample(c("A", "C", "G", "T"), 16, TRUE), collapse=""), ""))
