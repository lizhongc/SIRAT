# Quality profiles: first-order Markov chains of quality values along R1 and R2.

.qualityCounts <- function(q1, q2, symbols=NULL, probs=c(0.01, 0.025, 0.05, 0.1, 0.2, 0.35, 0.5, 0.75))
# Counts for a quality profile from paired quality strings (character vectors, the same order).
# Each read is put in a class by the quantiles probs of its mean quality, separately for R1 and R2,
# so that a class holds reads of similar quality; within a class, the qualities follow a first-order
# Markov chain. The joint table of the R1 and R2 classes keeps the dependence between mates. Returns
# the symbols (increasing quality), the joint class counts and the class breaks, and per class the
# initial-state counts and transition counts per cycle of R1 and R2.
{
  # symbols of all quality strings, in increasing quality (character code), not in locale order
  if(is.null(symbols)) symbols <- strsplit(rawToChar(unique(c(charToRaw(paste(q1, collapse="")), charToRaw(paste(q2, collapse=""))))), "")[[1]]
  symbols <- symbols[order(utf8ToInt(paste(symbols, collapse="")))]
  code <- utf8ToInt(paste(symbols, collapse=""))
  lut <- integer(256)
  lut[code + 1L] <- seq_along(code)
  K <- length(symbols)
  states <- function(q) {
    L <- nchar(q, type="bytes")
    b <- lut[as.integer(charToRaw(paste(q, collapse=""))) + 1L]
    if(any(b == 0L)) stop("quality strings contain symbols that are not in the profile.")
    first <- cumsum(L) - L + 1L
    cs <- cumsum(as.numeric(code[b] - 33L))
    list(L=L, b=b, first=first, sum=cs[first + L - 1L] - c(0, cs)[first])
  }
  a <- states(q1)
  b <- states(q2)
  nT <- max(a$L, b$L)
  C <- length(probs) + 1L
  classify <- function(x) {
    m <- x$sum / x$L
    br <- stats::quantile(m, probs, names=FALSE)
    list(br=br, cls=findInterval(m, br, left.open=TRUE) + 1L)
  }
  k1 <- classify(a)
  k2 <- classify(b)
  count <- function(x, cls) {
    pos <- sequence(x$L)
    cl <- rep(cls, x$L)
    i <- which(pos < rep(x$L, x$L))
    tr <- array(tabulate((((cl[i] - 1L) * (nT - 1L) + (pos[i] - 1L)) * K + (x$b[i] - 1L)) * K + x$b[i + 1L], C * (nT - 1L) * K * K), c(K, K, nT - 1L, C))
    # a mate shorter than nT has no transitions past its last cycle: repeat its last observed ones
    last <- max(x$L) - 1L
    if(last >= 1L && last < nT - 1L) tr[, , (last + 1L):(nT - 1L), ] <- tr[, , rep(last, nT - 1L - last), , drop=FALSE]
    list(init=matrix(tabulate((cls - 1L) * K + x$b[x$first], C * K), C, K, byrow=TRUE), trans=tr)
  }
  c1 <- count(a, k1$cls)
  c2 <- count(b, k2$cls)
  list(symbols=symbols, quality=code - 33L, length=nT, classes=matrix(tabulate((k1$cls - 1L) * C + k2$cls, C * C), C, C, byrow=TRUE),
       classbreaks=list(r1=k1$br, r2=k2$br), init1=c1$init, init2=c2$init, trans1=c1$trans, trans2=c2$trans, nreads=length(q1))
}

.profileFromCounts <- function(cn, name="custom", source="", pseudo=0.5)
# A quality profile from counts: probabilities with a pseudo-count on the initial states and the
# transitions, and nominal error rates 10^(-Q/10) with uniform substitutions (replaced by calibrated
# tables when available). Transitions are stored as [from, to, cycle, class].
{
  K <- length(cn$symbols)
  nT <- cn$length
  norm <- function(x) x / sum(x)
  # counts are [to, from, cycle, class]; normalise over "to" and put "from" first
  trans <- function(tr) aperm(apply(tr + pseudo, c(2, 3, 4), norm), c(2, 1, 3, 4))
  err <- matrix(pmin(10^(-cn$quality / 10), 0.75), nT, K, byrow=TRUE)
  subst <- matrix(1/3, 4, 4, dimnames=list(c("A", "C", "G", "T"), c("A", "C", "G", "T")))
  diag(subst) <- 0
  p <- list(name=name, source=source, symbols=cn$symbols, quality=cn$quality, length=nT,
            classprob=cn$classes / sum(cn$classes), classbreaks=cn$classbreaks,
            init1=t(apply(cn$init1 + pseudo, 1, norm)), init2=t(apply(cn$init2 + pseudo, 1, norm)),
            trans1=trans(cn$trans1), trans2=trans(cn$trans2),
            error1=err, error2=err, subst1=subst, subst2=subst, calibrated=FALSE, nreads=cn$nreads)
  class(p) <- "qualityProfile"
  p
}

.sampleFastqQualities <- function(fastq1, fastq2, n)
# Quality strings of n read pairs drawn uniformly from paired FASTQ files by reservoir sampling
# (R's random number generator), with the R1 sequences. Returns list(q1, q2, s1, total).
{
  c1 <- file(fastq1, "r")
  c2 <- file(fastq2, "r")
  on.exit({
    close(c1)
    close(c2)
  })
  r1 <- character(0)
  r2 <- character(0)
  s1 <- character(0)
  seen <- 0
  chunk <- 100000L
  repeat {
    a <- readLines(c1, 4L * chunk)
    b <- readLines(c2, 4L * chunk)
    # empty lines at the end of a file (for example a trailing blank line) are not reads
    a <- a[seq_len(max(c(0L, which(nzchar(a)))))]
    b <- b[seq_len(max(c(0L, which(nzchar(b)))))]
    if(length(a) %% 4L || length(b) %% 4L) stop("fastq1 and fastq2 must have four lines per read.")
    if(length(a) != length(b)) stop("fastq1 and fastq2 have different numbers of reads.")
    if(!length(a)) break
    k <- seq(4L, length(a), 4L)
    qa <- a[k]
    qb <- b[k]
    sa <- a[k - 2L]
    m <- length(qa)
    idx <- seen + seq_len(m)
    # reservoir: fill, then replace slot j with probability n / i
    fill <- idx <= n
    if(any(fill)) {
      r1 <- c(r1, qa[fill])
      r2 <- c(r2, qb[fill])
      s1 <- c(s1, sa[fill])
    }
    rest <- which(!fill)
    if(length(rest)) {
      j <- floor(stats::runif(length(rest)) * idx[rest]) + 1
      keep <- j <= n
      r1[j[keep]] <- qa[rest][keep]
      r2[j[keep]] <- qb[rest][keep]
      s1[j[keep]] <- sa[rest][keep]
    }
    seen <- seen + m
  }
  list(q1=r1, q2=r2, s1=s1, total=seen)
}

estimateQualityProfile <- function(fastq1, fastq2, n=1e6, name="custom", adapter=NULL)
# Estimate a quality profile from paired FASTQ files (gzipped or not): n read pairs are drawn
# uniformly from the whole files by reservoir sampling (R's random number generator), and the
# class-wise first-order Markov chains of R1 and R2 are counted. Error rates are nominal, 10^(-Q/10).
# The adapter is detected from the sampled R1 reads unless given.
{
  fastq1 <- .checkFile(fastq1, "fastq1")
  fastq2 <- .checkFile(fastq2, "fastq2")
  if(!is.numeric(n) || length(n) != 1L || !is.finite(n) || n < 100 || n != round(n)) stop("n must be a whole number of at least 100.")
  if(n > .Machine$integer.max) stop("n must be at most ", .Machine$integer.max, ".")
  if(!is.null(adapter)) .readThrough(adapter)
  q <- .sampleFastqQualities(fastq1, fastq2, as.integer(n))
  if(q$total < 100) stop("too few reads to estimate a profile.")
  if(any(nchar(q$q1) < 2L) || any(nchar(q$q2) < 2L)) stop("reads must be at least 2 bases long.")
  p <- .profileFromCounts(.qualityCounts(q$q1, q$q2), name=name, source=paste(basename(fastq1), basename(fastq2)))
  p$adapter <- if(is.null(adapter)) .detectAdapter(q$s1) else adapter
  p
}

.detectAdapter <- function(s)
# "nextera" or "truseq", whichever adapter start (12 bases) occurs in more of the reads s;
# "nextera" with a message when neither occurs (for example in trimmed reads).
{
  nx <- sum(grepl("CTGTCTCTTATA", s, fixed=TRUE))
  ts <- sum(grepl("AGATCGGAAGAG", s, fixed=TRUE))
  if(nx + ts == 0L){
    message("No adapter found in the reads; using \"nextera\". Set the adapter with the argument adapter.")
    return("nextera")
  }
  if(nx >= ts) "nextera" else "truseq"
}

getQualityProfile <- function(name="novaseqx-150")
# A built-in quality profile as an object, for example to change its adapter.
{
  if(!is.character(name) || length(name) != 1L || !name %in% names(.qualityProfiles)) stop("name must be one of ", paste(sQuote(names(.qualityProfiles)), collapse=", "), ".")
  .getQualityProfile(name)
}

print.qualityProfile <- function(x, ...)
{
  cat("Quality profile", sQuote(x$name), "\n")
  cat("  read length", if(!is.null(x$length1) && !is.null(x$length2) && (x$length1 != x$length || x$length2 != x$length)) paste0(x$length1, " (R1) and ", x$length2, " (R2)") else x$length, "; quality values", paste0(x$symbols, "=Q", x$quality, collapse=" "), ";", nrow(x$init1), "quality classes per mate\n")
  cat("  adapter", if(is.character(x$adapter)) x$adapter else "custom read-through templates", if(!is.null(x$protocol)) paste0("; droplet protocol ", x$protocol) else "", if(!is.null(x$tso.rate) && x$tso.rate > 0) paste0("; TSO reads ", x$tso.rate) else "", "\n")
  cat("  estimated from", format(x$nreads, big.mark=","), "read pairs;", if(isTRUE(x$calibrated)) "calibrated error rates" else "nominal error rates 10^(-Q/10)", "\n")
  invisible(x)
}

.getQualityProfile <- function(x)
# A quality profile from a built-in name or a qualityProfile object, checked.
{
  if(is.character(x) && length(x) == 1L){
    if(!x %in% names(.qualityProfiles)) stop("quality.profile must be one of ", paste(sQuote(names(.qualityProfiles)), collapse=", "), ", or a profile from estimateQualityProfile().")
    x <- .qualityProfiles[[x]]
  }
  if(!inherits(x, "qualityProfile")) stop("quality.profile must be the name of a built-in profile or a profile from estimateQualityProfile().")
  K <- length(x$symbols)
  nT <- x$length
  C <- nrow(x$init1)
  ok <- K >= 1 && K <= 64 && C >= 1 && C <= 16 && identical(dim(x$classprob), c(C, C)) && all(nchar(x$symbols) == 1L) && length(x$quality) == K &&
    identical(dim(x$init1), c(C, K)) && identical(dim(x$init2), c(C, K)) &&
    identical(dim(x$trans1), c(K, K, nT - 1L, C)) && identical(dim(x$trans2), c(K, K, nT - 1L, C)) &&
    identical(dim(x$error1), c(nT, K)) && identical(dim(x$error2), c(nT, K)) &&
    identical(dim(x$subst1), c(4L, 4L)) && identical(dim(x$subst2), c(4L, 4L))
  if(!isTRUE(ok)) stop("quality.profile is not a valid quality profile.")
  # the C sampler draws from cumulative sums, so every distribution must be finite, non-negative and sum to 1
  prob <- function(a, margin) is.numeric(a) && all(is.finite(a)) && all(a >= 0) && all(abs((if(is.null(margin)) sum(a) else apply(a, margin, sum)) - 1) < 1e-6)
  bad <- !c(classprob=prob(x$classprob, NULL), init1=prob(x$init1, 1), init2=prob(x$init2, 1), trans1=prob(x$trans1, c(1, 3, 4)), trans2=prob(x$trans2, c(1, 3, 4)), subst1=prob(x$subst1, 1), subst2=prob(x$subst2, 1))
  if(any(bad)) stop("quality.profile has probabilities that are missing, negative or do not sum to 1: ", paste(names(bad)[bad], collapse=", "), ".")
  rate <- function(a) is.numeric(a) && all(is.finite(a)) && all(a >= 0 & a <= 1)
  if(!rate(x$error1) || !rate(x$error2)) stop("quality.profile has error rates that are missing or outside 0 to 1.")
  if(!is.numeric(x$quality) || any(!is.finite(x$quality)) || any(x$quality != round(x$quality)) || any(x$quality < 0 | x$quality > 93)) stop("quality.profile has quality values that are not whole numbers from 0 to 93.")
  if(is.null(x$adapter)) stop("quality.profile has no adapter; set it, for example p$adapter <- \"nextera\".")
  .readThrough(x$adapter)
  x
}

.profileForC <- function(p)
# The list passed to C (see qprofile_build in src/R_exports.c).
{
  list(symbols=paste(p$symbols, collapse=""), quality=as.integer(p$quality), classprob=matrix(as.double(p$classprob), nrow(p$classprob)), init1=matrix(as.double(p$init1), nrow(p$init1)), init2=matrix(as.double(p$init2), nrow(p$init2)),
       trans1=array(as.double(p$trans1), dim(p$trans1)), trans2=array(as.double(p$trans2), dim(p$trans2)),
       error1=matrix(as.double(p$error1), nrow(p$error1)), error2=matrix(as.double(p$error2), nrow(p$error2)),
       subst1=matrix(as.double(p$subst1), 4), subst2=matrix(as.double(p$subst2), 4), length=as.integer(p$length))
}
