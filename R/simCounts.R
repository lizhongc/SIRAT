# Simulate bulk RNA-seq counts from an abundance matrix with the Smyth-style design.
# abundance: a simAbundance object or a G x n matrix whose columns sum to 1. Expected counts are
# mu = abundance * library.size; counts come from .simEngine() with params. library.size: one value is
# recycled, length n is used as given, any other length is an error.
# params$noisy: sample indices whose dispersions are multiplied by params$k. group: needed only
# with a plain matrix when params$mean, params$duplication.rate or params$pcr.* have one value per group; taken from a
# simAbundance object otherwise. composition: "fixnull" (default) multiplies the library sizes by S_i, so
# null genes keep mu = p_g N_i exactly, as in the published voom code; "rescale" keeps every library at
# its expected size, so DE shifts the null genes by -log2 S_i (report Proposition 3). A plain matrix
# carries no S_i, so its library sizes are used as given (an explicit "fixnull" is then an error).
# The result keeps the truth of a simAbundance object (lfc, lfcVsFirst, deVsFirst, blfc, size) and the
# composition applied.
simCounts <- function(abundance, params = simParams(), library.size = 2e7, group = NULL, composition = c("fixnull", "rescale")) {
  explicit <- !missing(composition)
  composition <- match.arg(composition)
  from <- NULL
  if (inherits(abundance, "simAbundance")) {
    from <- abundance
    abundance <- abundance$abundance
    if (is.null(group)) group <- from$group
  }
  abundance <- as.matrix(abundance)
  if (!is.numeric(abundance) || anyNA(abundance) || any(abundance < 0)) stop("abundance must be non-negative numbers without NA")
  if (any(abs(colSums(abundance) - 1) > 1e-6)) stop("the columns of abundance must sum to 1")
  G <- nrow(abundance)
  n <- ncol(abundance)
  if (!inherits(params, "simParams")) stop("params must be made by simParams()")
  params <- .validateParams(params)
  if (!is.numeric(library.size) || any(!is.finite(library.size)) || any(library.size <= 0)) stop("library.size must be positive and finite")
  if (length(library.size) == 1) {
    library.size <- rep(library.size, n)
  } else if (length(library.size) != n) {
    stop("library.size must have length 1 or n = ", n, "; to draw sizes from a pool, pass library.size = sample(pool, n, replace = TRUE)")
  }
  if (composition == "fixnull") {
    if (is.null(from) && explicit) stop("composition = \"fixnull\" needs a simAbundance object, which carries the totals S_i")
    if (!is.null(from)) library.size <- library.size * from$size else composition <- "rescale"
  }
  kvec <- rep(1, n)
  if (!is.null(params$noisy)) {
    if (any(params$noisy > n)) stop("params$noisy must index samples 1..n")
    kvec[params$noisy] <- params$k
  }
  mu <- t(t(abundance) * library.size)
  sim <- .simEngine(mu, params, kvec, meanvec = .groupExpand(params$mean, group, n, "mean"),
    pcrvec = .pcrSamples(params, group, n))
  genes <- if (is.null(rownames(abundance))) paste0("gene", seq_len(G)) else rownames(abundance)
  samples <- if (is.null(colnames(abundance))) paste0("sample", seq_len(n)) else colnames(abundance)
  dimnames(sim$counts) <- list(genes, samples)
  dimnames(mu) <- list(genes, samples)
  dimnames(sim$phi) <- list(genes, samples)
  samp <- data.frame(library.size = library.size, k = kvec, row.names = samples)
  if (!is.null(group)) samp$group <- droplevels(as.factor(group))
  if (!is.null(from) && !is.null(from$batch)) samp$batch <- from$batch
  structure(list(counts = sim$counts, mu = mu, phi = sim$phi, delta = sim$delta, samples = samp,
    lfc = from$lfc, lfcVsFirst = from$lfcVsFirst, deVsFirst = from$deVsFirst, blfc = from$blfc, size = from$size, composition = composition, params = params), class = "simCounts")
}

# Fractions: the library is sequenced size times deeper (library.size * size reads), so the duplication rate rises
# to 1 - (1 - d) / size (d = 0 without PCR), and the counts are divided by size. size: one integer > 1.
# duplication.rate must not be NA. ... is passed to simCounts() (group, composition). counts, mu and
# samples$library.size are on the scale of library.size; params is returned as given.
simFrac <- function(abundance, params = simParams(), library.size = 2e7, size = 10, ...) {
  if (!is.numeric(size) || length(size) != 1 || !is.finite(size) || size <= 1 || size != round(size)) stop("size must be one integer greater than 1")
  if (!inherits(params, "simParams")) stop("params must be made by simParams()")
  d <- params$duplication.rate
  if (anyNA(d)) stop("simFrac does not allow NA in duplication.rate")
  deep <- params
  deep$duplication.rate <- 1 - (if (is.null(d)) 1 else 1 - d) / size
  out <- simCounts(abundance, deep, library.size = library.size * size, ...)
  out$counts <- out$counts / size
  out$mu <- out$mu / size
  out$samples$library.size <- out$samples$library.size / size
  out$params <- params
  out
}
