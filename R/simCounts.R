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
	sim <- .simEngine(mu, params, kvec, meanvec = .groupExpand(params$mean, group, n, "mean"), pcrvec = .pcrSamples(params, group, n))
	genes <- if (is.null(rownames(abundance))) paste0("gene", seq_len(G)) else rownames(abundance)
	samples <- if (is.null(colnames(abundance))) paste0("sample", seq_len(n)) else colnames(abundance)
	dimnames(sim$counts) <- list(genes, samples)
	dimnames(mu) <- list(genes, samples)
	dimnames(sim$phi) <- list(genes, samples)
	samp <- data.frame(library.size = library.size, k = kvec, row.names = samples)
	if (!is.null(group)) samp$group <- droplevels(as.factor(group))
	if (!is.null(from) && !is.null(from$batch)) samp$batch <- from$batch
	structure(list(counts = sim$counts, mu = mu, phi = sim$phi, delta = sim$delta, samples = samp, lfc = from$lfc, lfcVsFirst = from$lfcVsFirst, deVsFirst = from$deVsFirst, blfc = from$blfc, size = from$size, composition = composition, params = params), class = "simCounts")
}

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
