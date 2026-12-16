baselineQuantiles <- function(counts, ngrid = 20001) {
	prop <- .goodTuringProportions(as.matrix(counts))
	pooled <- sort(as.vector(prop))
	qgrid <- seq(0, 1, length.out = ngrid)
	list(qgrid = qgrid, qprop = stats::approx(seq(0, 1, length.out = length(pooled)), pooled, xout = qgrid, rule = 2)$y, G = nrow(counts))
}

.goodTuringProportions <- function(counts, conf = 1.96) {
	if (any(counts < 0 | counts != round(counts))) stop("counts must be non-negative integers")
	apply(counts, 2, function(x) {
		r <- sort(unique(x[x > 0]))
		n <- tabulate(match(x[x > 0], r), length(r))
		k <- length(r)
		prev <- c(0, r[-k])
		logr <- log(r)
		logz <- log(2 * n / (c(r[-1], 2 * r[k] - prev[k]) - prev))
		slope <- sum((logr - mean(logr)) * (logz - mean(logz))) / sum((logr - mean(logr))^2)
		N <- sum(r * n)
		P0 <- if (r[1] == 1) n[1] / N else 0
		lgt <- (r + 1) * exp(slope * (log(r + 1) - logr))
		nn <- c(n[-1], 0)
		turing <- (r + 1) * nn / n
		adjacent <- c(r[-1] == r[-k] + 1, FALSE)
		agree <- abs(lgt - turing) <= conf * sqrt((r + 1)^2 * nn / n^2 * (1 + nn / n))
		s <- which(!adjacent | agree)[1]
		rstar <- c(turing[seq_len(s - 1)], lgt[s:k])
		p <- (1 - P0) * rstar / sum(n * rstar)
		out <- p[match(x, r)]
		out[x == 0] <- P0 / sum(x == 0)
		out
	})
}

.baselineProps <- function(G, baseline) {
	if (is.null(baseline)) baseline <- "basal"
	if (is.character(baseline)) baseline <- switch(match.arg(baseline, c("H1975", "basal", "kidney", "soleus")), H1975 = h1975Baseline, basal = basalBaseline, kidney = kidneyBaseline, soleus = soleusBaseline)
	if (is.null(G)) G <- if (is.numeric(baseline)) length(baseline) else baseline$G
	if (is.null(G)) stop("ngenes must be given for a baseline without a number of reference genes")
	if (is.numeric(baseline)) {
		if (length(baseline) != G) stop("a numeric baseline must have length ngenes")
		if (any(!is.finite(baseline)) || any(baseline < 0) || sum(baseline) <= 0) stop("baseline proportions must be non-negative")
		return(baseline / sum(baseline))
	}
	p <- stats::approx(baseline$qgrid, baseline$qprop, xout = (1:G) / (G + 1))$y
	p / sum(p)
}
