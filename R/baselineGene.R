# Good-Turing baseline abundance quantiles from reference libraries (report Section 4.3).
# counts: integer matrix, genes x samples. Good-Turing proportions of every library are pooled,
# sorted and interpolated onto a grid of ngrid points. Returns list(qgrid, qprop, G), G the number of reference
# genes, usable as the baseline argument of simAbundance().
baselineQuantiles <- function(counts, ngrid = 20001) {
  prop <- .goodTuringProportions(as.matrix(counts))
  pooled <- sort(as.vector(prop))
  qgrid <- seq(0, 1, length.out = ngrid)
  list(qgrid = qgrid, qprop = stats::approx(seq(0, 1, length.out = length(pooled)), pooled, xout = qgrid, rule = 2)$y,
    G = nrow(counts))
}

# Simple Good-Turing proportions (Gale and Sampson 1995) of each column of an integer count matrix, as
# edgeR::goodTuringProportions(). For the distinct non-zero counts r with frequencies n_r, log Z_r =
# log(2 n_r / (r_next - r_prev)) is regressed on log r; the adjusted count r* is the Turing estimate
# (r + 1) n_{r+1} / n_r up to the first r where r + 1 is not observed or the Turing and regression estimates
# (r + 1) ((r + 1) / r)^slope differ by at most conf standard deviations, and the regression estimate from there
# on. Non-zero counts get (1 - P0) r* / sum(n_r r*), and the zero counts share P0 = n_1 / N equally.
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

# Baseline proportions p_g = Q(g/(G+1)) / sum_h Q(h/(G+1)) (equation s1), or a user vector rescaled to sum 1.
# baseline: NULL or "basal" (built-in default), "H1975", "kidney", "soleus", list(qgrid, qprop, G) or numeric proportions.
# G = NULL takes the number of reference genes (baseline$G, or the length of a numeric baseline).
.baselineProps <- function(G, baseline) {
  if (is.null(baseline)) baseline <- "basal"
  if (is.character(baseline)) baseline <- switch(match.arg(baseline, c("H1975", "basal", "kidney", "soleus")), H1975 = h1975Baseline, basal = basalBaseline,
    kidney = kidneyBaseline, soleus = soleusBaseline)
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
