.trendFactor <- function(mu, trend) {
	switch(trend, null = mu * 0 + 1, inverse = 1 + 1 / mu, "inv-sq" = (1 + 1 / sqrt(mu))^2)
}

.delta <- function(par, n) {
	if (par$var == 0) return(rep(1, n))
	if (par$dist == "PTIII") {
		s <- if (is.null(par$skewness)) .invchisqSkewness(par$var) else par$skewness
		if (s == 0) return(exp(sqrt(par$var) * stats::rnorm(n)))
		k <- 4 / s^2
		return(exp(sign(s) * sqrt(par$var) * (stats::rgamma(n, k) - k) / sqrt(k)))
	}
	if (par$dist == "lognormal") return(exp(sqrt(par$var) * stats::rnorm(n)))
	d <- 2 * .trigammaInverse(par$var)
	s <- exp(digamma(d / 2) - log(d / 2))
	s * d / stats::rchisq(n, d)
}

.invchisqSkewness <- function(var) {
	a <- .trigammaInverse(var)
	-psigamma(a, 2) / trigamma(a)^1.5
}

.trigammaInverse <- function(x) {
	if (x > 1e7) return(1 / sqrt(x))
	if (x < 1e-6) return(1 / x)
	y <- 0.5 + 1 / x
	for (i in 1:50) {
		tri <- trigamma(y)
		dif <- tri * (1 - tri / x) / psigamma(y, deriv = 2)
		y <- y + dif
		if (-dif / y < 1e-8) break
	}
	y
}

.groupExpand <- function(x, group, n, what) {
	if (length(x) == 1) return(rep(unname(x), n))
	if (is.null(group)) stop("params$", what, " has one value per group, so group is needed")
	group <- droplevels(as.factor(group))
	if (length(group) != n) stop("group must have one label per sample")
	if (length(x) != nlevels(group)) stop("params$", what, " must have one value per group level")
	if (!is.null(names(x))) {
		if (!setequal(names(x), levels(group))) stop("names of params$", what, " must be the group levels")
		x <- x[levels(group)]
	}
	unname(x)[as.integer(group)]
}

.pcrSamples <- function(par, group, n) {
	rate <- if (is.null(par$duplication.rate)) rep(NA_real_, n) else .groupExpand(par$duplication.rate, group, n, "duplication.rate")
	out <- list(cycles = .groupExpand(par$pcr.cycles, group, n, "pcr.cycles"), p = .groupExpand(par$pcr.efficiency, group, n, "pcr.efficiency"), rho = rep(NA_real_, n))
	for (i in which(!is.na(rate))) out$rho[i] <- .rhoForDuplication(rate[i], out$p[i], out$cycles[i])
	out
}

.simEngine <- function(mu, par, kvec, meanvec = par$mean[1], pcrvec = .pcrSamples(par, NULL, ncol(mu))) {
	G <- nrow(mu)
	n <- ncol(mu)
	cyc <- pcrvec$cycles
	pp <- pcrvec$p
	rho <- pcrvec$rho
	delta <- .delta(par, G)
	phi <- t(t(.trendFactor(mu, par$trend) * delta) * (kvec * exp(rep_len(meanvec, n))))
	phi <- pmin(pmax(phi, 1e-8), 1e4)
	lambda <- stats::rgamma(length(mu), shape = 1 / phi, scale = mu * phi)
	lambda[is.na(lambda)] <- 0
	lambda <- matrix(lambda, G, n)
	rate <- lambda
	on <- !is.na(rho)
	if (any(on)) {
		rate0 <- t(t(lambda[, on, drop = FALSE]) * rho[on])
		mol <- stats::rpois(length(rate0), rate0)
		amp <- matrix(pcrAmplify(mol, rep(pp[on], each = G), rep(cyc[on], each = G)), G, sum(on))
		tot <- colSums(amp)
		tot[tot == 0] <- 1
		rate[, on] <- t(t(amp) / tot * colSums(mu[, on, drop = FALSE]))
	}
	y <- stats::rpois(length(rate), rate)
	if (any(y > .Machine$integer.max))
		stop("a simulated count exceeds the largest R integer (", .Machine$integer.max, "); use a smaller library.size")
	list(counts = matrix(as.integer(y), G, n), delta = delta, phi = phi)
}
