.perMillion <- function(x) 1e6 * t(t(x) / colSums(x))

.dispersion <- function(M, efflen, library.size, group, gene, par) {
	delta <- if (par$unit == "gene") {
		u <- unique(gene)
		.delta(par, length(u))[match(gene, u)]
	} else .delta(par, nrow(M))
	tf <- 1
	if (par$trend != "null") {
		if (is.null(efflen))
			stop("a dispersion trend needs the EffectiveLength column of the baseline")
		w <- M * efflen
		mu <- t(t(w) / colSums(w) * library.size)
		tf <- .trendFactor(mu, par$trend)
	}
	kvec <- rep(1, length(group))
	kvec[par$noisy] <- par$k
	phi <- t(t(tf * matrix(delta, nrow(M), ncol(M))) * (kvec * exp(.groupExpand(par$mean, group, ncol(M), "mean"))))
	pmin(pmax(phi, 1e-8), 1e4)
}

.drawTPM <- function(M, phi) {
	expr <- rgamma(length(M), shape = 1 / phi, scale = M * phi)
	expr[is.na(expr)] <- 0
	.perMillion(matrix(expr, nrow(M), ncol(M)))
}
