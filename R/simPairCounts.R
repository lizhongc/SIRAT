simPairCounts <- function(abundance, params = simParams(), ratio = list(prop = 0.1, lfc = 1, dist = "null"), sigma = 0.3, tau = 0, library.size = 2e7, group = NULL, composition = c("fixnull", "rescale")) {
	if (is.null(group) && inherits(abundance, "simAbundance")) group <- abundance$group
	if (is.null(group)) stop("group is needed with a plain abundance matrix")
	if (anyNA(group)) stop("group must not contain NA")
	group <- droplevels(as.factor(group))
	if (!is.numeric(sigma) || anyNA(sigma) || any(!is.finite(sigma)) || any(sigma < 0)) stop("sigma must be non-negative and finite")
	if (length(sigma) != 1 && length(sigma) != nlevels(group)) stop("sigma must have one value, or one per group level")
	if (length(sigma) > 1 && !is.null(names(sigma)) && !setequal(names(sigma), levels(group))) stop("names of sigma must be the group levels")
	if (!is.numeric(tau) || length(tau) != 1 || !is.finite(tau) || tau < 0) stop("tau must be one non-negative number")
	if (!is.matrix(ratio) && !is.list(ratio)) stop("ratio must be a list(prop, lfc, dist) or a G x nlevels(group) matrix")
	s <- if (missing(composition)) simCounts(abundance, params = params, library.size = library.size, group = group)
		else simCounts(abundance, params = params, library.size = library.size, group = group, composition = composition)
	total <- s$counts
	G <- nrow(total)
	n <- ncol(total)
	if (length(group) != n) stop("group must have one label per sample")
	beta <- .effectMatrix(G, group, ratio, "ratio", "group")
	sg <- .groupExpand(sigma, group, n, "sigma")
	z <- stats::rnorm(G)
	sgm <- outer(exp(tau * z), sg)
	eta <- beta[, as.integer(group), drop = FALSE] + matrix(stats::rnorm(G * n), G, n) * sgm
	pi <- stats::plogis(eta * log(2))
	A1 <- matrix(as.integer(stats::rbinom(G * n, total, pi)), G, n, dimnames = dimnames(total))
	dimnames(eta) <- dimnames(pi) <- dimnames(sgm) <- dimnames(total)
	dimnames(beta) <- list(rownames(total), levels(group))
	vs <- beta[, -1, drop = FALSE] - beta[, 1]
	structure(list(A1 = A1, A2 = total - A1, total = total, pi = pi, eta = eta, sigma = sgm, ratio = beta, ratioVsFirst = vs, ratioDEVsFirst = vs != 0, group = group, counts = s), class = "simPairCounts")
}
