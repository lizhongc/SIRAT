# Paired counts (A1, A2) with a differential ratio: two classes of the reads of each gene, such as two alleles or
# two isoforms, whose split can differ between groups.
# Totals T = simCounts(abundance, params, library.size, group, composition)$counts. The log2 ratio of gene g in
# sample i is eta_gi = log2(pi_gi / (1 - pi_gi)) = beta_g,c(i) + e_gi, e_gi ~ N(0, sigma_gi^2), with
# sigma_gi = sigma_c(i) exp(tau z_g), z_g ~ N(0, 1) (tau = 0: no gene-wise variation); A1 ~ Binomial(T, pi), A2 = T - A1.
# ratio: list(prop, lfc, dist) for makeLFC() (prop and lfc per later group named by level or in level order, as de in
# simAbundance()), or a G x nlevels(group) matrix of log2-ratio effects. The first group is the reference: its
# effects are those of the spec (0 for makeLFC), so a gene without a differential ratio has pi = 1/2 on the eta scale.
# sigma: one value, or one per group (as params$mean). group: needed only for a plain abundance matrix.
# RNG order: simCounts(), then the ratio effects (makeLFC), z (G draws), e (G x n draws), the binomial split; with the
# same seed the totals are those of simCounts() alone.
# Returns a list of class "simPairCounts": A1, A2, total (integer G x n), pi, eta, sigma (G x n), ratio (G x nlevels
# effects), ratioVsFirst (G x (nlevels - 1): beta of each later group minus the first), ratioDEVsFirst
# (ratioVsFirst != 0), group and counts (the simCounts() result, with the truth of the totals).
simPairCounts <- function(abundance, params = simParams(), ratio = list(prop = 0.1, lfc = 1, dist = "null"), sigma = 0.3, tau = 0,
  library.size = 2e7, group = NULL, composition = c("fixnull", "rescale")) {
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
  pi <- stats::plogis(eta * log(2))   # 2^eta / (1 + 2^eta), without overflow
  A1 <- matrix(as.integer(stats::rbinom(G * n, total, pi)), G, n, dimnames = dimnames(total))
  dimnames(eta) <- dimnames(pi) <- dimnames(sgm) <- dimnames(total)
  dimnames(beta) <- list(rownames(total), levels(group))
  vs <- beta[, -1, drop = FALSE] - beta[, 1]
  structure(list(A1 = A1, A2 = total - A1, total = total, pi = pi, eta = eta, sigma = sgm, ratio = beta,
    ratioVsFirst = vs, ratioDEVsFirst = vs != 0, group = group, counts = s), class = "simPairCounts")
}
