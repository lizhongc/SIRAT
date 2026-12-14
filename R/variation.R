# Biological variation of simTPM(), parametrised as simParams() / .simEngine()
# (engine.R): the dispersion of transcript t in sample i is
#   phi_ti = T(mu_ti) * delta_u(t) * k_i * exp(mean_group(i)),
# with T the trend factor of the expected count mu_ti, delta a gene-wise factor with
# log-scale mean 0 and variance `var` (one per transcript or one per gene, `unit`),
# k_i = k for noisy samples and 1 otherwise. The TPM of the sample is a gamma draw with
# mean = the group mean and dispersion phi, rescaled to 1e6.

# .perMillion: rescale each column to sum to 1e6 (TPM).
.perMillion <- function(x) 1e6 * t(t(x) / colSums(x))

# .dispersion: phi (transcripts x samples) for sample means M (TPM) and simParams par.
#   efflen   effective lengths, needed for a trend (mu = library.size * M * efflen, rescaled).
#   library.size  expected library size per sample.
#   group    sample group factor; gene: gene of each transcript (for unit = "gene").
# Dispersions are bounded to [1e-8, 1e4].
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

# .drawTPM: gamma draw with mean M and dispersion phi (NA draws from tiny shapes are 0),
# each column rescaled to 1e6. Returns a transcripts x samples matrix.
.drawTPM <- function(M, phi) {
  expr <- rgamma(length(M), shape = 1 / phi, scale = M * phi)
  expr[is.na(expr)] <- 0
  .perMillion(matrix(expr, nrow(M), ncol(M)))
}
