# Parameters of the Smyth-style simulation.
# The dispersion of gene g in sample i is phi_gi = T(mu_gi) * exp(mean) * delta_g * k_i: T is the trend
# factor ("null" 1, "inverse" 1 + 1/mu, "inv-sq" (1 + 1/sqrt(mu))^2), mean the log-scale level (one value,
# or one per group), delta_g the gene-wise shape with log-scale mean 0 and variance `var` from `dist` (for "PTIII" also skewness
# `skewness`; NULL: that of "invchisq" with the same var), and
# k_i = k for the noisy samples (indices noisy, checked against n by simCounts() and simTPM()), 1 otherwise.
# unit (simTPM() only): one delta per transcript ("transcript") or one per gene shared by its transcripts
# ("gene"); in simCounts() every row is its own unit.
# PCR, with the arguments of simBulk(): on when duplication.rate is given (NA: no PCR in that group);
# Poisson starting molecules with mean rho * lambda, rho solved from duplication.rate, pcr.cycles cycles with
# efficiency pcr.efficiency, Poisson reads. mean, duplication.rate, pcr.cycles and pcr.efficiency may have one
# value per group. PCR is for counts only: simTPM() refuses it (the PCR of reads is set in simFASTQ() and simBulk()).
# Returns a list of class "simParams".
simParams <- function(dist = c("invchisq", "lognormal", "PTIII"), trend = c("null", "inverse", "inv-sq"), mean = log(0.04), var = trigamma(5), skewness = NULL, k = 1, noisy = NULL, unit = c("transcript", "gene"), duplication.rate = NULL, pcr.cycles = 12, pcr.efficiency = 0.8) {
  dist <- match.arg(dist)
  trend <- match.arg(trend)
  unit <- match.arg(unit)
  par <- list(dist = dist, trend = trend, mean = mean, var = var, skewness = skewness, k = k, noisy = noisy, unit = unit, duplication.rate = duplication.rate,
    pcr.cycles = pcr.cycles, pcr.efficiency = pcr.efficiency)
  .validateParams(structure(par, class = "simParams"))
}

# Stops with a message naming the first invalid field; returns par unchanged otherwise.
.validateParams <- function(par) {
  scalar <- function(x) is.numeric(x) && length(x) == 1 && is.finite(x)
  vec <- function(x) is.numeric(x) && length(x) >= 1 && all(is.finite(x))
  if (!identical(length(par$dist), 1L) || !par$dist %in% c("invchisq", "lognormal", "PTIII")) stop("dist must be \"invchisq\", \"lognormal\" or \"PTIII\"")
  if (!identical(length(par$trend), 1L) || !par$trend %in% c("null", "inverse", "inv-sq")) stop("trend must be \"null\", \"inverse\" or \"inv-sq\"")
  if (!vec(par$mean)) stop("mean must be finite numbers, one or one per group")
  if (!scalar(par$var) || par$var < 0) stop("var must be a single non-negative number")
  if (!is.null(par$skewness) && !scalar(par$skewness)) stop("skewness must be NULL or a single finite number")
  if (!scalar(par$k) || par$k <= 0) stop("k must be a single positive number")
  nz <- par$noisy
  if (!is.null(nz) && (!vec(nz) || any(nz < 1) || any(nz != round(nz)))) stop("noisy must be NULL or sample indices (positive integers)")
  if (!identical(length(par$unit), 1L) || !par$unit %in% c("transcript", "gene")) stop("unit must be \"transcript\" or \"gene\"")
  if (!vec(par$pcr.cycles) || any(par$pcr.cycles < 0) || any(par$pcr.cycles != round(par$pcr.cycles))) stop("pcr.cycles must be non-negative integers, one or one per group")
  d <- par$duplication.rate
  if (!is.null(d) && (length(d) < 1 || !(is.numeric(d) || all(is.na(d))) || any(!is.na(d) & (d <= 0 | d >= 1)))) stop("duplication.rate must be NULL or numbers strictly between 0 and 1 (NA: no PCR), one or one per group")
  if (!vec(par$pcr.efficiency) || any(par$pcr.efficiency <= 0) || any(par$pcr.efficiency > 1)) stop("pcr.efficiency must be in (0, 1]")
  par
}
