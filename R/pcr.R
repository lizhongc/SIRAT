# PCR amplification as a Galton-Watson process: in each cycle every molecule is copied with
# probability p. p and cycles are recycled to length(x), so molecules can differ in protocol. Binomial
# steps are exact below 1e7 molecules; above, the binomial increment is replaced by its normal
# approximation. x: starting molecules. Returns molecules after amplification.
pcrAmplify <- function(x, p, cycles) {
  x <- as.numeric(x)
  p <- rep_len(p, length(x))
  cycles <- rep_len(cycles, length(x))
  for (t in seq_len(max(cycles, 0))) {
    on <- cycles >= t
    small <- on & x < 1e7
    big <- on & !small
    inc <- numeric(length(x))
    inc[small] <- stats::rbinom(sum(small), x[small], p[small])
    if (any(big)) inc[big] <- pmax(0, stats::rnorm(sum(big), x[big] * p[big], sqrt(x[big] * p[big] * (1 - p[big]))))
    x <- x + inc
  }
  x
}

# Moments of amplification from one molecule: mean m^c, variance s^2 m^(c-1) (m^c - 1)/(m - 1),
# relative variance kappa = (1 - p)/(1 + p) (1 - m^-c), with m = 1 + p and s^2 = p(1 - p).
# p and cycles are recycled to a common length: one pair gives a named vector, several give a matrix with
# one row per pair and columns mean, var, kappa.
pcrMoments <- function(p, cycles) {
  len <- max(length(p), length(cycles))
  p <- rep_len(p, len)
  cycles <- rep_len(cycles, len)
  m <- 1 + p
  s2 <- p * (1 - p)
  v <- ifelse(cycles == 0, 0, s2 * m^(cycles - 1) * (m^cycles - 1) / (m - 1))
  out <- cbind(mean = m^cycles, var = v, kappa = (1 - p) / (1 + p) * (1 - m^(-cycles)))
  if (len == 1) out[1, ] else out
}

# Expected duplicate fraction of reads with rho starting molecules per expected read, as in
# simBulk(duplication.rate): d = 1 - rho E[1 - exp(-X / (rho E X))], X the copies of one molecule
# (Poisson reads, so N drops out). E exp(-tX) is the pgf of X at exp(-t), computed exactly by iterating
# the offspring pgf s (1 - p + p s) in the form q <- q (1 + p - p q), q = 1 - s.
.duplicationRate <- function(rho, p, cycles) {
  q <- -expm1(-1 / (rho * (1 + p)^cycles))
  for (t in seq_len(cycles)) q <- q * (1 + p - p * q)
  1 - rho * q
}

# rho with .duplicationRate(rho) = rate, for 0 < rate < 1 (the rate decreases from 1 to 0 in rho).
.rhoForDuplication <- function(rate, p, cycles) {
  f <- function(l) .duplicationRate(exp(l), p, cycles) - rate
  exp(stats::uniroot(f, c(-40, 40), tol = 1e-12)$root)
}
