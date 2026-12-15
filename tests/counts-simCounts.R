source("preamble.R")
## structure, from a simAbundance object and from a plain matrix
set.seed(4)
a <- simAbundance(rep(c("A", "B", "C"), c(3, 3, 4)), ngenes = 500, effects = "reference")
s <- simCounts(a)
stopifnot(inherits(s, "simCounts"), is.integer(s$counts), identical(dim(s$counts), c(500L, 10L)), !anyNA(s$counts))
stopifnot(identical(colnames(s$lfc), c("A", "B", "C")), identical(s$samples$group, a$group), near(colMeans(s$counts), 2e7 * a$size / 500, 0.05))
stopifnot(identical(s$deVsFirst, a$deVsFirst), identical(s$lfcVsFirst, a$lfcVsFirst), identical(s$size, a$size))
s <- simCounts(a$abundance)
stopifnot(is.null(s$lfc), is.null(s$samples$group), is.null(s$size), is.null(s$deVsFirst), identical(dim(s$counts), c(500L, 10L)))
ab <- simAbundance(rep(c("A", "B"), each = 2), ngenes = 100, batch = rep(c("b1", "b2"), 2))
stopifnot(identical(simCounts(ab)$blfc, ab$blfc))
expectError(simCounts(a$abundance * 2), "sum to 1")
## a count past the R integer range is an error, not NA
set.seed(3)
expectError(simCounts(simAbundance(c("A", "B"), ngenes = 2), library.size = 1e10), "largest R integer")
expectError(simCounts(matrix(-1, 2, 2)), "non-negative")
expectError(simCounts(a, params = list(mean = 1)), "simParams")

## dispersion: phi = T(mu) exp(mean) delta k; delta has log-mean 0 and variance var
set.seed(5)
s <- simCounts(simAbundance(rep("A", 2), ngenes = 100, effects = "reference"), params = simParams(trend = "inverse", mean = -3))
stopifnot(near(s$phi, (1 + 1 / s$mu) * exp(-3) * s$delta, 1e-10))
for (dd in c("invchisq", "lognormal")) {
  set.seed(6)
  s <- simCounts(simAbundance(rep("A", 2), ngenes = 20000, effects = "reference"), params = simParams(dd, mean = -3, var = 0.4))
  stopifnot(near(mean(log(s$delta)), 0, 0.01), near(var(log(s$delta)), 0.4, 0.05), near(mean(log(s$phi[, 1])), -3, 0.01))
}
# extreme gene-wise variation gives no NA; var = 0 gives delta = 1
set.seed(13)
stopifnot(all(simCounts(simAbundance(rep("A", 4), ngenes = 500, effects = "reference"), params = simParams(var = 0))$delta == 1))
for (dd in c("invchisq", "lognormal", "PTIII")) stopifnot(!anyNA(simCounts(simAbundance(rep("A", 4), ngenes = 2000, effects = "reference"), params = simParams(dd, trend = "inv-sq", var = 5))$counts))
# one mean per group (named, unnamed with group); noisy samples multiply phi by k
set.seed(16)
a <- simAbundance(rep(c("A", "B"), each = 3), ngenes = 500, de = list(prop = 0), effects = "reference")
for (s in list(simCounts(a, params = simParams(mean = c(B = -2, A = -3))), simCounts(a$abundance, params = simParams(mean = c(-3, -2)), group = a$group)))
  stopifnot(near(s$phi[, 4] / s$phi[, 1], rep(exp(1), 500), 1e-10), near(s$phi[, 2] / s$phi[, 1], rep(1, 500), 1e-10))
expectError(simCounts(a$abundance, params = simParams(mean = c(-3, -2))), "group is needed")
expectError(simCounts(a, params = simParams(mean = c(-3, -2, -1))), "one value per group")
expectError(simCounts(a, params = simParams(mean = c(A = -3, C = -2))), "group levels")
set.seed(9)
s <- simCounts(simAbundance(rep(c("A", "B"), each = 3), ngenes = 200, effects = "reference"), params = simParams(trend = "inv-sq", k = 4, noisy = 6))
stopifnot(near(s$phi[, 6] / s$phi[, 5], rep(4, 200), 1e-10), identical(s$samples$k, c(1, 1, 1, 1, 1, 4)))
expectError(simCounts(simAbundance(rep("A", 3), ngenes = 10), params = simParams(k = 2, noisy = 4)), "noisy")

## variance: mu + phi mu^2 without PCR (each trend), omega mu + phi mu^2 with PCR (also per group)
vratio <- function(s, j, omega) {
  m <- rowMeans(s$counts[, j])
  v <- apply(s$counts[, j], 1, var)
  ok <- m > 5
  median(v[ok] / (omega * m[ok] + s$phi[ok, which(j)[1]] * m[ok]^2))
}
for (tr in c("null", "inverse", "inv-sq")) {
  set.seed(7)
  s <- simCounts(simAbundance(rep("A", 400), ngenes = 300, effects = "reference"), params = simParams(trend = tr, var = 0), library.size = 1e6)
  stopifnot(near(vratio(s, rep(TRUE, 400), 1), 1, 0.1))
}
om <- 1 + (1 + SIRAT:::pcrMoments(0.8, 12)[["kappa"]]) / SIRAT:::.rhoForDuplication(0.5, 0.8, 12)
set.seed(8)
s <- simCounts(simAbundance(rep("A", 300), ngenes = 300, effects = "reference"), params = simParams(mean = log(1e-4), var = 0, duplication.rate = 0.5), library.size = 1e6)
stopifnot(near(vratio(s, rep(TRUE, 300), om), 1, 0.15))
set.seed(17)
a <- simAbundance(rep(c("A", "B"), each = 200), ngenes = 300, de = list(prop = 0), effects = "reference")
s <- simCounts(a, params = simParams(mean = log(1e-4), var = 0, duplication.rate = c(A = NA, B = 0.5)), library.size = 1e6)
stopifnot(near(vratio(s, a$group == "A", 1), 1, 0.15), near(vratio(s, a$group == "B", om), 1, 0.15))
expectError(simCounts(a, params = simParams(duplication.rate = 0.3, pcr.cycles = c(0, 12, 5))), "one value per group")
# no PCR without a duplication rate, whatever the other PCR settings
set.seed(16)
r0 <- simCounts(a, params = simParams(pcr.cycles = 0))
set.seed(16)
stopifnot(identical(r0$counts, simCounts(a, params = simParams(pcr.cycles = 20, pcr.efficiency = 0.5))$counts))
# PCR with no molecules gives zero counts
set.seed(15)
s <- simCounts(simAbundance(rep("A", 3), ngenes = 50), params = simParams(duplication.rate = 1 - 1e-9), library.size = 10)
stopifnot(!anyNA(s$counts), all(s$counts >= 0))

## reproducibility and library sizes
ab <- simAbundance(rep(c("A", "B"), each = 2), ngenes = 100)
set.seed(10)
r1 <- simCounts(ab, params = simParams(duplication.rate = 0.3, pcr.cycles = 5))
set.seed(10)
stopifnot(identical(r1$counts, simCounts(ab, params = simParams(duplication.rate = 0.3, pcr.cycles = 5))$counts))
a3 <- simAbundance(rep("A", 3), ngenes = 50, effects = "reference")
stopifnot(near(simCounts(a3, library.size = c(1e6, 2e6, 3e6))$samples$library.size, c(1e6, 2e6, 3e6), 1e-12))
stopifnot(near(simCounts(a3$abundance[, 1:2], params = simParams(), library.size = c(1e6, 3e6))$samples$library.size, c(1e6, 3e6), 1e-12))
expectError(simCounts(a3, library.size = rep(1e6, 5)), "length 1 or n = 3")
expectError(simCounts(a3, params = simParams(), library.size = c(1e6, 2e6)), "length 1 or n = 3")
expectError(simCounts(a3, library.size = c(1e6, -1, 1)), "library.size")

## composition: "fixnull" (default) keeps mu = p_g N_i for null genes; "rescale" keeps library totals at N_i
set.seed(18)
a <- simAbundance(rep(c("A", "B"), each = 3), ngenes = 1000, de = list(prop = 0.1, lfc = 2), effects = "reference")
s0 <- simCounts(a, library.size = 1e7, composition = "rescale")
s1 <- simCounts(a, library.size = 1e7)
nul <- !a$deVsFirst[, "B"]
stopifnot(identical(c(s1$composition, s0$composition), c("fixnull", "rescale")), near(s1$mu[nul, ], matrix(a$baseline[nul] * 1e7, sum(nul), 6), 1e-10))
stopifnot(near(s1$samples$library.size, 1e7 * a$size, 1e-12), near(colSums(s1$mu), 1e7 * a$size, 1e-10), near(colSums(s0$mu), rep(1e7, 6), 1e-10))
stopifnot(near(s0$mu[nul, 4] / s0$mu[nul, 1], rep(1 / a$size[4], sum(nul)), 1e-10))
s2 <- simCounts(a$abundance, library.size = 1e7)   # a plain matrix carries no S_i: library.size as given
stopifnot(near(colSums(s2$mu), rep(1e7, 6), 1e-10), identical(s2$composition, "rescale"))
expectError(simCounts(a$abundance, composition = "fixnull"), "simAbundance")
cat("test-simCounts: OK\n")
