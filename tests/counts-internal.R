# Internal helpers: makeLFC, PCR, Good-Turing baselines, built-in data, trigamma inverse, trend factor, gene-wise factor.
source("preamble.R")
makeLFC <- SIRAT:::makeLFC
pcrAmplify <- SIRAT:::pcrAmplify
pcrMoments <- SIRAT:::pcrMoments
baselineQuantiles <- SIRAT:::baselineQuantiles
baselineProps <- SIRAT:::.baselineProps
goodTuring <- SIRAT:::.goodTuringProportions

## makeLFC: round(prop * G) DE genes per later group, sizes by dist
set.seed(3)
m <- makeLFC(1000, 3, prop = 0.1)
stopifnot(identical(dim(m), c(1000L, 3L)), all(m[, 1] == 0), all(colSums(m != 0)[2:3] == 100))
stopifnot(all(abs(m[m != 0]) == 2), any(m > 0), any(m < 0))
x <- makeLFC(5000, 2, prop = 0.5, lfc = 1.5, dist = "uniform")[, 2]
x <- x[x != 0]
stopifnot(all(abs(x) <= 1.5), abs(mean(x)) < 0.1, near(var(x), 1.5^2 / 3, 0.1))
x <- makeLFC(5000, 2, prop = 0.5, lfc = 2, dist = "normal")[, 2]
x <- x[x != 0]
stopifnot(abs(mean(x)) < 0.1, near(sd(x), 2, 0.05), all(makeLFC(10, 1) == 0))
# prop and lfc per later group; one dist for every group
set.seed(31)
m <- makeLFC(4000, 3, prop = c(0.1, 0.05), lfc = c(1, 2), dist = "normal")
stopifnot(sum(m[, 2] != 0) == 400, sum(m[, 3] != 0) == 200, near(sd(m[m[, 2] != 0, 2]), 1, 0.1), near(sd(m[m[, 3] != 0, 3]), 2, 0.15))
expectError(makeLFC(10, 3, dist = c("null", "normal")), "one family for every level")
expectError(makeLFC(10, 4, dist = c("null", "uniform", "normal")), "one family for every level")
# draws are stable across versions (values saved from an earlier version)
set.seed(5)
m <- makeLFC(1000, 3, prop = 0.1, lfc = 1.5, dist = "uniform")
stopifnot(near(sum(m), -3.6445445863064378, 1e-12), identical(which(m[, 3] != 0)[1:3], c(1L, 2L, 25L)))
stopifnot(near(m[which(m[, 2] != 0)[1:2], 2], c(1.294915504754, 0.338275775313), 1e-10))
expectError(makeLFC(10, 2, prop = 2), "prop")
expectError(makeLFC(10, 2, lfc = -1), "lfc")
expectError(makeLFC(10, 2, dist = "gamma"), "dist must be")
expectError(makeLFC(10, 3, dist = c("null", "beta")), "dist must be")
expectError(makeLFC(10, 3, prop = c(0.1, 0.2, 0.3)), "one per level after the first (2)")

## pcrAmplify / pcrMoments
set.seed(2)
z <- pcrAmplify(rep(1, 2e5), 0.9, 12)
m <- pcrMoments(0.9, 12)
stopifnot(near(mean(z), m[["mean"]], 0.01), near(var(z), m[["var"]], 0.03), near(m[["kappa"]], (0.1 / 1.9) * (1 - 1.9^-12), 1e-12))
stopifnot(identical(pcrAmplify(c(0, 0), 0.9, 12), c(0, 0)), identical(pcrAmplify(c(3, 5), 0.9, 0), c(3, 5)))
stopifnot(near(pcrAmplify(2e7, 0.9, 2) / (2e7 * 1.9^2), 1, 0.001))
set.seed(3)
z <- pcrAmplify(rep(1000, 4), p = c(0.9, 0.9, 0.5, 0.5), cycles = c(0, 2, 2, 0))   # per-molecule p and cycles
stopifnot(z[1] == 1000, z[4] == 1000, near(z[2], 1000 * 1.9^2, 0.05), near(z[3], 1000 * 1.5^2, 0.05))
mm <- pcrMoments(c(0.8, 0.9, 0.9), c(10, 12, 0))   # vectorised: one row per pair
stopifnot(identical(dim(mm), c(3L, 3L)), identical(colnames(mm), c("mean", "var", "kappa")))
stopifnot(near(mm[1, ], pcrMoments(0.8, 10), 1e-12), near(mm[2, ], m, 1e-12), near(mm[3, ], c(1, 0, 0), 1e-12))

## duplication rate <-> molecules per expected read (rho = C / N of simBulk)
rhoFor <- SIRAT:::.rhoForDuplication
dupRate <- SIRAT:::.duplicationRate
stopifnot(near(dupRate(rhoFor(0.3, 0.8, 12), 0.8, 12), 0.3, 1e-8), near(dupRate(rhoFor(0.6, 0.7, 15), 0.7, 15), 0.6, 1e-8))
r <- rhoFor(0.3, 0.8, 0)   # no amplification: d = 1 - rho (1 - exp(-1 / rho))
stopifnot(near(1 - r * -expm1(-1 / r), 0.3, 1e-8), rhoFor(0.5, 0.8, 12) < rhoFor(0.3, 0.8, 12))
# SIRAT:::.complexityForDuplication(rate, N, ...) / N, a Monte Carlo solver with 20000 copy numbers
stopifnot(near(rhoFor(0.3, 0.8, 12), 1.43176, 0.003), near(rhoFor(0.5, 0.8, 12), 0.67201, 0.003), near(rhoFor(0.1, 0.9, 8), 4.89517, 0.003))
# the model itself: Poisson(rho * lambda) molecules, PCR, Poisson reads; duplicates = reads - observed molecules
set.seed(5)
C <- 2e5
X <- pcrAmplify(rep(1, C), 0.8, 12)
reads <- rpois(C, C / 0.5 * X / sum(X))
stopifnot(near(1 - sum(reads > 0) / sum(reads), dupRate(0.5, 0.8, 12), 0.005))

## Good-Turing proportions (match edgeR::goodTuringProportions to 1e-13): columns sum to 1, zeros share n_1 / N
set.seed(1)
counts <- matrix(rnbinom(2000 * 4, mu = rep(exp(rnorm(2000, 3, 2)), 4), size = 5), 2000)
gt <- goodTuring(counts)
x1 <- counts[, 1]
stopifnot(near(colSums(gt), rep(1, 4), 1e-12), near(gt[x1 == 0, 1], rep(sum(x1 == 1) / sum(x1) / sum(x1 == 0), sum(x1 == 0)), 1e-12))
expectError(goodTuring(matrix(c(0, 1.5, 2, 10), 4)), "non-negative integers")

## baselineQuantiles and baseline proportions; G = NULL takes the number of reference genes
b <- baselineQuantiles(counts)
stopifnot(identical(names(b), c("qgrid", "qprop", "G")), b$G == 2000, length(b$qgrid) == 20001)
stopifnot(length(baselineProps(NULL, b)) == 2000, near(sum(baselineProps(500, b)), 1, 1e-12))
stopifnot(near(baselineProps(3, c(1, 1, 2)), c(0.25, 0.25, 0.5), 1e-12), length(baselineProps(NULL, c(1, 1, 2))) == 3)
p <- baselineProps(1000, NULL)
stopifnot(length(p) == 1000, near(sum(p), 1, 1e-12), all(diff(p) >= 0), all(p > 0), identical(p, baselineProps(1000, "basal")))
expectError(baselineProps(4, c(1, 1, 2)), "length")
expectError(baselineProps(NULL, b[c("qgrid", "qprop")]), "ngenes must be given")
expectError(baselineProps(100, "liver"), "arg")

## built-in baselines: name, number of reference genes, increasing quantiles on 20001 grid points
G <- c(basal = 34544, H1975 = 34794, kidney = 19785, soleus = 34154)
for (n in names(G)) {
  bi <- get(paste0(if (n == "H1975") "h1975" else n, "Baseline"), envir = asNamespace("SIRAT"))
  stopifnot(bi$G == G[[n]], length(bi$qgrid) == 20001, all(diff(bi$qprop) >= 0), length(baselineProps(NULL, n)) == G[[n]])
}

## trigamma inverse, including the asymptotic branches; literal trend factors
for (x in c(1e-8, 1e-3, 0.2, trigamma(5), 1, 10, 1e4, 1e8)) stopifnot(near(trigamma(SIRAT:::.trigammaInverse(x)), x, 1e-6))
mu <- matrix(c(4, 100), 2, 1)
stopifnot(near(SIRAT:::.trendFactor(mu, "null"), matrix(1, 2, 1), 1e-12), near(SIRAT:::.trendFactor(mu, "inverse"), 1 + 1 / mu, 1e-12),
  near(SIRAT:::.trendFactor(mu, "inv-sq"), (1 + 1 / sqrt(mu))^2, 1e-12))
# gene-wise factor: log-mean 0 and log-variance var for both distributions; var = 0 gives 1 without random draws
set.seed(5)
for (dd in c("invchisq", "lognormal")) {
  dl <- SIRAT:::.delta(simParams(dd, var = 0.3), 2e5)
  stopifnot(abs(mean(log(dl))) < 0.01, abs(var(log(dl)) - 0.3) < 0.01)
}
r0 <- .Random.seed
stopifnot(all(SIRAT:::.delta(simParams(var = 0), 10) == 1), all(SIRAT:::.delta(simParams("PTIII", var = 0), 10) == 1),
  identical(.Random.seed, r0))
# PTIII: log delta has mean 0, variance var and skewness s (s = 0: normal); default s is that of invchisq with the same var
skew <- function(x) mean((x - mean(x))^3) / mean((x - mean(x))^2)^1.5
set.seed(6)
s0 <- SIRAT:::.invchisqSkewness(0.3)
stopifnot(abs(skew(log(SIRAT:::.delta(simParams(var = 0.3), 2e5))) - s0) < 0.05)
for (s in list(-1, 0, 1, NULL)) {
  ld <- log(SIRAT:::.delta(simParams("PTIII", var = 0.3, skewness = s), 2e5))
  stopifnot(abs(mean(ld)) < 0.01, abs(var(ld) - 0.3) < 0.01, abs(skew(ld) - if (is.null(s)) s0 else s) < 0.05)
}
cat("test-internal: OK\n")
