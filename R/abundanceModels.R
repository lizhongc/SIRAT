# Gene abundance models fitted as Poisson compounds (base R).
#
# A gene's expected count is lambda = exp(y); y has density g(y) under a model and the
# observed count is k ~ Poisson(lambda), so P(k) = integral of dpois(k, e^y) g(y) dy.
# Models (densities of y; `th` is the unconstrained parameter vector):
#   LN2   mixture of two log-normals          th = (logit w, mu1, log sd1, mu2, log sd2)
#   Zipf  Pareto in lambda (exponential in y) th = (y0, log a); Zipf exponent 1/a
# LN2 is used by dist = "EB" and "LN2" of makeBaseline(), Zipf by dist = "Zipf".

.abDens <- list(
  LN2  = function(y, th) {
    w <- plogis(th[1])
    w * dnorm(y, th[2], exp(th[3])) + (1 - w) * dnorm(y, th[4], exp(th[5]))
  },
  Zipf = function(y, th) {
    a <- exp(th[2])
    ifelse(y >= th[1], a * exp(-a * (y - th[1])), 0)
  })

.abCDF <- list(
  LN2  = function(y, th) {
    w <- plogis(th[1])
    w * pnorm(y, th[2], exp(th[3])) + (1 - w) * pnorm(y, th[4], exp(th[5]))
  },
  Zipf = function(y, th) ifelse(y >= th[1], 1 - exp(-exp(th[2]) * (y - th[1])), 0))

# Starting values on the log expected-count scale (several per model).
.abStart <- list(
  LN2  = list(c(0.5, -4, log(2), 7, log(2)), c(1, -2, log(3), 6.5, log(1.5)),
              c(0, -6, log(1), 7.5, log(2.5))),
  Zipf = list(c(-5, log(0.3)), c(-2, log(0.15))))

# Quadrature for counts k <= K1, built once on first use: a fixed grid of y (trapezoid
# rule, step 0.005) and W[k + 1, j] = dpois(k, e^y_j) times the trapezoid weight, so
# P(0:K1) = W %*% g(grid). Each row is non-negligible only on a contiguous band of the
# grid (about 3% of W), so P(0:K1) is computed from the bands (start, len, w) in C;
# weights below 1e-15 of their row maximum are dropped. For k > K1 the Poisson is far
# narrower than g and P(k) = G(log(k + 0.5)) - G(log(k - 0.5)).
.abEnv <- new.env(parent = emptyenv())
.abK1 <- 1000
.abGrid <- function() {
  if (is.null(.abEnv$W)) {
    grid <- seq(-25, 7.6, by = 0.005)
    W <- outer(0:.abK1, exp(grid), dpois)
    W <- sweep(W, 2, c(0.5, rep(1, length(grid) - 2), 0.5) * 0.005, "*")
    band <- apply(W, 1, function(r) range(which(r > 1e-15 * max(r))))
    .abEnv$start <- as.integer(band[1, ] - 1L)            # 0-based, for C
    .abEnv$len <- as.integer(band[2, ] - band[1, ] + 1L)
    .abEnv$w <- unlist(lapply(seq_len(nrow(W)), function(i) W[i, band[1, i]:band[2, i]]))
    .abEnv$grid <- grid
    .abEnv$W <- W
  }
  .abEnv
}

# .abPMF: marginal P(k) of model m. Returns list(low = P(0:K1), high = function(k) P(k)
# for k > K1).
.abPMF <- function(m, th) {
  q <- .abGrid()
  p <- .Call(C_bandSum, .abDens[[m]](q$grid, th), q$start, q$len, q$w)
  p[1] <- p[1] + .abCDF[[m]](q$grid[1], th)             # mass below the grid gives k = 0
  list(low = p, high = function(k) .abCDF[[m]](log(k + 0.5), th) -
                                   .abCDF[[m]](log(k - 0.5), th))
}

# .abNLL: negative log-likelihood of a count table (k = distinct counts, n = genes each).
.abNLL <- function(th, m, k, n) {
  p <- .abPMF(m, th)
  lo <- k <= .abK1
  pk <- c(p$low[k[lo] + 1], p$high(k[!lo]))
  -sum(n * log(pmax(pk, 1e-300)))
}

# .abFit: maximum likelihood fit of model m to integer gene counts x, from each
# starting value (Nelder-Mead then BFGS); the best fit is kept.
# Returns list(model, par, logLik, N = total count).
.abFit <- function(m, x) {
  tb <- table(x)
  k <- as.numeric(names(tb)); n <- as.numeric(tb)
  best <- NULL
  for (st in .abStart[[m]]) {
    f <- optim(st, .abNLL, m = m, k = k, n = n, control = list(maxit = 4000))
    f <- optim(f$par, .abNLL, m = m, k = k, n = n, method = "BFGS",
               control = list(maxit = 1000))
    if (is.null(best) || f$value < best$value) best <- f
  }
  list(model = m, par = best$par, logLik = -best$value, N = sum(x))
}

# .abPost: empirical Bayes abundances. For each gene, lambda is drawn from its
# posterior given its count k, p(y | k) proportional to dpois(k, e^y) g(y): on the
# quadrature grid for k <= K1 (plus a uniform jitter within a grid step), and as
# Gamma(k, 1) for k > K1, where g is flat over the width of the likelihood.
# Returns lambda for each gene, in the order of x.
.abPost <- function(fit, x) {
  q <- .abGrid()
  g <- .abDens[[fit$model]](q$grid, fit$par)
  lam <- numeric(length(x))
  for (k in unique(x[x <= .abK1])) {
    i <- which(x == k)
    w <- q$W[k + 1, ] * g
    if (k == 0) w[1] <- w[1] + .abCDF[[fit$model]](q$grid[1], fit$par)
    j <- sample.int(length(q$grid), length(i), replace = TRUE, prob = w)
    lam[i] <- exp(q$grid[j] + runif(length(i), -0.0025, 0.0025))
  }
  i <- which(x > .abK1)
  lam[i] <- rgamma(length(i), shape = x[i], rate = 1)
  lam
}

# .abDraw: n draws of y = log lambda from a fitted model.
.abDraw <- function(fit, n) {
  th <- fit$par
  switch(fit$model,
    LN2  = ifelse(runif(n) < plogis(th[1]), rnorm(n, th[2], exp(th[3])),
                  rnorm(n, th[4], exp(th[5]))),
    Zipf = th[1] + rexp(n, exp(th[2])))
}

# .abShift: express a fit on the log-proportion scale (location parameters minus
# log N), with the LN2 components ordered so that component 1 is the lower one.
.abShift <- function(fit) {
  th <- fit$par
  if (fit$model == "LN2" && th[2] > th[4]) th <- c(-th[1], th[4:5], th[2:3])
  loc <- switch(fit$model, LN2 = c(2, 4), Zipf = 1)
  th[loc] <- th[loc] - log(fit$N)
  fit$par <- th
  fit$N <- 1
  fit
}
