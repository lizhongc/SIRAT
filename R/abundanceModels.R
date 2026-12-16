.abDens <- list(LN2  = function(y, th) {
		w <- plogis(th[1])
		w * dnorm(y, th[2], exp(th[3])) + (1 - w) * dnorm(y, th[4], exp(th[5]))
	}, Zipf = function(y, th) {
		a <- exp(th[2])
		ifelse(y >= th[1], a * exp(-a * (y - th[1])), 0)
	})

.abCDF <- list(LN2  = function(y, th) {
		w <- plogis(th[1])
		w * pnorm(y, th[2], exp(th[3])) + (1 - w) * pnorm(y, th[4], exp(th[5]))
	}, Zipf = function(y, th) ifelse(y >= th[1], 1 - exp(-exp(th[2]) * (y - th[1])), 0))

.abStart <- list(LN2  = list(c(0.5, -4, log(2), 7, log(2)), c(1, -2, log(3), 6.5, log(1.5)), c(0, -6, log(1), 7.5, log(2.5))), Zipf = list(c(-5, log(0.3)), c(-2, log(0.15))))

.abEnv <- new.env(parent = emptyenv())
.abK1 <- 1000
.abGrid <- function() {
	if (is.null(.abEnv$W)) {
		grid <- seq(-25, 7.6, by = 0.005)
		W <- outer(0:.abK1, exp(grid), dpois)
		W <- sweep(W, 2, c(0.5, rep(1, length(grid) - 2), 0.5) * 0.005, "*")
		band <- apply(W, 1, function(r) range(which(r > 1e-15 * max(r))))
		.abEnv$start <- as.integer(band[1, ] - 1L)
		.abEnv$len <- as.integer(band[2, ] - band[1, ] + 1L)
		.abEnv$w <- unlist(lapply(seq_len(nrow(W)), function(i) W[i, band[1, i]:band[2, i]]))
		.abEnv$grid <- grid
		.abEnv$W <- W
	}
	.abEnv
}

.abPMF <- function(m, th) {
	q <- .abGrid()
	p <- .Call(C_bandSum, .abDens[[m]](q$grid, th), q$start, q$len, q$w)
	p[1] <- p[1] + .abCDF[[m]](q$grid[1], th)
	list(low = p, high = function(k) .abCDF[[m]](log(k + 0.5), th) - .abCDF[[m]](log(k - 0.5), th))
}

.abNLL <- function(th, m, k, n) {
	p <- .abPMF(m, th)
	lo <- k <= .abK1
	pk <- c(p$low[k[lo] + 1], p$high(k[!lo]))
	-sum(n * log(pmax(pk, 1e-300)))
}

.abFit <- function(m, x) {
	tb <- table(x)
	k <- as.numeric(names(tb)); n <- as.numeric(tb)
	best <- NULL
	for (st in .abStart[[m]]) {
		f <- optim(st, .abNLL, m = m, k = k, n = n, control = list(maxit = 4000))
		f <- optim(f$par, .abNLL, m = m, k = k, n = n, method = "BFGS", control = list(maxit = 1000))
		if (is.null(best) || f$value < best$value) best <- f
	}
	list(model = m, par = best$par, logLik = -best$value, N = sum(x))
}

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

.abDraw <- function(fit, n) {
	th <- fit$par
	switch(fit$model, LN2  = ifelse(runif(n) < plogis(th[1]), rnorm(n, th[2], exp(th[3])), rnorm(n, th[4], exp(th[5]))), Zipf = th[1] + rexp(n, exp(th[2])))
}

.abShift <- function(fit) {
	th <- fit$par
	if (fit$model == "LN2" && th[2] > th[4]) th <- c(-th[1], th[4:5], th[2:3])
	loc <- switch(fit$model, LN2 = c(2, 4), Zipf = 1)
	th[loc] <- th[loc] - log(fit$N)
	fit$par <- th
	fit$N <- 1
	fit
}
