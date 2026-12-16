.fragmentPresets <- list(short=c(mean=180, sd=70, max=500), medium=c(mean=250, sd=85, max=1000), long=c(mean=300, sd=105, max=1000))

.fragWeights <- function(family, mu, sd, m, M)
{
	f <- m:M
	if(family == "gamma"){
		w <- stats::dgamma(f, shape=(mu/sd)^2, scale=sd^2/mu, log=TRUE)
	}else{
		s2 <- log(1 + (sd/mu)^2)
		w <- stats::dlnorm(f, meanlog=log(mu) - s2/2, sdlog=sqrt(s2), log=TRUE)
	}
	w <- exp(w - max(w))
	w / sum(w)
}

.truncMoments <- function(family, mu, sd, m, M)
{
	f <- m:M
	w <- .fragWeights(family, mu, sd, m, M)
	mm <- sum(f * w)
	c(mean=mm, sd=sqrt(sum((f - mm)^2 * w)))
}

.realisedParams <- function(family, mean, sd, m, M)
{
	if(mean <= m || mean >= M) stop("The realised fragment.length.mean must lie strictly between fragment.length.min and fragment.length.max.")
	obj <- function(p) {
		got <- suppressWarnings(.truncMoments(family, exp(p[1]), exp(p[2]), m, M))
		if(any(!is.finite(got))) return(Inf)
		sum((got / c(mean, sd) - 1)^2)
	}
	o <- stats::optim(c(log(mean), log(sd)), obj, control=list(reltol=1e-14, maxit=5000))
	got <- .truncMoments(family, exp(o$par[1]), exp(o$par[2]), m, M)
	if(max(abs(got / c(mean, sd) - 1)) > 1e-4) stop(sprintf("No %s distribution truncated to [%d, %d] has realised mean %g and sd %g; the closest is mean %.1f and sd %.1f.", if(family == "gamma") "gamma" else "log-normal", m, M, mean, sd, got[1], got[2]))
	c(mean=exp(o$par[1]), sd=exp(o$par[2]))
}

.complexityForDuplication <- function(rate, N, cycles, eta, eta.a, eta.b)
{
	X <- .Call(C_pcrCopies, as.integer(cycles), as.double(eta), as.double(eta.a), as.double(eta.b), c(20261006, 1), 20000L)
	mx <- mean(X)
	duprate <- function(C) 1 - C * mean(1 - exp(-N * X / (C * mx))) / N
	if(rate >= duprate(1)) stop(sprintf("duplication.rate must be below %.4f for library.size = %d.", duprate(1), N))
	f <- function(lc) duprate(exp(lc)) - rate
	hi <- log(N) + 20
	if(f(hi) > 0) stop("duplication.rate is too small to reach; give a larger rate or leave it out (every read pair its own molecule).")
	C <- exp(stats::uniroot(f, c(0, hi), tol=1e-10)$root)
	if(round(C) > .Machine$integer.max) stop(sprintf("duplication.rate = %g with library.size = %d needs %.3g library molecules, more than the 2147483647 supported; give a larger duplication.rate.", rate, N, C))
	C
}
