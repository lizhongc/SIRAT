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

.duplicationRate <- function(rho, p, cycles) {
	q <- -expm1(-1 / (rho * (1 + p)^cycles))
	for (t in seq_len(cycles)) q <- q * (1 + p - p * q)
	1 - rho * q
}

.rhoForDuplication <- function(rate, p, cycles) {
	f <- function(l) .duplicationRate(exp(l), p, cycles) - rate
	exp(stats::uniroot(f, c(-40, 40), tol = 1e-12)$root)
}
