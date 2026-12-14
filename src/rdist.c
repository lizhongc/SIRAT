/*
 * rdist.c -- random variates from standard distributions, driven by the xoshiro256** streams of
 * xoshiro.c: binomial, normal, gamma and beta.
 *
 * Role in the simulator. These draws are made inside OpenMP parallel regions, each thread on the
 * stream of its own chunk. They therefore use no R API (R is not thread-safe) and no global
 * mutable state; the only global data is a table of log-factorials that sirat_rdist_init() fills
 * once, outside any parallel region, and that is read-only afterwards. For the same reason the C
 * library function lgamma() is not used (it may write the global variable signgam and is not
 * guaranteed thread-safe); log-factorials come from the table or from Stirling's series instead.
 * Every variate is a deterministic function of the state of the stream it is drawn on.
 *
 * Methods:
 *   Binomial(n, p): inversion (sequential search from k = 0) when n * min(p, 1 - p) < 10, and
 *     otherwise the transformed rejection method with squeeze BTRS of Hormann (1993), "The
 *     generation of binomial random variates", J. Statist. Comput. Simul. 46, 101-110. The case
 *     p > 1/2 is reduced to p < 1/2 by symmetry.
 *   Normal(0, 1): the Box-Muller transform.
 *   Gamma(a, 1): Marsaglia and Tsang (2000), "A simple method for generating gamma variables",
 *     ACM Trans. Math. Softw. 26, 363-372, with the boost Gamma(a) = Gamma(a + 1) * U^(1/a) for
 *     a < 1.
 *   Beta(a, b): X / (X + Y) with independent X ~ Gamma(a, 1) and Y ~ Gamma(b, 1).
 */

#include <math.h>
#include <stdint.h>
#include "SIRAT.h"

/* Size of the log-factorial table: log(k!) is tabulated for k = 0..LFACT_N - 1. */
#define LFACT_N 1024

static double lfact_table[LFACT_N];
static int lfact_ready = 0;

/*
 * sirat_rdist_init -- fill the table lfact_table[k] = log(k!) for k = 0..1023 by the recursion
 * log(k!) = log((k - 1)!) + log(k). Must be called once before sirat_rbinom(), outside parallel
 * regions; later calls do nothing.
 */
void sirat_rdist_init(void)
{
	int k;
	if (lfact_ready)
	{
		return;
	}
	lfact_table[0] = 0;
	for (k = 1; k < LFACT_N; k++)
	{
		lfact_table[k] = lfact_table[k - 1] + log((double)k);
	}
	lfact_ready = 1;
}

/*
 * lfact -- log(k!) for a nonnegative integer k held in a double. Below 1024 it is read from the
 * table; from 1024 on it is Stirling's series
 *   log(k!) = (k + 1/2) log(k) - k + log(2 pi) / 2 + 1/(12 k) - 1/(360 k^3) + 1/(1260 k^5) - ...
 * (0.918938... is log(2 pi) / 2), truncated after the k^-5 term. The first omitted term is
 * 1/(1680 k^7) < 1e-24 for k >= 1024, far below double precision.
 */
static double lfact(double k)
{
	double r;
	if (k < LFACT_N)
	{
		return lfact_table[(int)k];
	}
	r = 1.0 / (k * k);
	return (k + 0.5) * log(k) - k + 0.91893853320467274178 + (1.0 / 12 - r * (1.0 / 360 - r / 1260)) / k;
}

/*
 * sirat_rbinom -- Binomial(n, p) variate: the number of successes in n independent trials with
 * success probability p, P(X = k) = C(n, k) p^k (1 - p)^(n - k), k = 0..n.
 *
 * Inputs: g, the stream; n >= 0; p (p <= 0 or NaN gives 0 and p >= 1 gives n). Side effect: advances g.
 * Requires sirat_rdist_init(). Returns the variate.
 *
 * Symmetry: if X ~ Bin(n, 1 - p) then n - X ~ Bin(n, p). For p > 1/2 the code draws with 1 - p
 * and returns n minus the result, so below p <= 1/2 and q = 1 - p.
 *
 * Small mean, n p < 10: inversion. With U uniform on [0, 1), return the smallest k with
 * U < P(X <= k). The probabilities are generated on the fly from
 *   P(0) = q^n,   P(k) = P(k - 1) * (n - k + 1) / k * p / q,
 * which the code writes as P(k) = P(k - 1) * (a / k - s) with s = p / q and a = (n + 1) s. Instead
 * of accumulating the CDF, the search subtracts P(0), P(1), ... from U until what is left of U
 * falls below the current P(k). The expected number of steps is about 1 + n p < 11. Rounding can
 * leave the computed probabilities summing to slightly less than 1, so a U that runs past k = n
 * is discarded and the search restarts with a new U (this happens with negligible probability).
 *
 * Large mean, n p >= 10: BTRS (Hormann 1993), transformed rejection with squeeze. Notation:
 * f(k) = P(X = k), m = floor((n + 1) p) the mode, spq = sqrt(n p q) the standard deviation, and
 * the constants of the method
 *   b = 1.15 + 2.53 spq,  a = -0.0873 + 0.0248 b + 0.01 p,  c = n p + 1/2,
 *   v_r = 0.92 - 4.2 / b,  alpha = (2.83 + 5.1 / b) spq.
 * Steps of one trial:
 *   1. Draw U uniform on [-1/2, 1/2) and V uniform on [0, 1); let us = 1/2 - |U|.
 *   2. Map U to y = F(U) = (2 a / us + b) U + c and let k = floor(y). F is increasing, with
 *      derivative F'(U) = a / us^2 + b, and its image has heavy, Cauchy-like tails centred near
 *      the mean; k outside 0..n is rejected at once.
 *   3. Squeeze: if us >= 0.07 and V <= v_r, accept k. In this central box the hat is known to lie
 *      below the binomial, so no probability needs computing (the common case).
 *   4. Otherwise accept k if
 *        log(V alpha / (a / us^2 + b)) <= log f(k) - log f(m)
 *                                       = h - log(k!) - log((n - k)!) + (k - m) log(p / q),
 *      with h = log(m!) + log((n - m)!) (the binomial coefficient and powers of p and q of f(k)
 *      relative to f(m)); else start a new trial.
 * Why it is exact: y = F(U) has density g(y) = 1 / F'(U) = 1 / (a / us^2 + b), the "hat". Given y,
 * step 4 accepts with probability f(floor(y)) / (f(m) alpha g(y)), which is at most 1 because the
 * constants are chosen so that alpha g(y) >= f(floor(y)) / f(m) for all y. The accepted y then
 * has density proportional to g(y) * f(floor(y)) / g(y) = f(floor(y)), so floor(y) has
 * probabilities proportional to f(k), i.e. exactly Bin(n, p). The squeeze of step 3 only accepts
 * where step 4 would surely accept, so it does not change the distribution. The expected number
 * of trials stays close to 1 for all n and p in this range.
 */
uint64_t sirat_rbinom(sirat_xo *g, uint64_t n, double p)
{
	int flip = 0;
	double q;
	uint64_t x;
	if (n == 0 || !(p > 0))
	{
		return 0;
	}
	if (p >= 1)
	{
		return n;
	}
	if (p > 0.5)
	{
		p = 1 - p;
		flip = 1;
	}
	q = 1 - p;
	if ((double)n * p < 10)
	{
		/* inversion: subtract P(0), P(1), ... from u until u <= P(x); r holds P(x) */
		double s = p / q;
		double a = ((double)n + 1) * s;
		while (1)
		{
			double r = exp((double)n * log1p(-p));
			double u = sirat_xo_unif(g);
			x = 0;
			while (u > r && x <= n)
			{
				u -= r;
				x++;
				r *= a / (double)x - s;
			}
			if (x <= n)
			{
				break;
			}
		}
	}
	else
	{
		/* BTRS (Hormann 1993): constants of the hat, the squeeze box and the mode m */
		double nd = (double)n;
		double spq = sqrt(nd * p * q);
		double b = 1.15 + 2.53 * spq;
		double a = -0.0873 + 0.0248 * b + 0.01 * p;
		double c = nd * p + 0.5;
		double vr = 0.92 - 4.2 / b;
		double alpha = (2.83 + 5.1 / b) * spq;
		double lpq = log(p / q);
		double m = floor((nd + 1) * p);
		double h = lfact(m) + lfact(nd - m);
		while (1)
		{
			/* trial: candidate k = floor(F(u)); reject k outside 0..n */
			double u = sirat_xo_unif(g) - 0.5;
			double v = sirat_xo_unif(g);
			double us = 0.5 - fabs(u);
			double k = floor((2 * a / us + b) * u + c);
			if (k < 0 || k > nd)
			{
				continue;
			}
			/* squeeze: quick acceptance in the central box */
			if (us >= 0.07 && v <= vr)
			{
				x = (uint64_t)k;
				break;
			}
			/* exact test: log(v * alpha * hat) against log(f(k) / f(m)) */
			v = log(v * alpha / (a / (us * us) + b));
			if (v <= h - lfact(k) - lfact(nd - k) + (k - m) * lpq)
			{
				x = (uint64_t)k;
				break;
			}
		}
	}
	return flip ? n - x : x;
}

/*
 * sirat_rnorm -- standard normal variate by the Box-Muller transform.
 *
 * Input: g. Side effect: advances g by two draws. Returns Z ~ N(0, 1).
 *
 * Method: with U1 uniform on (0, 1] (1 minus a draw in [0, 1), so log(U1) is finite) and U2 uniform
 * on [0, 1), Z = sqrt(-2 log U1) cos(2 pi U2). Reason: for two independent standard normals the
 * squared radius R^2 is exponential with mean 2 (so R = sqrt(-2 log U1)) and the angle is uniform
 * on [0, 2 pi) independently of R; Z = R cos(angle) is one coordinate. The second coordinate
 * R sin(angle) is also N(0, 1) but is not kept, so that no state is carried between calls.
 */
double sirat_rnorm(sirat_xo *g)
{
	double u1 = 1 - sirat_xo_unif(g);
	double u2 = sirat_xo_unif(g);
	return sqrt(-2 * log(u1)) * cos(6.28318530717958647693 * u2);
}

/*
 * sirat_rgamma -- Gamma(shape, 1) variate, shape > 0: density x^(shape - 1) e^(-x) / Gamma(shape)
 * on x > 0.
 *
 * Input: g; shape. Side effect: advances g. Returns the variate.
 *
 * Shape >= 1: Marsaglia and Tsang (2000). Let d = shape - 1/3 and c = 1 / sqrt(9 d). Repeat:
 *   1. Draw x ~ N(0, 1) and set v = (1 + c x)^3; if 1 + c x <= 0 start again.
 *   2. Draw U uniform on (0, 1].
 *   3. Squeeze: if U < 1 - 0.0331 x^4, return d v.
 *   4. If log U < x^2 / 2 + d (1 - v + log v), return d v; otherwise start again.
 * Why it is exact: if Y = d v with v = (1 + c x)^3, the change of variables from Y ~ Gamma(shape)
 * to x gives x the density proportional to
 *   h(x) = exp(d log v - d v + d),   for 1 + c x > 0,
 * (the factor (1 + c x)^2 of the Jacobian combines with v^(shape - 1) to give v^d, since
 * 3 (shape - 1) + 2 = 3 d). One can show h(x) <= exp(-x^2 / 2), so h is dominated by the normal
 * density, and accepting a normal x with probability h(x) / exp(-x^2 / 2) gives x with density
 * proportional to h; step 4 is exactly this test on the log scale. The cheap bound
 * 1 - 0.0331 x^4 <= h(x) exp(x^2 / 2) lets step 3 accept most candidates without logarithms. The
 * acceptance rate is above 0.95 for all shape >= 1.
 *
 * Shape < 1: if Y ~ Gamma(shape + 1) and U is uniform on (0, 1], independent, then
 * Y U^(1/shape) ~ Gamma(shape). The code draws Y by a recursive call (shape + 1 >= 1) and
 * multiplies.
 */
double sirat_rgamma(sirat_xo *g, double shape)
{
	double d;
	double c;
	if (shape < 1)
	{
		double u = 1 - sirat_xo_unif(g);
		return sirat_rgamma(g, shape + 1) * pow(u, 1 / shape);
	}
	d = shape - 1.0 / 3;
	c = 1 / sqrt(9 * d);
	while (1)
	{
		double x = sirat_rnorm(g);
		double v = 1 + c * x;
		double u;
		if (v <= 0)
		{
			continue;
		}
		v = v * v * v;
		u = 1 - sirat_xo_unif(g);
		if (u < 1 - 0.0331 * x * x * x * x)
		{
			return d * v;
		}
		if (log(u) < 0.5 * x * x + d * (1 - v + log(v)))
		{
			return d * v;
		}
	}
}

/*
 * sirat_rbeta -- Beta(a, b) variate, a, b > 0: density proportional to x^(a - 1) (1 - x)^(b - 1)
 * on (0, 1).
 *
 * Input: g; a; b. Side effect: advances g. Returns the variate.
 *
 * Method: draw independent X ~ Gamma(a, 1) and Y ~ Gamma(b, 1) and return X / (X + Y). This is the
 * standard representation of the beta distribution: X / (X + Y) ~ Beta(a, b) (and it is
 * independent of X + Y ~ Gamma(a + b, 1)).
 * For shapes far below 1 both gamma variates can underflow to 0, and 0 / 0 is NaN. Beta(a, b) then
 * puts almost all its mass next to 0 and 1, with P(near 1) = a / (a + b) (its mean), so the code
 * returns 1 with that probability and 0 otherwise; for other shapes it never gets there.
 */
double sirat_rbeta(sirat_xo *g, double a, double b)
{
	double x = sirat_rgamma(g, a);
	double y = sirat_rgamma(g, b);
	if (!(x + y > 0))
	{
		return sirat_xo_unif(g) < a / (a + b) ? 1 : 0;
	}
	return x / (x + y);
}
