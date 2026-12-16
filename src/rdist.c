#include <math.h>
#include <stdint.h>
#include "SIRAT.h"

#define LFACT_N 1024

static double lfact_table[LFACT_N];
static int lfact_ready = 0;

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
			double u = sirat_xo_unif(g) - 0.5;
			double v = sirat_xo_unif(g);
			double us = 0.5 - fabs(u);
			double k = floor((2 * a / us + b) * u + c);
			if (k < 0 || k > nd)
			{
				continue;
			}
			if (us >= 0.07 && v <= vr)
			{
				x = (uint64_t)k;
				break;
			}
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

double sirat_rnorm(sirat_xo *g)
{
	double u1 = 1 - sirat_xo_unif(g);
	double u2 = sirat_xo_unif(g);
	return sqrt(-2 * log(u1)) * cos(6.28318530717958647693 * u2);
}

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
