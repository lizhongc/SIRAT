#include <stdlib.h>
#include <limits.h>
#include <math.h>
#include "SIRAT.h"

static char current_base(const sirat_pool *p, const char *umi, int ulen, const char *seq, int mut0, int nmut, int pos)
{
	char b = pos < ulen ? umi[pos] : seq[pos - ulen];
	int k;
	for (k = 0; k < nmut; k++)
	{
		if (p->muts[mut0 + k].pos == pos)
		{
			b = p->muts[mut0 + k].base;
		}
	}
	return b;
}

static int new_position(const sirat_mut *fresh, int k, int len, sirat_xo *g)
{
	for (;;)
	{
		int pos = (int)sirat_xo_below(g, (uint32_t)len);
		int j = 0;
		while (j < k && fresh[j].pos != pos)
		{
			j++;
		}
		if (j == k)
		{
			return pos;
		}
	}
}

static int add_mutant(sirat_pool *p, const char *umi, int ulen, const char *seq, int len, int parent, int nnew, sirat_xo *g)
{
	int pm0 = p->types[parent].mut0;
	int pn = p->types[parent].nmut;
	int k;
	if ((long long)p->nmut + pn + nnew > INT_MAX / 2)
	{
		return 1;
	}
	if (sirat_grow((void **)&p->types, &p->tcap, p->ntypes + 1, sizeof(sirat_type)) || sirat_grow((void **)&p->muts, &p->mcap, p->nmut + pn + nnew, sizeof(sirat_mut)))
	{
		return 1;
	}
	for (k = 0; k < pn; k++)
	{
		p->muts[p->nmut + k] = p->muts[pm0 + k];
	}
	for (k = 0; k < nnew; k++)
	{
		int pos = new_position(&p->muts[p->nmut + pn], k, len, g);
		char cur = current_base(p, umi, ulen, seq, p->nmut, pn + k, pos);
		int idx = sirat_base_index(cur);
		char nb;
		if (idx < 0)
		{
			nb = "ACGT"[sirat_xo_below(g, 4)];
		}
		else
		{
			nb = "ACGT"[(idx + 1 + (int)sirat_xo_below(g, 3)) % 4];
		}
		p->muts[p->nmut + pn + k].pos = pos;
		p->muts[p->nmut + pn + k].base = nb;
	}
	p->types[p->ntypes].count = 1;
	p->types[p->ntypes].mut0 = p->nmut;
	p->types[p->ntypes].nmut = pn + nnew;
	p->nmut += pn + nnew;
	p->ntypes++;
	return 0;
}

static int trunc_binom(int len, double eps, double p1, double r, double pmut, sirat_xo *g)
{
	double u;
	double p = p1;
	int k = 1;
	if (pmut > 0.5)
	{
		uint64_t K;
		do
		{
			K = sirat_rbinom(g, (uint64_t)len, eps);
		}
		while (K == 0);
		return (int)K;
	}
	u = sirat_xo_unif(g) * pmut;
	while (u > p && k < len)
	{
		u -= p;
		p *= (double)(len - k) / (double)(k + 1) * r;
		k++;
	}
	return k;
}

int sirat_pcr_types(sirat_pool *p, int cycles, double eta, double eps, const char *umi, int ulen, const char *seq, int slen, sirat_xo *g, int *t0, int *nt, uint64_t *copies)
{
	int len = ulen + slen;
	double pmut = eps > 0 ? 1 - pow(1 - eps, len) : 0;
	double p1 = eps > 0 ? len * eps * pow(1 - eps, len - 1) : 0;
	double r = eps > 0 ? eps / (1 - eps) : 0;
	int t;
	int k;
	if (sirat_grow((void **)&p->types, &p->tcap, p->ntypes + 1, sizeof(sirat_type)))
	{
		return 1;
	}
	*t0 = p->ntypes;
	p->types[p->ntypes].count = 1;
	p->types[p->ntypes].mut0 = p->nmut;
	p->types[p->ntypes].nmut = 0;
	p->ntypes++;
	for (t = 0; t < cycles; t++)
	{
		int n = p->ntypes - *t0;
		for (k = 0; k < n; k++)
		{
			int idx = *t0 + k;
			uint64_t x = p->types[idx].count;
			uint64_t b = sirat_rbinom(g, x, eta);
			uint64_t e = (pmut > 0 && b > 0) ? sirat_rbinom(g, b, pmut) : 0;
			uint64_t j;
			p->types[idx].count += b - e;
			for (j = 0; j < e; j++)
			{
				int nnew = trunc_binom(len, eps, p1, r, pmut, g);
				if (add_mutant(p, umi, ulen, seq, len, idx, nnew, g))
				{
					return 1;
				}
			}
		}
	}
	*nt = p->ntypes - *t0;
	*copies = 0;
	for (k = 0; k < *nt; k++)
	{
		*copies += p->types[*t0 + k].count;
	}
	return 0;
}

int sirat_pcr_pick(const sirat_pool *p, int t0, int nt, uint64_t copies, sirat_xo *g)
{
	uint64_t pick;
	int t;
	if (nt < 2)
	{
		return t0;
	}
	pick = sirat_xo_below(g, (uint32_t)copies);
	for (t = 0; t < nt - 1; t++)
	{
		if (pick < p->types[t0 + t].count)
		{
			break;
		}
		pick -= p->types[t0 + t].count;
	}
	return t0 + t;
}

void sirat_pool_free(sirat_pool *p)
{
	free(p->types);
	free(p->muts);
	p->types = NULL;
	p->muts = NULL;
	p->ntypes = 0;
	p->nmut = 0;
	p->tcap = 0;
	p->mcap = 0;
}

void sirat_pool_reset(sirat_pool *p)
{
	p->ntypes = 0;
	p->nmut = 0;
}

int sirat_pool_copy(sirat_pool *dst, const sirat_pool *src, int t)
{
	const sirat_type *ty = &src->types[t];
	int k;
	if ((long long)dst->nmut + ty->nmut > INT_MAX / 2)
	{
		return -1;
	}
	if (sirat_grow((void **)&dst->types, &dst->tcap, dst->ntypes + 1, sizeof(sirat_type)) || sirat_grow((void **)&dst->muts, &dst->mcap, dst->nmut + ty->nmut, sizeof(sirat_mut)))
	{
		return -1;
	}
	for (k = 0; k < ty->nmut; k++)
	{
		dst->muts[dst->nmut + k] = src->muts[ty->mut0 + k];
	}
	dst->types[dst->ntypes].count = ty->count;
	dst->types[dst->ntypes].mut0 = dst->nmut;
	dst->types[dst->ntypes].nmut = ty->nmut;
	dst->nmut += ty->nmut;
	dst->ntypes++;
	return dst->ntypes - 1;
}

void sirat_pcr_copies(int cycles, double eta, double a, double b, uint64_t seed, double *out, int n)
{
	sirat_xo g;
	int i;
	int t;
	sirat_rdist_init();
	sirat_xo_seed(&g, seed);
	for (i = 0; i < n; i++)
	{
		double e = a > 0 ? sirat_rbeta(&g, a, b) : eta;
		uint64_t x = 1;
		for (t = 0; t < cycles; t++)
		{
			x += sirat_rbinom(&g, x, e);
		}
		out[i] = (double)x;
	}
}
