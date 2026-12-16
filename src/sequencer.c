#include <string.h>
#include <R.h>
#include "SIRAT.h"

static char complement(char b)
{
	switch (b)
	{
	case 'A':
		return 'T';
	case 'C':
		return 'G';
	case 'G':
		return 'C';
	case 'T':
	case 'U':
		return 'A';
	default:
		return 'N';
	}
}

void sirat_revcomp(char *seq, int len)
{
	int i;
	for (i = 0; i < len / 2; i++)
	{
		int j = len - 1 - i;
		char tmp = seq[j];
		seq[j] = complement(seq[i]);
		seq[i] = complement(tmp);
	}
	if (len % 2)
	{
		seq[i] = complement(seq[i]);
	}
}

int sirat_base_index(char b)
{
	if (b == 'A')
	{
		return 0;
	}
	if (b == 'C')
	{
		return 1;
	}
	if (b == 'G')
	{
		return 2;
	}
	if (b == 'T')
	{
		return 3;
	}
	return -1;
}

static int cum_draw(const double *c, int k, double u)
{
	int i;
	for (i = 0; i < k - 1; i++)
	{
		if (u < c[i])
		{
			return i;
		}
	}
	return k - 1;
}

void sirat_qprofile_init(sirat_qprofile *p, const char *sym, const int *qv, int T, int C, const double *cp, const double *const in[2], const double *const tr[2], const double *const er[2], const double *const su[2])
{
	int K = (int)strlen(sym);
	size_t nt = (size_t)(T > 1 ? T - 1 : 1);
	int m;
	int i;
	int j;
	int t;
	int c;
	p->K = K;
	p->T = T;
	p->C = C;
	for (i = 0; i < 256; i++)
	{
		p->lut[i] = -1;
	}
	for (i = 0; i < K; i++)
	{
		p->sym[i] = sym[i];
		p->lut[(unsigned char)sym[i]] = i;
		p->qval[i] = (double)qv[i];
	}
	for (c = 0; c < C * C; c++)
	{
		p->classcum[c] = (c > 0 ? p->classcum[c - 1] : 0) + cp[c / C + (size_t)C * (c % C)];
	}
	for (m = 0; m < 2; m++)
	{
		for (c = 0; c < C; c++)
		{
			for (i = 0; i < K; i++)
			{
				p->init[m][c][i] = (i > 0 ? p->init[m][c][i - 1] : 0) + in[m][c + (size_t)C * i];
			}
		}
		p->trans[m] = R_Calloc((size_t)C * nt * K * K, double);
		p->err[m] = R_Calloc((size_t)T * K, double);
		for (c = 0; c < C; c++)
		{
			for (t = 0; t < T - 1; t++)
			{
				for (i = 0; i < K; i++)
				{
					double cu = 0;
					for (j = 0; j < K; j++)
					{
						cu += tr[m][i + (size_t)K * j + (size_t)K * K * t + (size_t)K * K * (T - 1) * c];
						p->trans[m][(((size_t)c * (T - 1) + t) * K + i) * K + j] = cu;
					}
				}
			}
		}
		for (t = 0; t < T; t++)
		{
			for (i = 0; i < K; i++)
			{
				p->err[m][(size_t)t * K + i] = er[m][t + (size_t)T * i];
			}
		}
		for (i = 0; i < 4; i++)
		{
			double cu = 0;
			for (j = 0; j < 4; j++)
			{
				cu += su[m][i + 4 * j];
				p->subst[m][i][j] = cu;
			}
		}
	}
}

void sirat_qprofile_free(sirat_qprofile *p)
{
	R_Free(p->trans[0]);
	R_Free(p->trans[1]);
	R_Free(p->err[0]);
	R_Free(p->err[1]);
}

int sirat_qual_class(const sirat_qprofile *p, sirat_xo *g)
{
	return cum_draw(p->classcum, p->C * p->C, sirat_xo_unif(g));
}

void sirat_qual_draw(const sirat_qprofile *p, int mate, int cls, int len, char *out, sirat_xo *g)
{
	int K = p->K;
	int s;
	int t;
	int c = mate == 0 ? cls / p->C : cls % p->C;
	const double *tr = p->trans[mate] + (size_t)c * (p->T - 1) * K * K;
	s = cum_draw(p->init[mate][c], K, sirat_xo_unif(g));
	out[0] = p->sym[s];
	for (t = 1; t < len; t++)
	{
		s = cum_draw(tr + ((size_t)(t - 1) * K + s) * K, K, sirat_xo_unif(g));
		out[t] = p->sym[s];
	}
}

void sirat_qual_fill(const sirat_qprofile *p, int mate, int cls, int len, char *out, sirat_xo *g)
{
	int k;
	if (p != NULL)
	{
		sirat_qual_draw(p, mate, cls, len, out, g);
		return;
	}
	for (k = 0; k < len; k++)
	{
		out[k] = 'H';
	}
}

void sirat_qual_errors(const sirat_qprofile *p, int mate, char *seq, const char *qual, int len, sirat_xo *g)
{
	int b;
	for (b = 0; b < len; b++)
	{
		int idx;
		if (seq[b] == 'N')
		{
			continue;
		}
		if (sirat_xo_unif(g) >= p->err[mate][(size_t)b * p->K + p->lut[(unsigned char)qual[b]]])
		{
			continue;
		}
		idx = sirat_base_index(seq[b]);
		if (idx >= 0)
		{
			seq[b] = "ACGT"[cum_draw(p->subst[mate][idx], 4, sirat_xo_unif(g))];
		}
		else
		{
			seq[b] = "ACGT"[sirat_xo_below(g, 4)];
		}
	}
}

void sirat_fill_readthrough(char *dst, int n, const char *rt, int rtlen)
{
	int k;
	for (k = 0; k < n; k++)
	{
		dst[k] = k < rtlen ? rt[k] : 'G';
	}
}

void sirat_seq_read(const sirat_qprofile *qp, int mate, int cls, char *seq, char *qual, int len, sirat_xo *g)
{
	sirat_qual_fill(qp, mate, cls, len, qual, g);
	if (qp != NULL)
	{
		sirat_qual_errors(qp, mate, seq, qual, len, g);
	}
}
