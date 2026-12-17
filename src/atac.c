#include <math.h>
#include <stdlib.h>
#include <string.h>
#include <R.h>
#include "SIRAT.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#define ATAC_NOFF 500
#define ATAC_OFF0 249
#define ATAC_DMAX 250
#define ATAC_NBG 100000

static int atac_class(const sirat_atac *a, int L)
{
	if (L <= a->brk[0])
	{
		return 1;
	}
	if (L <= a->brk[1])
	{
		return 2;
	}
	if (L <= a->brk[2])
	{
		return 3;
	}
	return 4;
}

static double omega_left(const double *r, const char *seq, int x)
{
	double w = 1;
	int d;
	for (d = 0; d < 13; d++)
	{
		int b = sirat_base_index(seq[x - 6 + d]);
		if (b < 0)
		{
			return 0;
		}
		w *= r[d * 4 + b];
	}
	return w;
}

static double omega_right(const double *r, const char *seq, int xr)
{
	double w = 1;
	int d;
	for (d = 0; d < 13; d++)
	{
		int b = sirat_base_index(seq[xr + 5 - d]);
		if (b < 0)
		{
			return 0;
		}
		w *= r[d * 4 + 3 - b];
	}
	return w;
}

static int acgt_only(const char *seq, int lo, int hi)
{
	int k;
	for (k = lo; k <= hi; k++)
	{
		if (sirat_base_index(seq[k]) < 0)
		{
			return 0;
		}
	}
	return 1;
}

static double gc_fraction(const char *seq, int s0, int L)
{
	int n = 0;
	int k;
	for (k = s0; k < s0 + L; k++)
	{
		n += seq[k] == 'G' || seq[k] == 'C';
	}
	return (double)n / L;
}

static int is_mito(const char *name)
{
	return strcmp(name, "chrM") == 0 || strcmp(name, "MT") == 0;
}

int sirat_atac_init(sirat_atac *a, const sirat_fasta *fa, int K, const int *chr, const int *summit, const sirat_atac_presets *ps, char *msg)
{
	int lmin = ps->lmin;
	int lmax = ps->lmax;
	const int *brk = ps->brk;
	const double *lenw = ps->lenw;
	const double *offw = ps->offw;
	const double *bglenw = ps->bglenw;
	const double *tn5 = ps->tn5;
	double *w;
	int m;
	int k;
	int pass;

	a->fa = fa;
	a->K = K;
	a->chr = chr;
	a->summit = summit;
	a->lmin = lmin;
	a->lmax = lmax;
	a->mt = -1;
	for (k = 0; k < 3; k++)
	{
		a->brk[k] = brk[k];
	}
	if (sirat_alias_build(&a->bglen, bglenw, lmax - lmin + 1))
	{
		snprintf(msg, SIRAT_MSG_LEN, "the background fragment-length preset has no positive weight");
		return 1;
	}
	w = R_Calloc(lmax - lmin + 1, double);
	for (m = 0; m < 4; m++)
	{
		int bad;
		for (k = 0; k <= lmax - lmin; k++)
		{
			w[k] = atac_class(a, lmin + k) == m + 1 ? lenw[k] : 0;
		}
		bad = sirat_alias_build(&a->len[m], w, lmax - lmin + 1);
		if (bad)
		{
			R_Free(w);
			snprintf(msg, SIRAT_MSG_LEN, "the fragment-length preset has no positive weight in class %d", m + 1);
			return 1;
		}
	}
	R_Free(w);
	for (m = 0; m < 4; m++)
	{
		if (sirat_alias_build(&a->off[m], offw + m * ATAC_NOFF, ATAC_NOFF))
		{
			snprintf(msg, SIRAT_MSG_LEN, "the midpoint-offset preset of class %d has no positive weight", m + 1);
			return 1;
		}
	}

	a->wmax = 1;
	if (tn5 != NULL)
	{
		int d;
		a->r = R_Calloc(52, double);
		for (d = 0; d < 13; d++)
		{
			double mx = 0;
			int b;
			for (b = 0; b < 4; b++)
			{
				a->r[d * 4 + b] = pow(2, tn5[d * 4 + b]);
				if (a->r[d * 4 + b] > mx)
				{
					mx = a->r[d * 4 + b];
				}
			}
			a->wmax *= mx;
		}
	}

	for (pass = 0; pass < 2; pass++)
	{
		int n = 0;
		int i;
		for (i = 0; i < fa->n; i++)
		{
			const char *s = fa->seq[i];
			int start = -1;
			int mito = is_mito(fa->name[i]);
			if (mito && a->mt < 0)
			{
				a->mt = i;
			}
			for (k = 0; k <= fa->len[i]; k++)
			{
				int ok = k < fa->len[i] && sirat_base_index(s[k]) >= 0;
				if (ok && start < 0)
				{
					start = k;
				}
				if (!ok && start >= 0)
				{
					if (k - start >= lmin)
					{
						if (pass == 1)
						{
							a->irec[n] = i;
							a->istart[n] = start;
							a->ilen[n] = k - start;
							a->imt[n] = mito;
						}
						n++;
					}
					start = -1;
				}
			}
		}
		if (pass == 0)
		{
			a->nint = n;
			a->irec = R_Calloc(n + 1, int);
			a->istart = R_Calloc(n + 1, int);
			a->ilen = R_Calloc(n + 1, int);
			a->imt = R_Calloc(n + 1, int);
		}
	}

	a->bgmax = 0;
	a->mtmax = 0;
	for (k = 0; k < a->nint; k++)
	{
		int *mx = a->imt[k] ? &a->mtmax : &a->bgmax;
		if (a->ilen[k] > *mx)
		{
			*mx = a->ilen[k];
		}
	}
	a->lpos = lmax + 1;
	for (k = lmax - lmin; k >= 0; k--)
	{
		if (bglenw[k] > 0)
		{
			a->lpos = lmin + k;
		}
	}

	w = R_Calloc(a->nint + 1, double);
	for (k = 0; k < a->nint; k++)
	{
		w[k] = a->imt[k] ? 0 : a->ilen[k];
	}
	sirat_alias_build(&a->bgint, w, a->nint);
	for (k = 0; k < a->nint; k++)
	{
		w[k] = a->imt[k] ? a->ilen[k] : 0;
	}
	sirat_alias_build(&a->mtint, w, a->nint);
	R_Free(w);
	return 0;
}

void sirat_atac_build(const sirat_atac *a, int W, int n, uint64_t seed, int nthreads, double *omega, double *ml, double *mr, int *hasn)
{
	int K = a->K;
	int span = 2 * ATAC_NOFF + a->lmax + 32;
	sirat_xo *st = R_Calloc(K, sirat_xo);
	double *wl = R_Calloc((size_t)nthreads * span, double);
	double *wr = R_Calloc((size_t)nthreads * span, double);
	int *cg = R_Calloc((size_t)nthreads * (span + 1), int);
	int *nn = R_Calloc((size_t)nthreads * (span + 1), int);
	int i;

	sirat_make_streams(st, K, seed);
	#ifdef _OPENMP
	#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 64)
	#endif
	for (i = 0; i < K; i++)
	{
		int th = 0;
		#ifdef _OPENMP
		th = omp_get_thread_num();
		#endif
		double *wlptr = wl + (size_t)th * span;
		double *wrptr = wr + (size_t)th * span;
		int *cgptr = cg + (size_t)th * (span + 1);
		int *nnptr = nn + (size_t)th * (span + 1);
		sirat_xo g = st[i];
		int z = a->summit[i];
		const char *seq = a->fa->seq[a->chr[i]];
		int len = a->fa->len[a->chr[i]];
		int xlo = z - ATAC_OFF0 - (a->lmax - 8) / 2;
		int xhi = z + ATAC_DMAX - (a->lmin - 8) / 2;
		int rlo = z - ATAC_OFF0 + (a->lmin - 7) / 2 - 1;
		int rhi = z + ATAC_DMAX + (a->lmax - 7) / 2 - 1;
		int lo = xlo - 6;
		int hi = rhi + 5;
		int wlo = z - W / 2 + 1;
		int whi = z + W / 2;
		int x;
		int t;
		double mxl = 0;
		double mxr = 0;

		if (lo < 0)
		{
			lo = 0;
		}
		if (hi > len - 1)
		{
			hi = len - 1;
		}
		cgptr[0] = 0;
		nnptr[0] = 0;
		for (x = lo; x <= hi; x++)
		{
			cgptr[x - lo + 1] = cgptr[x - lo] + (seq[x] == 'G' || seq[x] == 'C');
			nnptr[x - lo + 1] = nnptr[x - lo] + (sirat_base_index(seq[x]) < 0);
		}
		hasn[i] = nnptr[hi - lo + 1] > 0;

		for (x = lo; x <= hi; x++)
		{
			wlptr[x - lo] = 0;
			wrptr[x - lo] = 0;
			if (a->r == NULL)
			{
				continue;
			}
			if (x >= xlo && x <= xhi && x - 6 >= lo && x + 6 <= hi)
			{
				wlptr[x - lo] = omega_left(a->r, seq, x);
				if (wlptr[x - lo] > mxl)
				{
					mxl = wlptr[x - lo];
				}
			}
			if (x >= rlo && x <= rhi && x - 7 >= lo && x + 5 <= hi)
			{
				wrptr[x - lo] = omega_right(a->r, seq, x);
				if (wrptr[x - lo] > mxr)
				{
					mxr = wrptr[x - lo];
				}
			}
		}
		ml[i] = mxl > 0 ? mxl : 1;
		mr[i] = mxr > 0 ? mxr : 1;

		for (t = 0; t < 4 * n; t++)
		{
			int m = t / n;
			int L = a->lmin + sirat_alias_draw(&a->len[m], &g);
			int D = sirat_alias_draw(&a->off[m], &g) - ATAC_OFF0;
			int xl = z + D - (L - 8) / 2;
			int xr = xl + L - 9;
			int s0 = xl - 4;
			double w = 1;
			double gc;
			double p;
			int kappa;
			int k;
			if (s0 - 2 < lo || s0 + L > hi || nnptr[s0 + L - lo + 1] - nnptr[s0 - 2 - lo] > 0)
			{
				continue;
			}
			if (a->r != NULL)
			{
				w = wlptr[xl - lo] * wrptr[xr - lo];
			}
			gc = (double)(cgptr[s0 + L - lo] - cgptr[s0 - lo]) / L;
			kappa = (xl + 1 >= wlo && xl + 1 <= whi) + (xr >= wlo && xr <= whi);
			p = 20 * gc;
			k = (int)p;
			if (k >= 20)
			{
				omega[i + (size_t)K * (m + 4 * (kappa + 3 * 20))] += w;
				continue;
			}
			omega[i + (size_t)K * (m + 4 * (kappa + 3 * k))] += w * (k + 1 - p);
			omega[i + (size_t)K * (m + 4 * (kappa + 3 * (k + 1)))] += w * (p - k);
		}
	}
	R_Free(st);
	R_Free(wl);
	R_Free(wr);
	R_Free(cg);
	R_Free(nn);
}

typedef struct
{
	int rec;
	int lo;
	int hi;
} atac_win;

static int win_cmp(const void *x, const void *y)
{
	const atac_win *u = x;
	const atac_win *v = y;
	if (u->rec != v->rec)
	{
		return u->rec < v->rec ? -1 : 1;
	}
	return (u->lo > v->lo) - (u->lo < v->lo);
}

static int in_window(const atac_win *win, int K, int rec, int x)
{
	int lo = 0;
	int hi = K;
	while (lo < hi)
	{
		int mid = lo + (hi - lo) / 2;
		if (win[mid].rec < rec || (win[mid].rec == rec && win[mid].lo <= x))
		{
			lo = mid + 1;
		}
		else
		{
			hi = mid;
		}
	}
	return lo > 0 && win[lo - 1].rec == rec && x <= win[lo - 1].hi;
}

void sirat_atac_bgtable(const sirat_atac *a, int W, uint64_t seed, double *bg)
{
	int K = a->K;
	atac_win *win;
	sirat_xo g;
	int i;
	int t;
	if (a->bgint.n == 0)
	{
		return;
	}
	win = R_Calloc(K, atac_win);
	for (i = 0; i < K; i++)
	{
		win[i].rec = a->chr[i];
		win[i].lo = a->summit[i] - W / 2 + 1;
		win[i].hi = a->summit[i] + W / 2;
	}
	qsort(win, K, sizeof(atac_win), win_cmp);
	sirat_xo_seed(&g, seed ^ 0x9e3779b97f4a7c15ULL);
	for (t = 0; t < ATAC_NBG; t++)
	{
		int L = a->lmin + sirat_alias_draw(&a->bglen, &g);
		int b = sirat_alias_draw(&a->bgint, &g);
		int s = a->istart[b] + (int)sirat_xo_below(&g, (uint32_t)a->ilen[b]);
		int rec = a->irec[b];
		const char *seq = a->fa->seq[rec];
		int len = a->fa->len[rec];
		double w = 1;
		double p;
		int kappa;
		int k;
		if (s + L > a->istart[b] + a->ilen[b] || s - 2 < 0 || s + L > len - 1)
		{
			continue;
		}
		if (sirat_base_index(seq[s - 2]) < 0 || sirat_base_index(seq[s - 1]) < 0 || sirat_base_index(seq[s + L]) < 0)
		{
			continue;
		}
		if (a->r != NULL)
		{
			w = omega_left(a->r, seq, s + 4) * omega_right(a->r, seq, s + L - 5);
		}
		kappa = in_window(win, K, rec, s + 5) + in_window(win, K, rec, s + L - 5);
		p = 20 * gc_fraction(seq, s, L);
		k = (int)p;
		if (k >= 20)
		{
			bg[kappa + 3 * 20] += w;
			continue;
		}
		bg[kappa + 3 * k] += w * (k + 1 - p);
		bg[kappa + 3 * (k + 1)] += w * (p - k);
	}
	R_Free(win);
}

int sirat_atac_sampler(sirat_atac *a, const double *w, const double *pim, double pisig, double pimt, const double *gcw, const double *ml, const double *mr, const int *hasn, char *msg)
{
	a->pisig = pisig;
	a->pimt = pimt;
	a->gcw = gcw;
	a->ml = ml;
	a->mr = mr;
	a->hasn = hasn;
	if (pisig > 0 && (sirat_alias_build(&a->region, w, a->K) || sirat_alias_build(&a->cls, pim, 4)))
	{
		snprintf(msg, SIRAT_MSG_LEN, "no region or no fragment class has a positive weight");
		return 1;
	}
	if (pisig < 1 && a->bgmax < a->lpos + 3)
	{
		snprintf(msg, SIRAT_MSG_LEN, "the genome has no nuclear run of at least %d A, C, G, T bases for background fragments", a->lpos + 3);
		return 1;
	}
	if (pimt > 0 && a->mtmax < a->lpos + 3)
	{
		snprintf(msg, SIRAT_MSG_LEN, "the genome has no chrM (or MT) run of at least %d A, C, G, T bases", a->lpos + 3);
		return 1;
	}
	return 0;
}

static void draw_interval(const sirat_atac *a, const sirat_alias *ia, sirat_xo *g, int *rec, int *flen, int *start0)
{
	for (;;)
	{
		int L = a->lmin + sirat_alias_draw(&a->bglen, g);
		int b = sirat_alias_draw(ia, g);
		int s = a->istart[b] + (int)sirat_xo_below(g, (uint32_t)a->ilen[b]);
		const char *seq = a->fa->seq[a->irec[b]];
		int len = a->fa->len[a->irec[b]];
		if (s + L > a->istart[b] + a->ilen[b] || s - 2 < 0 || s + L > len - 1)
		{
			continue;
		}
		if (sirat_base_index(seq[s - 2]) < 0 || sirat_base_index(seq[s - 1]) < 0 || sirat_base_index(seq[s + L]) < 0)
		{
			continue;
		}
		if (a->r != NULL)
		{
			if (sirat_xo_unif(g) * a->wmax >= omega_left(a->r, seq, s + 4))
			{
				continue;
			}
			if (sirat_xo_unif(g) * a->wmax >= omega_right(a->r, seq, s + L - 5))
			{
				continue;
			}
		}
		if (a->gcw != NULL && sirat_xo_unif(g) >= sirat_gc_weight(a->gcw, gc_fraction(seq, s, L)))
		{
			continue;
		}
		*rec = a->irec[b];
		*flen = L;
		*start0 = s;
		return;
	}
}

void sirat_atac_draw(const void *sp, sirat_xo *g, int *rec, int *flen, int *start0, int *src, int *cls)
{
	const sirat_atac *a = (const sirat_atac *)sp;
	double u = sirat_xo_unif(g);
	int i;
	int z;
	const char *seq;
	int len;

	if (u < a->pimt || u >= a->pimt + (1 - a->pimt) * a->pisig)
	{
		int mito = u < a->pimt;
		draw_interval(a, mito ? &a->mtint : &a->bgint, g, rec, flen, start0);
		*src = mito ? a->K + 1 : a->K;
		*cls = atac_class(a, *flen);
		return;
	}
	i = sirat_alias_draw(&a->region, g);
	z = a->summit[i];
	seq = a->fa->seq[a->chr[i]];
	len = a->fa->len[a->chr[i]];
	for (;;)
	{
		int m = 1 + sirat_alias_draw(&a->cls, g);
		int L = a->lmin + sirat_alias_draw(&a->len[m - 1], g);
		int D = sirat_alias_draw(&a->off[m - 1], g) - ATAC_OFF0;
		int xl = z + D - (L - 8) / 2;
		int xr = xl + L - 9;
		int s0 = xl - 4;
		if (s0 - 2 < 0 || s0 + L > len - 1)
		{
			continue;
		}
		if (a->hasn[i] && !acgt_only(seq, s0 - 2, s0 + L))
		{
			continue;
		}
		if (a->r != NULL)
		{
			if (sirat_xo_unif(g) * a->ml[i] >= omega_left(a->r, seq, xl))
			{
				continue;
			}
			if (sirat_xo_unif(g) * a->mr[i] >= omega_right(a->r, seq, xr))
			{
				continue;
			}
		}
		if (a->gcw != NULL && sirat_xo_unif(g) >= sirat_gc_weight(a->gcw, gc_fraction(seq, s0, L)))
		{
			continue;
		}
		*rec = a->chr[i];
		*flen = L;
		*start0 = s0;
		*src = i;
		*cls = m;
		return;
	}
}

void sirat_atac_free(sirat_atac *a)
{
	int m;
	sirat_alias_free(&a->bglen);
	for (m = 0; m < 4; m++)
	{
		sirat_alias_free(&a->len[m]);
		sirat_alias_free(&a->off[m]);
	}
	sirat_alias_free(&a->cls);
	sirat_alias_free(&a->bgint);
	sirat_alias_free(&a->mtint);
	sirat_alias_free(&a->region);
	R_Free(a->r);
	R_Free(a->irec);
	R_Free(a->istart);
	R_Free(a->ilen);
	R_Free(a->imt);
}
