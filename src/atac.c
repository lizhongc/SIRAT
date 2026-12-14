/*
 * atac.c -- the ATAC-seq fragment source of simATAC(): genome tables and presets (sirat_atac_init),
 * the tables shared by all samples (sirat_atac_build: the Monte Carlo acceptance table Omega and the
 * Tn5 bounds of each region), the tables of one sample (sirat_atac_sampler) and the draw of one
 * fragment (sirat_atac_draw), a sirat_draw_fn for the read engines.
 *
 * Coordinates. A region has a 1-based summit z. A region fragment of length L whose midpoint lies
 * D bases from the summit has the 0-based insertion centres
 *   xL = z + D - (L - 8) / 2 (integer division),   xR = xL + L - 9,
 * and covers the 0-based bases s0 = xL - 4 .. xR + 4 = s0 + L - 1. This inverts the measurement of
 * the presets, where the 1-based midpoint (xL + 1 + xR) / 2 (integer division) equals z + D.
 * The Tn5 context of the left end is xL - 6 .. xL + 6 on the + strand; that of the right end is
 * centred at xR - 1 and read on the - strand (offset d at base xR - 1 - d, complemented). A fragment
 * is valid when s0 - 2 .. s0 + L (the fragment and both contexts) lies inside its record and holds
 * only A, C, G and T. The insertions counted in the window of a region are the 1-based positions
 * xL + 1 and xR; the window of width W is z - W/2 + 1 .. z + W/2.
 *
 * Acceptance. alpha(f) = omegaL(xL) omegaR(xR) gamma(GC fraction of the fragment), with
 * omegaL(x) = prod_d r_d(b_{x+d}) for the Tn5 ratios r_d(b) (1 without a Tn5 preference) and gamma
 * the GC weight (1 without). A proposal is kept after three tests in turn, U1 ML < omegaL,
 * U2 MR < omegaR and U3 < gamma, with bounds ML, MR of the region (global bounds for the
 * background and chrM); a rejected proposal is redrawn within the same source. So the accepted
 * fragments of a source have law P(f) alpha(f) / mean alpha, and the source keeps its share.
 *
 * Classes. A region fragment draws its class m first, with the proposal shares of the sample, then
 * its length from the lengths of class m and its offset from the offsets of class m. The accepted
 * share of class m is proportional to pi'_m sum_i a*_i abar_im, abar_im the mean acceptance of class m
 * in region i, so proposal shares pi'_m proportional to pi_m / sum_i a*_i abar_im (set by simATAC)
 * give accepted class shares equal to the preset shares pi_m.
 */

#include <math.h>
#include <string.h>
#include <R.h>
#include "SIRAT.h"
#ifdef _OPENMP
#include <omp.h>
#endif

#define ATAC_NOFF 500           /* midpoint offsets D = -249..250 */
#define ATAC_OFF0 249           /* offset D is stored as D + ATAC_OFF0 */
#define ATAC_DMAX 250           /* largest offset */

/* Class 1-4 of a fragment of length L: nucleosome-free, mono-, di-nucleosomal, longer. */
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

/* Tn5 weight of a left end with 0-based centre x: prod_d r[d][b_{x+d}], 0 if a base of the context
   is not A, C, G or T. The caller ensures that x - 6 .. x + 6 lies inside the record. */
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

/* Tn5 weight of a right end with insertion centre xR: the context is centred at xR - 1 on the -
   strand, so offset d - 6 is the complement (3 - b) of base xR - 1 - (d - 6). The caller ensures
   that xR - 7 .. xR + 5 lies inside the record. */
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

/* 1 if bases lo..hi of seq are all A, C, G or T. */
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

/* GC fraction of the L bases from s0. */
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

/* 1 if the record name is chrM or MT. */
static int is_mito(const char *name)
{
	return strcmp(name, "chrM") == 0 || strcmp(name, "MT") == 0;
}

/*
 * sirat_atac_init -- the genome tables and presets of the ATAC-seq source.
 * Input: fa, the genome (records with upper-case sequences); K regions with 0-based records chr and
 * 1-based summits summit; ps, the presets: lengths lmin..lmax; brk, the longest lengths of classes 1-3; lenw and
 * bglenw, weights of the region and background fragment lengths lmin..lmax; offw, 4 x 500 weights
 * of the midpoint offsets -249..250 per class (class by class); tn5, the 4 x 13 log2 Tn5 ratios
 * (column d - 6 for offset d, rows A C G T, column-major) or NULL.
 * Output: *a (zeroed by the caller) with its alias tables (region lengths split by class), Tn5 ratios,
 * the global Tn5 bound wmax and
 * the intervals of A, C, G, T of at least lmin bases on every record (chrM intervals flagged).
 * Returns 0, or 1 with a message in msg if a length or offset table has no positive weight.
 */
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

	/* Tn5 ratios and the global bound prod_d max_b r_d(b) */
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

	/* intervals: runs of A, C, G, T of at least lmin bases; counted in pass 0, stored in pass 1 */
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

	/* alias tables of the nuclear and the chrM intervals by length (empty when there are none) */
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

/*
 * sirat_atac_build -- the tables shared by all samples, region by region.
 * Input: a from sirat_atac_init; W, the window width (even); n, proposals per region and class; seed;
 * nthreads.
 * Output (arrays allocated by the caller): omega, K x 4 x 3 x 21 (column-major, zeroed), with
 *   Omega[i, m, kappa, k] = sum over the n proposals t of class m in region i with kappa insertions in
 *                           its window of omegaL omegaR B_k(GC_t),  B_k(x) = max(0, 1 - |20 x - k|),
 * so that abar_ijm = sum_{kappa,k} gamma_j[k] Omega[i, m, kappa, k] / n is the mean acceptance of class
 * m in region i for any GC curve gamma_j (Proposition gcsuff of the design report); an invalid
 * proposal adds nothing. ml[i] and mr[i], the
 * largest Tn5 weights of a left and a right end that region i can reach (1 without Tn5); hasn[i] = 1
 * if that span holds a base other than A, C, G, T.
 * Method per region i (summit z, record of length len):
 *   1. The span: left centres xL in z - 249 - (lmax - 8)/2 .. z + 250 - (lmin - 8)/2, right centres
 *      xR in z - 250 + ceil((lmin - 8)/2) .. z + 249 + ceil((lmax - 8)/2), bases from the lowest
 *      xL - 6 to the highest xR + 5, clipped to the record. Tn5 weights of every centre, prefix
 *      counts of G or C and of other-than-ACGT bases over the span.
 *   2. For each class m, n proposals: L from the lengths of m, D from the offsets of m; the
 *      fragment as in the coordinates above; GC fraction and validity in O(1) from the prefix
 *      counts.
 * Region i draws from its own stream, the seed jumped i times, so the tables do not depend on the
 * number of threads. Each region writes only its own entries.
 */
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

		/* span clipped to the record; prefix counts over lo..hi */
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

		/* Tn5 weights of the left and right centres whose contexts lie inside the span */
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

		/* n proposals per class */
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

/*
 * sirat_atac_sampler -- the tables of one sample.
 * Input: w, K region weights a*_ij abar_ij; pim, the 4 proposal shares of the classes; pisig, the
 * share of region fragments among the nuclear ones; pimt, the share of chrM fragments; gcw, the GC
 * weights (21, maximum 1) or NULL; ml, mr, hasn from sirat_atac_build (kept as pointers, not copied).
 * Returns 0, or 1 with a message in msg if a source with a positive share has nothing to draw from.
 */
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
	if (pisig < 1 && a->bgint.n == 0)
	{
		snprintf(msg, SIRAT_MSG_LEN, "the genome has no nuclear interval of at least %d bases for background fragments", a->lmin);
		return 1;
	}
	if (pimt > 0 && a->mtint.n == 0)
	{
		snprintf(msg, SIRAT_MSG_LEN, "the genome has no chrM (or MT) record of at least %d bases", a->lmin);
		return 1;
	}
	return 0;
}

/*
 * draw_interval -- a background or chrM fragment (Algorithm bg of the design report): a length from
 * the background table, an interval from ia with probability proportional to its length, a uniform
 * start in it; redrawn from the length on if the fragment does not fit in the interval, if the two
 * context bases before it or the one after it are outside the record or not A, C, G, T, or if the
 * acceptance tests with the global Tn5 bound fail.
 */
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

/*
 * sirat_atac_draw -- one ATAC-seq fragment (a sirat_draw_fn; sp is a sirat_atac).
 * Output: rec, the genome record; flen, the length; start0, the 0-based start; src, the source:
 * 0..K-1 a region, K the background, K + 1 chrM; cls, the class 1-4 of the length.
 * Method, in draw order on g (fixed, so the output is reproducible):
 *   1. one uniform u: chrM if u < pimt, a region if u < pimt + (1 - pimt) pisig, else background;
 *   2. region: the region from its alias table (once); then, until accepted: class, length, offset,
 *      the fragment from the coordinates above (redrawn if invalid; bases checked only when the
 *      span of the region holds a non-ACGT base), then with Tn5 two uniforms against ML and MR of
 *      the region, then with a GC curve one uniform against gamma (each only if the test before it
 *      passed);
 *   3. background or chrM: draw_interval on the nuclear or the chrM intervals.
 */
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

/* sirat_atac_free -- release the tables of a (zeroed or partly built tables are fine). */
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
