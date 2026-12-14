/*
 * fragment.c -- the bulk fragment sampler: where on which transcript each RNA-seq fragment lies.
 *
 * Role in the simulator. Before any read is written, sirat_sampler_build turns the transcript
 * lengths, one expression vector and the fragment-length and coverage-bias settings into a set of
 * read-only tables. The read-writing kernels then call sirat_draw_fragment once per fragment; it
 * returns (transcript, fragment length, start) and the caller cuts the fragment out of the
 * transcript sequence and turns it into a read pair. The tables are never modified after the build,
 * so all threads share them; every thread passes its own random number stream g. The file also
 * provides the general alias-table sampler (sirat_alias_*) used for the two discrete draws.
 *
 * Notation. Transcript i has length L_i and expression level e_i >= 0 (the expected relative
 * number of molecules; biological variation is already contained in e). Fragment lengths lie in
 * m..M (minimum and maximum fragment length) and have unnormalised weights g(f), f = m..M. Starts
 * are 1-based here, s = 1..L - f + 1 (the code uses 0-based starts s0 = s - 1).
 *
 * The model without coverage bias. Each fragment is drawn independently in three steps:
 *   1. transcript I = i with probability p_i = e_i * Leff_i / sum_j e_j * Leff_j, where
 *        Leff_i = L_i - E[F | F <= min(L_i, M)] + 1      (0 if L_i < m)
 *      is the effective length;
 *   2. fragment length F from g restricted to m..min(L_i, M), i.e. from the conditional law
 *      g(f | F <= L_i) = g(f) / sum_{f' <= L_i} g(f');
 *   3. start S uniform on 1..L_i - F + 1.
 * Why this effective length: a molecule of length L, broken into a fragment of length f, can give
 * L - f + 1 different fragments. Averaging over the fragment lengths possible on this molecule,
 *   sum_f g(f | F <= L) (L - f + 1) = L - E[F | F <= L] + 1,
 * which is the number of fragment positions per molecule. The fragment count of transcript i is
 * therefore proportional to e_i * Leff_i, and count_i / Leff_i is proportional to e_i: the input
 * expression is exactly what a correct quantifier estimates. This is the effective length used by
 * RSEM, kallisto and Salmon (Salmon omits the "+ 1"). Transcripts shorter than m produce no fragment
 * and get weight 0.
 *
 * Coverage bias (optional). Given F = f, start s gets the weight
 *   w(s, f) = exp(-delta * d) * w_gc(x),   d = L - s + 1,
 * where d is the distance from the start to the 3' end (so delta > 0 favours fragments near the
 * 3' end, as for partially degraded RNA), x is the GC fraction of the fragment, and w_gc is a GC
 * response curve given at x = 0, 0.05, ..., 1 and scaled to maximum 1. Both factors are at most 1,
 * so w(s, f) is the relative probability that a fragment at this position is captured. The length
 * distribution is not changed: F still follows g(f | F <= L). The start is drawn with probability
 * w(s, f) / W(f), W(f) = sum_s w(s, f), and transcript i is drawn with probability proportional to
 * e_i times the biased effective length
 *   Leff_i = sum_f g(f | F <= L_i) W_i(f),
 * the expected number of captured fragment positions per molecule. With delta = 0 and no GC curve,
 * W(f) = L - f + 1 and this reduces to the effective length above. The joint law is
 *   P(I = i, F = f, S = s) proportional to e_i * Leff_i * g(f | F <= L_i) * w(s, f) / W_i(f),
 * so P(I = i) is proportional to e_i * Leff_i and again count_i / Leff_i is proportional to e_i.
 *
 * Independent draws of the transcript give multinomial transcript counts, and the fragments come
 * out in random order.
 */

#include <math.h>
#include <stdlib.h>
#include <R.h>
#include <Rmath.h>
#include "SIRAT.h"
#ifdef _OPENMP
#include <omp.h>
#endif

/* GC weight w_gc(x) at GC fraction x in [0, 1]: linear interpolation between the 21 grid values
   w[k] at x = k / 20 = 0, 0.05, ..., 1 (x = 1 returns w[20]). */
double sirat_gc_weight(const double *w, double x)
{
	double p = x * 20;
	int i = (int)p;
	if (i >= 20)
	{
		return w[20];
	}
	return w[i] + (p - i) * (w[i + 1] - w[i]);
}

/* Degradation weight of all starts of a fragment of length f on a transcript of length L: the
   distances to the 3' end run over d = f..L, so with q = exp(-delta) the sum is a geometric series,
     sum_{d=f}^{L} q^d = q^f (1 - q^(L-f+1)) / (1 - q),
   evaluated with expm1 for accuracy when delta is small; L - f + 1 when delta = 0. */
static double deg_sum(double delta, int L, int f)
{
	if (delta == 0)
	{
		return (double)(L - f + 1);
	}
	return exp(-delta * f) * expm1(-delta * (L - f + 1)) / expm1(-delta);
}

/*
 * gc_ratio -- mean GC weight of the starts of fragments of length f under the degradation law:
 *   R(f) = sum_s q^d(s) w_gc(x_s) / sum_s q^d(s),   q = exp(-delta), d(s) = L - s0,
 * where x_s is the GC fraction of the fragment at 0-based start s0 = 0..L - f. R(f) is the
 * acceptance rate of the GC step in biased_start, and W(f) = deg_sum(f) R(f) is the biased sum of
 * start weights used for the effective length.
 * Input: sp (delta, gcw); cg[0..L], cg[t] the number of G and C among the first t bases, so the
 * fragment at s0 has cg[s0 + f] - cg[s0] G or C bases (O(1) per start, O(L) in total); L; f.
 * Return: R(f), between the smallest and the largest GC weight.
 * Method. Numerator and denominator share the factor q^f, the weight of the 3'-most start
 * (s0 = L - f, d = f), so both are written with weights q^j, j = d - f = 0..L - f, counted from
 * that start: the first term has weight 1 and the weights decrease geometrically towards the 5'
 * end. Accumulating from the 3' end therefore loses only terms below the smallest double relative
 * to the first, which do not change the sums, and the denominator is at least 1. Accumulating from
 * the 5' end instead starts from q^L, which underflows to 0 once delta * L exceeds about 745 and
 * would make the whole sum 0. With delta = 0 all weights are 1 and R(f) is the plain mean GC
 * weight of the starts.
 */
static double gc_ratio(const sirat_sampler *sp, const int *cg, int L, int f)
{
	double q = exp(-sp->delta);
	double wq = 1;
	double num = 0;
	double den = 0;
	int s0;
	for (s0 = L - f; s0 >= 0; s0--)
	{
		num += sirat_gc_weight(sp->gcw, (double)(cg[s0 + f] - cg[s0]) / f) * wq;
		den += wq;
		wq *= q;
	}
	return num / den;
}

/*
 * biased_eff -- effective length of transcript i (length L >= m) under the coverage bias.
 * Input: sp, the sampler (m, M, cum, delta, use_gc, gcw, seq); w[0..M-m], the fragment-length
 * weights g(m + t); i, the transcript; L, its length.
 * Return: Leff = sum_{f=m}^{min(L,M)} g(f | F <= L) W(f), W(f) = sum_s exp(-delta d) w_gc(x),
 * or -1 if memory runs out.
 * Method. The conditional weights are g(m + t) / G with G = cum[min(L,M) - m], the total weight
 * of the lengths possible on this transcript.
 *   Degradation alone: W(f) is the geometric sum of deg_sum, so Leff is exact at O(M - m) cost.
 *   With a GC curve: W(f) is written as deg_sum(f) * R(f), where
 *     R(f) = sum_s q^d w_gc(x_s) / sum_s q^d
 *   is the mean GC weight of the starts under the degradation law (the acceptance rate of the
 *   GC step in biased_start). The exact W(f) costs O(L) per length, O(L (M - m)) per transcript.
 *   R(f) changes slowly with f, because fragments of neighbouring lengths cover almost the same
 *   bases, while the factor deg_sum(f), which can change fast with f, stays exact. So the lengths
 *   are cut into blocks of 10 consecutive values (the last block may be shorter); R is computed
 *   exactly (gc_ratio) at the middle length of each block and used as a constant for
 *   the whole block. This cuts the cost about tenfold.
 * The GC prefix counts cg[0..L] are built once per transcript. The function runs inside an OpenMP
 * region, so it allocates with malloc/free and uses no R API (R_Calloc included).
 */
static double biased_eff(const sirat_sampler *sp, const double *w, int i, int L)
{
	int top = (L < sp->M ? L : sp->M) - sp->m;
	double G = sp->cum[top];
	double eff = 0;
	int j;
	int *cg = NULL;
	if (sp->use_gc)
	{
		const char *q = sp->seq[i];
		cg = malloc(sizeof(int) * (size_t)(L + 1));
		if (cg == NULL)
		{
			return -1;
		}
		cg[0] = 0;
		for (j = 0; j < L; j++)
		{
			cg[j + 1] = cg[j] + (q[j] == 'G' || q[j] == 'C');
		}
	}
	for (j = 0; j <= top; j += 10)
	{
		int hi = j + 9 < top ? j + 9 : top;
		int fc = sp->m + (j + hi) / 2;
		double ratio = 1;
		int t;
		if (sp->use_gc)
		{
			ratio = gc_ratio(sp, cg, L, fc);
		}
		for (t = j; t <= hi; t++)
		{
			eff += w[t] / G * deg_sum(sp->delta, L, sp->m + t) * ratio;
		}
	}
	free(cg);
	return eff;
}

/*
 * sirat_alias_build -- alias table (Vose 1991) for drawing an index k with probability
 * w[k] / sum_j w[j] in constant time per draw.
 * Input: w[0..n-1], non-negative weights (they need not sum to 1); n, their number.
 * Output: al filled; return 0 on success, 1 if no weight is positive (al is then empty).
 * Side effect: allocates al->prob, al->alias and al->idx (released by sirat_alias_free).
 * Method. Entries with zero weight are left out: only the npos positive weights get a slot, and
 * al->idx maps slots back to original indices, so a zero-weight entry can never be drawn, not
 * even through rounding. Let n = npos from here on.
 *   1. Scale the weights to mean 1: p_k = w_k * n / sum w, so sum_k p_k = n.
 *   2. Split the slots into "small" (p < 1) and "large" (p >= 1) stacks.
 *   3. Repeatedly take a small slot s and a large slot l. Slot s is closed: it keeps its own
 *      value with probability prob[s] = p_s and otherwise returns l (alias[s] = l). Slot l has
 *      given 1 - p_s of its mass to slot s, so p_l becomes p_l + p_s - 1 (computed in this
 *      order for numerical stability), and l is pushed back as small or large accordingly.
 *   4. Slots left over at the end hold mass 1 up to rounding error and get prob = 1.
 * Correctness. Before and after every step, the open slots hold total mass equal to their number,
 * so a small slot always has a large partner while slots remain open (both stacks run out together
 * except for rounding). Each closed slot holds mass exactly 1. Value k ends with its own residual
 * mass prob[k] plus everything it gave to slots that alias it, and these add up to its original
 * p_k. A draw picks a slot with probability 1/n, so value k is returned with probability
 * p_k / n = w_k / sum w.
 */
int sirat_alias_build(sirat_alias *al, const double *w, int n)
{
	int k;
	int npos = 0;
	int nsmall = 0;
	int nlarge = 0;
	double total = 0;
	double *p;
	int *small;
	int *large;

	al->n = 0;
	al->prob = NULL;
	al->alias = NULL;
	al->idx = NULL;
	for (k = 0; k < n; k++)
	{
		if (w[k] > 0)
		{
			npos++;
			total += w[k];
		}
	}
	if (npos == 0)
	{
		return 1;
	}
	al->n = npos;
	al->prob = R_Calloc(npos, double);
	al->alias = R_Calloc(npos, int);
	al->idx = R_Calloc(npos, int);
	p = R_Calloc(npos, double);
	small = R_Calloc(npos, int);
	large = R_Calloc(npos, int);
	npos = 0;
	for (k = 0; k < n; k++)
	{
		if (w[k] > 0)
		{
			al->idx[npos] = k;
			p[npos] = w[k] * al->n / total;
			npos++;
		}
	}
	for (k = al->n - 1; k >= 0; k--)
	{
		if (p[k] < 1)
		{
			small[nsmall++] = k;
		}
		else
		{
			large[nlarge++] = k;
		}
	}
	while (nsmall > 0 && nlarge > 0)
	{
		int s = small[--nsmall];
		int l = large[--nlarge];
		al->prob[s] = p[s];
		al->alias[s] = l;
		p[l] = (p[l] + p[s]) - 1;
		if (p[l] < 1)
		{
			small[nsmall++] = l;
		}
		else
		{
			large[nlarge++] = l;
		}
	}
	while (nlarge > 0)
	{
		int l = large[--nlarge];
		al->prob[l] = 1;
		al->alias[l] = l;
	}
	while (nsmall > 0)
	{
		int s = small[--nsmall];
		al->prob[s] = 1;
		al->alias[s] = s;
	}
	R_Free(p);
	R_Free(small);
	R_Free(large);
	return 0;
}

/*
 * sirat_alias_draw -- one draw from an alias table built by sirat_alias_build.
 * Return: an original index k, with probability w[k] / sum w.
 * Method: a slot j uniform on 0..n-1 (exact bounded integer), then one uniform U in [0, 1):
 * return slot j's own value if U < prob[j], otherwise the value of alias[j].
 * Side effect: advances g (one bounded integer and one uniform).
 */
int sirat_alias_draw(const sirat_alias *al, sirat_xo *g)
{
	uint32_t j = sirat_xo_below(g, (uint32_t)al->n);
	if (sirat_xo_unif(g) < al->prob[j])
	{
		return al->idx[j];
	}
	return al->idx[al->alias[j]];
}

/*
 * sirat_alias_free -- release the arrays of an alias table and mark it empty (n = 0).
 */
void sirat_alias_free(sirat_alias *al)
{
	R_Free(al->prob);
	R_Free(al->alias);
	R_Free(al->idx);
	al->n = 0;
}

/*
 * length_weights -- unnormalised fragment-length weights g(f), f = m..M, and their prefix sums.
 * Input: m, M, minimum and maximum fragment length; mu, sd, mean and standard deviation of the
 * gamma distribution before truncation; wlen, NULL for the gamma, or non-negative weights of the
 * lengths m..M computed in R (log-normal or empirical distribution), copied unchanged.
 * Output: lw[t] = g(m + t) for t = 0..nf-1, nf = M - m + 1; sp->cum[t] = g(m) + ... + g(m + t);
 * cumf[t] = sum_{u <= t} g(m + u) (m + u).
 * Gamma: shape alpha = (mu / sd)^2 and scale beta = mu / alpha = sd^2 / mu give mean
 * alpha * beta = mu and variance alpha * beta^2 = sd^2. The weights are the densities at the
 * integer lengths, computed on the log scale; the largest log density is subtracted before
 * exponentiating, so the largest weight is 1 and none overflows, even on a wide length range where
 * the densities span many orders of magnitude (the scale does not matter, because the weights are
 * only ever used relative to each other).
 * The gamma case of the R function .fragWeights computes the same weights (and then normalises).
 * Use of the prefix sums: for a transcript of length L, with top = min(L, M) - m,
 * cum[top] is the total weight of the lengths possible on it and
 *   E[F | F <= L] = cumf[top] / cum[top],
 * so its effective length costs O(1); cum also serves the inverse-CDF redraw of
 * sirat_draw_fragment.
 */
static void length_weights(sirat_sampler *sp, double *lw, double *cumf, int m, int M, double mu, double sd, const double *wlen)
{
	int nf = M - m + 1;
	int k;
	double alpha = (mu / sd) * (mu / sd);
	double beta = mu / alpha;
	double maxlog = R_NegInf;
	if (wlen == NULL)
	{
		for (k = 0; k < nf; k++)
		{
			lw[k] = dgamma((double)(m + k), alpha, beta, 1);
			if (lw[k] > maxlog)
			{
				maxlog = lw[k];
			}
		}
		for (k = 0; k < nf; k++)
		{
			lw[k] = exp(lw[k] - maxlog);
		}
	}
	else
	{
		for (k = 0; k < nf; k++)
		{
			lw[k] = wlen[k];
		}
	}
	for (k = 0; k < nf; k++)
	{
		sp->cum[k] = (k > 0 ? sp->cum[k - 1] : 0) + lw[k];
		cumf[k] = (k > 0 ? cumf[k - 1] : 0) + lw[k] * (m + k);
	}
}

/*
 * biased_lengths -- replace sp->eff[k] by the biased effective length (biased_eff) for every
 * transcript of length at least sp->m (shorter ones keep 0).
 * Input: len[0..ntx-1], transcript lengths; nthreads, OpenMP threads.
 * Return: 0, or 1 if memory ran out in biased_eff for some transcript.
 * The transcripts are independent, so they are spread over the threads with dynamic scheduling
 * (lengths, and so costs, vary widely). A result that is not positive (including NaN, which arises
 * when all lengths possible on the transcript have weight 0) is stored as 0, so the transcript can
 * never be drawn.
 */
static int biased_lengths(sirat_sampler *sp, const int *len, int ntx, int nthreads)
{
	int nf = sp->M - sp->m + 1;
	int k;
	int nomem = 0;
	double *gw = R_Calloc(nf, double);
	/* the weights g(m + k) are recovered as differences of the prefix sums on purpose: biased_eff
	   divides them by a prefix sum, and taking both from the same table makes the conditional
	   weights g(f | F <= L) sum to 1 up to rounding */
	for (k = 0; k < nf; k++)
	{
		gw[k] = sp->cum[k] - (k > 0 ? sp->cum[k - 1] : 0);
	}
	#ifdef _OPENMP
	#pragma omp parallel for schedule(dynamic, 64) num_threads(nthreads) reduction(|:nomem)
	#endif
	for (k = 0; k < ntx; k++)
	{
		if (len[k] >= sp->m)
		{
			double e = biased_eff(sp, gw, k, len[k]);
			if (e < 0)
			{
				nomem = 1;
			}
			sp->eff[k] = e > 0 ? e : 0;
		}
	}
	R_Free(gw);
	return nomem;
}

/*
 * sirat_sampler_build -- build the tables that sirat_draw_fragment samples from.
 * Input: len[0..ntx-1], transcript lengths L_i; expr[0..ntx-1], expression levels e_i (NA already
 * set to 0); fm, the fragment-length model: m, M, minimum and maximum fragment length; mu, sd, mean
 * and standard deviation of the gamma fragment-length distribution before truncation; wlen, NULL for
 * the gamma, or non-negative weights of the lengths m..M (log-normal or empirical distribution,
 * computed in R), which then replace the gamma everywhere, the effective lengths included; delta,
 * the degradation rate per base (0 = no degradation bias); gcw, NULL (no GC bias) or 21 positive GC
 * weights at GC fraction 0, 0.05, ..., 1; seq, the transcript sequences (read only when gcw is given); nthreads, threads
 * for the biased effective lengths.
 * Output: sp filled (it keeps pointers to len and seq, which must outlive it); sp->eff[i] is the
 * effective length Leff_i of every transcript. Return 0 on success, or 1 with a message in msg if
 * the fragment-length weights are all zero, no transcript can produce a fragment, or memory runs
 * out; on failure the tables allocated so far are released.
 * Steps:
 *   1. GC weights: copied (all 1 without a curve) and divided by their maximum, so that
 *      w_gc <= 1 can serve as an acceptance probability in biased_start. A common factor changes
 *      neither the start distribution nor the ratios of the effective lengths.
 *   2. Fragment-length weights g and their prefix sums (length_weights), and the alias table
 *      sp->flen for drawing F from g on m..M.
 *   3. Effective length without bias for every transcript: with top = min(L_i, M) - m,
 *        Leff_i = L_i - cumf[top] / cum[top] + 1 = L_i - E[F | F <= min(L_i, M)] + 1,
 *      and Leff_i = 0 if L_i < m. Since the conditional mean is at most L_i, Leff_i >= 1 whenever
 *      some possible length has positive weight; otherwise the ratio is NaN and Leff_i is set to 0.
 *   4. With degradation (delta > 0) or a GC curve, Leff_i is replaced by the biased effective
 *      length sum_f g(f | F <= L_i) W_i(f) (biased_lengths, in parallel).
 *   5. The transcript alias table sp->tx from the weights e_i * Leff_i, so that transcript i is
 *      drawn with probability e_i Leff_i / sum_j e_j Leff_j (see the file header for why). With
 *      background records (group != NULL: 0 for a transcript, 1 intronic, 2 intergenic, 3 rRNA),
 *      the weights of each background group g are first scaled so that their total is
 *      share[g] / (1 - share[1] - share[2] - share[3]) times the total of the transcripts: the
 *      group takes exactly the fraction share[g] of the fragments, with or without coverage bias.
 * Must be called outside parallel regions (Rmath and the R allocator are not thread-safe).
 */
int sirat_sampler_build(sirat_sampler *sp, const int *len, const double *expr, int ntx, const sirat_fragmodel *fm, char *const *seq, const int *group, const double *share, int nthreads, char *msg)
{
	int m = fm->m;
	int M = fm->M;
	double mu = fm->mu;
	double sd = fm->sd;
	const double *wlen = fm->wlen;
	double delta = fm->delta;
	const double *gcw = fm->gcw;
	int nf = M - m + 1;
	int k;
	double gmax = 0;
	double *lw = NULL;
	double *cumf = NULL;
	double *tw = NULL;

	sp->m = m;
	sp->M = M;
	sp->len = len;
	sp->delta = delta;
	sp->use_gc = gcw != NULL;
	sp->seq = seq;
	for (k = 0; k < 21; k++)
	{
		sp->gcw[k] = gcw != NULL ? gcw[k] : 1;
		gmax = sp->gcw[k] > gmax ? sp->gcw[k] : gmax;
	}
	for (k = 0; k < 21; k++)
	{
		sp->gcw[k] /= gmax;
	}
	sp->eff = R_Calloc(ntx, double);
	sp->cum = R_Calloc(nf, double);
	cumf = R_Calloc(nf, double);
	lw = R_Calloc(nf, double);
	length_weights(sp, lw, cumf, m, M, mu, sd, wlen);
	if (sirat_alias_build(&sp->flen, lw, nf))
	{
		snprintf(msg, SIRAT_MSG_LEN, "the fragment length distribution has no positive weight between %d and %d", m, M);
		goto fail;
	}
	for (k = 0; k < ntx; k++)
	{
		if (len[k] < m)
		{
			sp->eff[k] = 0;
		}
		else
		{
			int top = (len[k] < M ? len[k] : M) - m;
			double eff = (double)len[k] - cumf[top] / sp->cum[top] + 1;
			sp->eff[k] = eff > 0 ? eff : 0;
		}
	}
	if ((delta > 0 || sp->use_gc) && biased_lengths(sp, len, ntx, nthreads))
	{
		snprintf(msg, SIRAT_MSG_LEN, "out of memory while computing the effective lengths");
		goto fail;
	}
	tw = R_Calloc(ntx, double);
	for (k = 0; k < ntx; k++)
	{
		tw[k] = sp->eff[k] * expr[k];
	}
	if (group != NULL)
	{
		static const char *src[4] = {"", "intronic", "intergenic", "rRNA"};
		double tot[4] = {0, 0, 0, 0};
		double scale[4] = {1, 0, 0, 0};
		int g;
		for (k = 0; k < ntx; k++)
		{
			tot[group[k]] += tw[k];
		}
		for (g = 1; g < 4; g++)
		{
			if (share[g] > 0 && tot[g] <= 0)
			{
				snprintf(msg, SIRAT_MSG_LEN, "the %s records of the background file cannot produce fragments (no weight, or all shorter than fragment.length.min)", src[g]);
				goto fail;
			}
			if (share[g] > 0)
			{
				scale[g] = share[g] / (1 - share[1] - share[2] - share[3]) * tot[0] / tot[g];
			}
		}
		for (k = 0; k < ntx; k++)
		{
			tw[k] *= scale[group[k]];
		}
	}
	if (sirat_alias_build(&sp->tx, tw, ntx))
	{
		snprintf(msg, SIRAT_MSG_LEN, "no transcript can produce reads: every transcript with a positive expression level is shorter than fragment.length.min");
		goto fail;
	}
	R_Free(lw);
	R_Free(cumf);
	R_Free(tw);
	return 0;

fail:
	R_Free(lw);
	R_Free(cumf);
	R_Free(tw);
	R_Free(sp->cum);
	R_Free(sp->eff);
	sirat_alias_free(&sp->flen);
	return 1;
}

/*
 * sirat_sampler_free -- release the tables of sirat_sampler_build (not len or seq, which the
 * sampler does not own).
 */
void sirat_sampler_free(sirat_sampler *sp)
{
	sirat_alias_free(&sp->tx);
	sirat_alias_free(&sp->flen);
	R_Free(sp->cum);
	R_Free(sp->eff);
}

/*
 * biased_start -- draw the 0-based start s0 of a fragment of length f on transcript i (length L),
 * with probability proportional to w(s, f) = exp(-delta d) w_gc(x), d = L - s0 the distance from
 * the start to the 3' end and x the GC fraction of the fragment.
 * Return: s0 in 0..D, D = L - f. Side effect: advances g.
 * Without any bias this is a single exact bounded integer, uniform on 0..D.
 * Degradation (delta > 0). Write q = exp(-delta) and J = d - f = D - s0, the offset of the start
 * from the 3'-most possible start. Then P(J = j) is proportional to q^(f + j), i.e. to q^j on
 * 0..D: a geometric law truncated at D, with distribution function
 *   P(J <= j) = (1 - q^(j+1)) / (1 - q^(D+1)),   j = 0..D.
 * It is drawn exactly by inversion with one uniform U in [0, 1):
 *   J = floor( log(1 - U (1 - q^(D+1))) / log q ).
 * Check: since log q < 0, J <= j if and only if 1 - U (1 - q^(D+1)) > q^(j+1), that is
 * U < (1 - q^(j+1)) / (1 - q^(D+1)), which has exactly the probability above. With log q = -delta
 * the code computes 1 - q^(D+1) as -expm1(-delta (D + 1)) and the logarithm as log1p, which stay
 * accurate when delta is small; J is clamped to D against rounding, and s0 = D - J.
 * GC bias, by rejection. A start proposed from the law above (uniform without degradation) is
 * accepted with probability w_gc(x) <= 1, computed by counting G and C in the fragment; otherwise
 * a new start is proposed. The accepted start has probability proportional to
 * (proposal probability) x (acceptance probability) = q^d w_gc(x) / const, as required. The
 * expected number of proposals is 1 / R(f), R(f) the mean of w_gc under the proposal (see
 * biased_eff); the GC weights are positive, so the loop ends with probability 1.
 * Draws per proposal: one uniform (with degradation) or one bounded integer (without), plus one
 * uniform for the GC acceptance when a GC curve is used.
 */
static int biased_start(const sirat_sampler *sp, sirat_xo *g, int i, int L, int f)
{
	int D = L - f;
	while (1)
	{
		int s0;
		int b;
		int ngc = 0;
		const char *q;
		if (sp->delta > 0)
		{
			double qd = -expm1(-sp->delta * (D + 1));
			int k = (int)floor(-log1p(-sirat_xo_unif(g) * qd) / sp->delta);
			s0 = D - (k > D ? D : k);
		}
		else
		{
			s0 = (int)sirat_xo_below(g, (uint32_t)(D + 1));
		}
		if (!sp->use_gc)
		{
			return s0;
		}
		q = sp->seq[i] + s0;
		for (b = 0; b < f; b++)
		{
			ngc += q[b] == 'G' || q[b] == 'C';
		}
		if (sirat_xo_unif(g) < sirat_gc_weight(sp->gcw, (double)ngc / f))
		{
			return s0;
		}
	}
}

/*
 * sirat_draw_fragment -- draw one fragment (transcript, length, start) from the model in the file
 * header.
 * Input: sp, tables from sirat_sampler_build (read only, shared between threads); g, the caller's
 * random number stream.
 * Output: *tx, 0-based transcript; *flen, fragment length F; *start0, 0-based start, so the
 * fragment covers bases start0..start0 + F - 1 of the transcript. Side effect: advances g.
 * Steps, in this fixed order of random draws (the order matters for reproducibility):
 *   1. Transcript i from the alias table of e_i * Leff_i (a bounded integer and a uniform).
 *   2. F from the alias table of g on m..M (a bounded integer and a uniform).
 *   3. If F > L_i, F is redrawn from g restricted to m..L_i, by inversion with one uniform U:
 *      F = m + k for the smallest k <= L_i - m with cum[k] > U * cum[L_i - m], found by bisection
 *      on the increasing prefix sums (O(log(M - m))). P(F = m + k) is then
 *      (cum[k] - cum[k-1]) / cum[L_i - m] = g(m + k | F <= L_i).
 *      Why steps 2 and 3 together give the conditional law: with g normalised and
 *      G = P(F <= L_i), a length f <= L_i is obtained either directly (probability g(f)) or after
 *      a rejected first draw (probability (1 - G) g(f) / G), in total g(f) / G = g(f | F <= L_i).
 *      The redraw needs only one uniform, and in the common case F <= L_i no draw at all.
 *   4. The start from biased_start; without coverage bias one bounded integer, uniform on
 *      0..L_i - F.
 * Transcripts with Leff_i = 0 (in particular those shorter than m) are never drawn in step 1, so
 * L_i >= m and the redraw range is never empty.
 */
void sirat_draw_fragment(const sirat_sampler *sp, sirat_xo *g, int *tx, int *flen, int *start0)
{
	int i = sirat_alias_draw(&sp->tx, g);
	int L = sp->len[i];
	int f = sp->m + sirat_alias_draw(&sp->flen, g);
	if (f > L)
	{
		int lo = 0;
		int hi = L - sp->m;
		double target = sirat_xo_unif(g) * sp->cum[hi];
		while (lo < hi)
		{
			int mid = (lo + hi) / 2;
			if (sp->cum[mid] > target)
			{
				hi = mid;
			}
			else
			{
				lo = mid + 1;
			}
		}
		f = sp->m + lo;
	}
	*tx = i;
	*flen = f;
	*start0 = biased_start(sp, g, i, L, f);
}

/*
 * sirat_draw_rna -- sirat_draw_fragment as a fragment source of the read engines (sirat_frags):
 * sp is a sirat_sampler; the source is the transcript itself and the class is 0. Same draws as
 * sirat_draw_fragment, so simBulk output does not change.
 */
void sirat_draw_rna(const void *sp, sirat_xo *g, int *tx, int *flen, int *start0, int *src, int *cls)
{
	sirat_draw_fragment((const sirat_sampler *)sp, g, tx, flen, start0);
	*src = *tx;
	*cls = 0;
}
