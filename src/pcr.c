/*
 * pcr.c -- PCR amplification of one molecule with substitution errors, simulated exactly at the
 * level of "sequence types", and the choice of the copy that a read comes from.
 *
 * Role in the simulator. The molecule engines (molecules.c, cells.c) call sirat_pcr_types() once
 * per molecule to get its PCR copies, then sirat_pcr_pick() once per read of the molecule to choose
 * the copy that the read is sequenced from; the substitutions of that copy are applied to the read.
 * The types of a molecule are made in a scratch pool (sirat_pool) that the caller empties before
 * each molecule; the types that reads pick are copied to a second pool (sirat_pool_copy), so the
 * memory is that of one molecule's types plus one type per read. All draws are made on the stream g given by the caller, so the result is
 * a deterministic function of the stream state: an engine that replays a molecule from the same
 * stream state (as the engines do in their two passes) gets the same types and counts.
 *
 * Model. The template is the molecule's UMI followed by its sequence, len = ulen + slen bases.
 * PCR runs c cycles with efficiency eta. Let X_t be the number of copies after cycle t, X_0 = 1.
 * In each cycle every existing copy is duplicated independently with probability eta, so
 *   X_t = X_(t-1) + Bin(X_(t-1), eta),
 * a Galton-Watson branching process with offspring 1 + Bernoulli(eta) (mean 1 + eta, variance
 * eta (1 - eta)). Its moments are
 *   E[X_c] = (1 + eta)^c,
 *   Var[X_c] = (1 - eta) (1 + eta)^(c-1) ((1 + eta)^c - 1).
 * Each base of a new copy is substituted independently with probability eps (eps per base per new
 * copy), to one of the three other bases chosen uniformly, and a copy inherits all the
 * substitutions of the copy it was made from. Old copies never change.
 *
 * Sequence types. Tracking up to 2^c copies one by one would be wasteful, since almost all of them
 * are identical. Copies with the same set of substitutions form a sequence type, stored as a count
 * and a list of substitutions (position, new base). Per cycle and per type with count x:
 *   b ~ Bin(x, eta)      new copies made from the x copies of the type;
 *   e ~ Bin(b, pi)       of them carry at least one new substitution, where
 *                        pi = 1 - (1 - eps)^len is the probability that a new copy of len bases
 *                        has at least one substitution;
 *   the b - e unmutated new copies are identical to their parent and join its type (count += b - e);
 *   each of the e mutated copies founds a new type of count 1, with the parent's substitutions plus
 *   K new ones, K ~ Bin(len, eps) conditioned on K >= 1 (zero-truncated binomial), each at a
 *   uniform position of the template and to one of the three bases other than the current one.
 * Types created in a cycle are amplified from the next cycle on, like the copies they stand for.
 *
 * Why this matches the per-copy model. For one new copy, the number of substituted bases is
 * M ~ Bin(len, eps). It is zero with probability 1 - pi (the copy equals its parent), and given
 * M >= 1 it has the zero-truncated binomial law; given M = k the substituted positions are a
 * uniform k-subset of the template. Summing independent copies gives b ~ Bin(x, eta) and
 * e ~ Bin(b, pi). The one approximation is that the k positions are drawn independently (with
 * replacement) rather than as a k-subset: the chance of a repeated position is about
 * k (k - 1) / (2 len), which is negligible because k is almost always 1 for realistic eps and len;
 * a repeated position is substituted again from its current base.
 *
 * Reads. A read picks a type with probability count / (total count), which is the same as picking
 * one of the copies uniformly at random. Tracing a random final copy back through its ancestry,
 * about a fraction eta / (1 + eta) of the copies present after a cycle are new, so the expected
 * fraction of read bases that carry a PCR substitution is about 1 - (1 - eps eta / (1 + eta))^c.
 *
 * Memory. Each type stores a full copy of its substitution list (mut0, nmut into the pool's
 * mutation array). The pool arrays grow by doubling and refuse to grow beyond INT_MAX / 2
 * elements, so that an extreme setting fails with "out of memory" instead of overflowing an int.
 */

#include <stdlib.h>
#include <limits.h>
#include <math.h>
#include "SIRAT.h"

/*
 * current_base -- the base at template position pos (UMI first, then the sequence) of a copy whose
 * substitutions are muts[mut0 .. mut0 + nmut - 1]: the original base, overridden by the last
 * substitution at pos in list order (later entries are more recent).
 */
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

/*
 * add_mutant -- append to the pool a new sequence type of count 1 that descends from type parent
 * with nnew >= 1 new substitutions.
 *
 * Inputs: p, the pool; umi (ulen bases) and seq, the template; len = ulen + slen; parent, the type
 * the copy was made from; nnew, the number of new substitutions; g, the stream. Side effects:
 * appends one type and its pn + nnew substitutions to the pool (which may be reallocated, so
 * pointers into it are invalidated); advances g. Returns 0, or 1 if out of memory.
 *
 * Method: copy the parent's substitution list to the end of the mutation array, then for each new
 * substitution draw a position uniformly from 0..len - 1, find the base currently there (the
 * original base, or the latest substitution at that position, including the new ones already
 * drawn), and replace it with one of the three other bases uniformly: (idx + 1 + U{0,1,2}) mod 4,
 * where idx is the index of the current base in ACGT. A non-ACGT base (such as N) is replaced with
 * a uniform base of ACGT.
 */
static int add_mutant(sirat_pool *p, const char *umi, int ulen, const char *seq, int len, int parent, int nnew, sirat_xo *g)
{
	int pm0 = p->types[parent].mut0;
	int pn = p->types[parent].nmut;
	int k;
	if ((long)p->nmut + pn + nnew > INT_MAX / 2)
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
		int pos = (int)sirat_xo_below(g, (uint32_t)len);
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

/*
 * trunc_binom -- draw K ~ Bin(len, eps) conditioned on K >= 1, the number of new substitutions of
 * a copy that has at least one.
 *
 * Inputs: len; eps; p1 = P(Bin(len, eps) = 1) = len eps (1 - eps)^(len-1); r = eps / (1 - eps);
 * pmut = P(Bin(len, eps) >= 1) = 1 - (1 - eps)^len; g. Side effect: advances g. Returns K in
 * 1..len.
 *
 * Method when pmut > 0.5: rejection, K ~ Bin(len, eps) (sirat_rbinom) drawn again until K >= 1,
 * fewer than two draws on average. This covers every case where (1 - eps)^len, and so p1, could
 * underflow (pmut is then 1), and long templates, where the inversion below would take many steps.
 *
 * Method when pmut <= 0.5: inversion from k = 1. The conditional probabilities are P(K = k) = P(Bin = k) / pmut; to
 * avoid the division, U is scaled instead: u = U * pmut is compared with the unconditional
 * probabilities P(Bin = 1), P(Bin = 2), ..., subtracting each in turn, which are generated by
 *   P(Bin = k + 1) = P(Bin = k) * (len - k) / (k + 1) * eps / (1 - eps).
 * The search stops at k = len at the latest, which absorbs any rounding left in u. Here
 * (1 - eps)^len >= 0.5, so p1 cannot underflow, and len eps <= log 2 keeps the number of steps small:
 * K is 1 with probability close to 1.
 */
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

/*
 * sirat_pcr_types -- amplify one molecule by PCR and store its copies as sequence types.
 *
 * Inputs: p, the pool (types of earlier molecules of the chunk stay untouched); cycles, the number
 * of PCR cycles c (0 gives one copy); eta, the efficiency of this molecule; eps, the substitution
 * probability per base per new copy; umi (ulen bases) and seq (slen bases), the template, so
 * len = ulen + slen; g, the stream.
 * Outputs: *t0, the index of the molecule's first type in the pool; *nt, its number of types (the
 * types t0 .. t0 + nt - 1, contiguous, the first one being the unmutated original); *copies, the
 * total count X_c over these types.
 * Side effects: appends types and substitutions to the pool; advances g.
 * Returns 0, or 1 if out of memory.
 *
 * Algorithm (the model and its justification are in the file header):
 *   1. Precompute pi = 1 - (1 - eps)^len (pmut), p1 = len eps (1 - eps)^(len-1) and
 *      r = eps / (1 - eps); all three are 0 when eps = 0, which turns off substitutions.
 *   2. Append the original type: count 1, no substitutions.
 *   3. For each cycle, for each type that existed at the start of the cycle (n of them; types
 *      added during the cycle are skipped until the next one): draw b ~ Bin(count, eta) and
 *      e ~ Bin(b, pi); add b - e to the type's count; for each of the e mutated copies draw
 *      K = trunc_binom() and append a new type with add_mutant().
 *   4. Sum the counts of the molecule's types into *copies.
 * Every copy is accounted for: each cycle adds b copies to the molecule, b - e to the parent type
 * and e as new types of count 1, so *copies follows the branching process X_t exactly.
 */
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
				/* number of new substitutions: Binomial(len, eps) given at least one */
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

/*
 * sirat_pcr_pick -- choose the sequence type of one read of a molecule.
 *
 * Inputs: p, the pool; t0, nt, copies, as returned by sirat_pcr_types() for the molecule; g, the
 * stream. Side effect: advances g (not when nt < 2, where the answer is t0 without a draw).
 * Returns the index of the chosen type in the pool.
 *
 * Method: draw an integer uniformly from 0..copies - 1, i.e. one of the copies uniformly, and find
 * the type it belongs to by walking the cumulative counts of types t0, t0 + 1, ...; the last type
 * takes whatever remains. Type t is thus chosen with probability count_t / copies.
 */
int sirat_pcr_pick(const sirat_pool *p, int t0, int nt, uint64_t copies, sirat_xo *g)
{
	uint64_t pick;
	int t;
	if (nt < 2)
	{
		return t0;
	}
	/* copies <= 2^30 < 2^32: R limits pcr.cycles to 30 and the efficiency to 1 */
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

/* Release the pool buffers and reset the pool to empty. */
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

/* sirat_pool_reset -- empty the pool (its sequence types and mutations) for the next molecule or chunk; keeps the memory. */
void sirat_pool_reset(sirat_pool *p)
{
	p->ntypes = 0;
	p->nmut = 0;
}

/*
 * sirat_pool_copy -- append a copy of type t of pool src, with its substitutions, to pool dst.
 * Returns the index of the copy in dst, or -1 if out of memory (same limits as add_mutant).
 */
int sirat_pool_copy(sirat_pool *dst, const sirat_pool *src, int t)
{
	const sirat_type *ty = &src->types[t];
	int k;
	if ((long)dst->nmut + ty->nmut > INT_MAX / 2)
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

/*
 * sirat_pcr_copies -- n independent PCR copy numbers X, for the R-side solver of the library
 * complexity.
 *
 * Inputs: cycles c, efficiency eta (used when a <= 0), Beta(a, b) parameters (a > 0: a new
 * efficiency per molecule), seed, n. Output: out[0..n) the simulated X. No other side effects.
 *
 * Each X follows the same branching process as a molecule of the engine, without sequence types:
 * X_0 = 1, X_{t+1} = X_t + Binomial(X_t, eta_i), after drawing eta_i. The stream is seeded from
 * the fixed seed passed by the caller, so the solver's answer does not depend on the user's seed.
 *
 * Use: when a duplication rate d is requested instead of a complexity, the R side finds C such
 * that the expected duplicate fraction equals d. With N read pairs and copy shares
 * x_j = X_j / sum X ~= X_j / (C E(X)), the expected number of observed molecules is
 *     E(U) = sum_j (1 - (1 - x_j)^N) ~= C E[1 - exp(-N X / (C E(X)))],
 * (Poisson approximation of the binomial), and the duplicate fraction 1 - E(U)/N is solved for C,
 * with the expectations over X replaced by averages over these simulated copy numbers.
 */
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
