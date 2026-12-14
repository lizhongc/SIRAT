/*
 * sequencer.c -- the sequencer model: base qualities, sequencing errors, read-through and the
 * reverse complement of the antisense read.
 *
 * A read of len true bases (insert, then read-through when the insert is shorter than the read)
 * is "sequenced" in two steps on the caller's random stream (sirat_seq_read):
 *   1. its quality string, a Markov chain over the cycles drawn from the quality profile for the
 *      read's mate (R1 or R2) and the joint quality class of its read pair (sirat_qual_fill);
 *   2. substitution errors, independent across bases given the qualities (sirat_qual_errors).
 * The caller draws the class (sirat_qual_class) at the point its engine's draw order requires, and
 * sequences the mates in its own order, so this file never draws a class itself. Without a profile
 * every quality is 'H' and no errors are made (no random draws).
 */

#include <string.h>
#include <R.h>
#include "SIRAT.h"

/* Watson-Crick complement of an upper-case base: A<->T, C<->G, U->A (RNA input); anything else,
   including N, becomes N. */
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

/*
 * sirat_revcomp -- reverse complement seq[0..len-1] in place: the result at position i is the
 * complement of the original base at len - 1 - i. Swaps pairs (i, len - 1 - i) from both ends,
 * complementing both; the middle base of an odd length is complemented in place. This turns the
 * transcript (sense) bases of the 3' end of a fragment into the antisense read a sequencer outputs.
 */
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

/* Index 0..3 of an upper-case base in "ACGT" (the row of the substitution matrix), or -1 for any
   other character (also used by molecules.c). */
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

/* Inverse-CDF draw from a discrete distribution on 0..k-1 given its cumulative probabilities
   c[0..k-1]: the smallest i with u < c[i] for u uniform on [0, 1), so P(i) = c[i] - c[i-1]. Linear
   search, cheap for the few states used here; the last index is returned if rounding leaves
   c[k-1] slightly below u. */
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

/*
 * sirat_qprofile_init -- build the sampling tables of a quality profile from its R arrays.
 *
 * Purpose. A quality profile describes, separately for R1 (mate m = 0) and R2 (mate m = 1), how
 * base qualities evolve along a read and how often each quality is wrong. Reads are grouped into
 * C quality classes per mate (in the package's profiles, groups of reads by mean read quality),
 * and the K quality characters are the states of a Markov chain over the T cycles of a read. The
 * model, for one read pair, is
 *   (c1, c2) ~ P(c1, c2)                            joint class of R1 and R2 (C x C)
 *   q_1 | c ~ pi_m,c(q)                              initial state of the read of mate m
 *   q_(t+1) | q_t = i, c ~ A_m,c,t(i, j)             transition at cycle t, t = 1..T-1
 *   error at cycle t | q_t = q ~ Bernoulli(e_m(t, q))
 *   read base | error, true base b ~ S_m(b, .)       substitution matrix (4 x 4)
 * This function only rearranges and accumulates the arrays; the draws are in sirat_qual_class,
 * sirat_qual_draw and sirat_qual_errors.
 *
 * Inputs. All arrays are column-major, as R stores them (the first index varies fastest):
 *   sym   the K quality characters as one string, K = strlen(sym) (K <= SIRAT_MAXQ);
 *   qv    their K Phred values;
 *   T     cycles (the longest read the profile can describe); C classes per mate (<= SIRAT_MAXCLASS);
 *   cp    C x C joint class probabilities, cp[c1 + C * c2] = P(R1 class c1, R2 class c2);
 *   in[m] C x K initial distributions, in[m][c + C * i] = pi_m,c(i);
 *   tr[m] K x K x (T - 1) x C transition probabilities [from i, to j, cycle t, class c], at offset
 *         i + K * j + K^2 * t + K^2 * (T - 1) * c;
 *   er[m] T x K error probabilities, er[m][t + T * q] = e_m(t, q);
 *   su[m] 4 x 4 substitution probabilities [true base, read base] in the order A, C, G, T,
 *         su[m][b + 4 * b'] = S_m(b, b').
 *
 * Output (fields of p). Every distribution that is sampled is stored as a cumulative sum over its
 * last index, so that one uniform u and an inverse-CDF search (cum_draw) give a draw:
 *   lut[ch]       state index of quality character ch, -1 for characters not in sym;
 *   classcum[k]   with k = c1 * C + c2: cumulative sum of P over k, i.e. the C x C matrix read
 *                 row by row (R1 class major) as one distribution over C^2 joint classes;
 *   init[m][c][i] sum over i' <= i of pi_m,c(i');
 *   trans[m][((c * (T - 1) + t) * K + i) * K + j] = sum over j' <= j of A_m,c,t(i, j'),
 *                 so the K values for a given (class, cycle, from-state) are contiguous;
 *   err[m][t * K + q] = e_m(t, q) (transposed to row-major, not cumulative: it is a Bernoulli
 *                 probability);
 *   subst[m][b][b'] = sum over b'' <= b' of S_m(b, b'').
 * Side effects: trans and err are allocated with R_Calloc and released by sirat_qprofile_free. A
 * one-cycle profile (T = 1) has no transitions; one row is still allocated so the pointer is valid.
 */
void sirat_qprofile_init(sirat_qprofile *p, const char *sym, const int *qv, int T, int C, const double *cp, const double *const in[2], const double *const tr[2], const double *const er[2], const double *const su[2])
{
	int K = (int)strlen(sym);
	size_t nt = (size_t)(T > 1 ? T - 1 : 1);   /* a one-cycle profile has no transitions */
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
		/* joint matrix [c1, c2] (column-major) to index c1 * C + c2 */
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

/* sirat_qprofile_free -- release the transition and error tables allocated by sirat_qprofile_init. */
void sirat_qprofile_free(sirat_qprofile *p)
{
	R_Free(p->trans[0]);
	R_Free(p->trans[1]);
	R_Free(p->err[0]);
	R_Free(p->err[1]);
}

/*
 * sirat_qual_class -- draw the joint quality class of a read pair.
 * The C x C joint distribution P(c1, c2) is sampled as one distribution over the C^2 codes
 * k = c1 * C + c2 by inverse CDF on classcum, which keeps the dependence between the two mates
 * (a poor R1 tends to come with a poor R2). Draws one uniform from g.
 * Returns k; the R1 class is k / C and the R2 class k % C (decoded in sirat_qual_draw).
 */
int sirat_qual_class(const sirat_qprofile *p, sirat_xo *g)
{
	return cum_draw(p->classcum, p->C * p->C, sirat_xo_unif(g));
}

/*
 * sirat_qual_draw -- draw the quality string of one read from the first-order Markov chain of its
 * class.
 * Input: p, the profile; mate, 0 (R1) or 1 (R2); cls, the joint class code c1 * C + c2 from
 * sirat_qual_class, of which this mate's class c is c1 (R1) or c2 (R2); len <= p->T, the read length.
 * Output: out[0..len-1], the quality characters (not zero-terminated).
 * Method: with q_t the 0-based state at cycle t,
 *   q_0 ~ pi_mate,c                          (inverse CDF on init[mate][c])
 *   q_t | q_(t-1) = i ~ A_mate,c,t-1(i, .)   for t = 1..len-1 (inverse CDF on the row of trans
 *                                             for class c, transition t - 1 and from-state i)
 * and out[t] = sym[q_t]. The transition matrix changes with the cycle, so the chain reproduces the
 * typical decline of quality along a read as well as runs of low quality. Draws exactly one
 * uniform per base from g. No side effects besides out and g.
 */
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

/*
 * sirat_qual_fill -- write the quality string of length len for mate 0 (R1) or 1 (R2) of a read
 * pair of class cls into out (not zero-terminated): sirat_qual_draw from the profile p, or, when p
 * is NULL, a constant 'H' (Phred 39 in Phred+33 encoding) with no random draw. Without a profile
 * the caller also applies no sequencing errors.
 */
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

/*
 * sirat_qual_errors -- apply sequencing substitution errors to a read given its quality string.
 * Input: p, the profile; mate, 0 (R1) or 1 (R2); seq[0..len-1], the error-free read bases (insert
 * and any read-through); qual[0..len-1], its quality string from sirat_qual_draw.
 * Output: seq modified in place. Draws from g as described below.
 * Model: errors are independent across bases given the qualities. The base at 0-based position b
 * (cycle b + 1) in quality state q = lut[qual[b]] is miscalled with probability
 *   e_mate(b, q) = err[mate][b * K + q],
 * a rate per cycle and state supplied by the profile (for example the nominal 10^(-Q/10) or rates
 * calibrated against observed mismatches), so low-quality bases are the ones that tend to be wrong.
 * Algorithm, for each position b:
 *   1. an N is skipped (no draw): it is already uninformative;
 *   2. draw u ~ U(0, 1); if u >= e_mate(b, q) the base is kept;
 *   3. otherwise, for a true base A, C, G or T (index x), the read base is drawn from row x of the
 *      mate's substitution matrix S_mate(x, .) by inverse CDF (one more uniform); the package's
 *      profiles have a zero diagonal, so the base always changes. Any other letter is replaced by a
 *      uniform choice of A, C, G, T (one bounded integer).
 * Draws: one uniform per non-N base, plus one more per error.
 */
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

/*
 * sirat_fill_readthrough -- write the n bases dst[0..n-1] that a read sequences after the end of
 * its insert (n = r - ins for read length r and ins insert bases). When the insert is shorter than
 * the read, the polymerase continues into the library construct: first the read-through rt[0..
 * rtlen-1] of this mate (the adapter, the sample index and the following adapter bases, as given by
 * the caller), then, once the construct has ended, G, the base called by two-colour instruments
 * when a cluster gives no signal:
 *   dst[k] = rt[k] for k < rtlen,   dst[k] = 'G' for k >= rtlen.
 */
void sirat_fill_readthrough(char *dst, int n, const char *rt, int rtlen)
{
	int k;
	for (k = 0; k < n; k++)
	{
		dst[k] = k < rtlen ? rt[k] : 'G';
	}
}

/*
 * sirat_seq_read -- sequence one read: draw its quality string, then its substitution errors.
 * Inputs: qp, the quality profile (NULL: constant 'H' qualities and no errors, no draws); mate, 0
 * (R1, and I1 or a UMI read) or 1 (R2); cls, the joint quality class of the read pair (from
 * sirat_qual_class); seq[0..len-1], the true bases of the read; g, the read stream.
 * Outputs: qual[0..len-1], the quality string (not zero-terminated); seq, the observed bases.
 * Draws, in order on g: the qualities (sirat_qual_fill), then the errors (sirat_qual_errors).
 */
void sirat_seq_read(const sirat_qprofile *qp, int mate, int cls, char *seq, char *qual, int len, sirat_xo *g)
{
	sirat_qual_fill(qp, mate, cls, len, qual, g);
	if (qp != NULL)
	{
		sirat_qual_errors(qp, mate, seq, qual, len, g);
	}
}
