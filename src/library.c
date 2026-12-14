/*
 * library.c -- the finite library: how the N read pairs of a run are spread over its C molecules.
 *
 * Shared by bulk runs with molecules (molecules.c) and droplet libraries (cells.c). The molecules
 * are cut into chunks of mchunk consecutive molecules. Pass 1 adds up the PCR copies S_c of each
 * chunk; the reads are then split over the chunks by successive binomials (sirat_lib_split), and
 * in pass 2 each chunk spreads its N_c reads over its molecules in proportion to their copies
 * (sirat_lib_reads), gives every read a sequence type of its molecule and shuffles them
 * (sirat_lib_pick, sirat_lib_shuffle), and adds adapter dimers and optical copies (sirat_lib_dimers_optical).
 * Together this draws a multinomial allocation of the N reads over all copies of all molecules,
 * whatever the chunk boundaries. Each step draws only from the stream it is given, in the order
 * documented, so the engines keep their own draw order around these calls.
 */

#include <R.h>
#include "SIRAT.h"

/*
 * sirat_lib_mchunk -- molecules per chunk for C molecules and N read pairs:
 *   mchunk = round(16384 C / N) bounded to [256, 16384], and to at most C,
 * so that a chunk receives about N mchunk / C = 16384 read pairs (SIRAT_CHUNK) on average.
 */
uint64_t sirat_lib_mchunk(uint64_t C, uint64_t N)
{
	double mc = (double)SIRAT_CHUNK * (double)C / (double)N;
	uint64_t m = mc < 256 ? 256 : (mc > SIRAT_CHUNK ? SIRAT_CHUNK : (uint64_t)(mc + 0.5));
	return m > C ? C : m;
}

/*
 * sirat_lib_split -- split N read pairs over nchunk chunks with copy totals S[c].
 * With draw = 1: N_c ~ Binomial(remaining reads, S_c / remaining copies) for c < nchunk - 1, the
 * remainder to the last chunk (a multinomial split by successive binomials), on the split stream
 * seeded from seed XOR a constant. With draw = 0 (no PCR: every molecule is one read pair):
 * N_c = S_c, no draws. Outputs: Nc[c] and off[c] = N_0 + ... + N_{c-1}, the first read number of
 * chunk c.
 */
void sirat_lib_split(long long nchunk, const double *S, uint64_t *Nc, uint64_t *off, uint64_t N, uint64_t seed, int draw)
{
	sirat_xo split;
	uint64_t rem = N;
	double tot = 0;
	uint64_t acc = 0;
	long long c;
	sirat_xo_seed(&split, seed ^ 0xc2b2ae3d27d4eb4fULL);
	for (c = 0; c < nchunk; c++)
	{
		tot += S[c];
	}
	for (c = 0; c < nchunk; c++)
	{
		if (!draw)
		{
			Nc[c] = (uint64_t)S[c];
		}
		else if (c == nchunk - 1)
		{
			Nc[c] = rem;
		}
		else
		{
			Nc[c] = sirat_rbinom(&split, rem, tot > 0 ? S[c] / tot : 0);
		}
		rem -= Nc[c];
		tot -= S[c];
		off[c] = acc;
		acc += Nc[c];
	}
}

/*
 * sirat_lib_reads -- spread the nc reads of a chunk over its nm molecules in proportion to their
 * copies: r_j ~ Binomial(remaining reads, X_j / remaining copies) for j < nm - 1, the remainder to
 * the last molecule (S, the chunk's copy total, is the sum of the X_j). Draws nm - 1 binomials from
 * the read stream rg. Output: mol[j].reads; mol[j].optical is set to 0.
 */
void sirat_lib_reads(sirat_mol *mol, uint64_t nm, uint64_t nc, double S, sirat_xo *rg)
{
	uint64_t rem = nc;
	double rems = S;
	uint64_t i;
	for (i = 0; i < nm; i++)
	{
		sirat_mol *m = &mol[i];
		m->reads = (i == nm - 1) ? rem : sirat_rbinom(rg, rem, rems > 0 ? (double)m->copies / rems : 0);
		rem -= m->reads;
		rems -= (double)m->copies;
		m->optical = 0;
	}
}

/*
 * sirat_lib_pick -- the entries of the m->reads reads of molecule i of a chunk, whose sequence types
 * m->t0 .. m->t0 + m->nt - 1 are in pool src: each read picks a type with probability count / copies
 * (sirat_pcr_pick, on rg), and a copy of that type with its substitutions is appended to pool dst,
 * which the entry then refers to; with dst = NULL the entry refers to the type in src (no copy).
 * Output: ent[0 .. m->reads - 1], not optical, not dimers.
 * Returns 0, or 1 if out of memory.
 */
int sirat_lib_pick(const sirat_mol *m, unsigned int i, const sirat_pool *src, sirat_pool *dst, sirat_entry *ent, sirat_xo *rg)
{
	uint64_t k;
	for (k = 0; k < m->reads; k++)
	{
		int t = sirat_pcr_pick(src, m->t0, m->nt, m->copies, rg);
		if (dst != NULL)
		{
			t = sirat_pool_copy(dst, src, t);
		}
		if (t < 0)
		{
			return 1;
		}
		ent[k].mol = i;
		ent[k].type = (unsigned int)t;
		ent[k].optical = 0;
		ent[k].dimer = 0;
	}
	return 0;
}

/*
 * sirat_lib_shuffle -- put the nc entries of a chunk in uniformly random order (Fisher-Yates on rg:
 * for i = nc, ..., 2, swap entry i - 1 with a uniform entry j < i).
 */
void sirat_lib_shuffle(sirat_entry *ent, uint64_t nc, sirat_xo *rg)
{
	uint64_t i;
	for (i = nc; i > 1; i--)
	{
		uint64_t j = sirat_xo_below(rg, (uint32_t)i);
		sirat_entry tmp = ent[i - 1];
		ent[i - 1] = ent[j];
		ent[j] = tmp;
	}
}

/*
 * sirat_lib_dimers_optical -- adapter dimers and optical copies among the nc reads of a chunk.
 * Draws on the read stream rg, in this order:
 *   1. with dimer > 0, each read is an adapter dimer with probability dimer (one uniform per read);
 *   2. with optical > 0, each read after the first is, with probability optical, an optical copy
 *      of the read before it (same molecule, type and dimer flag), replacing the read drawn for
 *      that position (one uniform per read after the first).
 * When either step ran, the reads and optical copies of every molecule are counted again from the
 * entries (dimers belong to no molecule and are added to *ndimer).
 */
void sirat_lib_dimers_optical(sirat_mol *mol, uint64_t nm, sirat_entry *ent, uint64_t nc, double dimer, double optical, sirat_xo *rg, double *ndimer)
{
	uint64_t i;
	uint64_t e;
	if (dimer > 0)
	{
		for (e = 0; e < nc; e++)
		{
			ent[e].dimer = sirat_xo_unif(rg) < dimer;
		}
	}
	if (optical > 0)
	{
		for (e = 1; e < nc; e++)
		{
			if (sirat_xo_unif(rg) < optical)
			{
				ent[e].mol = ent[e - 1].mol;
				ent[e].type = ent[e - 1].type;
				ent[e].dimer = ent[e - 1].dimer;
				ent[e].optical = 1;
			}
		}
	}
	if (dimer > 0 || optical > 0)
	{
		for (i = 0; i < nm; i++)
		{
			mol[i].reads = 0;
		}
		for (e = 0; e < nc; e++)
		{
			if (ent[e].dimer)
			{
				*ndimer += 1;
				continue;
			}
			mol[ent[e].mol].reads++;
			mol[ent[e].mol].optical += ent[e].optical;
		}
	}
}

/*
 * sirat_chunks_alloc -- the per-chunk arrays of ch, which has ch->nchunk set: the starting states
 * of the molecule streams (seed, jumped c times for chunk c) and of the read streams (seed XOR a
 * constant, jumped c times), and the zeroed copy totals S, read counts Nc and first read numbers
 * off. Free with sirat_chunks_free.
 */
void sirat_chunks_alloc(sirat_chunks *ch, uint64_t seed)
{
	ch->molst = R_Calloc(ch->nchunk, sirat_xo);
	ch->rdst = R_Calloc(ch->nchunk, sirat_xo);
	sirat_make_streams(ch->molst, ch->nchunk, seed);
	sirat_make_streams(ch->rdst, ch->nchunk, seed ^ 0x5bd1e9955bd1e995ULL);
	ch->S = R_Calloc(ch->nchunk, double);
	ch->Nc = R_Calloc(ch->nchunk, uint64_t);
	ch->off = R_Calloc(ch->nchunk, uint64_t);
}

/* sirat_chunks_free -- release the arrays of sirat_chunks_alloc. */
void sirat_chunks_free(sirat_chunks *ch)
{
	R_Free(ch->molst);
	R_Free(ch->rdst);
	R_Free(ch->S);
	R_Free(ch->Nc);
	R_Free(ch->off);
}
