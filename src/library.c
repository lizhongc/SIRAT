#include <R.h>
#include "SIRAT.h"

uint64_t sirat_lib_mchunk(uint64_t C, uint64_t N)
{
	double mc = (double)SIRAT_CHUNK * (double)C / (double)N;
	uint64_t m = mc < 256 ? 256 : (mc > SIRAT_CHUNK ? SIRAT_CHUNK : (uint64_t)(mc + 0.5));
	return m > C ? C : m;
}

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

void sirat_chunks_free(sirat_chunks *ch)
{
	R_Free(ch->molst);
	R_Free(ch->rdst);
	R_Free(ch->S);
	R_Free(ch->Nc);
	R_Free(ch->off);
}
