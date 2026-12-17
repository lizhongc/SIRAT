#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <zlib.h>
#include <R.h>
#include "SIRAT.h"

#define NOUT 4
#define OUT_I1 2
#define OUT_TRUTH 3

static const char *const out_suffix[NOUT] = {"_R1.fastq.gz", "_R2.fastq.gz", "_I1.fastq.gz", "_molecules.tsv.gz"};

typedef struct
{
	sirat_mol *mol;
	int molcap;
	sirat_pool pool;
	sirat_pool kept;
	const sirat_pool *tp;
	sirat_entry *ent;
	int entcap;
	sirat_fqbuf fq;
	int rawreads;
	char *frag;
	char *read;
	char *qual;
	char umi_obs[33];
	char umi_seen[33];
	char uqual[33];
	int *nreads;
	int *nmol;
	int *nobs;
	int *nopt;
	double ndimer;
	unsigned char **bk;
	size_t *bklen;
	size_t *bkcap;
	int nbk;
	int status;
} sirat_mws;

typedef struct
{
	const sirat_fasta *fa;
	const sirat_frags *fs;
	const sirat_read_opts *opt;
	const sirat_mol_opts *mo;
	uint64_t nmolecules;
	sirat_chunks ch;
	int pcr;
	size_t maxrec;
	size_t maxline;
	int nbucket;
} sirat_mrun;

static int make_molecule(const sirat_mrun *run, sirat_mws *w, sirat_mol *m, sirat_xo *g)
{
	const sirat_mol_opts *mo = run->mo;
	int u = mo->umi_len;
	double s = run->opt->strandedness;
	uint64_t bits = 0;
	int k;
	run->fs->draw(run->fs->sp, g, &m->tx, &m->flen, &m->s0, &m->src, &m->cls);
	if (run->opt->unstranded != NULL && run->opt->unstranded[m->tx])
	{
		s = 0;
	}
	m->is3 = -1;
	if (fabs(s) == 1)
	{
		m->is3 = s < 0;
	}
	else if (s != 0 && sirat_xo_unif(g) < fabs(s))
	{
		m->is3 = s < 0;
	}
	for (k = 0; k < u; k++)
	{
		if (k % 32 == 0)
		{
			bits = sirat_xo_next(g);
		}
		m->umi[k] = "ACGT"[bits & 3];
		bits >>= 2;
	}
	m->umi[u] = 0;
	m->eta = mo->eta_a > 0 ? sirat_rbeta(g, mo->eta_a, mo->eta_b) : mo->eta;
	return sirat_pcr_types(&w->pool, run->pcr ? mo->cycles : 0, m->eta, mo->pcr_err, m->umi, u, run->fa->seq[m->tx] + m->s0, m->flen, g, &m->t0, &m->nt, &m->copies);
}

static int flush_fastq(sirat_mws *w)
{
	return sirat_fq_flush_reads(&w->fq);
}

static int write_gz(const sirat_mws *w, int f0, int nf, FILE **out, char *msg)
{
	FILE **lanes[1];
	lanes[0] = out;
	return sirat_fq_write(&w->fq, f0, nf, lanes, msg);
}

static void write_record(const sirat_mrun *run, sirat_mws *w, int f, const char *name, const char *tail, const char *seq, const char *qual, int len)
{
	char *p = sirat_put_record(w->fq.raw[f] + w->fq.rawlen[f], run->opt, name, f + 1, tail, seq, qual, len);
	w->fq.rawlen[f] = (size_t)(p - w->fq.raw[f]);
}

static void put_mate(const sirat_mrun *run, sirat_mws *w, int mate, int cls, int inl, int from, int ins, int rc, const char *name, const char *tail, sirat_xo *g)
{
	const sirat_read_opts *opt = run->opt;
	const sirat_mol_opts *mo = run->mo;
	int rl = opt->read_length;
	if (inl)
	{
		memcpy(w->read, w->umi_obs, mo->umi_len);
		memcpy(w->read + mo->umi_len, mo->spacer, mo->spacer_len);
	}
	memcpy(w->read + inl, w->frag + from, ins);
	if (rc)
	{
		sirat_revcomp(w->read + inl, ins);
	}
	sirat_fill_readthrough(w->read + inl + ins, rl - inl - ins, opt->rt[mate], opt->rtlen[mate]);
	w->read[rl] = 0;
	sirat_seq_read(opt->qp, mate, cls, w->read, w->qual, rl, g);
	w->qual[rl] = 0;
	write_record(run, w, mate, name, tail, w->read, w->qual, rl);
}

static int emit_pair(const sirat_mrun *run, sirat_mws *w, const sirat_mol *m, const sirat_type *ty, unsigned long long rno, unsigned long long molid, int optical, int lastis3, int dimer, sirat_xo *g)
{
	const sirat_read_opts *opt = run->opt;
	const sirat_mol_opts *mo = run->mo;
	int u = mo->umi_len;
	int rl = opt->read_length;
	int inl1 = (u > 0 && mo->umi_loc == SIRAT_UMI_R1) ? u + mo->spacer_len : 0;
	int inl2 = (u > 0 && mo->umi_loc == SIRAT_UMI_R2) ? u + mo->spacer_len : 0;
	int r1 = rl - inl1;
	int r2 = rl - inl2;
	int flen = dimer ? 0 : m->flen;
	int s0 = dimer ? 0 : m->s0;
	int ins1 = flen < r1 ? flen : r1;
	int ins2 = flen < r2 ? flen : r2;
	const char *tname = dimer ? "dimer" : run->fa->name[m->tx];
	const char *sname = !dimer && run->fs->srcname != NULL ? run->fs->srcname[m->src] : NULL;
	int p1;
	int p2;
	int k;
	int is3;
	char name[2048];
	char tail[2048];
	int cls;
	sirat_truth t;

	if (dimer)
	{
		is3 = 0;
	}
	else if (optical)
	{
		is3 = lastis3;
	}
	else if (m->is3 >= 0)
	{
		is3 = m->is3;
	}
	else
	{
		is3 = sirat_xo_bit(g);
	}
	cls = opt->qp != NULL ? sirat_qual_class(opt->qp, g) : 0;

	if (dimer)
	{
		if (!optical)
		{
			for (k = 0; k < u; k++)
			{
				w->umi_obs[k] = "ACGT"[sirat_xo_below(g, 4)];
			}
			w->umi_obs[u] = 0;
		}
	}
	else
	{
		memcpy(w->frag, run->fa->seq[m->tx] + m->s0, m->flen);
		memcpy(w->umi_obs, m->umi, u + 1);
		for (k = 0; k < ty->nmut; k++)
		{
			const sirat_mut *mt = &w->tp->muts[ty->mut0 + k];
			if (mt->pos < u)
			{
				w->umi_obs[mt->pos] = mt->base;
			}
			else
			{
				w->frag[mt->pos - u] = mt->base;
			}
		}
	}

	if (u > 0 && (mo->umi_loc == SIRAT_UMI_I1 || mo->umi_loc == SIRAT_UMI_HEADER))
	{
		memcpy(w->umi_seen, w->umi_obs, u + 1);
		sirat_seq_read(opt->qp, 0, cls, w->umi_seen, w->uqual, u, g);
		w->uqual[u] = 0;
	}

	p1 = is3 ? s0 + flen - ins1 : s0;
	p2 = is3 ? s0 : s0 + flen - ins2;
	t.tname = tname;
	t.p1 = p1;
	t.p2 = p2;
	t.flen = flen;
	t.sname = sname;
	t.fcls = m->cls;
	t.hasmol = !dimer;
	t.molid = molid;
	t.optical = optical;
	sirat_put_name(name, tail, opt, rno, run->nbucket > 0, &t, u > 0 && mo->umi_loc == SIRAT_UMI_HEADER ? w->umi_seen : NULL);

	put_mate(run, w, 0, cls, inl1, is3 ? flen - ins1 : 0, ins1, is3, name, tail, g);
	put_mate(run, w, 1, cls, inl2, is3 ? 0 : flen - ins2, ins2, !is3, name, tail, g);

	if (u > 0 && mo->umi_loc == SIRAT_UMI_I1)
	{
		write_record(run, w, OUT_I1, name, tail, w->umi_seen, w->uqual, u);
	}
	return is3;
}

static int room(sirat_mws *w)
{
	int ret;
	if (w->rawreads < SIRAT_CHUNK)
	{
		return 0;
	}
	ret = flush_fastq(w);
	if (ret)
	{
		return ret;
	}
	w->rawreads = 0;
	return 0;
}

static int pass1_chunk(const sirat_mrun *run, sirat_mws *w, long long c, double *S)
{
	sirat_xo g = run->ch.molst[c];
	uint64_t first;
	uint64_t last;
	uint64_t i;
	double s = 0;
	sirat_mol m;
	sirat_chunk_range(c, run->ch.mchunk, run->nmolecules, &first, &last);
	for (i = first; i < last; i++)
	{
		sirat_pool_reset(&w->pool);
		if (make_molecule(run, w, &m, &g))
		{
			return 1;
		}
		s += (double)m.copies;
		w->nmol[m.src]++;
	}
	*S = s;
	return 0;
}

static int draw_molecules(const sirat_mrun *run, sirat_mws *w, uint64_t nm, uint64_t nc, double S, sirat_xo *g, sirat_xo *rg)
{
	uint64_t i;
	for (i = 0; i < nm; i++)
	{
		if (run->mo->pcr_err > 0)
		{
			sirat_pool_reset(&w->pool);
		}
		if (make_molecule(run, w, &w->mol[i], g))
		{
			return 1;
		}
	}
	if (run->pcr)
	{
		sirat_lib_reads(w->mol, nm, nc, S, rg);
		return 0;
	}
	for (i = 0; i < nm; i++)
	{
		w->mol[i].reads = 1;
		w->mol[i].optical = 0;
		w->nmol[w->mol[i].src]++;
	}
	return 0;
}

static int pick_types(const sirat_mrun *run, sirat_mws *w, long long c, uint64_t nm, sirat_xo *rg)
{
	sirat_xo g = run->ch.molst[c];
	uint64_t e = 0;
	uint64_t i;
	for (i = 0; i < nm; i++)
	{
		sirat_mol *m = &w->mol[i];
		uint64_t r = m->reads;
		if (run->mo->pcr_err > 0)
		{
			sirat_pool_reset(&w->pool);
			if (make_molecule(run, w, m, &g))
			{
				return 1;
			}
			m->reads = r;
		}
		if (sirat_lib_pick(m, (unsigned int)i, &w->pool, run->mo->pcr_err > 0 ? &w->kept : NULL, &w->ent[e], rg))
		{
			return 1;
		}
		e += r;
	}
	return 0;
}

static void apply_dimers_optical(const sirat_mrun *run, sirat_mws *w, uint64_t nm, uint64_t nc, sirat_xo *rg)
{
	uint64_t i;
	sirat_lib_dimers_optical(w->mol, nm, w->ent, nc, run->opt->dimer, run->opt->optical, rg, &w->ndimer);
	for (i = 0; i < nm; i++)
	{
		const sirat_mol *m = &w->mol[i];
		w->nreads[m->src] += (int)m->reads;
		w->nopt[m->src] += (int)m->optical;
		if (m->reads > 0)
		{
			w->nobs[m->src]++;
		}
	}
}

static int write_truth_table(const sirat_mrun *run, sirat_mws *w, uint64_t first, uint64_t nm)
{
	const sirat_mol_opts *mo = run->mo;
	uint64_t i;
	int ret;
	for (i = 0; i < nm; i++)
	{
		const sirat_mol *m = &w->mol[i];
		char *p;
		if (w->fq.rawlen[OUT_TRUTH] + run->maxline > w->fq.rawcap[OUT_TRUTH])
		{
			ret = sirat_fq_flush(&w->fq, OUT_TRUTH);
			if (ret)
			{
				return ret;
			}
		}
		p = w->fq.raw[OUT_TRUTH] + w->fq.rawlen[OUT_TRUTH];
		p = sirat_put_uint(p, (unsigned long long)(first + i), 1);
		*p++ = '\t';
		p = sirat_put_str(p, run->fa->name[m->tx]);
		*p++ = '\t';
		p = sirat_put_uint(p, (unsigned long long)(m->s0 + 1), 1);
		*p++ = '\t';
		p = sirat_put_uint(p, (unsigned long long)m->flen, 1);
		*p++ = '\t';
		*p++ = m->is3 < 0 ? '.' : (m->is3 ? '-' : '+');
		*p++ = '\t';
		p = sirat_put_str(p, mo->umi_len > 0 ? m->umi : "NA");
		*p++ = '\t';
		p += snprintf(p, 32, "%.6f", m->eta);
		*p++ = '\t';
		p = sirat_put_uint(p, (unsigned long long)m->copies, 1);
		*p++ = '\t';
		p = sirat_put_uint(p, (unsigned long long)m->nt, 1);
		*p++ = '\t';
		p = sirat_put_uint(p, (unsigned long long)m->reads, 1);
		if (run->opt->optical > 0)
		{
			*p++ = '\t';
			p = sirat_put_uint(p, (unsigned long long)m->optical, 1);
		}
		if (run->fs->srcname != NULL)
		{
			*p++ = '\t';
			p = sirat_put_str(p, run->fs->srcname[m->src]);
			*p++ = '\t';
			p = sirat_put_uint(p, (unsigned long long)m->cls, 1);
		}
		*p++ = '\n';
		w->fq.rawlen[OUT_TRUTH] = (size_t)(p - w->fq.raw[OUT_TRUTH]);
	}
	return sirat_fq_flush(&w->fq, OUT_TRUTH);
}

static int pass2_chunk(const sirat_mrun *run, sirat_mws *w, long long c)
{
	sirat_xo g = run->ch.molst[c];
	sirat_xo rg = run->ch.rdst[c];
	sirat_xo bg;
	uint64_t first;
	uint64_t last;
	uint64_t nm;
	uint64_t nc = run->ch.Nc[c];
	uint64_t e;
	int ret;
	int bucket = 0;
	int lastis3 = -1;
	sirat_chunk_range(c, run->ch.mchunk, run->nmolecules, &first, &last);
	nm = last - first;
	sirat_pool_reset(&w->pool);
	sirat_pool_reset(&w->kept);
	w->tp = run->mo->pcr_err > 0 ? &w->kept : &w->pool;
	sirat_fq_reset(&w->fq);
	w->rawreads = 0;
	if (sirat_grow((void **)&w->mol, &w->molcap, (int)nm, sizeof(sirat_mol)) || sirat_grow((void **)&w->ent, &w->entcap, (int)(nc > 0 ? nc : 1), sizeof(sirat_entry)))
	{
		return 1;
	}
	if (draw_molecules(run, w, nm, nc, run->ch.S[c], &g, &rg))
	{
		return 1;
	}
	if (pick_types(run, w, c, nm, &rg))
	{
		return 1;
	}
	sirat_lib_shuffle(w->ent, nc, &rg);
	apply_dimers_optical(run, w, nm, nc, &rg);

	if (run->nbucket > 0)
	{
		sirat_xo_seed(&bg, rg.s[0] ^ rg.s[3] ^ 0x9e3779b97f4a7c15ULL);
	}
	for (e = 0; e < nc; e++)
	{
		const sirat_mol *m = &w->mol[w->ent[e].mol];
		const sirat_entry *en = &w->ent[e];
		if (run->nbucket > 0)
		{
			if (!en->optical)
			{
				bucket = (int)sirat_xo_below(&bg, (uint32_t)run->nbucket);
			}
			lastis3 = emit_pair(run, w, m, &w->tp->types[en->type], 0ULL, (unsigned long long)(first + en->mol), (int)en->optical, lastis3, (int)en->dimer, &rg);
			if (sirat_bucket_append(&w->bk[bucket], &w->bklen[bucket], &w->bkcap[bucket], w->fq.raw, w->fq.rawlen, (int)en->optical))
			{
				return 1;
			}
			continue;
		}
		ret = room(w);
		if (ret)
		{
			return ret;
		}
		lastis3 = emit_pair(run, w, m, &w->tp->types[en->type], (unsigned long long)(run->ch.off[c] + e), (unsigned long long)(first + en->mol), (int)en->optical, lastis3, (int)en->dimer, &rg);
		w->rawreads++;
	}
	ret = flush_fastq(w);
	if (ret)
	{
		return ret;
	}
	if (run->mo->truth_table)
	{
		return write_truth_table(run, w, first, nm);
	}
	return 0;
}

static void free_ws(sirat_mws *w)
{
	free(w->mol);
	sirat_pool_free(&w->pool);
	sirat_pool_free(&w->kept);
	free(w->ent);
	sirat_fq_free(&w->fq);
	if (w->frag != NULL)
	{
		R_Free(w->frag);
	}
	if (w->read != NULL)
	{
		R_Free(w->read);
	}
	if (w->qual != NULL)
	{
		R_Free(w->qual);
	}
	R_Free(w->nreads);
	R_Free(w->nmol);
	R_Free(w->nobs);
	R_Free(w->nopt);
	if (w->bk != NULL)
	{
		int bucket;
		for (bucket = 0; bucket < w->nbk; bucket++)
		{
			free(w->bk[bucket]);
		}
		R_Free(w->bk);
		R_Free(w->bklen);
		R_Free(w->bkcap);
	}
}

typedef struct
{
	const sirat_mrun *run;
	sirat_mws *ws;
	FILE **out;
	FILE **bkf;
	const sirat_bucket *bk;
	uint64_t rno;
} sirat_mctx;

static void pass1_work(void *ctx, int t, long long c)
{
	sirat_mctx *x = ctx;
	if (pass1_chunk(x->run, &x->ws[t], c, &x->run->ch.S[c]))
	{
		x->ws[t].status = 1;
	}
}

static void pass2_work(void *ctx, int j, long long c)
{
	sirat_mctx *x = ctx;
	x->ws[j].status = pass2_chunk(x->run, &x->ws[j], c);
}

static int pass2_drain(void *ctx, int j, char *msg)
{
	sirat_mctx *x = ctx;
	int bad;
	if (x->ws[j].status)
	{
		snprintf(msg, SIRAT_MSG_LEN, x->ws[j].status == 1 ? "out of memory while writing reads" : "gzip compression failed");
		return 1;
	}
	bad = write_gz(&x->ws[j], 0, NOUT, x->out, msg);
	if (!bad && x->run->nbucket > 0)
	{
		bad = sirat_bucket_flush(x->run->nbucket, x->ws[j].bk, x->ws[j].bklen, x->bkf, msg);
	}
	return bad;
}

static void block_work(void *ctx, int j, long long b)
{
	sirat_mctx *x = ctx;
	size_t lo = (size_t)b * SIRAT_CHUNK;
	size_t hi = lo + SIRAT_CHUNK;
	if (hi > x->bk->n)
	{
		hi = x->bk->n;
	}
	x->ws[j].status = sirat_bucket_copy(&x->ws[j].fq, x->run->opt, x->bk, lo, hi, x->rno, 0);
}

static int block_drain(void *ctx, int j, char *msg)
{
	sirat_mctx *x = ctx;
	if (x->ws[j].status)
	{
		snprintf(msg, SIRAT_MSG_LEN, "compression failed in the global shuffle");
		return 1;
	}
	return write_gz(&x->ws[j], 0, 3, x->out, msg);
}

static int setup_run(sirat_mrun *run, const sirat_fasta *fa, const sirat_frags *fs, const sirat_read_opts *opt, const sirat_mol_opts *mo, uint64_t N, char *msg)
{
	int maxname = 0;
	int maxsrc = 0;
	int k;
	run->fa = fa;
	run->fs = fs;
	run->opt = opt;
	run->mo = mo;
	run->pcr = mo->complexity > 0;
	run->nmolecules = run->pcr ? (uint64_t)mo->complexity : N;
	run->ch.mchunk = run->pcr ? sirat_lib_mchunk(run->nmolecules, N) : SIRAT_CHUNK;
	if (run->ch.mchunk > run->nmolecules)
	{
		run->ch.mchunk = run->nmolecules;
	}
	run->ch.nchunk = (long long)((run->nmolecules + run->ch.mchunk - 1) / run->ch.mchunk);
	for (k = 0; k < fa->n; k++)
	{
		int nl = (int)strlen(fa->name[k]);
		if (nl > maxname)
		{
			maxname = nl;
		}
	}
	for (k = 0; fs->srcname != NULL && k < fs->nsrc; k++)
	{
		int nl = (int)strlen(fs->srcname[k]);
		if (nl > maxsrc)
		{
			maxsrc = nl;
		}
	}
	if (fs->srcname != NULL)
	{
		maxname += maxsrc + 20;
	}
	if (maxname > 1500)
	{
		snprintf(msg, SIRAT_MSG_LEN, "transcript names longer than 1500 characters are not supported with UMIs or PCR");
		return 1;
	}
	run->maxrec = 128 + (size_t)maxname + 2 * (size_t)opt->read_length + 2 * (size_t)mo->umi_len + (opt->illumina ? 320 : 0);
	run->maxline = 256 + (size_t)maxname + (size_t)mo->umi_len;
	run->nbucket = mo->shuffle_global ? sirat_bucket_count(N) : 0;
	return 0;
}

static int alloc_ws(const sirat_mrun *run, sirat_mws *ws, int nslot, char *msg)
{
	const sirat_read_opts *opt = run->opt;
	size_t rawcap[NOUT];
	int bad = 0;
	int j;
	int f;
	for (j = 0; j < nslot; j++)
	{
		sirat_mws *w = &ws[j];
		for (f = 0; f < NOUT; f++)
		{
			rawcap[f] = f == OUT_TRUTH ? (size_t)SIRAT_CHUNK * run->maxline : (size_t)SIRAT_CHUNK * run->maxrec;
		}
		if (sirat_fq_init(&w->fq, opt->level, rawcap, NOUT))
		{
			bad = 1;
		}
		w->frag = R_Calloc(run->fs->maxlen + 1, char);
		w->read = R_Calloc(opt->read_length + 1, char);
		w->qual = R_Calloc(opt->read_length + 1, char);
		w->nreads = R_Calloc(run->fs->nsrc, int);
		w->nmol = R_Calloc(run->fs->nsrc, int);
		w->nobs = R_Calloc(run->fs->nsrc, int);
		w->nopt = R_Calloc(run->fs->nsrc, int);
		if (run->nbucket > 0)
		{
			w->nbk = run->nbucket;
			w->bk = R_Calloc(run->nbucket, unsigned char *);
			w->bklen = R_Calloc(run->nbucket, size_t);
			w->bkcap = R_Calloc(run->nbucket, size_t);
		}
	}
	if (bad)
	{
		snprintf(msg, SIRAT_MSG_LEN, "cannot initialise gzip compression");
	}
	return bad;
}

static int run_pass1(const sirat_mrun *run, sirat_mws *ws, int nslot, char *msg)
{
	sirat_mctx ctx = {run, ws, NULL, NULL, NULL, 0};
	int j;
	int bad = 0;
	if (!run->pcr)
	{
		return 0;
	}
	sirat_run_dynamic(run->ch.nchunk, nslot, pass1_work, &ctx);
	for (j = 0; j < nslot; j++)
	{
		if (ws[j].status)
		{
			bad = 1;
			snprintf(msg, SIRAT_MSG_LEN, "out of memory while simulating PCR");
		}
	}
	return bad;
}

static void split_reads(sirat_mrun *run, uint64_t N, uint64_t seed)
{
	long long c;
	for (c = 0; !run->pcr && c < run->ch.nchunk; c++)
	{
		uint64_t first;
		uint64_t last;
		sirat_chunk_range(c, run->ch.mchunk, run->nmolecules, &first, &last);
		run->ch.S[c] = (double)(last - first);
	}
	sirat_lib_split(run->ch.nchunk, run->ch.S, run->ch.Nc, run->ch.off, N, seed, run->pcr);
}

static int open_outputs(const sirat_mrun *run, const char *prefix, const int *use, FILE **out, sirat_mws *w, char *msg)
{
	char *fname = R_Calloc(strlen(prefix) + 32, char);
	int bad = 0;
	int f;
	for (f = 0; !bad && f < NOUT; f++)
	{
		if (!use[f])
		{
			continue;
		}
		snprintf(fname, strlen(prefix) + 32, "%s%s", prefix, out_suffix[f]);
		out[f] = sirat_part_open(fname, msg);
		if (out[f] == NULL)
		{
			bad = 1;
		}
	}
	R_Free(fname);
	if (!bad && use[OUT_TRUTH])
	{
		const char *hdr = run->opt->optical > 0 ? "molecule\ttranscript\tstart\tlength\tstrand\tumi\tefficiency\tcopies\ttypes\treads\toptical" : "molecule\ttranscript\tstart\tlength\tstrand\tumi\tefficiency\tcopies\ttypes\treads";
		const char *hdr2 = run->fs->srcname != NULL ? "\tsource\tclass\n" : "\n";
		w->fq.rawlen[OUT_TRUTH] = strlen(hdr);
		memcpy(w->fq.raw[OUT_TRUTH], hdr, w->fq.rawlen[OUT_TRUTH]);
		memcpy(w->fq.raw[OUT_TRUTH] + w->fq.rawlen[OUT_TRUTH], hdr2, strlen(hdr2));
		w->fq.rawlen[OUT_TRUTH] += strlen(hdr2);
		if (sirat_fq_flush(&w->fq, OUT_TRUTH))
		{
			snprintf(msg, SIRAT_MSG_LEN, "cannot write the molecule table");
			bad = 1;
		}
		else
		{
			bad = write_gz(w, OUT_TRUTH, NOUT, out, msg);
		}
	}
	return bad;
}

static int run_pass2(const sirat_mrun *run, sirat_mws *ws, int nslot, FILE **out, FILE **bkf, char *msg)
{
	sirat_mctx ctx = {run, ws, out, bkf, NULL, 0};
	return sirat_run_batches(run->ch.nchunk, nslot, pass2_work, pass2_drain, &ctx, msg);
}

int sirat_simreads_mol(const sirat_fasta *fa, const sirat_frags *fs, const char *prefix, const sirat_read_opts *opt, const sirat_mol_opts *mo, uint64_t seed, int *nreads, int *nmol, int *nobs, int *nopt, double *ndimer, char *msg)
{
	sirat_mrun run;
	sirat_mws *ws;
	FILE *out[NOUT] = {NULL, NULL, NULL, NULL};
	int use[NOUT];
	char **bkname = NULL;
	FILE **bkf = NULL;
	uint64_t N = (uint64_t)opt->n_frag;
	int nslot;
	int bad;
	int k;
	int j;
	int f;

	sirat_rdist_init();
	if (setup_run(&run, fa, fs, opt, mo, N, msg))
	{
		return 1;
	}
	sirat_chunks_alloc(&run.ch, seed);
	nslot = opt->nthreads;
	if (nslot > run.ch.nchunk)
	{
		nslot = (int)run.ch.nchunk;
	}
	ws = R_Calloc(nslot, sirat_mws);
	bad = alloc_ws(&run, ws, nslot, msg);
	if (run.nbucket > 0)
	{
		bkname = R_Calloc(run.nbucket, char *);
		bkf = R_Calloc(run.nbucket, FILE *);
		if (!bad)
		{
			bad = sirat_bucket_open(mo->tmpdir, (const void *)&run, run.nbucket, bkname, bkf, msg);
		}
	}
	if (!bad)
	{
		bad = run_pass1(&run, ws, nslot, msg);
	}
	if (!bad)
	{
		split_reads(&run, N, seed);
	}

	use[0] = 1;
	use[1] = 1;
	use[OUT_I1] = mo->umi_len > 0 && mo->umi_loc == SIRAT_UMI_I1;
	use[OUT_TRUTH] = mo->truth_table;
	if (!bad)
	{
		bad = open_outputs(&run, prefix, use, out, &ws[0], msg);
	}
	if (!bad)
	{
		bad = run_pass2(&run, ws, nslot, out, bkf, msg);
	}

	if (run.nbucket > 0)
	{
		bad = sirat_bucket_closefiles(run.nbucket, bkf, bad ? NULL : msg) || bad;
		if (!bad)
		{
			sirat_mctx ctx = {&run, ws, out, NULL, NULL, 0};
			bad = sirat_bucket_final(run.nbucket, bkname, seed, nslot, block_work, block_drain, &ctx, &ctx.bk, &ctx.rno, msg);
		}
		sirat_bucket_close(run.nbucket, bkname, bkf);
		R_Free(bkname);
		R_Free(bkf);
	}

	for (j = 0; j < nslot; j++)
	{
		for (k = 0; k < fs->nsrc; k++)
		{
			nreads[k] += ws[j].nreads[k];
			nmol[k] += ws[j].nmol[k];
			nobs[k] += ws[j].nobs[k];
			nopt[k] += ws[j].nopt[k];
		}
		*ndimer += ws[j].ndimer;
		free_ws(&ws[j]);
	}
	R_Free(ws);
	sirat_chunks_free(&run.ch);
	for (f = 0; f < NOUT; f++)
	{
		if (out[f] != NULL && fclose(out[f]) != 0 && !bad)
		{
			snprintf(msg, SIRAT_MSG_LEN, "cannot close the output file");
			bad = 1;
		}
	}

	{
		char *fname = R_Calloc(strlen(prefix) + 32, char);
		for (f = 0; !bad && f < NOUT; f++)
		{
			if (out[f] != NULL)
			{
				snprintf(fname, strlen(prefix) + 32, "%s%s", prefix, out_suffix[f]);
				bad = sirat_part_publish(fname, msg);
			}
		}
		for (f = 0; bad && f < NOUT; f++)
		{
			if (out[f] != NULL)
			{
				snprintf(fname, strlen(prefix) + 32, "%s%s", prefix, out_suffix[f]);
				sirat_part_remove(fname);
			}
		}
		R_Free(fname);
	}
	return bad;
}
