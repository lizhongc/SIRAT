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
	char *read;
	char *qual;
	char *name;
	char *tail;
	char umi_obs[33];
	int last_s;
	int last_tso;
	int *opt_cell;
	int *opt_tx;
	char *tmpl;
	unsigned char **bk;
	size_t *bklen;
	size_t *bkcap;
	int nbk;
	int *reads_cell;
	int *obs_cell;
	int *reads_tx;
	int *obs_tx;
	int status;
} sirat_cws;

typedef struct
{
	const sirat_fasta *fa;
	const sirat_read_opts *opt;
	const sirat_cell_opts *co;
	uint64_t nmol;
	sirat_chunks ch;
	uint64_t N;
	size_t maxrec;
	size_t maxline;
	int nbucket;
} sirat_crun;

static void readable(const sirat_crun *run, int L, int *tail, int *head)
{
	const sirat_cell_opts *co = run->co;
	*tail = L < co->smax ? L : co->smax;
	*head = 0;
	if (co->tso_rate > 0 && co->tso_5prime > 0 && L > *tail)
	{
		*head = L - *tail < co->r2_len ? L - *tail : co->r2_len;
	}
}

static int make_molecule(const sirat_crun *run, sirat_cws *w, sirat_mol *m, uint64_t molid, sirat_xo *g)
{
	const sirat_cell_opts *co = run->co;
	int tx = co->mtx[molid];
	int L = run->fa->len[tx];
	int tail;
	int head;
	uint64_t bits = 0;
	int k;
	for (k = 0; k < co->umi_len; k++)
	{
		if (k % 32 == 0)
		{
			bits = sirat_xo_next(g);
		}
		m->umi[k] = "ACGT"[bits & 3];
		bits >>= 2;
	}
	m->umi[co->umi_len] = 0;
	m->eta = co->eta_a > 0 ? sirat_rbeta(g, co->eta_a, co->eta_b) : co->eta;
	m->reads = 0;
	readable(run, L, &tail, &head);
	if (co->pcr_err > 0)
	{
		memcpy(w->tmpl, run->fa->seq[tx] + L - tail, tail);
		memcpy(w->tmpl + tail, run->fa->seq[tx], head);
	}
	return sirat_pcr_types(&w->pool, co->cycles, m->eta, co->pcr_err, m->umi, co->umi_len, w->tmpl, tail + head, g, &m->t0, &m->nt, &m->copies);
}

static int flush_fastq(sirat_cws *w)
{
	int ret = sirat_fq_flush_reads(&w->fq);
	if (ret)
	{
		return ret;
	}
	w->rawreads = 0;
	return 0;
}

static void write_record(const sirat_crun *run, sirat_cws *w, int f, int readno, const char *seq, const char *qual, int len)
{
	char *p = sirat_put_record(w->fq.raw[f] + w->fq.rawlen[f], run->opt, w->name, readno, w->tail, seq, qual, len);
	w->fq.rawlen[f] = (size_t)(p - w->fq.raw[f]);
}

static void put_read(const sirat_crun *run, sirat_cws *w, int f, int mate, int cls, int len, sirat_xo *g)
{
	const sirat_read_opts *opt = run->opt;
	w->read[len] = 0;
	sirat_seq_read(opt->qp, mate, cls, w->read, w->qual, len, g);
	w->qual[len] = 0;
	write_record(run, w, f, f + 1, w->read, w->qual, len);
}

static int draw_start(const sirat_crun *run, int L, sirat_xo *g)
{
	const double *cum = run->co->startcum;
	int hi = L < run->co->smax ? L : run->co->smax;
	int lo = 0;
	double target = sirat_xo_unif(g) * cum[hi - 1];
	hi = hi - 1;
	while (lo < hi)
	{
		int mid = (lo + hi) / 2;
		if (cum[mid] > target)
		{
			hi = mid;
		}
		else
		{
			lo = mid + 1;
		}
	}
	return lo + 1;
}

static void emit_read(const sirat_crun *run, sirat_cws *w, const sirat_mol *m, const sirat_type *ty, uint64_t molid, unsigned long long rno, int optical, sirat_xo *g)
{
	const sirat_cell_opts *co = run->co;
	const sirat_read_opts *opt = run->opt;
	int cell = co->mcell[molid];
	int tx = co->mtx[molid];
	const char *seq = run->fa->seq[tx];
	int L = run->fa->len[tx];
	int r2 = co->r2_len;
	int cls = opt->qp != NULL ? sirat_qual_class(opt->qp, g) : 0;
	int s;
	int tso = 0;
	int tail;
	int head;
	int k;
	char *p;
	if (optical)
	{
		tso = w->last_tso;
		s = w->last_s;
	}
	else if (co->tso_rate > 0 && sirat_xo_unif(g) < co->tso_rate)
	{
		tso = 1;
		s = co->tso_5prime > 0 && sirat_xo_unif(g) < co->tso_5prime ? L : draw_start(run, L, g);
	}
	else
	{
		s = draw_start(run, L, g);
	}
	w->last_tso = tso;
	w->last_s = s;
	if (tso)
	{
		memcpy(w->read, co->tso, co->tso_len);
		k = co->tso_len;
		while (k < r2 && k < co->tso_len + 3)
		{
			w->read[k++] = 'G';
		}
		while (k < r2)
		{
			int pos = L - s + k - co->tso_len - 3;
			w->read[k++] = pos < L ? seq[pos] : 'A';
		}
	}
	else
	{
		for (k = 0; k < r2; k++)
		{
			int pos = L - s + k;
			w->read[k] = pos < L ? seq[pos] : 'A';
		}
	}
	memcpy(w->umi_obs, m->umi, co->umi_len + 1);
	readable(run, L, &tail, &head);
	for (k = 0; k < ty->nmut; k++)
	{
		const sirat_mut *mt = &w->tp->muts[ty->mut0 + k];
		if (mt->pos < co->umi_len)
		{
			w->umi_obs[mt->pos] = mt->base;
		}
		else
		{
			int q = mt->pos - co->umi_len;
			int tp = q < tail ? L - tail + q : q - tail;
			int at = tp - (L - s) + (tso ? co->tso_len + 3 : 0);
			if (at >= 0 && at < r2)
			{
				w->read[at] = mt->base;
			}
		}
	}
	p = sirat_put_readname(w->name, opt, rno, run->nbucket > 0);
	*p = 0;
	p = w->tail;
	if (opt->truth)
	{
		p = sirat_put_str(p, " cb=");
		p = sirat_put_str(p, co->barcode[cell]);
		p = sirat_put_str(p, ";umi=");
		p = sirat_put_str(p, m->umi);
		p = sirat_put_str(p, ";tx=");
		p = sirat_put_str(p, run->fa->name[tx]);
		p = sirat_put_str(p, ";s=");
		p = sirat_put_uint(p, (unsigned long long)s, 1);
		if (tso)
		{
			p = sirat_put_str(p, ";tso=1");
		}
		p = sirat_put_str(p, ";m=");
		p = sirat_put_uint(p, (unsigned long long)molid + 1, 1);
		if (optical)
		{
			p = sirat_put_str(p, ";opt=1");
		}
	}
	*p = 0;
	put_read(run, w, 1, 1, cls, r2, g);
	memcpy(w->read, co->barcode[cell], co->bc_len);
	memcpy(w->read + co->bc_len, w->umi_obs, co->umi_len);
	for (k = co->bc_len + co->umi_len; k < co->r1_len; k++)
	{
		w->read[k] = 'T';
	}
	put_read(run, w, 0, 0, cls, co->r1_len, g);
	if (co->index_len > 0)
	{
		memcpy(w->read, opt->index, co->index_len);
		put_read(run, w, OUT_I1, 0, cls, co->index_len, g);
	}
	w->reads_cell[cell]++;
	w->reads_tx[tx]++;
	if (optical)
	{
		w->opt_cell[cell]++;
		w->opt_tx[tx]++;
	}
}

static void count_observed(const sirat_crun *run, sirat_cws *w, uint64_t first, uint64_t nm)
{
	uint64_t i;
	for (i = 0; i < nm; i++)
	{
		if (w->mol[i].reads > 0)
		{
			w->obs_cell[run->co->mcell[first + i]]++;
			w->obs_tx[run->co->mtx[first + i]]++;
		}
	}
}

static int write_truth_table(const sirat_crun *run, sirat_cws *w, uint64_t first, uint64_t nm)
{
	uint64_t i;
	int ret;
	w->fq.curlane = 0;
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
		p = sirat_put_uint(p, (unsigned long long)(first + i + 1), 1);
		*p++ = '\t';
		p = sirat_put_str(p, run->co->barcode[run->co->mcell[first + i]]);
		*p++ = '\t';
		p = sirat_put_str(p, run->fa->name[run->co->mtx[first + i]]);
		*p++ = '\t';
		p = sirat_put_str(p, m->umi);
		*p++ = '\t';
		p += snprintf(p, 16, "%.4f", m->eta);
		*p++ = '\t';
		p = sirat_put_uint(p, (unsigned long long)m->copies, 1);
		*p++ = '\t';
		p = sirat_put_uint(p, (unsigned long long)m->reads, 1);
		if (run->opt->optical > 0)
		{
			*p++ = '\t';
			p = sirat_put_uint(p, (unsigned long long)m->optical, 1);
		}
		*p++ = '\n';
		w->fq.rawlen[OUT_TRUTH] = (size_t)(p - w->fq.raw[OUT_TRUTH]);
	}
	return sirat_fq_flush(&w->fq, OUT_TRUTH);
}

static int pass1_chunk(const sirat_crun *run, sirat_cws *w, long long c, double *S)
{
	sirat_xo g = run->ch.molst[c];
	uint64_t first;
	uint64_t last;
	uint64_t i;
	double s = 0;
	sirat_mol m;
	sirat_chunk_range(c, run->ch.mchunk, run->nmol, &first, &last);
	for (i = first; i < last; i++)
	{
		sirat_pool_reset(&w->pool);
		if (make_molecule(run, w, &m, i, &g))
		{
			return 1;
		}
		s += (double)m.copies;
	}
	*S = s;
	return 0;
}

static int pass2_chunk(const sirat_crun *run, sirat_cws *w, long long c)
{
	sirat_xo g = run->ch.molst[c];
	sirat_xo rg = run->ch.rdst[c];
	sirat_xo bg;
	int bucket = 0;
	uint64_t first;
	uint64_t last;
	uint64_t nm;
	uint64_t nc = run->ch.Nc[c];
	uint64_t i;
	uint64_t e;
	int ret;
	double nodimer = 0;
	sirat_chunk_range(c, run->ch.mchunk, run->nmol, &first, &last);
	nm = last - first;
	sirat_fq_reset(&w->fq);
	w->rawreads = 0;
	sirat_pool_reset(&w->pool);
	sirat_pool_reset(&w->kept);
	w->tp = run->co->pcr_err > 0 ? &w->kept : &w->pool;
	if (sirat_grow((void **)&w->mol, &w->molcap, (int)nm, sizeof(sirat_mol)) || sirat_grow((void **)&w->ent, &w->entcap, (int)(nc > 0 ? nc : 1), sizeof(sirat_entry)))
	{
		return 1;
	}
	for (i = 0; i < nm; i++)
	{
		if (run->co->pcr_err > 0)
		{
			sirat_pool_reset(&w->pool);
		}
		if (make_molecule(run, w, &w->mol[i], first + i, &g))
		{
			return 1;
		}
	}
	sirat_lib_reads(w->mol, nm, nc, run->ch.S[c], &rg);
	g = run->ch.molst[c];
	e = 0;
	for (i = 0; i < nm; i++)
	{
		uint64_t r = w->mol[i].reads;
		if (run->co->pcr_err > 0)
		{
			sirat_pool_reset(&w->pool);
			if (make_molecule(run, w, &w->mol[i], first + i, &g))
			{
				return 1;
			}
			w->mol[i].reads = r;
		}
		if (sirat_lib_pick(&w->mol[i], (unsigned int)i, &w->pool, run->co->pcr_err > 0 ? &w->kept : NULL, &w->ent[e], &rg))
		{
			return 1;
		}
		e += r;
	}
	sirat_lib_shuffle(w->ent, nc, &rg);
	sirat_lib_dimers_optical(w->mol, nm, w->ent, nc, 0, run->opt->optical, &rg, &nodimer);
	count_observed(run, w, first, nm);
	if (run->nbucket > 0)
	{
		sirat_xo_seed(&bg, rg.s[0] ^ rg.s[3] ^ 0x9e3779b97f4a7c15ULL);
	}
	w->fq.curlane = sirat_lane(run->opt, run->ch.off[c]);
	for (e = 0; e < nc; e++)
	{
		unsigned long long rno = run->ch.off[c] + e;
		const sirat_entry *en = &w->ent[e];
		int lane = sirat_lane(run->opt, rno);
		if (run->nbucket > 0)
		{
			if (!en->optical)
			{
				bucket = (int)sirat_xo_below(&bg, (uint32_t)run->nbucket);
			}
			emit_read(run, w, &w->mol[en->mol], &w->tp->types[en->type], first + en->mol, 0ULL, (int)en->optical, &rg);
			if (sirat_bucket_append(&w->bk[bucket], &w->bklen[bucket], &w->bkcap[bucket], w->fq.raw, w->fq.rawlen, (int)en->optical))
			{
				return 1;
			}
			continue;
		}
		if (lane != w->fq.curlane || w->rawreads >= SIRAT_CHUNK)
		{
			ret = flush_fastq(w);
			if (ret)
			{
				return ret;
			}
			w->fq.curlane = lane;
		}
		emit_read(run, w, &w->mol[en->mol], &w->tp->types[en->type], first + en->mol, rno, (int)en->optical, &rg);
		w->rawreads++;
	}
	ret = flush_fastq(w);
	if (ret)
	{
		return ret;
	}
	if (run->co->truth_table)
	{
		return write_truth_table(run, w, first, nm);
	}
	return 0;
}

static void free_ws(sirat_cws *w)
{
	sirat_fq_free(&w->fq);
	free(w->mol);
	free(w->ent);
	sirat_pool_free(&w->pool);
	sirat_pool_free(&w->kept);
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
	R_Free(w->read);
	R_Free(w->qual);
	R_Free(w->tmpl);
	R_Free(w->name);
	R_Free(w->tail);
	R_Free(w->reads_cell);
	R_Free(w->obs_cell);
	R_Free(w->reads_tx);
	R_Free(w->obs_tx);
	R_Free(w->opt_cell);
	R_Free(w->opt_tx);
}

static int setup_run(sirat_crun *run, const sirat_fasta *fa, const sirat_read_opts *opt, const sirat_cell_opts *co, uint64_t seed, char *msg)
{
	int maxname = 0;
	int k;
	run->fa = fa;
	run->opt = opt;
	run->co = co;
	run->nmol = co->nmol;
	run->N = (uint64_t)opt->n_frag;
	run->ch.mchunk = sirat_lib_mchunk(run->nmol, run->N);
	run->ch.nchunk = (long long)((run->nmol + run->ch.mchunk - 1) / run->ch.mchunk);
	for (k = 0; k < fa->n; k++)
	{
		int nl = (int)strlen(fa->name[k]);
		if (nl > maxname)
		{
			maxname = nl;
		}
	}
	if (maxname > 1500)
	{
		snprintf(msg, SIRAT_MSG_LEN, "transcript names longer than 1500 characters are not supported");
		return 1;
	}
	run->maxrec = 400 + (size_t)maxname + (size_t)co->bc_len + (size_t)co->umi_len + 2 * (size_t)(co->r2_len > co->r1_len ? co->r2_len : co->r1_len) + 2 * (size_t)co->index_len;
	run->maxline = 128 + (size_t)maxname + (size_t)co->bc_len + (size_t)co->umi_len;
	sirat_chunks_alloc(&run->ch, seed);
	run->nbucket = co->shuffle_global ? sirat_bucket_count(run->N) : 0;
	return 0;
}

static int alloc_ws(const sirat_crun *run, sirat_cws *ws, int nslot, char *msg)
{
	int bad = 0;
	int j;
	int f;
	int rl = run->co->r2_len > run->co->r1_len ? run->co->r2_len : run->co->r1_len;
	size_t rawcap[NOUT];
	for (j = 0; j < nslot; j++)
	{
		sirat_cws *w = &ws[j];
		for (f = 0; f < NOUT; f++)
		{
			rawcap[f] = f == OUT_TRUTH ? (size_t)SIRAT_CHUNK * run->maxline : (size_t)SIRAT_CHUNK * run->maxrec;
		}
		if (sirat_fq_init(&w->fq, run->opt->level, rawcap, NOUT))
		{
			bad = 1;
		}
		w->read = R_Calloc(rl + 1, char);
		w->qual = R_Calloc(rl + 1, char);
		w->tmpl = R_Calloc(run->co->smax + run->co->r2_len + 1, char);
		w->name = R_Calloc(400, char);
		w->tail = R_Calloc(run->maxline + 64, char);
		w->reads_cell = R_Calloc(run->co->ncell, int);
		w->obs_cell = R_Calloc(run->co->ncell, int);
		w->reads_tx = R_Calloc(run->fa->n, int);
		w->obs_tx = R_Calloc(run->fa->n, int);
		w->opt_cell = R_Calloc(run->co->ncell, int);
		w->opt_tx = R_Calloc(run->fa->n, int);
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

static void split_reads(sirat_crun *run, uint64_t seed)
{
	sirat_lib_split(run->ch.nchunk, run->ch.S, run->ch.Nc, run->ch.off, run->N, seed, 1);
}

static void out_name(char *fname, size_t cap, const char *prefix, int lane, int f)
{
	const char *tag[3] = {"R1", "R2", "I1"};
	if (f == OUT_TRUTH)
	{
		snprintf(fname, cap, "%s_molecules.tsv.gz", prefix);
	}
	else
	{
		snprintf(fname, cap, "%s_S1_L%03d_%s_001.fastq.gz", prefix, lane + 1, tag[f]);
	}
}

static int open_outputs(const sirat_crun *run, const char *prefix, FILE ***out, sirat_cws *w, char *msg)
{
	size_t cap = strlen(prefix) + 48;
	char *fname = R_Calloc(cap, char);
	int bad = 0;
	int lane;
	int f;
	for (lane = 0; !bad && lane < run->opt->lanes; lane++)
	{
		for (f = 0; !bad && f < 3; f++)
		{
			if (f == OUT_I1 && run->co->index_len == 0)
			{
				continue;
			}
			out_name(fname, cap, prefix, lane, f);
			out[lane][f] = sirat_part_open(fname, msg);
			if (out[lane][f] == NULL)
			{
				bad = 1;
			}
		}
	}
	if (!bad && run->co->truth_table)
	{
		const char *hdr = run->opt->optical > 0 ? "molecule\tcell\ttranscript\tumi\tefficiency\tcopies\treads\toptical\n" : "molecule\tcell\ttranscript\tumi\tefficiency\tcopies\treads\n";
		out_name(fname, cap, prefix, 0, OUT_TRUTH);
		out[0][OUT_TRUTH] = sirat_part_open(fname, msg);
		if (out[0][OUT_TRUTH] == NULL)
		{
			bad = 1;
		}
		else
		{
			w->fq.curlane = 0;
			w->fq.nseg[OUT_TRUTH] = 0;
			w->fq.gzlen[OUT_TRUTH] = 0;
			w->fq.rawlen[OUT_TRUTH] = strlen(hdr);
			memcpy(w->fq.raw[OUT_TRUTH], hdr, w->fq.rawlen[OUT_TRUTH]);
			if (sirat_fq_flush(&w->fq, OUT_TRUTH))
			{
				snprintf(msg, SIRAT_MSG_LEN, "cannot write the molecule table");
				bad = 1;
			}
			else
			{
				bad = sirat_fq_write(&w->fq, OUT_TRUTH, NOUT, out, msg);
			}
		}
	}
	R_Free(fname);
	return bad;
}

typedef struct
{
	const sirat_crun *run;
	sirat_cws *ws;
	FILE ***out;
	FILE **bkf;
	const sirat_bucket *bk;
	uint64_t rno;
} sirat_cctx;

static void pass1_work(void *ctx, int t, long long c)
{
	sirat_cctx *x = ctx;
	if (pass1_chunk(x->run, &x->ws[t], c, &x->run->ch.S[c]))
	{
		x->ws[t].status = 1;
	}
}

static void pass2_work(void *ctx, int j, long long c)
{
	sirat_cctx *x = ctx;
	x->ws[j].status = pass2_chunk(x->run, &x->ws[j], c);
}

static int pass2_drain(void *ctx, int j, char *msg)
{
	sirat_cctx *x = ctx;
	int bad;
	if (x->ws[j].status)
	{
		snprintf(msg, SIRAT_MSG_LEN, x->ws[j].status == 1 ? "out of memory while writing reads" : "gzip compression failed");
		return 1;
	}
	bad = sirat_fq_write(&x->ws[j].fq, 0, NOUT, x->out, msg);
	if (!bad && x->run->nbucket > 0)
	{
		bad = sirat_bucket_flush(x->run->nbucket, x->ws[j].bk, x->ws[j].bklen, x->bkf, msg);
	}
	return bad;
}

static void block_work(void *ctx, int j, long long b)
{
	sirat_cctx *x = ctx;
	size_t lo = (size_t)b * SIRAT_CHUNK;
	size_t hi = lo + SIRAT_CHUNK;
	if (hi > x->bk->n)
	{
		hi = x->bk->n;
	}
	x->ws[j].status = sirat_bucket_copy(&x->ws[j].fq, x->run->opt, x->bk, lo, hi, x->rno, 1);
}

static int block_drain(void *ctx, int j, char *msg)
{
	sirat_cctx *x = ctx;
	if (x->ws[j].status)
	{
		snprintf(msg, SIRAT_MSG_LEN, x->ws[j].status == 1 ? "out of memory in the global shuffle" : "compression failed in the global shuffle");
		return 1;
	}
	return sirat_fq_write(&x->ws[j].fq, 0, 3, x->out, msg);
}

int sirat_simcells(const sirat_fasta *fa, const sirat_read_opts *opt, const sirat_cell_opts *co, const char *prefix, uint64_t seed, int *reads_cell, int *obs_cell, int *opt_cell, int *reads_tx, int *obs_tx, int *opt_tx, char *msg)
{
	sirat_crun run;
	sirat_cws *ws;
	FILE ***out;
	char *fname;
	char **bkname = NULL;
	FILE **bkf = NULL;
	int nslot;
	int bad;
	int j;
	int k;
	int lane;
	int f;

	sirat_rdist_init();
	if (setup_run(&run, fa, opt, co, seed, msg))
	{
		return 1;
	}
	nslot = opt->nthreads;
	if (nslot > run.ch.nchunk)
	{
		nslot = (int)run.ch.nchunk;
	}
	ws = R_Calloc(nslot, sirat_cws);
	bad = alloc_ws(&run, ws, nslot, msg);
	out = R_Calloc(opt->lanes, FILE **);
	for (lane = 0; lane < opt->lanes; lane++)
	{
		out[lane] = R_Calloc(NOUT, FILE *);
	}

	if (run.nbucket > 0)
	{
		bkname = R_Calloc(run.nbucket, char *);
		bkf = R_Calloc(run.nbucket, FILE *);
		if (!bad)
		{
			bad = sirat_bucket_open(co->tmpdir, (const void *)&run, run.nbucket, bkname, bkf, msg);
		}
	}

	if (!bad)
	{
		sirat_cctx ctx = {&run, ws, NULL, NULL, NULL, 0};
		sirat_run_dynamic(run.ch.nchunk, nslot, pass1_work, &ctx);
		for (j = 0; j < nslot; j++)
		{
			if (ws[j].status)
			{
				snprintf(msg, SIRAT_MSG_LEN, "out of memory while simulating PCR");
				bad = 1;
			}
		}
		split_reads(&run, seed);
	}
	if (!bad)
	{
		bad = open_outputs(&run, prefix, out, &ws[0], msg);
	}

	if (!bad)
	{
		sirat_cctx ctx = {&run, ws, out, bkf, NULL, 0};
		bad = sirat_run_batches(run.ch.nchunk, nslot, pass2_work, pass2_drain, &ctx, msg);
	}

	if (run.nbucket > 0)
	{
		bad = sirat_bucket_closefiles(run.nbucket, bkf, bad ? NULL : msg) || bad;
		if (!bad)
		{
			sirat_cctx ctx = {&run, ws, out, NULL, NULL, 0};
			bad = sirat_bucket_final(run.nbucket, bkname, seed, nslot, block_work, block_drain, &ctx, &ctx.bk, &ctx.rno, msg);
		}
		sirat_bucket_close(run.nbucket, bkname, bkf);
		R_Free(bkname);
		R_Free(bkf);
	}

	for (j = 0; j < nslot; j++)
	{
		for (k = 0; k < co->ncell; k++)
		{
			reads_cell[k] += ws[j].reads_cell[k];
			obs_cell[k] += ws[j].obs_cell[k];
			opt_cell[k] += ws[j].opt_cell[k];
		}
		for (k = 0; k < fa->n; k++)
		{
			reads_tx[k] += ws[j].reads_tx[k];
			obs_tx[k] += ws[j].obs_tx[k];
			opt_tx[k] += ws[j].opt_tx[k];
		}
		free_ws(&ws[j]);
	}
	R_Free(ws);
	sirat_chunks_free(&run.ch);
	for (lane = 0; lane < opt->lanes; lane++)
	{
		for (f = 0; f < NOUT; f++)
		{
			if (out[lane][f] != NULL && fclose(out[lane][f]) != 0 && !bad)
			{
				snprintf(msg, SIRAT_MSG_LEN, "cannot close the output file");
				bad = 1;
			}
		}
	}
	fname = R_Calloc(strlen(prefix) + 48, char);
	for (lane = 0; !bad && lane < opt->lanes; lane++)
	{
		for (f = 0; !bad && f < NOUT; f++)
		{
			if (out[lane][f] != NULL)
			{
				out_name(fname, strlen(prefix) + 48, prefix, lane, f);
				bad = sirat_part_publish(fname, msg);
			}
		}
	}
	for (lane = 0; lane < opt->lanes; lane++)
	{
		for (f = 0; bad && f < NOUT; f++)
		{
			if (out[lane][f] != NULL)
			{
				out_name(fname, strlen(prefix) + 48, prefix, lane, f);
				sirat_part_remove(fname);
			}
		}
		R_Free(out[lane]);
	}
	R_Free(out);
	R_Free(fname);
	return bad;
}
