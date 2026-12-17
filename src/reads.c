#include <stdio.h>
#include <string.h>
#include <math.h>
#include <zlib.h>
#include <R.h>
#include "SIRAT.h"

typedef struct
{
	sirat_fqbuf fq;
	char *read;
	char *qual;
	char *name;
	char *tail;
	int *count;
	int *optcount;
	double ndimer;
	int status;
} sirat_slot;

typedef struct
{
	const sirat_fasta *fa;
	const sirat_frags *fs;
	const sirat_read_opts *opt;
	const sirat_xo *states;
} sirat_run;

static void put_read(const sirat_run *run, sirat_slot *sl, sirat_xo *g, int tx, int pos, int ins, int revcomp, int file, int cls)
{
	const sirat_read_opts *opt = run->opt;
	int rl = opt->read_length;
	char *p;
	if (ins > 0)
	{
		memcpy(sl->read, run->fa->seq[tx] + pos, ins);
		if (revcomp)
		{
			sirat_revcomp(sl->read, ins);
		}
	}
	sirat_fill_readthrough(sl->read + ins, rl - ins, opt->rt[file], opt->rtlen[file]);
	sirat_seq_read(opt->qp, file, cls, sl->read, sl->qual, rl, g);
	p = sirat_put_record(sl->fq.raw[file] + sl->fq.rawlen[file], opt, sl->name, file + 1, sl->tail, sl->read, sl->qual, rl);
	sl->fq.rawlen[file] = (size_t)(p - sl->fq.raw[file]);
}

static void put_pair(const sirat_run *run, sirat_slot *sl, sirat_xo *g, int tx, int flen, int s0, int is3, unsigned long long t, int copy, int cls, int src, int fcls)
{
	int rl = run->opt->read_length;
	int ins = flen < rl ? flen : rl;
	int small = s0;
	int large = s0 + flen - ins;
	int p1 = is3 ? large : small;
	int p2 = is3 ? small : large;
	sirat_truth tr;
	tr.tname = tx >= 0 ? run->fa->name[tx] : "dimer";
	tr.p1 = p1;
	tr.p2 = p2;
	tr.flen = flen;
	tr.sname = tx >= 0 && run->fs->srcname != NULL ? run->fs->srcname[src] : NULL;
	tr.fcls = fcls;
	tr.hasmol = 0;
	tr.molid = 0;
	tr.optical = copy;
	sirat_put_name(sl->name, sl->tail, run->opt, t, 0, &tr, NULL);
	put_read(run, sl, g, tx, p1, ins, is3, 0, cls);
	put_read(run, sl, g, tx, p2, ins, !is3, 1, cls);
}

static void run_chunk(const sirat_run *run, sirat_slot *sl, long long c)
{
	const sirat_read_opts *opt = run->opt;
	sirat_xo g = run->states[c];
	long long first = c * SIRAT_CHUNK;
	long long last = first + SIRAT_CHUNK;
	long long t;
	int f;
	int tx = 0;
	int flen = 0;
	int s0 = 0;
	int is3 = 0;
	int cls;
	int src = 0;
	int fcls = 0;
	int dimer = 0;

	if (last > opt->n_frag)
	{
		last = opt->n_frag;
	}
	sirat_fq_reset(&sl->fq);
	sl->status = 0;
	for (t = first; t < last; t++)
	{
		int copy;
		cls = opt->qp != NULL ? sirat_qual_class(opt->qp, &g) : 0;
		copy = opt->optical > 0 && t > first && sirat_xo_unif(&g) < opt->optical;
		if (!copy)
		{
			dimer = opt->dimer > 0 && sirat_xo_unif(&g) < opt->dimer;
		}
		if (copy || dimer)
		{
			if (dimer)
			{
				tx = -1;
				flen = 0;
				s0 = 0;
				is3 = 0;
				sl->ndimer += 1;
			}
			else
			{
				sl->count[src]++;
				sl->optcount[src]++;
			}
			put_pair(run, sl, &g, tx, flen, s0, is3, (unsigned long long)t, copy, cls, src, fcls);
			continue;
		}
		run->fs->draw(run->fs->sp, &g, &tx, &flen, &s0, &src, &fcls);
		sl->count[src]++;
		if (opt->unstranded != NULL && opt->unstranded[tx])
		{
			is3 = sirat_xo_bit(&g);
		}
		else if (opt->strandedness == 1)
		{
			is3 = 0;
		}
		else if (opt->strandedness == -1)
		{
			is3 = 1;
		}
		else if (opt->strandedness == 0)
		{
			is3 = sirat_xo_bit(&g);
		}
		else
		{
			is3 = sirat_xo_unif(&g) < (1 - opt->strandedness) / 2;
		}
		put_pair(run, sl, &g, tx, flen, s0, is3, (unsigned long long)t, 0, cls, src, fcls);
	}
	for (f = 0; f < 2; f++)
	{
		if (sirat_fq_flush(&sl->fq, f))
		{
			sl->status = 1;
		}
	}
}

static int slot_alloc(sirat_slot *sl, int level, size_t rawcap, int read_length, int ntx)
{
	size_t cap[2];
	int bad;
	cap[0] = rawcap;
	cap[1] = rawcap;
	bad = sirat_fq_init(&sl->fq, level, cap, 2);
	sl->read = R_Calloc(read_length + 1, char);
	sl->qual = R_Calloc(read_length + 1, char);
	sl->name = R_Calloc(rawcap / SIRAT_CHUNK, char);
	sl->tail = R_Calloc(rawcap / SIRAT_CHUNK, char);
	sl->count = R_Calloc(ntx, int);
	sl->optcount = R_Calloc(ntx, int);
	return bad;
}

static void slot_free(sirat_slot *sl)
{
	sirat_fq_free(&sl->fq);
	R_Free(sl->read);
	R_Free(sl->qual);
	R_Free(sl->name);
	R_Free(sl->tail);
	R_Free(sl->count);
	R_Free(sl->optcount);
}

typedef struct
{
	const sirat_run *run;
	sirat_slot *slots;
	FILE **out;
} sirat_reads_ctx;

static void reads_work(void *ctx, int j, long long c)
{
	sirat_reads_ctx *x = ctx;
	run_chunk(x->run, &x->slots[j], c);
}

static int reads_drain(void *ctx, int j, char *msg)
{
	sirat_reads_ctx *x = ctx;
	sirat_slot *sl = &x->slots[j];
	FILE **lanes[1];
	if (sl->status)
	{
		snprintf(msg, SIRAT_MSG_LEN, "gzip compression failed");
		return 1;
	}
	lanes[0] = x->out;
	return sirat_fq_write(&sl->fq, 0, 2, lanes, msg);
}

int sirat_simreads(const sirat_fasta *fa, const sirat_frags *fs, const char *prefix, const sirat_read_opts *opt, uint64_t seed, int *counts, int *nopt, double *ndimer, char *msg)
{
	sirat_run run;
	sirat_xo *states;
	sirat_slot *slots;
	FILE *out[2] = {NULL, NULL};
	char *fname;
	long long nchunk = (opt->n_frag + SIRAT_CHUNK - 1) / SIRAT_CHUNK;
	int nslot = opt->nthreads;
	int maxname = 0;
	int maxsrc = 0;
	size_t maxrec;
	size_t rawcap;
	int bad = 0;
	int k;
	int j;
	int f;

	run.fa = fa;
	run.fs = fs;
	run.opt = opt;
	states = R_Calloc(nchunk, sirat_xo);
	sirat_make_streams(states, nchunk, seed);
	run.states = states;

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
	maxrec = 64 + (size_t)maxname + 2 * (size_t)opt->read_length + (opt->illumina ? 320 : 0) + (fs->srcname != NULL ? (size_t)maxsrc + 20 : 0);
	rawcap = (size_t)SIRAT_CHUNK * maxrec;
	if (nslot > nchunk)
	{
		nslot = (int)nchunk;
	}
	slots = R_Calloc(nslot, sirat_slot);
	for (j = 0; j < nslot; j++)
	{
		if (slot_alloc(&slots[j], opt->level, rawcap, opt->read_length, fs->nsrc))
		{
			bad = 1;
		}
	}
	if (bad)
	{
		snprintf(msg, SIRAT_MSG_LEN, "cannot initialise gzip compression");
	}

	fname = R_Calloc(strlen(prefix) + 20, char);
	for (f = 0; !bad && f < 2; f++)
	{
		snprintf(fname, strlen(prefix) + 20, "%s_R%d.fastq.gz", prefix, f + 1);
		out[f] = sirat_part_open(fname, msg);
		if (out[f] == NULL)
		{
			bad = 1;
		}
	}

	if (!bad)
	{
		sirat_reads_ctx ctx = {&run, slots, out};
		bad = sirat_run_batches(nchunk, nslot, reads_work, reads_drain, &ctx, msg);
	}

	for (j = 0; j < nslot; j++)
	{
		sirat_slot *sl = &slots[j];
		for (k = 0; k < fs->nsrc; k++)
		{
			counts[k] += sl->count[k];
			nopt[k] += sl->optcount[k];
		}
		*ndimer += sl->ndimer;
		slot_free(sl);
	}
	R_Free(slots);
	R_Free(states);
	for (f = 0; f < 2; f++)
	{
		if (out[f] != NULL && fclose(out[f]) != 0 && !bad)
		{
			snprintf(msg, SIRAT_MSG_LEN, "cannot close the output file");
			bad = 1;
		}
	}

	for (f = 0; !bad && f < 2; f++)
	{
		snprintf(fname, strlen(prefix) + 20, "%s_R%d.fastq.gz", prefix, f + 1);
		bad = sirat_part_publish(fname, msg);
	}
	for (f = 0; bad && f < 2; f++)
	{
		if (out[f] != NULL)
		{
			snprintf(fname, strlen(prefix) + 20, "%s_R%d.fastq.gz", prefix, f + 1);
			sirat_part_remove(fname);
		}
	}
	R_Free(fname);
	return bad;
}
