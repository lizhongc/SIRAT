/*
 * reads.c -- paired-end read generation for bulk RNA-seq without library molecules, and the read
 * helpers shared by the other engines.
 *
 * Place in the simulator
 * ----------------------
 * The R function simBulk() passes the transcript sequences, the per-transcript expression levels
 * and the run options to C. The FASTA reader (fasta.c) loads the transcripts, the sampler
 * (fragment.c) turns expression levels, a fragment-length distribution and optional coverage biases
 * into tables from which one fragment (transcript, length F, start) is drawn at a time, and this
 * file turns N such fragments into N read pairs written to <prefix>_R1.fastq.gz and
 * <prefix>_R2.fastq.gz. In this engine every read pair is its own independent fragment: there is no
 * finite pool of library molecules and no PCR duplication (that engine lives in molecules.c, the
 * droplet single-cell engine in cells.c). Both of those reuse the helpers defined here: Illumina
 * read names and gzip members. The quality strings, sequencing errors, read-through and reverse
 * complement are in sequencer.c, the thread count and chunk driver in engine.c.
 *
 * Model of one read pair
 * ----------------------
 * A fragment of length F starting at 0-based position s on transcript i covers transcript bases
 * s .. s + F - 1. With read length r, each read holds ins = min(F, r) bases of insert:
 *   - the read from the 5' (left) end of the fragment copies transcript bases s .. s + ins - 1
 *     as they are (sense);
 *   - the read from the 3' (right) end copies bases s + F - ins .. s + F - 1 and is reverse
 *     complemented (antisense), as a sequencer reads the opposite strand.
 * R1 is the sense read with probability (1 + S) / 2, where S in [-1, 1] is the strandedness
 * (S = 0 unstranded, S = 1 R1 always sense, S = -1 R1 always antisense, as in dUTP libraries); R2
 * is always the read from the other end. When F < r the read runs off the insert into the
 * read-through (adapter, sample index and following adapter bases) and then into G, which is what
 * two-colour instruments call when there is no signal. An adapter dimer has no insert at all
 * (ins = 0) and both reads are pure read-through.
 * Each read then receives a quality string drawn from a Markov-chain quality profile and
 * substitution errors whose probability depends on the cycle and the quality state (see
 * sirat_qual_draw and sirat_qual_errors in sequencer.c); without a profile all qualities are 'H' and the reads
 * are error free.
 *
 * Reproducible parallel engine
 * ----------------------------
 * The N read pairs are cut into chunks of SIRAT_CHUNK = 16384 consecutive output positions. Chunk
 * c draws every random number it needs from its own xoshiro256** stream: the generator seeded from
 * the 64-bit run seed and then advanced by c jumps of 2^128 steps, so the streams never overlap.
 * The FASTQ text of a chunk is therefore a function of c and the seed only. Each chunk's text is
 * compressed into one complete gzip member per output file; deflate at a fixed level is
 * deterministic, and the members are written in chunk order. A file made of concatenated gzip
 * members is itself a valid gzip file whose decompressed content is the concatenation of the
 * members. Together this makes the output files byte-identical whatever the number of threads: the
 * threads only decide which chunks are computed at the same time (batches of nthreads chunks run in
 * parallel under OpenMP), never what a chunk contains or where it is written.
 */

#include <stdio.h>
#include <string.h>
#include <math.h>
#include <zlib.h>
#include <R.h>
#include "SIRAT.h"

/* Workspace of one batch slot. A batch runs up to nthreads chunks at once, chunk j of the batch in
   slot j, so a slot is used by one thread at a time and needs no locking. The per-transcript
   counts accumulate over all chunks the slot ever runs and are summed over slots at the end
   (addition is order free, so the totals do not depend on the threads either). */
typedef struct
{
	sirat_fqbuf fq;         /* FASTQ text of R1 and R2 for the current chunk and its gzip members */
	char *read;             /* one read, read_length + 1 bytes */
	char *qual;             /* its quality string, read_length + 1 bytes */
	char *name;             /* name and truth tail of the current read pair (maxrec bytes each) */
	char *tail;
	int *count;             /* fragments per source drawn in this slot */
	int *optcount;          /* optical copies per source in this slot */
	double ndimer;          /* adapter dimers in this slot */
	int status;             /* 0 = ok, otherwise an error code */
} sirat_slot;

/* Shared read-only data of a run, read concurrently by all threads. */
typedef struct
{
	const sirat_fasta *fa;
	const sirat_frags *fs;      /* fragment source */
	const sirat_read_opts *opt;
	const sirat_xo *states;     /* starting state of each chunk */
} sirat_run;

/*
 * put_read -- build, sequence and append one read of the current pair to the text buffer of file
 * (0 for R1, 1 for R2) in slot sl, as a FASTQ record with the pair's name and tail (sl->name,
 * sl->tail, from sirat_put_name).
 * Input: tx, 0-based transcript (-1 for an adapter dimer); pos, the 0-based lowest transcript
 * position of this read's insert; ins = min(F, r), the insert bases in the read (0 for a dimer);
 * revcomp, 1 if this read is antisense; cls, the joint quality class of the read pair.
 * Algorithm:
 *   1. bases 0..ins-1: transcript bases pos..pos+ins-1, reverse complemented if revcomp, so an
 *      antisense read starts at the 3' end of the fragment;
 *   2. bases ins..r-1: this mate's read-through, then G (sirat_fill_readthrough);
 *   3. qualities, then substitution errors given them (sirat_seq_read); read-through bases receive
 *      errors like insert bases;
 *   4. the record (sirat_put_record).
 * Side effects: advances sl->fq.rawlen[file]; with a quality profile draws r uniforms for the
 * qualities and then the error draws from g, in that order.
 */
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

/*
 * put_pair -- append the R1 and R2 records (in that order) of the read pair at output position t.
 * Input: tx, 0-based transcript (-1 for an adapter dimer, with flen 0); flen = F and s0 = s, the
 * fragment length and 0-based start; is3, 1 if R1 is antisense (reads from the 3' end of the
 * fragment); copy, 1 for an optical copy; cls, the joint quality class of the pair; src, fcls, the
 * source and class of the fragment.
 * Geometry: with ins = min(F, r), the 5' read holds transcript bases s .. s + ins - 1 and the 3'
 * read holds s + F - ins .. s + F - 1 (reverse complemented). Hence
 *   is3 = 0: R1 = 5' read (p1 = s, sense),           R2 = 3' read (p2 = s + F - ins, antisense);
 *   is3 = 1: R1 = 3' read (p1 = s + F - ins, antisense), R2 = 5' read (p2 = s, sense).
 * When F <= r, ins = F and both reads cover the whole fragment from s. The two reads overlap
 * whenever F < 2r.
 * Side effect: draws the R1 then the R2 qualities and errors from g.
 */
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

/*
 * run_chunk -- simulate chunk c into slot sl: its read pairs, their FASTQ text and one gzip member
 * per file.
 * Input: run, the shared data; c, the 0-based chunk. The chunk covers output positions
 * t = c * SIRAT_CHUNK .. min(N, (c + 1) * SIRAT_CHUNK) - 1 and uses only a private copy of the
 * random stream run->states[c], so its content does not depend on which thread runs it or when.
 * Model of the read pair at position t (probabilities from opt):
 *   - with probability opt->optical (never for the first pair of a chunk, whose predecessor lies in
 *     another stream) it is an optical copy: the cluster of the previous read pair duplicated into
 *     the neighbouring well. It repeats the previous template exactly (transcript, F, start,
 *     orientation; a copy of a dimer is a dimer) but is sequenced independently: new quality class,
 *     qualities and errors;
 *   - otherwise, with probability opt->dimer it is an adapter dimer: no insert, both reads are
 *     read-through (transcript -1, F = 0);
 *   - otherwise it is a new fragment (transcript, F, start, source, class) from the fragment source
 *     run->fs, and R1 is the antisense read (is3 = 1) with probability (1 - S) / 2, i.e. sense with
 *     probability (1 + S) / 2 for strandedness S.
 * Draw order per pair, all from the chunk's stream (fixed, so results are reproducible):
 *   1. quality class: one uniform, only with a quality profile;
 *   2. optical copy: one uniform, only if opt->optical > 0 and t is not the chunk's first pair;
 *   3. adapter dimer: one uniform, only if opt->dimer > 0 and the pair is not a copy;
 *   4. fragment (run->fs->draw), only for a new fragment;
 *   5. orientation, only for a new fragment: none for S = 1 or S = -1, one fair bit for S = 0,
 *      otherwise one uniform u with is3 = (u < (1 - S) / 2);
 *   6. R1 qualities and errors, then R2 qualities and errors (put_pair).
 * After the loop the R1 and R2 text are compressed into one gzip member each (sl->fq).
 * Side effects: fills the text and gzip buffers of sl->fq; adds to sl->count[src] (every read pair of a
 * source, copies included), sl->optcount[src] (copies of its fragments) and sl->ndimer
 * (dimers, copies of dimers included); sets sl->status to 1 if compression fails, 0 otherwise.
 */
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
			/* an optical copy repeats the previous cluster template in the neighbouring well; an
			   adapter dimer has no insert, so both reads are read-through */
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

/*
 * slot_alloc -- allocate the workspace of one slot (zeroed by the caller): the output buffers
 * (sirat_fq_init: a deflate stream at compression level level and text buffers of rawcap bytes for
 * R1 and R2; the gzip buffers grow when the chunk is compressed), one read and its qualities of
 * read_length bases plus terminator, name buffers, and zeroed counts of ntx sources.
 * Returns 0, or 1 if the deflate stream cannot be initialised (the buffers are still allocated,
 * so slot_free applies either way).
 */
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

/* slot_free -- release the workspace of slot_alloc. */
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

/* Context of the ordered batch loop of sirat_simreads: the run, the slots and the two output files. */
typedef struct
{
	const sirat_run *run;
	sirat_slot *slots;
	FILE **out;
} sirat_reads_ctx;

/* reads_work -- simulate chunk c in slot j (work function of sirat_run_batches). */
static void reads_work(void *ctx, int j, long long c)
{
	sirat_reads_ctx *x = ctx;
	run_chunk(x->run, &x->slots[j], c);
}

/*
 * reads_drain -- the drain of sirat_run_batches: append the R1 and R2 gzip members of slot j to the
 * two files. Returns 0, or 1 with a message in msg if the chunk failed or a write failed.
 */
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

/*
 * sirat_simreads -- the bulk engine without library molecules: simulate N = opt->n_frag read pairs
 * and write the paired FASTQ files.
 * Input: fa, the sequences (transcripts or chromosomes); fs, the fragment source (simBulk: the
 * sampler built from the expression levels); prefix, the output path prefix; opt, the read options
 * (read length, strandedness, quality profile, names, optical and dimer rates, read-through,
 * threads, gzip level); seed, the 64-bit seed of the run.
 * Output: returns 0 on success, otherwise 1 with a message in msg; counts[i] receives the number
 * of read pairs from source i and nopt[i] how many of them are optical copies (both arrays must
 * have fs->nsrc zeroed entries); *ndimer, the number of adapter dimers (must be zeroed).
 * Side effect: writes <prefix>_R1.fastq.gz and <prefix>_R2.fastq.gz, and removes them again after
 * a failure or a user interrupt; the counts are filled even after a failure, for the chunks that ran.
 * Algorithm:
 *   1. Streams: seed xoshiro256** once and record its state before each of the
 *      nchunk = ceil(N / SIRAT_CHUNK) jumps, so states[c] is the base state jumped c times.
 *   2. Workspaces: nslot = min(nthreads, nchunk) slots, all allocated before any parallel region
 *      (R's allocator is not thread safe). The text buffer of a slot must hold a whole chunk, so its
 *      size is SIRAT_CHUNK times a bound on one FASTQ record (see the bound below).
 *   3. Open both output files.
 *   4. For batches b0 = 0, nslot, 2 nslot, ...: run chunks b0 .. b0 + nb - 1 in parallel, chunk
 *      b0 + j in slot j (OpenMP, static schedule of one chunk per thread); then, serially, append
 *      each slot's R1 and R2 members to the files in chunk order. Memory therefore stays at nslot
 *      chunks whatever N is, and the files are the same for every thread count.
 *   5. Sum the per-slot counts, free everything and close the files (removing them after a failure).
 */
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

	/* chunk states */
	run.fa = fa;
	run.fs = fs;
	run.opt = opt;
	states = R_Calloc(nchunk, sirat_xo);
	sirat_make_streams(states, nchunk, seed);
	run.states = states;

	/* slot workspaces, all allocated before the parallel region */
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
	/* bound on one FASTQ record: a simple name "@R<rno>:<tx>:<p1>:<p2>:<f>" is at most 56 + maxname
	   bytes (rno and the positions are int, so at most 10 digits each), the two sequence lines and
	   "+" add 2 * read_length + 4; an Illumina name, comment and truth add the instrument, flowcell
	   and index (each capped at 50 characters in R), the run number (an int), lane, tile, x, y and
	   the truth fields, under 320 bytes in all; the source and class fields add at most
	   maxsrc + 20 bytes */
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

	/* output files */
	fname = R_Calloc(strlen(prefix) + 20, char);
	for (f = 0; !bad && f < 2; f++)
	{
		snprintf(fname, strlen(prefix) + 20, "%s_R%d.fastq.gz", prefix, f + 1);
		out[f] = fopen(fname, "wb");
		if (out[f] == NULL)
		{
			snprintf(msg, SIRAT_MSG_LEN, "cannot create the output file '%s'", fname);
			bad = 1;
		}
	}

	/* batches of nslot chunks: simulate in parallel, then write in chunk order */
	if (!bad)
	{
		sirat_reads_ctx ctx = {&run, slots, out};
		bad = sirat_run_batches(nchunk, nslot, reads_work, reads_drain, &ctx, msg);
	}

	/* counts, then release everything */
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

	/* after a failure or an interrupt, remove the files this run created */
	for (f = 0; bad && f < 2; f++)
	{
		if (out[f] != NULL)
		{
			snprintf(fname, strlen(prefix) + 20, "%s_R%d.fastq.gz", prefix, f + 1);
			remove(fname);
		}
	}
	R_Free(fname);
	return bad;
}
