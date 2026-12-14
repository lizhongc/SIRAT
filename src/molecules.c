/*
 * molecules.c -- the bulk RNA-seq engine with library molecules: UMIs, PCR amplification, PCR
 * duplicates, optical duplicates, adapter dimers and the global read order.
 *
 * Place in the simulator. The plain bulk engine (reads.c) treats every read pair as an independent
 * fragment. This file is used instead (entry point sirat_simreads_mol) whenever the library has to
 * be modelled as a finite set of molecules: when a library complexity or a duplication rate is
 * requested, when reads carry UMIs, when a molecule table is written, or when the reads are written
 * in a globally random order. Fragments themselves (transcript, start, length) still come from the
 * bulk fragment sampler, so the expression model and the fragment length and position models are
 * the same as in the plain engine; this file adds the library preparation and sequencing of a
 * finite, amplified library on top.
 *
 * Model. Let N be the number of read pairs (library size) and C the number of unique molecules
 * (library complexity). With complexity C > 0 ("PCR mode"):
 *
 *   1. Molecules. C molecules j = 1..C are drawn independently. Molecule j is a fragment
 *      (transcript, 0-based start s0, length F) from the fragment sampler, plus
 *        - a strand mark: with probability |s| (s = strandedness in [-1, 1]) the molecule is
 *          marked and every read of it has orientation sign(s) (s > 0: R1 is the sense strand);
 *          an unmarked molecule gives each of its read pairs an independent fair-coin orientation.
 *          Hence for any read pair P(R1 sense) = |s| [s > 0] + (1 - |s|)/2 = (1 + s)/2, and two
 *          read pairs of the same molecule have the same orientation with probability
 *          |s| + (1 - |s|)/2 = (1 + |s|)/2;
 *        - a UMI of u independent uniform bases (Kivioja et al. 2012), u = 0 for no UMI;
 *        - a PCR efficiency eta_j: either a fixed eta, or eta_j ~ Beta(a, b) with
 *          a = m k, b = (1 - m) k, k = m (1 - m) / v - 1, which has mean m and variance v
 *          (the requested mean and squared sd; a and b are computed on the R side).
 *   2. PCR. The template is the UMI followed by the fragment, L = u + F bases. Starting from one
 *      copy, each of c cycles duplicates every existing copy independently with probability eta_j:
 *          X_0 = 1,  X_{t+1} = X_t + Binomial(X_t, eta_j),  so E(X_c | eta_j) = (1 + eta_j)^c.
 *      Each base of a new copy is substituted with probability eps; substitutions are inherited
 *      by all descendants. Copies are not tracked one by one: copies with identical substitutions
 *      form a "sequence type" with a count (pcr.c), and X_j is the sum of the type counts.
 *   3. Sequencing. N read pairs are drawn with replacement from the pooled copies: each read pair
 *      comes from molecule j with probability X_j / sum_k X_k, and within the molecule from
 *      sequence type t with probability count_t / X_j, i.e. every copy in the pool is equally
 *      likely. So the reads per molecule are (r_1, ..., r_C) ~ Multinomial(N; X_j / sum X).
 *      A molecule is observed if r_j >= 1. With x_j = X_j / sum X the expected number of observed
 *      molecules is E(U | X) = sum_j (1 - (1 - x_j)^N) and the duplicate fraction is 1 - U/N.
 *   4. After the reads are drawn and shuffled, each read pair is, with probability "dimer", an
 *      adapter dimer (no insert) instead, and each read pair after the first is, with probability
 *      "optical", an optical duplicate of the preceding cluster (same molecule, sequence type and
 *      orientation, its own quality and error draws). Both replace the read pair drawn for that
 *      position, so the library size stays N.
 *   5. Each read pair is written with qualities and sequencing errors from the quality profile.
 *      The UMI is written as an index read (file I1), inline at the start of R1 or R2 followed by a
 *      fixed spacer (the insert part of that read is shortened by u + spacer length), or appended
 *      to the read name as _<UMI>. The UMI read has its own quality string and errors.
 *
 * Without a complexity (C = 0 on input; UMIs, molecule table or global order only) there is no
 * PCR: the engine uses C = N molecules, one read pair each, and every read pair is a distinct
 * molecule.
 *
 * Engine. The C molecules are processed in chunks of mchunk consecutive molecules, with
 *     mchunk = 16384 C / N  bounded to [256, 16384] (and to at most C),
 * so that a chunk receives about N mchunk / C = 16384 read pairs on average. mchunk depends only on
 * C and N, never on the number of threads. Neither the C molecules nor the N read pairs are ever
 * held in memory at once: each thread holds one chunk.
 *   Pass 1 (PCR mode only) draws every molecule of chunk c and keeps only the chunk copy total
 *     S_c = sum_{j in c} X_j.
 *   Split. N is divided over the chunks by (N_1, ..., N_K) ~ Multinomial(N; S_c / sum S).
 *   Pass 2 replays the molecules of each chunk from the same random stream, so they are identical
 *     to pass 1, and divides N_c over them by Multinomial(N_c; X_j / S_c). A multinomial split of
 *     a multinomial count is again multinomial: read pairs fall on molecule j with probability
 *     (S_c / sum S) (X_j / S_c) = X_j / sum X, exactly as in step 3 above. The chunk's read pairs
 *     are then given sequence types, shuffled, subjected to dimers and optical copies, and
 *     written as gzip members (chunk order), or appended to random temporary bucket files
 *     (global order), which a final pass shuffles and writes.
 * Every multinomial is drawn as successive binomials: for Multinomial(n; p_1, ..., p_K),
 *     r_1 ~ Bin(n, p_1),
 *     r_k | r_1..r_{k-1} ~ Bin(n - r_1 - ... - r_{k-1},  p_k / (1 - p_1 - ... - p_{k-1})),
 * and the last category takes the remainder; this is the chain rule for the multinomial pmf.
 *
 * Random streams and determinism. All draws use xoshiro256** generators; jumping a state advances
 * it by 2^128 steps, giving non-overlapping streams. From the user seed:
 *   - molecule stream of chunk c: base seed, jumped c times. Draws the fragments, strand marks,
 *     UMIs, efficiencies and PCR copies of the chunk, identically in pass 1 and pass 2;
 *   - read stream of chunk c: a second base seed, jumped c times. Draws the reads per molecule,
 *     the sequence types, the chunk shuffle, dimers, optical copies and, for every read pair, the
 *     orientation, quality strings and sequencing errors;
 *   - bucket stream of chunk c (global order only): seeded from the state of the chunk's read
 *     stream when the FASTQ records start; picks the bucket of each read pair. Because it is
 *     separate, the read pairs themselves are the same in the chunk and the global order;
 *   - split stream: a third base seed; splits N over the chunks;
 *   - order stream of bucket b (global order only): a fourth base seed, jumped b times; shuffles
 *     the read pairs of bucket b in the final pass.
 * Since every stream is tied to a chunk or a bucket, never to a thread, and the outputs are written
 * in chunk (bucket) order with gzip member boundaries that do not depend on the thread count, the
 * output files are identical for any number of threads.
 *
 * Memory inside OpenMP regions is managed with malloc/realloc (no R API); a failure sets a status
 * in the thread's workspace that is turned into an error message after the region.
 */

#include <limits.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <zlib.h>
#include <R.h>
#include "SIRAT.h"

#define NOUT 4                  /* output streams: R1, R2, I1, molecule table */
#define OUT_I1 2
#define OUT_TRUTH 3

/* file name suffixes of the output streams */
static const char *const out_suffix[NOUT] = {"_R1.fastq.gz", "_R2.fastq.gz", "_I1.fastq.gz", "_molecules.tsv.gz"};

/* Workspace of one slot (one thread): buffers for one chunk at a time, and running per-transcript
   counts that are summed over the slots at the end. */
typedef struct
{
	sirat_mol *mol;             /* molecules of the current chunk */
	int molcap;
	sirat_pool pool;            /* scratch: sequence types and PCR mutations of one molecule */
	sirat_pool kept;            /* the types picked by the chunk's reads (sirat_lib_pick), with PCR errors */
	const sirat_pool *tp;       /* the pool the chunk's entries refer to: kept with PCR errors, else pool */
	sirat_entry *ent;           /* read pairs of the current chunk */
	int entcap;
	sirat_fqbuf fq;             /* output buffers: text and gzip members (one lane) */
	int rawreads;               /* read pairs in the text buffers */
	char *frag;                 /* fragment sequence with PCR mutations */
	char *read;                 /* one read */
	char *qual;                 /* quality string of one read */
	char umi_obs[33];           /* UMI with PCR mutations */
	char umi_seen[33];          /* UMI as sequenced, with sequencing errors */
	char uqual[33];             /* qualities of the UMI read */
	int *nreads;                /* per source: read pairs */
	int *nmol;                  /* per source: molecules */
	int *nobs;                  /* per source: molecules with at least one read */
	int *nopt;                  /* per source: read pairs that are optical copies */
	double ndimer;              /* adapter dimers */
	unsigned char **bk;         /* global shuffle: read pairs of the chunk for each bucket */
	size_t *bklen;
	size_t *bkcap;
	int nbk;                    /* number of bucket buffers */
	int status;                 /* 0 = ok, 1 = out of memory, 2 = gzip failure */
} sirat_mws;

/* Shared data of a run; read-only inside the passes. */
typedef struct
{
	const sirat_fasta *fa;
	const sirat_frags *fs;      /* fragment source */
	const sirat_read_opts *opt;
	const sirat_mol_opts *mo;
	uint64_t nmolecules;        /* C */
	sirat_chunks ch;            /* library chunks: streams and read split */
	int pcr;                    /* 1: PCR and duplicates are simulated */
	size_t maxrec;              /* bound on the bytes of one FASTQ record */
	size_t maxline;             /* bound on the bytes of one molecule-table line */
	int nbucket;                /* global shuffle: number of buckets, 0 = chunk-local shuffle */
} sirat_mrun;


/*
 * make_molecule -- draw one library molecule and its PCR amplification.
 *
 * Purpose: the single place where a molecule is generated, so that pass 1 (which only needs the
 * copy number X_j) and pass 2 (which needs everything) consume exactly the same draws from the
 * chunk's molecule stream and therefore see the same molecule.
 * Inputs: run (fragment source, transcripts, options), the molecule stream g of the chunk.
 * Output: *m filled with transcript, source, class, start s0, length F, strand mark is3, UMI,
 * efficiency eta_j, copy number X_j and the range t0..t0+nt-1 of its sequence types.
 * Side effects: advances g; appends the molecule's sequence types and mutations to w->pool.
 * Returns 0, or 1 if out of memory.
 *
 * Method, in draw order on g:
 *   1. Fragment (transcript, s0, F, source, class) from the fragment source run->fs.
 *   2. Strand mark, with s the strandedness: if |s| = 1 the molecule is always marked; if s = 0
 *      never; otherwise one uniform U is drawn and the molecule is marked when U < |s|. A marked
 *      molecule has is3 = [s < 0] (R1 antisense when s < 0); an unmarked one has is3 = -1 and
 *      emit_pair draws a fair orientation bit per read pair. This gives P(R1 sense) = (1 + s)/2.
 *      No uniform is drawn when |s| is 0 or 1, so those settings do not shift later draws.
 *   3. UMI of u bases, each uniform on {A, C, G, T}: one 64-bit word supplies 32 bases, two bits
 *      per base (the two low bits, then shift by two).
 *   4. Efficiency: eta_j ~ Beta(a, b) when a > 0 (mean m and sd set on the R side), else the fixed
 *      eta.
 *   5. PCR on the template UMI + fragment (sirat_pcr_types, pcr.c): c cycles of
 *      X <- X + Binomial(X, eta_j) per sequence type, new copies receiving substitutions with
 *      probability eps per base, tracked as sequence types. Without PCR mode the number of
 *      cycles is 0: one type with count 1 and no draws.
 */
static int make_molecule(const sirat_mrun *run, sirat_mws *w, sirat_mol *m, sirat_xo *g)
{
	const sirat_mol_opts *mo = run->mo;
	int u = mo->umi_len;
	double s = run->opt->strandedness;
	uint64_t bits = 0;
	int k;
	run->fs->draw(run->fs->sp, g, &m->tx, &m->flen, &m->s0, &m->src, &m->cls);
	/* an unstranded record (intergenic background, genomic DNA): no strand mark, every read pair
	   gets its own random orientation */
	if (run->opt->unstranded != NULL && run->opt->unstranded[m->tx])
	{
		s = 0;
	}
	/* strand marking: with probability |s| every read of the molecule has orientation sign(s),
	   otherwise each read pair gets its own random orientation in emit_pair; a uniform is drawn
	   only when 0 < |s| < 1 */
	m->is3 = -1;
	if (fabs(s) == 1)
	{
		m->is3 = s < 0;
	}
	else if (s != 0 && sirat_xo_unif(g) < fabs(s))
	{
		m->is3 = s < 0;
	}
	/* UMI: 32 uniform bases per 64-bit draw, two bits per base */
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
	/* efficiency eta_j, then the PCR branching process with sequence types */
	m->eta = mo->eta_a > 0 ? sirat_rbeta(g, mo->eta_a, mo->eta_b) : mo->eta;
	return sirat_pcr_types(&w->pool, run->pcr ? mo->cycles : 0, m->eta, mo->pcr_err, m->umi, u, run->fa->seq[m->tx] + m->s0, m->flen, g, &m->t0, &m->nt, &m->copies);
}

/* Flush the three FASTQ text buffers (R1, R2, I1) as gzip members. Returns 0, 1 (out of memory) or 2 (gzip failure). */
static int flush_fastq(sirat_mws *w)
{
	return sirat_fq_flush_reads(&w->fq);
}

/* write_gz -- write the gzip members of streams f0 <= f < nf of workspace w to the files out[f]
   (NULL: the stream is not written); sirat_fq_write with one lane. Returns 0, or 1 with a message in msg. */
static int write_gz(const sirat_mws *w, int f0, int nf, FILE **out, char *msg)
{
	FILE **lanes[1];
	lanes[0] = out;
	return sirat_fq_write(&w->fq, f0, nf, lanes, msg);
}

/*
 * write_record -- append one FASTQ record to the text buffer of stream f: the read name (shared by
 * R1, R2 and I1), with Illumina names followed by the Illumina comment of read f + 1 and the truth
 * comment tail; then the sequence seq of length len, "+", and the first len characters of qual.
 * The buffer is assumed to have room (see room() and maxrec).
 */
static void write_record(const sirat_mrun *run, sirat_mws *w, int f, const char *name, const char *tail, const char *seq, const char *qual, int len)
{
	char *p = sirat_put_record(w->fq.raw[f] + w->fq.rawlen[f], run->opt, name, f + 1, tail, seq, qual, len);
	w->fq.rawlen[f] = (size_t)(p - w->fq.raw[f]);
}

/*
 * put_mate -- build, sequence and write one mate (0 = R1, 1 = R2) of the current read pair.
 *
 * Inputs: inl = u + spacer length if the UMI is inline in this mate, else 0; the insert part is
 * the ins bases of w->frag (the fragment with this copy's PCR mutations) starting at offset from,
 * reverse-complemented when rc = 1; cls is the quality class of the pair; name and tail are the
 * record name and comment. Side effects: advances g; appends a record to stream "mate".
 *
 * The read of length R (read length) is laid out as
 *     [observed UMI, spacer]  (inline placement only, inl bases)
 *     insert part             (ins = min(F, R - inl) bases)
 *     read-through            (R - inl - ins bases: the mate's adapter read-through, then G,
 *                              the no-signal base of two-colour instruments)
 * so a fragment shorter than the space left for it runs into the adapter. Then the quality string
 * is drawn for this mate and class, and, with a quality profile, substitution errors are drawn
 * given the qualities (in that order on g). An inline UMI therefore gets sequencing errors like
 * any other base of the read.
 */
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

/*
 * emit_pair -- sequence one read pair and append its FASTQ records (R1, R2 and, for the I1 UMI
 * placement, I1) to the text buffers of w.
 *
 * Inputs: molecule m and its sequence type ty (the copy being read), read number rno, global
 * molecule number molid, optical = 1 for an optical copy of the previous read pair (whose
 * orientation was lastis3), dimer = 1 for an adapter dimer, and the chunk's read stream g.
 * Returns the orientation is3 used (0: R1 reads the fragment's 5' end forward; 1: R1 reads the
 * 3' end as reverse complement), so that a following optical copy can repeat it.
 *
 * Method, in draw order on g:
 *   1. Orientation: an optical copy repeats its source; a strand-marked molecule uses its mark;
 *      an unmarked molecule draws a fair bit. A dimer uses 0 and draws nothing.
 *   2. Quality class of the pair (with a quality profile), shared by R1, R2 and the UMI read.
 *   3. Sequence of this copy: the fragment and UMI are copied and the type's PCR mutations applied
 *      (template position p < u is UMI base p, otherwise fragment base p - u). A dimer instead
 *      gets u uniform random bases as its UMI read.
 *   4. UMI read (I1 and header placements): quality string for u bases, then errors given the
 *      qualities (with a profile), giving the UMI as sequenced.
 *   5. Insert geometry. With R the read length and inl1, inl2 the inline UMI + spacer lengths,
 *      mate k holds ins_k = min(F, R - inl_k) insert bases. For is3 = 0, R1 is the first ins1
 *      bases of the fragment (start p1 = s0) read forward and R2 the last ins2 bases
 *      (p2 = s0 + F - ins2) reverse-complemented; for is3 = 1 the roles are swapped
 *      (p1 = s0 + F - ins1, reverse-complemented; p2 = s0, forward). p1 and p2 go into the name.
 *   6. R1, then R2 (put_mate): qualities and errors each; then the I1 record if used.
 * A dimer has F = 0: both reads are read-through only, named after the pseudo-transcript "dimer"
 * with no molecule.
 */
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

	/* orientation: that of the source for an optical copy, fixed for a strand-marked molecule,
	   random for an unmarked one */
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
	/* quality class of the read pair, shared by the UMI read, R1 and R2 */
	cls = opt->qp != NULL ? sirat_qual_class(opt->qp, g) : 0;

	/* fragment and UMI with this type's PCR mutations; a dimer has a random UMI read */
	if (dimer)
	{
		for (k = 0; k < u; k++)
		{
			w->umi_obs[k] = "ACGT"[sirat_xo_below(g, 4)];
		}
		w->umi_obs[u] = 0;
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

	/* UMI as sequenced (index read or header) */
	if (u > 0 && (mo->umi_loc == SIRAT_UMI_I1 || mo->umi_loc == SIRAT_UMI_HEADER))
	{
		memcpy(w->umi_seen, w->umi_obs, u + 1);
		sirat_seq_read(opt->qp, 0, cls, w->umi_seen, w->uqual, u, g);
		w->uqual[u] = 0;
	}

	/* positions of the insert parts of R1 and R2 */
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

	/* R1 reads the fragment end at p1, R2 the other end; the mate on the 3' end is reverse-complemented */
	put_mate(run, w, 0, cls, inl1, is3 ? flen - ins1 : 0, ins1, is3, name, tail, g);
	put_mate(run, w, 1, cls, inl2, is3 ? 0 : flen - ins2, ins2, !is3, name, tail, g);

	/* I1 */
	if (u > 0 && mo->umi_loc == SIRAT_UMI_I1)
	{
		write_record(run, w, OUT_I1, name, tail, w->umi_seen, w->uqual, u);
	}
	return is3;
}

/* Ensure the text buffers can take one more read pair: after every SIRAT_CHUNK read pairs the FASTQ
   buffers are flushed as gzip members, so member boundaries depend only on the position in the
   chunk. Returns 0, 1 (out of memory) or 2 (gzip failure). */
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

/*
 * pass1_chunk -- pass 1 for chunk c: the chunk copy total S_c = sum_{j in c} X_j.
 *
 * Draws every molecule of the chunk on a copy of the chunk's molecule stream (the stored stream
 * itself is left untouched so that pass 2 can replay it), adds its PCR copy number X_j to S_c and
 * counts it in w->nmol[source]. Nothing is kept per molecule: the type pool is reset before
 * each molecule, so memory is that of one molecule. Output *S = S_c. Returns 0, or 1 if out of
 * memory.
 */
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

/*
 * draw_molecules -- pass 2: regenerate the nm molecules of a chunk and give each its read count.
 *
 * Inputs: the chunk's molecule stream g (a fresh copy, so the draws equal those of pass 1), its
 * read stream rg, the chunk's read pairs nc = N_c and copy total S = S_c. Output: w->mol[0..nm)
 * with r_j in .reads and .optical = 0; the sequence types are appended to w->pool. Returns 0, or 1
 * if out of memory.
 *
 * PCR mode: (r_1, ..., r_nm) ~ Multinomial(N_c; X_1 / S_c, ..., X_nm / S_c), drawn as successive
 * binomials on rg (sirat_lib_reads). The molecules use g only and the binomials rg only, so the
 * molecules are generated first. Combined with the split of N over chunks, every read pair falls
 * on molecule j with probability X_j / sum X over the whole library.
 * Without PCR: r_j = 1 for every molecule (molecules are counted here, since pass 1 is skipped).
 */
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

/*
 * pick_types -- the entries of the nc reads of chunk c, molecule by molecule, before the shuffle.
 * Replays the nm molecules on a fresh copy of the chunk's molecule stream (make_molecule, the same
 * draws as in draw_molecules) and picks the sequence types of each molecule's reads right after its
 * types are made (sirat_lib_pick, on rg), so only one molecule's types are held at a time and the
 * picked types are kept in w->kept. The read stream is used exactly as if all types were kept.
 * Without PCR errors every molecule has a single type, draw_molecules keeps them all in w->pool,
 * and the types are picked from there without the replay or a copy (w->tp is then w->pool).
 * Returns 0, or 1 if out of memory.
 */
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

/*
 * apply_dimers_optical -- replace some of the chunk's shuffled read pairs by adapter dimers and
 * optical duplicates (sirat_lib_dimers_optical, on rg), then add the per-molecule counts to the
 * per-source counts w->nreads, w->nopt and w->nobs (a molecule is observed when r_j >= 1; its r_j
 * counts its optical copies). Both steps overwrite the read pair originally drawn for the
 * position, so the number of read pairs stays N_c.
 */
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

/*
 * write_truth_table -- the molecule table lines of the nm molecules of the chunk, whose global
 * numbers start at first; compressed into gzip members in w->fq.gz[OUT_TRUTH]. No draws.
 *
 * One tab-separated line per molecule, unobserved molecules included:
 *   molecule    global 0-based molecule number (as m<number> / m=<number> in the read names)
 *   transcript  transcript name
 *   start       1-based fragment start; length: fragment length F
 *   strand      '+' (marked, R1 sense), '-' (marked, R1 antisense), '.' (unmarked)
 *   umi         true UMI, or NA without UMIs
 *   efficiency  eta_j;  copies: X_j;  types: number of sequence types
 *   reads       read pairs written from the molecule (r_j, optical copies included)
 *   optical     of these, optical copies (column present only when optical copies are simulated)
 *   source      source name and class: the last two columns, present only when the fragment
 *   class       source names its sources (simATAC)
 * The text buffer is flushed whenever a line of up to maxline bytes might not fit. Returns 0,
 * 1 (out of memory) or 2 (gzip failure).
 */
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

/*
 * pass2_chunk -- pass 2 for chunk c: everything that produces output for the chunk.
 *
 * Inputs: run (with the chunk's streams, S_c, N_c = run->ch.Nc[c] and the number off[c] of its first
 * read pair), the slot's workspace w. Output: gzip members of R1, R2, I1 and the molecule table in
 * w->fq.gz[] (chunk order), or for the global order the chunk's read pairs in the bucket buffers
 * w->bk[] (plus the molecule table in w->fq.gz[]). Per-transcript counts in w are updated.
 * Returns 0, 1 (out of memory) or 2 (gzip failure).
 *
 * Algorithm (draws on copies of the stored streams, so the stored states are not modified):
 *   1. draw_molecules: replay the molecules on the molecule stream and draw r_j on the read stream.
 *   2. pick_types: the molecules are replayed and each read pair picks its sequence type
 *      (sirat_lib_pick); then sirat_lib_shuffle (Fisher-Yates).
 *   3. apply_dimers_optical: dimers and optical copies; counts.
 *   4. For each entry in order, emit_pair sequences and formats the read pair:
 *      chunk order: read number off[c] + e, records written to text buffers that are compressed
 *        every SIRAT_CHUNK read pairs;
 *      global order: read number placeholder 0; the pair (with its R1, R2 and I1 records) is
 *        appended to bucket B ~ Uniform{0, ..., nbucket - 1} drawn on the bucket stream, except
 *        that an optical copy goes to the bucket of its source, right after it, so the two stay
 *        adjacent. The bucket stream is seeded from the read stream's state at this point, so
 *        the read stream sees the same draws in both orders and the reads are identical.
 *   5. The molecule table lines of the chunk, if requested.
 * Within a chunk the order is uniformly random, but read pairs of one chunk are contiguous in
 * chunk order and come from the same mchunk molecules, so duplicates of a molecule appear within
 * about N_c read pairs of each other; the global order removes this locality.
 */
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

	/* FASTQ records; for the global shuffle each read pair goes to a random bucket instead, with
	   read number 0 that is replaced in the final pass. Buckets are drawn from a separate stream
	   so that the reads themselves are the same as with the chunk-local order. */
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
			/* an optical copy goes to the bucket of its source, right after it */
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

/* Free the buffers of a workspace. */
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

/* Context of the driver loops of sirat_simreads_mol (engine.c): the run, the workspaces, the output
   files (NULL: not written), the bucket files (pass 2) and the bucket being written with the read
   number of its first pair (final pass). Unused members are NULL or 0. */
typedef struct
{
	const sirat_mrun *run;
	sirat_mws *ws;
	FILE **out;
	FILE **bkf;
	const sirat_bucket *bk;
	uint64_t rno;
} sirat_mctx;

/* pass1_work -- pass 1 of chunk c in the workspace of thread t: the copy total S_c; sets the
   workspace status to 1 if out of memory. */
static void pass1_work(void *ctx, int t, long long c)
{
	sirat_mctx *x = ctx;
	if (pass1_chunk(x->run, &x->ws[t], c, &x->run->ch.S[c]))
	{
		x->ws[t].status = 1;
	}
}

/* pass2_work -- pass 2 of chunk c in workspace j; its status is that of pass2_chunk. */
static void pass2_work(void *ctx, int j, long long c)
{
	sirat_mctx *x = ctx;
	x->ws[j].status = pass2_chunk(x->run, &x->ws[j], c);
}

/* pass2_drain -- write the gzip members of workspace j to the output files and, for the global
   order, its bucket buffers to the bucket files. Returns 0, or 1 with a message in msg. */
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

/* block_work -- compress block b of the shuffled bucket, read pairs [b 16384, min((b + 1) 16384, n)),
   in workspace j. */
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

/* block_drain -- write the R1, R2 and I1 members of workspace j. Returns 0, or 1 with a message in msg. */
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

/*
 * setup_run -- the fixed parameters of a run, all functions of the inputs only (never of the
 * thread count). Fills run; returns 0, or 1 with a message in msg if a transcript name is too long.
 *
 *   PCR mode   when complexity C > 0; then nmolecules = C, otherwise nmolecules = N (one read pair
 *              per molecule).
 *   chunk size PCR mode: mchunk = round(16384 C / N), bounded to [256, 16384], so that the expected
 *              read pairs per chunk, N mchunk / C, is about 16384 (SIRAT_CHUNK) and a chunk's
 *              buffers stay of bounded size; the lower bound 256 keeps chunks from becoming tiny
 *              when molecules are read many times each (C << N), at the cost of more read pairs per
 *              chunk. Without PCR: mchunk = 16384. In both cases at most nmolecules.
 *              nchunk = ceil(nmolecules / mchunk).
 *   bounds     maxrec bounds the bytes of one FASTQ record and maxline those of one molecule table
 *              line, from the longest transcript name (plus the longest source name and the class
 *              when the fragment source names its sources), the read and UMI lengths and the
 *              Illumina name; they size the text buffers.
 *   buckets    global order: one bucket per SIRAT_BUCKET read pairs, ceil(N / SIRAT_BUCKET), between
 *              1 and 512; 0 for the chunk order.
 */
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
	/* the source name and class fields count as part of the name */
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


/*
 * alloc_ws -- allocate the buffers of the nslot workspaces ws (zeroed on entry): a gzip deflate
 * state (gzip wrapper, given compression level), the text buffers (SIRAT_CHUNK records or lines
 * each), fragment, read and quality buffers, zeroed per-source counts and, for the global
 * order, one empty buffer per bucket. The molecule and entry arrays grow on demand in pass 2.
 * Returns 0, or 1 with a message in msg if gzip cannot be initialised.
 */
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
		/* streams 0-2 hold the SIRAT_CHUNK records of at most maxrec bytes between flushes by room();
		   the molecule table is flushed whenever a line of maxline bytes would not fit */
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

/*
 * run_pass1 -- pass 1 (PCR mode only): the copy total S_c of every chunk, chunks distributed
 * dynamically over nslot threads (thread t uses workspace t). The result does not depend on the
 * scheduling: S_c depends only on chunk c's molecule stream, and the per-transcript molecule
 * counts are integer sums. Returns 0, or 1 with a message in msg.
 */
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

/*
 * split_reads -- divide the N read pairs over the chunks: run->ch.Nc[c] = N_c, and run->ch.off[c] =
 * N_1 + ... + N_{c-1}, the number of the chunk's first read pair in the chunk order.
 *
 * PCR mode: (N_1, ..., N_K) ~ Multinomial(N; S_1 / S, ..., S_K / S), S = sum_c S_c, i.e. the
 * number of reads landing on each chunk's copies when N copies are drawn from the whole pool.
 * Drawn on the split stream as successive binomials (sirat_lib_split).
 * Without PCR: S_c is set to the number of molecules in the chunk and N_c = S_c (one read pair
 * per molecule; the sum is N). No draws.
 */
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

/*
 * open_outputs -- create the output files in use, <prefix>_R1.fastq.gz, _R2.fastq.gz,
 * _I1.fastq.gz and _molecules.tsv.gz, into out (zeroed on entry), and write the header line of the
 * molecule table (with the optical column when optical copies are simulated) through workspace w.
 * Returns 0, or 1 with a message in msg.
 */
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
		out[f] = fopen(fname, "wb");
		if (out[f] == NULL)
		{
			snprintf(msg, SIRAT_MSG_LEN, "cannot create the output file '%s'", fname);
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

/*
 * run_pass2 -- pass 2 over all chunks, in batches of nslot consecutive chunks: chunk batch0 + j
 * is processed by thread j with workspace j (pass2_chunk), then the main thread writes the batch's
 * gzip members to the output files in chunk order and, for the global order, appends each
 * workspace's bucket buffers to the bucket files bkf, also in chunk order. Writing in chunk order
 * makes the output files and the bucket files independent of the number of threads. Memory is
 * one chunk per workspace. Returns 0, or 1 with a message in msg.
 */
static int run_pass2(const sirat_mrun *run, sirat_mws *ws, int nslot, FILE **out, FILE **bkf, char *msg)
{
	sirat_mctx ctx = {run, ws, out, bkf, NULL, 0};
	return sirat_run_batches(run->ch.nchunk, nslot, pass2_work, pass2_drain, &ctx, msg);
}

/*
 * sirat_simreads_mol -- entry point of the molecule engine: simulate library molecules, PCR and
 * sequencing of N = opt->n_frag read pairs, and write the FASTQ files (and the molecule table).
 *
 * Inputs: sequences fa, fragment source fs, output prefix, read options opt (read length,
 * strandedness, quality profile, names, optical and dimer rates, threads, compression), molecule
 * options mo (complexity, PCR cycles and efficiency, PCR error rate, UMI length and placement,
 * spacer, read order, molecule table, temporary directory), seed.
 * Outputs (all zeroed by the caller, length fs->nsrc for the arrays): per source, nreads = read
 * pairs written (dimers excluded, optical copies included), nmol = molecules in the library,
 * nobs = molecules with at least one read pair, nopt = read pairs that are optical copies;
 * ndimer = number of adapter dimers. So per source the number of duplicate read pairs is
 * nreads - nobs. Returns 0, or 1 with a message in msg; after a failure or a user interrupt the
 * output files are removed again.
 *
 * Steps:
 *   1. setup_run, sirat_chunks_alloc: chunking and the per-chunk random streams; nslot = number of
 *      threads, at most the number of chunks, one workspace per slot; bucket files for the
 *      global order.
 *   2. run_pass1: chunk copy totals S_c (PCR mode).
 *   3. split_reads: N_c per chunk.
 *   4. open_outputs; R1 and R2 are always written, I1 only for the I1 UMI placement.
 *   5. run_pass2: molecules, reads and output per chunk.
 *   6. Global order: sirat_bucket_final shuffles and writes the buckets; bucket files are removed.
 *   7. Sum the per-workspace counts, free all memory, close the files (removing them after a
 *      failure).
 */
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

	/* output files; R1 and R2 are always written */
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

	/* global shuffle: final pass over the buckets */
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

	/* counts, then release everything */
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

	/* after a failure or an interrupt, remove the files this run created */
	if (bad)
	{
		char *fname = R_Calloc(strlen(prefix) + 32, char);
		for (f = 0; f < NOUT; f++)
		{
			if (out[f] != NULL)
			{
				snprintf(fname, strlen(prefix) + 32, "%s%s", prefix, out_suffix[f]);
				remove(fname);
			}
		}
		R_Free(fname);
	}
	return bad;
}
