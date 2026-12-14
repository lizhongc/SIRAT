/*
 * cells.c -- simulation of droplet-based 3' single-cell RNA-seq libraries (10x Chromium 3' v3 and
 * v2, Drop-seq). The entry point sirat_simcells() turns a list of captured mRNA molecules, each a
 * (cell, transcript) pair expanded from a cells x transcripts count matrix on the R side, into
 * per-lane gzipped FASTQ files: R1 (cell barcode + UMI + poly-T), R2 (a cDNA read anchored near
 * the transcript's 3' end), and optionally I1 (the sample index), plus an optional per-molecule
 * truth table. It reuses the PCR model of pcr.c, the bucket files of bucket.c for a global read
 * order, and the same two-pass chunked engine as the bulk molecule simulator in molecules.c.
 *
 * Library model, for molecule j = (cell, transcript) with transcript length L:
 *
 *   1. Capture and UMI. The molecule is captured by its poly(A) tail on a bead primer that carries
 *      the cell barcode and a UMI of u bases; the UMI is u independent uniform bases from ACGT.
 *
 *   2. PCR. The molecule goes through c PCR cycles with an efficiency eta_j that is either fixed
 *      (eta) or drawn per molecule from Beta(a, b). In each cycle every existing copy is duplicated
 *      independently with probability eta_j, so the copy number X_j is a Galton-Watson branching
 *      process with E[X_j | eta_j] = (1 + eta_j)^c. Every new copy also receives PCR substitutions:
 *      each base of its template is substituted with probability eps (pcr_err), and substitutions
 *      are inherited by all descendants. Copies with identical substitutions form a "sequence type";
 *      pcr.c tracks the types and their counts rather than individual copies.
 *
 *      The substitution template is not the whole molecule but only what a read can show: the UMI
 *      followed by the readable region of the cDNA, namely
 *        tail = the last min(L, smax) bases (where 3'-anchored R2 reads can start; smax is the
 *               length of the start distribution, 1000 for the presets), and
 *        head = when TSO reads start at the 5' end (tso_rate > 0, tso_5prime > 0), the first
 *               min(r2, L - tail) bases (what such a read shows).
 *      A substitution outside this region would change no output base, so restricting the template
 *      is exact for the output, and it bounds the work per molecule by u + smax + r2 bases instead
 *      of L. Template positions are mapped back to the transcript tail first, then head.
 *
 *   3. Sequencing. N read pairs are drawn from the pool of all copies of all molecules: each read
 *      picks one copy uniformly at random, i.e. molecule j with probability X_j / sum_k X_k and,
 *      within it, sequence type t with probability count_t / X_j. Molecules with zero reads are
 *      unobserved (dropouts); molecules with several reads give UMI duplicates.
 *
 *   4. Read content. Because the full-length cDNA is amplified before it is fragmented, every read
 *      comes from its own copy and is fragmented independently: the R2 position is drawn PER READ,
 *      not per molecule.
 *        - With probability tso_rate, R2 is a TSO read: the template-switch oligo, GGG, then the
 *          transcript. Template switching happens where reverse transcription stops, mostly early on
 *          a short cDNA, so a TSO read starts like a 3'-anchored read (s drawn as below); a share
 *          tso_5prime of them comes from full-length cDNA and starts at the 5' end (s = L).
 *        - Otherwise R2 is 3'-anchored: a start distance s from the 3' end is drawn with
 *              P(s) = h(s) / sum_{s' <= min(L, smax)} h(s'),   s = 1, ..., min(L, smax),
 *          where h is the start weight (the run's start distribution truncated at L). R2 then
 *          reads the sense strand over the 1-based positions L - s + 1, ..., L - s + r2 and shows
 *          A (the poly(A) tail) for positions past L. The expected R2 coverage of the base at
 *          distance x from the 3' end (x = 1 is the last base) per anchored read is therefore
 *              sum_{s = x}^{x + r2 - 1} P(s),
 *          since a read starting at distance s covers distances s, s - 1, ..., s - r2 + 1.
 *        - R1 is the cell barcode, the UMI with the PCR substitutions of the read's sequence type,
 *          then T (the poly-dT primer) up to the R1 length of the chemistry (for example two T for
 *          a v2 library with a 28-cycle R1).
 *        - I1, if present, is the sample index.
 *
 *   5. Instrument. Quality strings and sequencing errors come from the empirical quality profile:
 *      mate 0 of the profile for R1 and I1, mate 1 for R2, and one joint quality class drawn per
 *      read pair and shared by its reads. Errors in the barcode and UMI therefore arise only from
 *      the instrument's error rate eps_t at each cycle t (given the quality there), so
 *      P(barcode read exactly) = prod_t (1 - eps_t) over the barcode cycles.
 *
 *   6. Optical duplicates. With probability opt->optical each read (after the first of a chunk)
 *      is replaced by a copy of the previous read: same molecule, sequence type, start s and TSO
 *      flag, but fresh qualities and sequencing errors. They are counted per cell and transcript.
 *
 * Engine (shared with molecules.c). The molecules are cut into chunks of consecutive molecules.
 *   Pass 1 replays each chunk's molecules and sums their copy numbers, S_c = sum_{j in c} X_j.
 *   Split: the N reads are divided over the chunks by a multinomial with probabilities
 *          S_c / sum_c' S_c', drawn as successive binomials on the split stream.
 *   Pass 2 replays each chunk again (identical draws), gives molecule j of chunk c a binomial
 *          share of the chunk's N_c reads with probability X_j / S_c (successive binomials, see
 *          pass2_chunk), picks each read's sequence type, shuffles the chunk's reads (Fisher-Yates),
 *          adds optical copies, and writes the records as gzip members.
 * Composing the two multinomials gives exactly a multinomial of N over all molecules with
 * probabilities X_j / sum_k X_k, i.e. step 3 above, without holding all molecules in memory.
 *
 * Output. Reads are numbered t = 0, ..., N - 1 in output order; read t belongs to lane
 * floor(t lanes / N) (sirat_lane), consistent with the lane field of the Illumina names,
 * and goes to <prefix>_S1_L00<lane>_<R1|R2|I1>_001.fastq.gz. A chunk's records are compressed into
 * gzip members; a member never straddles a lane boundary, so the chunk's compressed bytes are
 * split into lane segments and each segment is appended to its lane's file. The molecule table
 * <prefix>_molecules.tsv.gz is written once, under lane 0.
 *   Chunk order: reads appear chunk by chunk, shuffled within each chunk.
 *   Global order: pass 2 appends each read pair, with an 11-byte placeholder name, to one of the
 *   bucket files of bucket.c chosen uniformly at random; a final pass loads each bucket, shuffles
 *   it, numbers its reads consecutively, writes the Illumina names over the placeholders and
 *   splits the lanes as above. Optical copies stay in the bucket of their source, right after it.
 *   With truth output on, every record of a read pair (R1, R2 and I1) ends its name line with
 *   cb=<barcode>;umi=<true UMI>;tx=<transcript>;s=<s>[;tso=1];m=<1-based molecule number>
 *   (plus ;opt=1 for an optical copy) after the Illumina comment.
 *
 * Random streams (xoshiro256**, independent streams obtained by jumps of 2^128 steps):
 *   molecule stream of chunk c -- UMIs, efficiencies, PCR copies and substitutions; replayed
 *                                 identically in pass 1 and pass 2;
 *   read stream of chunk c     -- reads per molecule, sequence types, the shuffle, optical copies,
 *                                 quality classes, TSO choices, start distances, qualities, errors;
 *   bucket stream of chunk c   -- (global order only) the bucket of each read; seeded from the read
 *                                 stream's state when the records start and never advancing it, so
 *                                 the reads themselves are identical in both orders;
 *   split stream               -- the split of N over the chunks;
 *   order stream of bucket b   -- the shuffle of bucket b in the final pass.
 * Determinism: the chunking depends only on the number of molecules and N, every chunk draws from
 * its own streams, chunks are written in chunk order, gzip member boundaries depend only on read
 * numbers, and the per-cell and per-transcript counts are integer sums; so the output is the same
 * for every number of threads for a given seed.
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

/* Workspace of one slot (one per thread): buffers reused from chunk to chunk and per-slot counts. */
typedef struct
{
	sirat_mol *mol;            /* molecules of the current chunk */
	int molcap;
	sirat_pool pool;            /* scratch: sequence types and PCR substitutions of one molecule */
	sirat_pool kept;            /* the types picked by the chunk's reads (sirat_lib_pick), with PCR errors */
	const sirat_pool *tp;       /* the pool the chunk's entries refer to: kept with PCR errors, else pool */
	sirat_entry *ent;          /* reads of the chunk */
	int entcap;
	sirat_fqbuf fq;             /* output buffers: text, gzip members and their lane segments */
	int rawreads;               /* reads in the text buffers */
	char *read;                 /* one read */
	char *qual;                 /* its quality string */
	char *name;                 /* read name */
	char *tail;                 /* truth comment */
	char umi_obs[33];           /* UMI with the PCR substitutions of a read's type */
	int last_s;                 /* start distance and TSO flag of the last read, repeated by an optical copy */
	int last_tso;
	int *opt_cell;              /* per cell: reads that are optical copies */
	int *opt_tx;                /* per transcript: reads that are optical copies */
	char *tmpl;                 /* readable region of the current molecule's cDNA, tail then head (the PCR substitution template after the UMI) */
	unsigned char **bk;         /* global order: the chunk's read pairs destined for each bucket */
	size_t *bklen;
	size_t *bkcap;
	int nbk;                    /* number of bucket buffers */
	int *reads_cell;            /* per cell: reads */
	int *obs_cell;              /* per cell: molecules with at least one read */
	int *reads_tx;              /* per transcript: reads */
	int *obs_tx;                /* per transcript: molecules with at least one read */
	int status;                 /* 0 = ok, 1 = out of memory, 2 = gzip failure */
} sirat_cws;

/* Shared data of a run: inputs, chunking, per-chunk streams and the read split; read-only inside the parallel passes. */
typedef struct
{
	const sirat_fasta *fa;
	const sirat_read_opts *opt;
	const sirat_cell_opts *co;
	uint64_t nmol;              /* molecules */
	sirat_chunks ch;            /* library chunks: streams and read split */
	uint64_t N;                 /* reads */
	size_t maxrec;              /* bound on the bytes of one FASTQ record */
	size_t maxline;             /* bound on the bytes of one molecule-table line */
	int nbucket;                /* global order: number of buckets, 0 = chunk order */
} sirat_crun;

/*
 * readable -- the part of a transcript of length L that some read can show.
 * Output: *tail = min(L, smax), the last bases of the transcript, where every 3'-anchored R2
 * starts (s <= min(L, smax)) and, since it reads towards the 3' end, also stays;
 * *head = min(r2, L - tail) when TSO reads start at the 5' end (tso_rate > 0 and tso_5prime > 0) and
 * the transcript is longer than the tail, otherwise 0: the first bases, which such a read shows after
 * the oligo and GGG (at most r2 - tso_len - 3 <= r2 transcript bases), excluding those already in the
 * tail. Every other read, TSO or not, starts within the tail.
 * The PCR substitution template is UMI + tail + head, so template position u + q maps to the
 * 0-based transcript position L - tail + q for q < tail and q - tail otherwise. Every base that
 * any read can show lies in this region, which makes the restriction exact.
 */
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

/*
 * make_molecule -- draw everything about molecule molid that does not depend on sequencing.
 * Input: run; molid, the global 0-based molecule number (its transcript is co->mtx[molid]); g, the
 * molecule stream of the molecule's chunk, positioned after the previous molecule's draws.
 * Output: m->umi, m->eta, m->copies, m->t0 and m->nt; m->reads set to 0. Side effects: appends the
 * molecule's sequence types and substitutions to w->pool, fills w->tmpl, advances g.
 * Returns 0, or 1 if out of memory.
 *
 * Method, in the order of the draws on g:
 *   1. UMI: u bases, two bits each, taken from 64-bit outputs of g (one output per 32 bases),
 *      lowest bits first; 00 -> A, 01 -> C, 10 -> G, 11 -> T, so every base is uniform on ACGT.
 *   2. Efficiency: eta_j ~ Beta(a, b) if a > 0, else the fixed eta.
 *   3. PCR (sirat_pcr_types in pcr.c): start from one copy of the unmutated type; in each of the c
 *      cycles, each type with count x gains B ~ Binomial(x, eta_j) new copies, of which
 *      E ~ Binomial(B, 1 - (1 - eps)^n) carry at least one new substitution (n = u + tail + head,
 *      the template length); each of those becomes a new type with count 1 that inherits its
 *      parent's substitutions and adds K >= 1 more (K ~ Binomial(n, eps) conditioned on K >= 1) at
 *      uniform template positions, each to one of the other three bases. The other B - E copies
 *      join the parent type. X_j = sum of the type counts.
 * The template (w->tmpl = tail then head of the transcript, see readable) is filled only when
 * eps > 0, since it is not read otherwise. Because only g is used and g is the same stream in both
 * passes, pass 1 and pass 2 reproduce the same molecule exactly.
 */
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

/* flush_fastq -- sirat_fq_flush for R1, R2 and I1 (an empty I1 buffer is skipped); resets the read count. Returns as sirat_fq_flush. */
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

/*
 * write_record -- append one four-line FASTQ record to the text buffer of stream f:
 *   <w->name> <readno>:N:0:<sample index><w->tail>
 *   <seq, len bases>
 *   +
 *   <qual, len characters>
 * readno is the Illumina read number of the file (1 for R1, 2 for R2, 3 for I1). The buffer has
 * room by construction (capacity SIRAT_CHUNK records of at most maxrec bytes).
 */
static void write_record(const sirat_crun *run, sirat_cws *w, int f, int readno, const char *seq, const char *qual, int len)
{
	char *p = sirat_put_record(w->fq.raw[f] + w->fq.rawlen[f], run->opt, w->name, readno, w->tail, seq, qual, len);
	w->fq.rawlen[f] = (size_t)(p - w->fq.raw[f]);
}

/*
 * put_read -- "sequence" the len true bases in w->read and write the record on stream f.
 * Input: mate, the profile mate (0 for R1 and I1, 1 for R2); cls, the joint quality class of the
 * read pair (from sirat_qual_class, shared by its reads; I1 uses the R1 part of it); g, the read
 * stream. Side effects: w->read becomes the observed read, w->qual its quality string, and the
 * record (Illumina read number f + 1) is appended to stream f.
 * Method: the quality string is a Markov chain over the cycles drawn from the profile for (mate,
 * class); then base t is miscalled independently with the probability e_mate(t, q_t) that the
 * profile attaches to cycle t and quality q_t, the wrong base drawn from the profile's
 * substitution matrix. A barcode or UMI of length n is thus read without error with probability
 * prod_{t=1..n} (1 - e_0(t, q_t)). Without a profile every quality is 'H' and no errors are made.
 */
static void put_read(const sirat_crun *run, sirat_cws *w, int f, int mate, int cls, int len, sirat_xo *g)
{
	const sirat_read_opts *opt = run->opt;
	w->read[len] = 0;
	sirat_seq_read(opt->qp, mate, cls, w->read, w->qual, len, g);
	w->qual[len] = 0;
	write_record(run, w, f, f + 1, w->read, w->qual, len);
}

/*
 * draw_start -- the distance s of a 3'-anchored R2 start from the transcript's 3' end.
 * Input: L, the transcript length; g, the read stream. Output: s in 1 .. m, m = min(L, smax).
 *
 * Model: cum[i] = h(1) + ... + h(i + 1) are the cumulative start weights (co->startcum, i = 0 ..
 * smax - 1). Truncating at L and renormalising gives
 *     P(s) = h(s) / cum[m - 1],   s = 1 .. m,
 * so a read never starts upstream of the transcript's 5' end.
 * Method: inverse CDF with one uniform U in [0, 1): target = U * cum[m - 1]; the answer is the
 * smallest index i in 0 .. m - 1 with cum[i] > target, found by bisection on [lo, hi] (the
 * invariant: the answer lies in [lo, hi]; cum[m - 1] > target guarantees one exists), and
 * s = i + 1. Then P(s) = (cum[s - 1] - cum[s - 2]) / cum[m - 1] = h(s) / cum[m - 1], and
 * distances with zero weight are never drawn. Cost O(log m) per read.
 */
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

/*
 * emit_read -- build and write one read pair (R2, R1 and, with an index read, I1).
 * Input: m, the molecule (global 0-based number molid, giving its cell co->mcell[molid] and
 * transcript co->mtx[molid]); ty, the sequence type (PCR copy) the read comes from; rno, the
 * 0-based read number in output order (unused in the global order); optical, 1 if the read is an
 * optical copy of the previous read of this workspace; g, the read stream of the chunk.
 * Side effects: appends the records to the text buffers of R1, R2, I1; sets w->last_s and
 * w->last_tso; increments reads_cell, reads_tx and, for an optical copy, opt_cell and opt_tx.
 *
 * Algorithm (draws on g in this order):
 *   1. Quality class of the pair (with a profile).
 *   2. R2 content. An optical copy reuses the previous read's (tso, s): it is the same cluster
 *      imaged twice, so it shows the same fragment. Otherwise, if tso_rate > 0, one uniform
 *      decides a TSO read (probability tso_rate); for a TSO read, if tso_5prime > 0, a second
 *      uniform decides a 5' read (s = L, probability tso_5prime); every other read, TSO or not,
 *      takes s = draw_start(L). The fragment is
 *      drawn for each read separately, because each read comes from a different copy of the
 *      amplified full-length cDNA, which is fragmented after amplification.
 *        TSO read:     R2 = oligo (tso_len bases), then G up to 3 bases, then transcript bases
 *                      from 1-based position L - s + 1 (0-based seq[L - s], ...), A past the
 *                      transcript end; everything truncated at r2.
 *        anchored read: R2[k] = seq[L - s + k] for k = 0 .. r2 - 1, i.e. 1-based positions
 *                      L - s + 1 .. L - s + r2 on the sense strand, A (poly(A) tail) where
 *                      L - s + k >= L. Since s <= L, the read never starts before the 5' end.
 *   3. PCR substitutions of the type. The UMI starts as the true UMI. Each substitution at template
 *      position pos either changes UMI base pos (pos < u) or transcript base
 *          tp = L - tail + q   (q = pos - u < tail, the tail part of the template)
 *          tp = q - tail       (otherwise, the head part),
 *      which sits in R2 at index at = tp - (L - s), plus tso_len + 3 for a TSO read; it is applied
 *      only if 0 <= at < r2 (the read shows that base).
 *   4. Name: in chunk order the Illumina name of read rno; in the global order the 11-byte
 *      placeholder "@R" + 9 digits (here all zero), which the final pass overwrites with the
 *      Illumina name once the read's position is known. With truth output, the comment
 *      " cb=<barcode>;umi=<true UMI>;tx=<transcript>;s=<s>[;tso=1];m=<molid + 1>[;opt=1]".
 *   5. Sequencing, R2 first (its bases are already in w->read): put_read with mate 1; then
 *      R1 = barcode (bc_len) + observed UMI (u) + T up to r1_len, with mate 0; then I1 = the sample
 *      index (index_len bases of opt->index), with mate 0. All use the same class.
 */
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
	/* R2 content: TSO read (probability tso_rate) or 3'-anchored with s drawn per read; an optical
	   copy repeats the previous read's choice */
	if (optical)
	{
		tso = w->last_tso;
		s = w->last_s;
	}
	else if (co->tso_rate > 0 && sirat_xo_unif(g) < co->tso_rate)
	{
		/* a TSO read starts like a 3'-anchored read, or at the 5' end (s = L) with probability tso_5prime */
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
	/* PCR substitutions of this type in the UMI and in the window of R2: template position
	   u + q -> transcript position tp (tail part, then head part) -> index `at` in R2 */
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
	/* name (placeholder in the global order) and truth comment */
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
	/* R2 first (its content is in w->read), then R1 = barcode + UMI + poly-T, then I1 */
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

/*
 * count_observed -- observed molecules: each of the nm molecules of the chunk (starting at global
 * molecule first) with at least one read, optical copies included, adds 1 to its cell's and its
 * transcript's count. This is the number of distinct molecules a perfect UMI deduplication would
 * recover.
 */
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

/*
 * write_truth_table -- append one tab-separated line per molecule of the chunk to stream OUT_TRUTH:
 * 1-based molecule number, cell barcode, transcript name, true UMI, PCR efficiency eta_j (4
 * decimals), copies X_j, reads (optical copies included) and, when optical copies are simulated,
 * the reads that are optical copies. The text buffer is compressed whenever another line might not
 * fit, and at the end. The table is a single file, kept under lane 0. Returns as sirat_fq_flush.
 */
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

/*
 * pass1_chunk -- the copy total S_c = sum_{j in chunk c} X_j, into *S.
 * Replays the molecules of chunk c on a copy of the chunk's molecule stream (make_molecule) and
 * sums their copy numbers. Only the totals are needed, so the pool of w is emptied before each
 * molecule and its memory stays that of one molecule. Returns 0, or 1 if out of memory.
 */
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

/*
 * pass2_chunk -- simulate and write the N_c reads of chunk c.
 * Input: run (with S_c, N_c and the chunk's first read number off[c] from the split); w, the
 * workspace of the calling thread. Output: the chunk's compressed records in w->fq.gz with their lane
 * segments (chunk order), or its read pairs in the bucket buffers w->bk (global order); the
 * molecule-table lines when requested; the per-cell and per-transcript counts of w are increased.
 * Returns 0, 1 (out of memory) or 2 (gzip failure).
 *
 * Algorithm:
 *   1. Molecules and reads per molecule. Each molecule is replayed with make_molecule on the
 *      molecule stream (identical to pass 1, so the copies sum to S_c), and immediately given its
 *      reads by successive binomials on the read stream:
 *          R_j ~ Binomial(N_c - R_1 - ... - R_{j-1},  X_j / (S_c - X_1 - ... - X_{j-1})),
 *      and the last molecule takes the remainder. This is the standard sequential construction of
 *      Multinomial(N_c; X_1 / S_c, ..., X_m / S_c): given the earlier counts, the remaining reads
 *      are multinomial over the remaining molecules with probabilities renormalised by the
 *      remaining copies, whose first marginal is the binomial above. Each read is thus a uniform
 *      draw from the chunk's copies.
 *   2. Sequence types. Each read of molecule j picks a type t with probability count_t / X_j
 *      (sirat_pcr_pick), i.e. a uniform copy within the molecule.
 *   3. Shuffle. The reads, listed molecule by molecule, are put in uniformly random order by a
 *      Fisher-Yates shuffle: for i = N_c, ..., 2, swap entry i - 1 with a uniform entry j < i.
 *   4. Optical copies (if opt->optical = p > 0). For each position e >= 1 in the shuffled order,
 *      with probability p the read is replaced by a copy of read e - 1 (same molecule and type).
 *      Because read e - 1 may itself be a copy, clusters of k optical copies occur with
 *      probability about p^k (1 - p). The reads per molecule are then recounted from the entries,
 *      and the optical copies per molecule counted. Replacing (rather than adding) keeps the total
 *      at exactly N_c, so the library has exactly N reads.
 *   5. Observed molecules are counted (count_observed).
 *   6. Records, in shuffled order, read number rno = off[c] + e:
 *        chunk order:  the text buffers are compressed into a gzip member whenever the lane
 *                      sirat_lane(rno) changes or SIRAT_CHUNK reads are buffered, so each member
 *                      belongs to a single lane;
 *        global order: each read pair is emitted with a placeholder name and appended to a
 *                      bucket chosen uniformly on the bucket stream; an optical copy draws no
 *                      bucket and goes to its source's bucket, right after it, so that the final
 *                      shuffle keeps it next to its source (as optical duplicates are adjacent
 *                      clusters on the flow cell). The bucket stream is seeded from the read
 *                      stream's state at this point and the read stream is used exactly as in
 *                      chunk order, so the read pairs are the same in both orders.
 *   7. The molecule-table lines, if requested.
 */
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
	/* replay the molecules (molecule stream), then on the read stream: reads per molecule by
	   successive binomials; the molecules are replayed again (fresh copy of the molecule stream)
	   and each read picks its sequence type right after its molecule's types are made, so only one
	   molecule's types are held at a time; then the entries are shuffled and optical copies drawn.
	   Without PCR errors every molecule has a single type: all stay in w->pool, none is replayed
	   or copied, and the entries refer to w->pool (w->tp). */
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
	/* 6. the records; in the global order the bucket stream is seeded from the read stream's state */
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
			/* an optical copy goes to the bucket of its source, right after it (no bucket draw) */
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

/* free_ws -- release the buffers of a workspace (and its gzip state). */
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

/*
 * setup_run -- fill run: inputs, chunking, buffer bounds, the per-chunk random streams and the
 * per-chunk arrays (S, Nc, off allocated zeroed). Returns 0, or 1 with a message in msg (a
 * transcript name longer than 1500 characters).
 *
 * Chunking: the chunk size aims at about SIRAT_CHUNK reads per chunk on average,
 *     mchunk = round(SIRAT_CHUNK * nmol / N), clamped to [256, SIRAT_CHUNK] and to at most nmol,
 * and nchunk = ceil(nmol / mchunk). It depends only on nmol and N, never on the thread count.
 * Streams: the molecule base stream is seeded with seed and the read base stream with seed XOR a
 * constant; chunk c gets each base jumped c times (2^128 steps per jump), so all chunk streams are
 * non-overlapping and a chunk's draws do not depend on which thread runs it or when.
 * Bounds: maxrec bounds the bytes of one FASTQ record (name under 320 bytes, Illumina and truth
 * comments, sequence and quality), maxline those of one molecule-table line; the text buffers hold
 * SIRAT_CHUNK of them. Global order: nbucket = sirat_bucket_count(N) buckets, otherwise 0.
 */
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
	/* name < 320 bytes (fields capped at 50 characters in R), comment and truth, three records */
	run->maxrec = 400 + (size_t)maxname + (size_t)co->bc_len + (size_t)co->umi_len + 2 * (size_t)(co->r2_len > co->r1_len ? co->r2_len : co->r1_len) + 2 * (size_t)co->index_len;
	run->maxline = 128 + (size_t)maxname + (size_t)co->bc_len + (size_t)co->umi_len;
	sirat_chunks_alloc(&run->ch, seed);
	run->nbucket = co->shuffle_global ? sirat_bucket_count(run->N) : 0;
	return 0;
}

/*
 * alloc_ws -- allocate the buffers of the nslot workspaces ws (which arrive zeroed): a gzip
 * deflate stream (gzip wrapper, compression level opt->level), text buffers for SIRAT_CHUNK
 * records or table lines per stream, read/quality/name/truth buffers, the substitution template
 * (smax + r2 bases), the per-cell and per-transcript counts, and in the global order the empty
 * per-bucket buffers. Returns 0, or 1 with a message in msg if gzip cannot be initialised.
 */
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

/*
 * split_reads -- divide the N reads over the chunks and number them.
 * Output: run->ch.Nc[c], the reads of chunk c, and run->ch.off[c] = Nc[0] + ... + Nc[c - 1], the 0-based
 * number of its first read (reads are numbered in chunk order).
 * Model: (N_1, ..., N_C) ~ Multinomial(N; S_1 / S, ..., S_C / S), S = sum_c S_c, so that every read
 * picks a copy uniformly from the whole pool; drawn as successive binomials (sirat_lib_split).
 */
static void split_reads(sirat_crun *run, uint64_t seed)
{
	sirat_lib_split(run->ch.nchunk, run->ch.S, run->ch.Nc, run->ch.off, run->N, seed, 1);
}

/*
 * out_name -- the name of output stream f of lane (0-based) for prefix, written to fname (cap
 * bytes): <prefix>_S1_L<lane + 1, 3 digits>_<R1|R2|I1>_001.fastq.gz, or <prefix>_molecules.tsv.gz
 * for f = OUT_TRUTH.
 */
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

/*
 * open_outputs -- create the output files: for each lane l = 1 .. lanes,
 * <prefix>_S1_L<l, 3 digits>_<R1|R2|I1>_001.fastq.gz into out[l - 1][f] (I1 only with an index
 * read), and, if requested, <prefix>_molecules.tsv.gz into out[0][OUT_TRUTH] with its header line
 * (an "optical" column only when optical copies are simulated) compressed and written through the
 * workspace w. out arrives zeroed. Returns 0, or 1 with a message in msg.
 */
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
			out[lane][f] = fopen(fname, "wb");
			if (out[lane][f] == NULL)
			{
				snprintf(msg, SIRAT_MSG_LEN, "cannot create the output file '%s'", fname);
				bad = 1;
			}
		}
	}
	if (!bad && run->co->truth_table)
	{
		const char *hdr = run->opt->optical > 0 ? "molecule\tcell\ttranscript\tumi\tefficiency\tcopies\treads\toptical\n" : "molecule\tcell\ttranscript\tumi\tefficiency\tcopies\treads\n";
		out_name(fname, cap, prefix, 0, OUT_TRUTH);
		out[0][OUT_TRUTH] = fopen(fname, "wb");
		if (out[0][OUT_TRUTH] == NULL)
		{
			snprintf(msg, SIRAT_MSG_LEN, "cannot create the output file '%s'", fname);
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

/* Context of the driver loops of sirat_simcells (engine.c): the run, the workspaces, the output
   files (per lane), the bucket files (pass 2) and the bucket being written with the read number of
   its first read (final pass). Unused members are NULL or 0. */
typedef struct
{
	const sirat_crun *run;
	sirat_cws *ws;
	FILE ***out;
	FILE **bkf;
	const sirat_bucket *bk;
	uint64_t rno;
} sirat_cctx;

/* pass1_work -- pass 1 of chunk c in the workspace of thread t: the copy total S_c; sets the
   workspace status to 1 if out of memory. */
static void pass1_work(void *ctx, int t, long long c)
{
	sirat_cctx *x = ctx;
	if (pass1_chunk(x->run, &x->ws[t], c, &x->run->ch.S[c]))
	{
		x->ws[t].status = 1;
	}
}

/* pass2_work -- pass 2 of chunk c in workspace j; its status is that of pass2_chunk. */
static void pass2_work(void *ctx, int j, long long c)
{
	sirat_cctx *x = ctx;
	x->ws[j].status = pass2_chunk(x->run, &x->ws[j], c);
}

/* pass2_drain -- write the gzip members of workspace j to the lane files and, for the global order,
   its bucket buffers to the bucket files. Returns 0, or 1 with a message in msg. */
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

/* block_work -- name and compress block b of the shuffled bucket, reads [b 16384, min((b + 1) 16384, n)),
   in workspace j. */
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

/* block_drain -- write the R1, R2 and I1 members of workspace j. Returns 0, or 1 with a message in msg. */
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

/*
 * sirat_simcells -- simulate a droplet 3' single-cell library and write its per-lane FASTQ files
 * (and optionally the molecule table).
 * Input: fa, the transcript sequences; opt, the read options (n_frag = N read pairs, lanes,
 * Illumina name fields and sample index, quality profile, optical rate, truth comments, threads,
 * gzip level; the read length is not used, R1/R2/I1 lengths come from co); co, the single-cell
 * options (molecules as (cell, transcript) pairs, barcodes, UMI length, start weights, TSO rate,
 * PCR, global order, molecule table); prefix of the output files; seed.
 * Output: returns 0 on success, otherwise 1 with a message in msg. reads_cell, obs_cell and
 * opt_cell (length co->ncell) and reads_tx, obs_tx and opt_tx (length fa->n), all zeroed by the
 * caller, receive per cell and per transcript the reads, the observed molecules (at least one
 * read) and the reads that are optical copies.
 *
 * Algorithm:
 *   1. setup_run: chunking and streams; one workspace per slot, slots = min(threads, chunks).
 *   2. Pass 1 (parallel over chunks, any order): S_c for every chunk.
 *   3. split_reads: N_c and the first read number of every chunk; open the output files.
 *   4. Pass 2 in batches of nslot consecutive chunks: the chunks of a batch run in parallel
 *      (pass2_chunk), then the main thread writes their gzip segments to the lane files (chunk
 *      order) or appends their bucket buffers to the bucket files (global order), in chunk order.
 *   5. Global order only: sirat_bucket_final over the bucket files, which are then removed.
 *   6. Sum the per-slot counts into the outputs, free everything and close the files; after a
 *      failure or a user interrupt, remove the files this run created.
 * The output is identical for every thread count (see the file header).
 */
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

	/* pass 1: copy totals S_c (molecule streams only); then the split of N over the chunks */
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

	/* pass 2: batches of nslot chunks simulated in parallel, written by this thread in chunk order */
	if (!bad)
	{
		sirat_cctx ctx = {&run, ws, out, bkf, NULL, 0};
		bad = sirat_run_batches(run.ch.nchunk, nslot, pass2_work, pass2_drain, &ctx, msg);
	}

	/* global order: final pass over the buckets (shuffle, number, name, split lanes) */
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

	/* per-slot counts summed into the outputs (integer sums: independent of the slot a chunk ran on), then release everything */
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
	for (lane = 0; lane < opt->lanes; lane++)
	{
		for (f = 0; bad && f < NOUT; f++)
		{
			if (out[lane][f] != NULL)
			{
				out_name(fname, strlen(prefix) + 48, prefix, lane, f);
				remove(fname);
			}
		}
		R_Free(out[lane]);
	}
	R_Free(out);
	R_Free(fname);
	return bad;
}
