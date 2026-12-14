/*
 * bucket.c -- temporary bucket files for the global read order: a uniformly random order of all
 * the read pairs of a run, produced with the memory of one bucket.
 *
 * Role in the simulator. By default the read pairs of a run are shuffled only within each chunk.
 * In the global order the engines (molecules.c, cells.c) instead put the read pairs of the whole
 * run in a uniformly random order. Holding all N read pairs in memory to shuffle them is not
 * possible for large runs, so the shuffle is done in two stages on disk:
 *   1. Scatter (pass 2 of an engine). Each unit -- a read pair together with its optical copies,
 *      which must stay right after it -- is sent to one of B buckets chosen uniformly at random,
 *      B = min(512, ceil(N / SIRAT_BUCKET)), SIRAT_BUCKET = 2^18 read pairs. The bucket is drawn
 *      on a stream of the chunk, so the bucket of every read pair is fixed by the seed. Each
 *      workspace appends its records to an in-memory buffer per bucket (sirat_bucket_append), and
 *      the buffers of the chunks are appended to one temporary file per bucket in chunk order
 *      (sirat_bucket_flush). The files therefore do not depend on the number of threads.
 *   2. Gather (the final pass). The buckets are processed one at a time, b = 0, 1, ..., B - 1: the
 *      file is loaded (sirat_bucket_load), its units are put in a uniformly random order by a
 *      Fisher-Yates shuffle on the bucket's own stream (sirat_bucket_order), and the read pairs are
 *      written out in that order (sirat_bucket_pair), numbered consecutively, the numbers of
 *      bucket b following those of bucket b - 1.
 *
 * Record format. A bucket file is a sequence of records, one per read pair: three uint32 lengths
 * (bytes of the R1, R2 and I1 FASTQ records, in native byte order since the file never leaves the
 * run), then the three FASTQ records themselves, each written with a placeholder read name that
 * the final pass replaces. The top bit of the first length flags an optical copy, i.e. a read pair
 * that belongs to the unit of the read pair before it; real lengths are far below 2^31.
 *
 * Why the result is a uniformly random order. Let the units carry independent uniform bucket
 * labels B_i in {0, ..., B - 1}. Within a bucket, a uniform random permutation (Fisher-Yates) has
 * the same law as sorting the units by independent Uniform(0, 1) keys U_i, and the buckets use
 * independent streams. Writing the buckets in order b = 0, 1, ... and each bucket in its shuffled
 * order is thus the same, in law, as sorting all units by the keys B_i + U_i. These keys are
 * independent and identically distributed (uniform on (0, B)) and continuous (no ties), so every
 * ordering of the units is equally likely: the output is a uniformly random permutation of the
 * units, whatever the bucket sizes turn out to be.
 *
 * Resources. Memory: one bucket at a time, about N / B read pairs (2^18 on average while
 * N <= 512 * 2^18, more above). Disk: all read pairs, uncompressed, in tmpdir.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <R.h>
#include "SIRAT.h"

/*
 * sirat_bucket_count -- the number of buckets B for N read pairs: ceil(N / SIRAT_BUCKET), clamped
 * to 1..512. The cap of 512 bounds the number of open temporary files; above 512 * 2^18 read
 * pairs the buckets grow beyond 2^18 read pairs instead.
 */
int sirat_bucket_count(uint64_t N)
{
	uint64_t nbk = (N + SIRAT_BUCKET - 1) / SIRAT_BUCKET;
	return nbk < 1 ? 1 : (nbk > 512 ? 512 : (int)nbk);
}

/*
 * sirat_bucket_open -- create the nbucket temporary bucket files, opened for writing.
 *
 * Inputs: tmpdir, the directory, made by R for this run alone (one per process, see .bucketDir);
 * tag, a pointer unique to the run, printed into the file names (tmpdir/sirat_bucket_<tag>_<k>.bin);
 * bkname and bkf,
 * arrays of nbucket entries, zeroed by the caller. Outputs: bkname[k], the file name (R_Calloc'ed);
 * bkf[k], the open file. Stops at the first failure, leaving the entries made so far for
 * sirat_bucket_close() to clean up. Returns 0, or 1 with a message in msg.
 */
int sirat_bucket_open(const char *tmpdir, const void *tag, int nbucket, char **bkname, FILE **bkf, char *msg)
{
	int k;
	for (k = 0; k < nbucket; k++)
	{
		bkname[k] = R_Calloc(strlen(tmpdir) + 64, char);
		snprintf(bkname[k], strlen(tmpdir) + 64, "%s/sirat_bucket_%p_%d.bin", tmpdir, tag, k);
		bkf[k] = fopen(bkname[k], "wb");
		if (bkf[k] == NULL)
		{
			snprintf(msg, SIRAT_MSG_LEN, "cannot create a temporary file in '%s'", tmpdir);
			return 1;
		}
	}
	return 0;
}

/*
 * Close the bucket files that are open and set their entries to NULL (after the scatter, before the
 * final pass reads them). fclose writes the last buffered bytes, so a full disk shows up here.
 * Returns 0, or 1 if a file could not be closed, with a message in msg unless msg is NULL (the
 * caller already has an error).
 */
int sirat_bucket_closefiles(int nbucket, FILE **bkf, char *msg)
{
	int k;
	int bad = 0;
	for (k = 0; k < nbucket; k++)
	{
		if (bkf[k] != NULL)
		{
			if (fclose(bkf[k]) != 0)
			{
				bad = 1;
			}
			bkf[k] = NULL;
		}
	}
	if (bad && msg != NULL)
	{
		snprintf(msg, SIRAT_MSG_LEN, "cannot write a temporary bucket file (is the disk full?)");
	}
	return bad;
}

/* Final clean-up, also on error: close the bucket files still open, remove the files still present and free the names (NULL entries skipped). */
void sirat_bucket_close(int nbucket, char **bkname, FILE **bkf)
{
	int k;
	for (k = 0; k < nbucket; k++)
	{
		if (bkf[k] != NULL)
		{
			fclose(bkf[k]);
		}
		if (bkname[k] != NULL)
		{
			remove(bkname[k]);
			R_Free(bkname[k]);
		}
	}
}

/*
 * sirat_bucket_append -- append one read pair as a record to a bucket buffer.
 *
 * Inputs: buf, len, cap, the bucket buffer of the workspace (contents, bytes used, capacity);
 * raw[0..2] and rawlen[0..2], the R1, R2 and I1 FASTQ records just formatted; optical, nonzero if
 * this read pair is an optical copy of the previous one (it then joins the previous unit).
 * Side effects: the buffer grows by 12 + rawlen[0] + rawlen[1] + rawlen[2] bytes (record format in
 * the file header); rawlen[] is reset to 0 so the caller's text buffers can be reused.
 * Returns 0, or 1 if out of memory.
 */
int sirat_bucket_append(unsigned char **buf, size_t *len, size_t *cap, char *const raw[3], size_t rawlen[3], int optical)
{
	uint32_t hdr[3];
	size_t need;
	unsigned char *dst;
	int f;
	for (f = 0; f < 3; f++)
	{
		hdr[f] = (uint32_t)rawlen[f];
	}
	if (optical)
	{
		hdr[0] |= 0x80000000u;
	}
	need = *len + sizeof(hdr) + rawlen[0] + rawlen[1] + rawlen[2];
	if (sirat_grow_bytes(buf, cap, need))
	{
		return 1;
	}
	dst = *buf + *len;
	memcpy(dst, hdr, sizeof(hdr));
	dst += sizeof(hdr);
	for (f = 0; f < 3; f++)
	{
		memcpy(dst, raw[f], rawlen[f]);
		dst += rawlen[f];
		rawlen[f] = 0;
	}
	*len = need;
	return 0;
}

/*
 * sirat_bucket_flush -- append the nbucket bucket buffers of one workspace (bk[k], bklen[k] bytes)
 * to the bucket files bkf[k] and mark the buffers empty (bklen[k] = 0, memory kept for reuse).
 * The caller flushes the workspaces in chunk order, which makes the file contents independent of
 * the number of threads. Returns 0, or 1 with a message in msg.
 */
int sirat_bucket_flush(int nbucket, unsigned char **bk, size_t *bklen, FILE **bkf, char *msg)
{
	int k;
	for (k = 0; k < nbucket; k++)
	{
		size_t l = bklen[k];
		if (l > 0 && fwrite(bk[k], 1, l, bkf[k]) != l)
		{
			snprintf(msg, SIRAT_MSG_LEN, "cannot write a temporary bucket file");
			return 1;
		}
		bklen[k] = 0;
	}
	return 0;
}

/* Total bytes of the bucket record at p: the 12-byte header plus the three lengths (optical flag masked off). */
static size_t pair_bytes(const unsigned char *p)
{
	uint32_t hdr[3];
	memcpy(hdr, p, sizeof(hdr));
	return sizeof(hdr) + (hdr[0] & 0x7fffffffu) + hdr[1] + hdr[2];
}

/*
 * sirat_bucket_load -- load one bucket file into memory and index it.
 *
 * Inputs: fname, the bucket file (already closed for writing); bk, zeroed by the caller.
 * Outputs in bk: buf and size, the whole file; n, the number of read pairs, and offs[i], the byte
 * offset of read pair i in buf; nu, the number of units, and unit[u], the index of the read pair
 * that starts unit u, with the sentinel unit[nu] = n, so unit u is read pairs
 * unit[u] .. unit[u + 1] - 1.
 * Side effects: removes the file once it is read. On failure the buffers allocated so far stay in
 * bk for sirat_bucket_free(). Returns 0, or 1 with a message in msg.
 *
 * Method: the file is read to its end; its size from ftell only sizes the first allocation, since
 * ftell fails above 2 GB where long has 32 bits (Windows). One scan over the records counts them
 * (each record's size comes from its header, checked against the bytes left, so a truncated file
 * is an error and never read past its end), a
 * second scan records the offsets and starts a new unit at every record without the optical flag.
 * An optical copy is always written to the same bucket right after its source, so a bucket never
 * starts with an optical copy and every read pair belongs to a unit.
 */
int sirat_bucket_load(const char *fname, sirat_bucket *bk, char *msg)
{
	FILE *fp = fopen(fname, "rb");
	long hint = -1;
	size_t cap;
	size_t got;
	size_t pos;
	size_t rec = 0;
	size_t i;
	if (fp == NULL)
	{
		snprintf(msg, SIRAT_MSG_LEN, "cannot read a temporary bucket file");
		return 1;
	}
	if (fseek(fp, 0, SEEK_END) == 0)
	{
		hint = ftell(fp);
	}
	rewind(fp);
	cap = hint > 0 ? (size_t)hint + 1 : 0;
	bk->buf = cap > 0 ? malloc(cap) : NULL;
	bk->size = 0;
	got = 1;
	while (got > 0)
	{
		if ((cap > 0 && bk->buf == NULL) || sirat_grow_bytes(&bk->buf, &cap, bk->size + 1))
		{
			fclose(fp);
			snprintf(msg, SIRAT_MSG_LEN, "out of memory in the global shuffle");
			return 1;
		}
		got = fread(bk->buf + bk->size, 1, cap - bk->size, fp);
		bk->size += got;
	}
	if (ferror(fp))
	{
		fclose(fp);
		snprintf(msg, SIRAT_MSG_LEN, "cannot load a temporary bucket file");
		return 1;
	}
	fclose(fp);
	remove(fname);
	bk->n = 0;
	bk->nu = 0;
	for (pos = 0; pos < bk->size; pos += rec)
	{
		if (bk->size - pos < 3 * sizeof(uint32_t) || (rec = pair_bytes(bk->buf + pos)) > bk->size - pos)
		{
			snprintf(msg, SIRAT_MSG_LEN, "a temporary bucket file is corrupt");
			return 1;
		}
		bk->n++;
	}
	bk->offs = malloc((bk->n > 0 ? bk->n : 1) * sizeof(size_t));
	bk->unit = malloc((bk->n + 1) * sizeof(size_t));
	if (bk->offs == NULL || bk->unit == NULL)
	{
		snprintf(msg, SIRAT_MSG_LEN, "out of memory in the global shuffle");
		return 1;
	}
	pos = 0;
	for (i = 0; i < bk->n; i++)
	{
		uint32_t hdr0;
		bk->offs[i] = pos;
		memcpy(&hdr0, bk->buf + pos, sizeof(hdr0));
		if (!(hdr0 & 0x80000000u))
		{
			bk->unit[bk->nu++] = i;
		}
		pos += pair_bytes(bk->buf + pos);
	}
	bk->unit[bk->nu] = bk->n;
	return 0;
}

/*
 * sirat_bucket_order -- put the units of a loaded bucket in a uniformly random order.
 *
 * Inputs: bk, loaded by sirat_bucket_load(); g, the bucket's own stream. Output: bk->ord[k], the
 * byte offset of the k-th read pair in output order, k = 0..n - 1; the read pairs of a unit stay
 * together and in their original order (a read pair, then its optical copies). Side effect:
 * advances g. Returns 0, or 1 with a message in msg.
 *
 * Method: Fisher-Yates shuffle of perm = (0, 1, ..., nu - 1): for i = nu, nu - 1, ..., 2, draw j
 * uniformly from 0..i - 1 (sirat_xo_below, exactly unbiased) and swap perm[i - 1] with perm[j].
 * Each step fixes the unit at position i - 1 as a uniform choice among the i not yet placed, so all
 * nu! permutations have probability 1 / nu!. Then the read pairs of units perm[0], perm[1], ... are
 * listed in turn into ord.
 */
int sirat_bucket_order(sirat_bucket *bk, sirat_xo *g, char *msg)
{
	size_t *perm = malloc((bk->nu > 0 ? bk->nu : 1) * sizeof(size_t));
	size_t q = 0;
	size_t i;
	bk->ord = malloc((bk->n > 0 ? bk->n : 1) * sizeof(size_t));
	if (perm == NULL || bk->ord == NULL)
	{
		free(perm);
		snprintf(msg, SIRAT_MSG_LEN, "out of memory in the global shuffle");
		return 1;
	}
	for (i = 0; i < bk->nu; i++)
	{
		perm[i] = i;
	}
	for (i = bk->nu; i > 1; i--)
	{
		size_t j = (size_t)sirat_xo_below(g, (uint32_t)i);
		size_t tmp = perm[i - 1];
		perm[i - 1] = perm[j];
		perm[j] = tmp;
	}
	for (i = 0; i < bk->nu; i++)
	{
		size_t r;
		for (r = bk->unit[perm[i]]; r < bk->unit[perm[i] + 1]; r++)
		{
			bk->ord[q++] = bk->offs[r];
		}
	}
	free(perm);
	return 0;
}

/*
 * sirat_bucket_pair -- the k-th read pair, in output order, of a bucket ordered by
 * sirat_bucket_order(). Output: hdr, its three record lengths (R1, R2, I1) with the optical flag
 * cleared. Returns a pointer into the bucket buffer to the records, R1 then R2 then I1,
 * contiguous; the caller replaces the placeholder names as it writes them out.
 */
const unsigned char *sirat_bucket_pair(const sirat_bucket *bk, size_t k, uint32_t hdr[3])
{
	const unsigned char *src = bk->buf + bk->ord[k];
	memcpy(hdr, src, 3 * sizeof(uint32_t));
	hdr[0] &= 0x7fffffffu;
	return src + 3 * sizeof(uint32_t);
}

/* Free the buffers of a loaded bucket (NULL buffers are fine). */
void sirat_bucket_free(sirat_bucket *bk)
{
	free(bk->buf);
	free(bk->offs);
	free(bk->unit);
	free(bk->ord);
}

/*
 * sirat_bucket_copy -- final pass of the global order: the read pairs at positions lo <= k < hi of
 * the shuffled bucket bk, given their final read numbers rno + k (rno = read pairs in earlier
 * buckets), copied into the text buffers of b and compressed into gzip members.
 *
 * Each stored record begins with the placeholder "@R" + 9 digits (SIRAT_PH_LEN bytes). With simple
 * names the placeholder is rewritten with the read number; with Illumina names it is replaced by the
 * Illumina name of the read and the rest of the record is copied after it. Absent records (length
 * 0, e.g. I1 without an index read) are skipped. With bylane = 1 (droplet libraries, one set of
 * files per lane; read t is in lane sirat_lane(opt, t)) the buffers are compressed at every lane
 * change, so that every gzip member belongs to one lane's files; with bylane = 0 everything goes to
 * lane 0. The buffers are always compressed at the
 * end. No draws. Returns 0, 1 (out of memory) or 2 (gzip failure).
 */
int sirat_bucket_copy(sirat_fqbuf *b, const sirat_read_opts *opt, const sirat_bucket *bk, size_t lo, size_t hi, uint64_t rno, int bylane)
{
	size_t k;
	int f;
	int ret;
	sirat_fq_reset(b);
	b->curlane = bylane ? sirat_lane(opt, rno + lo) : 0;
	for (k = lo; k < hi; k++)
	{
		uint32_t hdr[3];
		const unsigned char *src = sirat_bucket_pair(bk, k, hdr);
		if (bylane && sirat_lane(opt, rno + k) != b->curlane)
		{
			ret = sirat_fq_flush_reads(b);
			if (ret)
			{
				return ret;
			}
			b->curlane = sirat_lane(opt, rno + k);
		}
		for (f = 0; f < 3; f++)
		{
			char *dst = b->raw[f] + b->rawlen[f];
			if (hdr[f] == 0)
			{
				continue;
			}
			if (opt->illumina)
			{
				char *e = sirat_put_illumina(dst, opt, (unsigned long long)(rno + k));
				memcpy(e, src + SIRAT_PH_LEN, hdr[f] - SIRAT_PH_LEN);
				b->rawlen[f] += (size_t)(e - dst) + hdr[f] - SIRAT_PH_LEN;
			}
			else
			{
				memcpy(dst, src, hdr[f]);
				sirat_put_placeholder(dst, (unsigned long long)(rno + k));
				b->rawlen[f] += hdr[f];
			}
			src += hdr[f];
		}
	}
	return sirat_fq_flush_reads(b);
}

/*
 * sirat_bucket_final -- the final pass of the global read order: turn the nbucket bucket files
 * bkname[] into the output.
 *
 * For each bucket, *bk points to the loaded, shuffled bucket and *rno to the number of read pairs
 * in earlier buckets (both are fields of ctx); the bucket is cut into blocks of SIRAT_CHUNK read
 * pairs, which sirat_run_batches hands to work (compress block i in a workspace) and drain (write
 * it, in block order). The block boundaries do not depend on nslot, so neither do the output bytes.
 * Returns 0, or 1 with a message in msg.
 *
 * Algorithm: for b = 0, 1, ..., nbucket - 1 in turn, load bucket b (one bucket in memory at a
 * time, about SIRAT_BUCKET read pairs), shuffle its units by Fisher-Yates on the order stream of
 * bucket b (a fourth base seed jumped b times), number its read pairs consecutively after those of
 * buckets 0..b-1, and write them (work, drain). A unit is a read pair followed by its
 * optical copies (top bit of the record's first length set), so optical copies stay right after
 * their source; without optical copies the units are single read pairs.
 *
 * Why the result is a uniformly random order of the n units: in pass 2 each unit goes to an
 * independent uniform bucket among B, and here each bucket is permuted uniformly. For a fixed
 * target order sigma and bucket sizes (n_1, ..., n_B) summing to n, sigma is produced only if
 * the first n_1 units of sigma went to bucket 1, the next n_2 to bucket 2, and so on (probability
 * B^(-n)) and each bucket was put in the required order (probability prod_b 1/n_b!). Summing over
 * the size vectors, P(sigma) = sum B^(-n) prod_b 1/n_b!, which does not depend on sigma; hence all
 * n! orders are equally likely (and the sum equals 1/n! by the multinomial theorem).
 */
int sirat_bucket_final(int nbucket, char **bkname, uint64_t seed, int nslot, sirat_work_fn work, sirat_drain_fn drain, void *ctx, const sirat_bucket **bk, uint64_t *rno, char *msg)
{
	sirat_xo sb;
	int b;
	int bad = 0;
	sirat_xo_seed(&sb, seed ^ 0x2545f4914f6cdd1dULL);
	*rno = 0;
	for (b = 0; !bad && b < nbucket; b++)
	{
		sirat_xo g = sb;
		sirat_bucket cur = {NULL, 0, 0, NULL, NULL, 0, NULL};
		sirat_xo_jump(&sb);
		bad = sirat_bucket_load(bkname[b], &cur, msg) || sirat_bucket_order(&cur, &g, msg);
		if (!bad)
		{
			*bk = &cur;
			bad = sirat_run_batches((long long)((cur.n + SIRAT_CHUNK - 1) / SIRAT_CHUNK), nslot, work, drain, ctx, msg);
			*bk = NULL;
		}
		*rno += cur.n;
		sirat_bucket_free(&cur);
	}
	return bad;
}
