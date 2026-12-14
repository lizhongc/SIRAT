/*
 * fastq.c -- the FASTQ writer: read names, the name placeholder of the global order, and gzip
 * members.
 *
 * Every engine writes its records as text into per-workspace buffers and compresses each buffer
 * into a complete gzip member (sirat_gz_member); members are written in a fixed order, and a file
 * of concatenated members is a valid gzip file. Names are a deterministic function of the read's
 * output position, so no state is shared between chunks or threads. In the global read order the
 * position is not known when a record is made: it is written with the placeholder "@R" + 9 digits
 * (SIRAT_PH_LEN bytes, sirat_put_placeholder), which the final pass overwrites with the number or
 * replaces with the Illumina name.
 */

#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <zlib.h>
#include <R.h>
#include "SIRAT.h"

/* sirat_put_uint -- write v in decimal at p with at least width digits (left-padded with zeros);
   digits are produced least significant first into tmp, then copied in reverse. Returns the new end. */
char *sirat_put_uint(char *p, unsigned long long v, int width)
{
	char tmp[24];
	int n = 0;
	do
	{
		tmp[n++] = (char)('0' + v % 10);
		v /= 10;
	}
	while (v > 0);
	while (n < width)
	{
		tmp[n++] = '0';
	}
	while (n > 0)
	{
		*p++ = tmp[--n];
	}
	return p;
}

/* sirat_put_str -- copy the zero-terminated string s to p without its terminator; return the new end. */
char *sirat_put_str(char *p, const char *s)
{
	while (*s)
	{
		*p++ = *s++;
	}
	return p;
}

/*
 * sirat_lane -- the 0-based lane of the read pair at 0-based output position t: floor(t L / N),
 * with N = opt->n_frag read pairs and L = opt->lanes lanes (1 <= L <= 8 and L <= N, checked in R). The lanes differ in size by at most one read pair, so none is empty. t L < 2^64 since
 * t < N < 2^31.
 */
int sirat_lane(const sirat_read_opts *opt, unsigned long long t)
{
	return (int)(t * (unsigned long long)opt->lanes / (unsigned long long)opt->n_frag);
}

/*
 * sirat_put_illumina -- write the Illumina (Casava 1.8 style) name of the read pair at 0-based
 * output position t,
 *   @<instrument>:<run>:<flowcell>:<lane>:<tile>:<x>:<y>
 * (the " <read>:N:0:<index>" comment is added by sirat_put_illumina_comment). Returns the end of the
 * written text; no random draws.
 * Purpose: give every read pair a realistic, unique cluster position that is a deterministic
 * function of t alone, so names need no state shared between chunks and threads, and so that read
 * pairs adjacent in the output sit in adjacent wells of the flow cell (tools that flag optical
 * duplicates look for identical reads at nearby coordinates of the same tile).
 * Mapping from t to (lane, tile, x, y), with N = opt->n_frag read pairs and L = opt->lanes:
 *   1. Lanes. lane = sirat_lane(opt, t) = floor(t L / N) (printed 1-based); lane l starts at
 *      t = ceil(l N / L), and w = t - ceil(lane N / L) is the position within the lane. The lanes
 *      are filled in order and differ in size by at most one read pair, so none is empty; n_lane =
 *      ceil(N / L) is the size of the largest.
 *   2. Tiles. n_tiles = min(624, ceil(n_lane / 1000)) tiles per lane, the fewest that hold at most
 *      1000 read pairs each, capped at the 624 tiles of a NovaSeq-like flow cell (beyond that tiles
 *      hold more). n_tile = ceil(n_lane / n_tiles) read pairs per tile; tile index ti =
 *      floor(w / n_tile) and k = w mod n_tile is the position within the tile. The tile index is
 *      printed in the flow cell's surface/swath/tile numbering,
 *        tile = 1000 * surface + 100 * swath + number,
 *        surface = floor(ti / 312) + 1 (1-2), swath = floor((ti mod 312) / 78) + 1 (1-4),
 *        number = (ti mod 78) + 1 (01-78),
 *      so ti = 0..623 maps to 1101..1178, 1201, ..., 2478 (312 = 4 swaths x 78 tiles per surface).
 *   3. Wells. The n_tile wells of a tile form a grid of ncol columns and nrow = ceil(n_tile / ncol)
 *      rows spread over x in [1000, 32000) and y in [1000, 37000), a 31000 x 36000 area. The column
 *      spacing is dx = 31000 / ncol and the row spacing dy = 36000 / nrow; choosing
 *        ncol = ceil(sqrt(n_tile * 31 / 36))
 *      makes ncol / nrow about 31 / 36, so that dx and dy are about equal (both about
 *      sqrt(31000 * 36000 / n_tile)). Position k goes to row = floor(k / ncol) and column
 *      k mod ncol; odd rows are traversed right to left (col = ncol - 1 - col, snake order) and
 *      shifted right by half a well, which gives the staggered hexagonal packing of patterned flow
 *      cells. Then
 *        x = round(1000 + (col + 0.5 * (row mod 2)) * dx),   y = round(1000 + row * dy).
 *      Snake order makes consecutive k neighbouring wells, also across the end of a row (the next
 *      row starts at the same end, half a well across), so an optical copy written right after its
 *      source lands next to it whenever both are on the same tile.
 * The map from t to (lane, tile, row, col) is one to one, and so are the rounded coordinates while
 * dx and dy exceed 1, i.e. while a tile holds fewer than about 10^9 read pairs: names are unique.
 */
char *sirat_put_illumina(char *p, const sirat_read_opts *opt, unsigned long long t)
{
	unsigned long long L = (unsigned long long)opt->lanes;
	unsigned long long N = (unsigned long long)opt->n_frag;
	unsigned long long nlane = (N + L - 1) / L;
	unsigned long long ntiles = (nlane + 999) / 1000 < 624 ? (nlane + 999) / 1000 : 624;
	unsigned long long ntile = (nlane + ntiles - 1) / ntiles;
	unsigned long long lane = (unsigned long long)sirat_lane(opt, t);
	unsigned long long within = t - (lane * N + L - 1) / L;
	unsigned long long ti = within / ntile;
	unsigned long long k = within % ntile;
	unsigned long long ncol = (unsigned long long)ceil(sqrt((double)ntile * 31.0 / 36.0));
	/* n_frag >= lanes >= 1 (R checks library.size >= 1 and lanes <= library.size), so nlane, ntiles
	   and ntile are at least 1 and so are ncol and nrow */
	unsigned long long nrow = (ntile + ncol - 1) / ncol;
	unsigned long long row = k / ncol;
	unsigned long long col = k % ncol;
	double dx = 31000.0 / (double)ncol;
	double dy = 36000.0 / (double)nrow;
	if (row % 2 == 1)
	{
		col = ncol - 1 - col;
	}
	*p++ = '@';
	p = sirat_put_str(p, opt->instrument);
	*p++ = ':';
	p = sirat_put_uint(p, (unsigned long long)opt->run, 1);
	*p++ = ':';
	p = sirat_put_str(p, opt->flowcell);
	*p++ = ':';
	p = sirat_put_uint(p, lane + 1, 1);
	*p++ = ':';
	p = sirat_put_uint(p, (ti / 312 + 1) * 1000 + (ti % 312) / 78 * 100 + 100 + ti % 78 + 1, 1);
	*p++ = ':';
	p = sirat_put_uint(p, (unsigned long long)floor(1000 + ((double)col + 0.5 * (double)(row % 2)) * dx + 0.5), 1);
	*p++ = ':';
	p = sirat_put_uint(p, (unsigned long long)floor(1000 + (double)row * dy + 0.5), 1);
	return p;
}

/*
 * sirat_put_illumina_comment -- write the Casava 1.8 comment " <read>:N:0:<index>" at p: readno is
 * 1 for R1, 2 for R2, 3 for an index read I1; N = the read passed the chastity filter; 0 = not a
 * control read; index = the sample index sequence opt->index. Returns the new end.
 */
char *sirat_put_illumina_comment(char *p, const sirat_read_opts *opt, int readno)
{
	*p++ = ' ';
	p = sirat_put_uint(p, (unsigned long long)readno, 1);
	p = sirat_put_str(p, ":N:0:");
	return sirat_put_str(p, opt->index);
}

/*
 * sirat_gz_member -- compress in[0..inlen-1] into one complete, self-contained gzip member
 * (header, deflate data, CRC-32 and length trailer) in out[0..outcap-1].
 * Input: zsv, a z_stream * initialised by deflateInit2 with a gzip wrapper (passed as void *
 * because SIRAT.h does not include zlib.h); it is reset first, so one stream serves many members.
 * The caller makes outcap at least deflateBound of the input size, so a single deflate call with
 * Z_FINISH completes the member.
 * Returns 0, or 1 if the reset or deflate failed. Side effect: *outlen = bytes written.
 * The compressed bytes depend only on the input, the zlib version and the stream parameters, so a
 * chunk's member is reproducible; members are later concatenated, which gzip readers decode as
 * the concatenation of their contents.
 */
int sirat_gz_member(void *zsv, const char *in, size_t inlen, unsigned char *out, size_t outcap, size_t *outlen)
{
	z_stream *zs = (z_stream *)zsv;
	int ret;
	if (deflateReset(zs) != Z_OK)
	{
		return 1;
	}
	zs->next_in = (Bytef *)in;
	zs->avail_in = (uInt)inlen;
	zs->next_out = out;
	zs->avail_out = (uInt)outcap;
	ret = deflate(zs, Z_FINISH);
	if (ret != Z_STREAM_END)
	{
		return 1;
	}
	*outlen = outcap - zs->avail_out;
	return 0;
}

/*
 * sirat_put_placeholder -- write the simple read name "@R" + rno zero-padded to 9 digits at p, the
 * SIRAT_PH_LEN-byte name every record carries until the global-order final pass renames it.
 * Returns the new end. rno must be below 10^9 (R limits the library size to 999999999).
 */
char *sirat_put_placeholder(char *p, unsigned long long rno)
{
	*p++ = '@';
	*p++ = 'R';
	return sirat_put_uint(p, rno, 9);
}

/*
 * sirat_put_readname -- write the name of read pair rno at p and return the new end: its Illumina
 * name with Illumina names, unless placeholder is 1 (global order, position not known yet); else
 * "@R" + rno in 9 digits (SIRAT_PH_LEN bytes).
 */
char *sirat_put_readname(char *p, const sirat_read_opts *opt, unsigned long long rno, int placeholder)
{
	if (opt->illumina && !placeholder)
	{
		return sirat_put_illumina(p, opt, rno);
	}
	return sirat_put_placeholder(p, rno);
}

/*
 * sirat_put_name -- the read name of read pair rno (into name) and its truth (into name or tail).
 * Inputs: opt, the read options (illumina, truth); rno, the 0-based output position; placeholder,
 * 1 in the global order, where the position is not known yet; t, the truth of the pair (used only
 * with opt->truth); umi, the UMI as sequenced for the header placement (NULL: none).
 * Outputs: name and tail, zero-terminated; no draws.
 *   name: the Illumina name of rno (Illumina names, chunk order) or "@R" + rno in 9 digits (simple
 *         names, and the placeholder of the global order, SIRAT_PH_LEN bytes); with simple names and
 *         truth followed by ":<tx>:<p1 + 1>:<p2 + 1>:<F>[:<src>:<cls>][:m<molecule>]"; then
 *         "_<UMI>" when umi is given;
 *   tail: with Illumina names and truth the comment " tx=<tx>;p1=..;p2=..;f=<F>[;src=<src>;cls=<cls>]
 *         [;m=<molecule>][;opt=1]", which sirat_put_record writes after the Illumina comment;
 *         otherwise empty.
 * The source fields appear when t->sname is not NULL, the molecule field when t->hasmol.
 */
void sirat_put_name(char *name, char *tail, const sirat_read_opts *opt, unsigned long long rno, int placeholder, const sirat_truth *t, const char *umi)
{
	char *np = sirat_put_readname(name, opt, rno, placeholder);
	char *tp = tail;
	if (opt->truth && opt->illumina)
	{
		tp = sirat_put_str(tp, " tx=");
		tp = sirat_put_str(tp, t->tname);
		tp = sirat_put_str(tp, ";p1=");
		tp = sirat_put_uint(tp, (unsigned long long)(t->p1 + 1), 1);
		tp = sirat_put_str(tp, ";p2=");
		tp = sirat_put_uint(tp, (unsigned long long)(t->p2 + 1), 1);
		tp = sirat_put_str(tp, ";f=");
		tp = sirat_put_uint(tp, (unsigned long long)t->flen, 1);
		if (t->sname != NULL)
		{
			tp = sirat_put_str(tp, ";src=");
			tp = sirat_put_str(tp, t->sname);
			tp = sirat_put_str(tp, ";cls=");
			tp = sirat_put_uint(tp, (unsigned long long)t->fcls, 1);
		}
		if (t->hasmol)
		{
			tp = sirat_put_str(tp, ";m=");
			tp = sirat_put_uint(tp, t->molid, 1);
		}
		if (t->optical)
		{
			tp = sirat_put_str(tp, ";opt=1");
		}
	}
	else if (opt->truth)
	{
		*np++ = ':';
		np = sirat_put_str(np, t->tname);
		*np++ = ':';
		np = sirat_put_uint(np, (unsigned long long)(t->p1 + 1), 1);
		*np++ = ':';
		np = sirat_put_uint(np, (unsigned long long)(t->p2 + 1), 1);
		*np++ = ':';
		np = sirat_put_uint(np, (unsigned long long)t->flen, 1);
		if (t->sname != NULL)
		{
			*np++ = ':';
			np = sirat_put_str(np, t->sname);
			*np++ = ':';
			np = sirat_put_uint(np, (unsigned long long)t->fcls, 1);
		}
		if (t->hasmol)
		{
			*np++ = ':';
			*np++ = 'm';
			np = sirat_put_uint(np, t->molid, 1);
		}
	}
	if (umi != NULL)
	{
		*np++ = '_';
		np = sirat_put_str(np, umi);
	}
	*np = 0;
	*tp = 0;
}

/*
 * sirat_put_record -- write one four-line FASTQ record at p and return its end.
 * Inputs: opt, the read options; name, the read name; readno, the Illumina read number (1 = R1,
 * 2 = R2, 3 = I1); tail, the truth comment (may be empty); seq and qual, the len bases and
 * qualities. With Illumina names the name is followed by the comment " <readno>:N:0:<index>" and
 * the tail; with simple names both are left out (the truth is in the name). The caller makes sure
 * the buffer has room.
 */
char *sirat_put_record(char *p, const sirat_read_opts *opt, const char *name, int readno, const char *tail, const char *seq, const char *qual, int len)
{
	p = sirat_put_str(p, name);
	if (opt->illumina)
	{
		p = sirat_put_illumina_comment(p, opt, readno);
		p = sirat_put_str(p, tail);
	}
	*p++ = '\n';
	memcpy(p, seq, len);
	p += len;
	*p++ = '\n';
	*p++ = '+';
	*p++ = '\n';
	memcpy(p, qual, len);
	p += len;
	*p++ = '\n';
	return p;
}

/*
 * sirat_fq_init -- set up the output buffer b (zeroed by the caller): a deflate stream with a gzip
 * wrapper at compression level level, and a text buffer of rawcap[f] bytes for each stream f < nf
 * (none when rawcap[f] is 0). Must be called outside parallel regions (R's allocator). Returns 0,
 * or 1 if gzip cannot be initialised; b is then still safe to pass to sirat_fq_free.
 */
int sirat_fq_init(sirat_fqbuf *b, int level, const size_t *rawcap, int nf)
{
	z_stream *zs = R_Calloc(1, z_stream);
	int f;
	b->zs = zs;
	b->zs_ok = deflateInit2(zs, level, Z_DEFLATED, 15 + 16, 8, Z_DEFAULT_STRATEGY) == Z_OK;
	for (f = 0; f < nf; f++)
	{
		b->rawcap[f] = rawcap[f];
		if (rawcap[f] > 0)
		{
			b->raw[f] = R_Calloc(rawcap[f], char);
		}
	}
	return !b->zs_ok;
}

/* sirat_fq_free -- release the buffers and the deflate stream of b. */
void sirat_fq_free(sirat_fqbuf *b)
{
	int f;
	if (b->zs_ok)
	{
		deflateEnd((z_stream *)b->zs);
	}
	if (b->zs != NULL)
	{
		R_Free(b->zs);
	}
	for (f = 0; f < SIRAT_NOUT; f++)
	{
		free(b->gz[f]);
		free(b->seg[f]);
		if (b->raw[f] != NULL)
		{
			R_Free(b->raw[f]);
		}
	}
}

/* sirat_fq_reset -- empty every text buffer, gzip buffer and segment list of b (start of a chunk or block). */
void sirat_fq_reset(sirat_fqbuf *b)
{
	int f;
	for (f = 0; f < SIRAT_NOUT; f++)
	{
		b->rawlen[f] = 0;
		b->gzlen[f] = 0;
		b->nseg[f] = 0;
	}
}

/*
 * sirat_fq_flush -- compress the text buffer of stream f into one complete gzip member appended to
 * b->gz[f], and record its byte range as a segment of lane b->curlane, so that sirat_fq_write sends
 * it to that lane's file (a concatenation of gzip members is a valid gzip file). Empties the text
 * buffer; does nothing if it is empty. The gzip buffer and the segment list grow by doubling.
 * Where members end is part of the output bytes: each engine calls this at fixed points of its
 * read order (end of a chunk, every SIRAT_CHUNK reads, a lane change). Returns 0, 1 (out of memory)
 * or 2 (gzip failure).
 */
int sirat_fq_flush(sirat_fqbuf *b, int f)
{
	size_t need;
	size_t got;
	sirat_seg *s;
	if (b->rawlen[f] == 0)
	{
		return 0;
	}
	need = b->gzlen[f] + deflateBound((z_stream *)b->zs, (uLong)b->rawlen[f]) + 64;
	if (sirat_grow_bytes(&b->gz[f], &b->gzcap[f], need))
	{
		return 1;
	}
	if (b->nseg[f] == b->segcap[f])
	{
		int nc = b->segcap[f] > 0 ? 2 * b->segcap[f] : 64;
		sirat_seg *q = realloc(b->seg[f], (size_t)nc * sizeof(sirat_seg));
		if (q == NULL)
		{
			return 1;
		}
		b->seg[f] = q;
		b->segcap[f] = nc;
	}
	if (sirat_gz_member(b->zs, b->raw[f], b->rawlen[f], b->gz[f] + b->gzlen[f], b->gzcap[f] - b->gzlen[f], &got))
	{
		return 2;
	}
	s = &b->seg[f][b->nseg[f]];
	s->lane = b->curlane;
	s->off = b->gzlen[f];
	s->len = got;
	b->nseg[f]++;
	b->gzlen[f] += got;
	b->rawlen[f] = 0;
	return 0;
}

/* sirat_fq_flush_reads -- sirat_fq_flush for the read streams R1, R2 and I1 (empty ones are skipped). Returns as sirat_fq_flush. */
int sirat_fq_flush_reads(sirat_fqbuf *b)
{
	int f;
	int ret;
	for (f = 0; f < 3; f++)
	{
		ret = sirat_fq_flush(b, f);
		if (ret)
		{
			return ret;
		}
	}
	return 0;
}

/*
 * sirat_fq_write -- append the gzip segments of streams f0 <= f < nf of b, in the order they were
 * made, to the files of their lanes, out[lane][f] (skipped when NULL: the stream is not written).
 * Called by the main thread only, in chunk (or block) order, which fixes the order of the bytes in
 * each file. Returns 0, or 1 with a message in msg.
 */
int sirat_fq_write(const sirat_fqbuf *b, int f0, int nf, FILE ***out, char *msg)
{
	int f;
	int k;
	for (f = f0; f < nf; f++)
	{
		for (k = 0; k < b->nseg[f]; k++)
		{
			const sirat_seg *s = &b->seg[f][k];
			FILE *fp = out[s->lane][f];
			if (fp != NULL && fwrite(b->gz[f] + s->off, 1, s->len, fp) != s->len)
			{
				snprintf(msg, SIRAT_MSG_LEN, "cannot write the output file");
				return 1;
			}
		}
	}
	return 0;
}
