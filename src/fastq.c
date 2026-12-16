#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#include <zlib.h>
#include <R.h>
#include "SIRAT.h"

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

char *sirat_put_str(char *p, const char *s)
{
	while (*s)
	{
		*p++ = *s++;
	}
	return p;
}

int sirat_lane(const sirat_read_opts *opt, unsigned long long t)
{
	return (int)(t * (unsigned long long)opt->lanes / (unsigned long long)opt->n_frag);
}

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

char *sirat_put_illumina_comment(char *p, const sirat_read_opts *opt, int readno)
{
	*p++ = ' ';
	p = sirat_put_uint(p, (unsigned long long)readno, 1);
	p = sirat_put_str(p, ":N:0:");
	return sirat_put_str(p, opt->index);
}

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

char *sirat_put_placeholder(char *p, unsigned long long rno)
{
	*p++ = '@';
	*p++ = 'R';
	return sirat_put_uint(p, rno, 9);
}

char *sirat_put_readname(char *p, const sirat_read_opts *opt, unsigned long long rno, int placeholder)
{
	if (opt->illumina && !placeholder)
	{
		return sirat_put_illumina(p, opt, rno);
	}
	return sirat_put_placeholder(p, rno);
}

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
