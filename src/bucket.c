#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <R.h>
#include "SIRAT.h"

int sirat_bucket_count(uint64_t N)
{
	uint64_t nbk = (N + SIRAT_BUCKET - 1) / SIRAT_BUCKET;
	return nbk < 1 ? 1 : (nbk > 512 ? 512 : (int)nbk);
}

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

static size_t pair_bytes(const unsigned char *p)
{
	uint32_t hdr[3];
	memcpy(hdr, p, sizeof(hdr));
	return sizeof(hdr) + (hdr[0] & 0x7fffffffu) + hdr[1] + hdr[2];
}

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

const unsigned char *sirat_bucket_pair(const sirat_bucket *bk, size_t k, uint32_t hdr[3])
{
	const unsigned char *src = bk->buf + bk->ord[k];
	memcpy(hdr, src, 3 * sizeof(uint32_t));
	hdr[0] &= 0x7fffffffu;
	return src + 3 * sizeof(uint32_t);
}

void sirat_bucket_free(sirat_bucket *bk)
{
	free(bk->buf);
	free(bk->offs);
	free(bk->unit);
	free(bk->ord);
}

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
