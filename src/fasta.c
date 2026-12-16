#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <zlib.h>
#include <R.h>
#include "SIRAT.h"

int sirat_read_line(void *fp, sirat_line *ln)
{
	int used = 0;
	if (ln->cap < 2)
	{
		ln->cap = 4096;
		ln->buf = R_Realloc(ln->buf, ln->cap, char);
	}
	ln->buf[0] = 0;
	while (1)
	{
		if (gzgets((gzFile)fp, ln->buf + used, ln->cap - used) == NULL)
		{
			break;
		}
		used += (int)strlen(ln->buf + used);
		if (used > 0 && ln->buf[used - 1] == '\n')
		{
			break;
		}
		if (used < ln->cap - 1)
		{
			break;
		}
		ln->cap *= 2;
		ln->buf = R_Realloc(ln->buf, ln->cap, char);
	}
	if (used == 0)
	{
		return -1;
	}
	while (used > 0 && (ln->buf[used - 1] == '\n' || ln->buf[used - 1] == '\r'))
	{
		used--;
	}
	ln->buf[used] = 0;
	return used;
}

static void reserve(sirat_fasta *fa, int need)
{
	int cap = fa->cap;
	if (need <= cap)
	{
		return;
	}
	cap = cap ? cap : 1024;
	while (cap < need)
	{
		cap *= 2;
	}
	fa->name = R_Realloc(fa->name, cap, char *);
	fa->seq = R_Realloc(fa->seq, cap, char *);
	fa->len = R_Realloc(fa->len, cap, int);
	fa->cap = cap;
}

static void grow(sirat_fasta *fa)
{
	reserve(fa, fa->n + 1);
}

static int cmp_name(const void *a, const void *b)
{
	return strcmp(*(char * const *)a, *(char * const *)b);
}

static int finish(sirat_fasta *fa, int seqlen, char *msg)
{
	int k = fa->n - 1;
	if (seqlen < 1)
	{
		snprintf(msg, SIRAT_MSG_LEN, "the FASTA record '%s' has no sequence", fa->name[k]);
		return 1;
	}
	fa->len[k] = seqlen;
	fa->seq[k] = R_Realloc(fa->pend, seqlen + 1, char);
	fa->pend = NULL;
	fa->seq[k][seqlen] = 0;
	return 0;
}

static int header_line(char *ln, int len, int simplify)
{
	int k;
	while (len > 1 && (ln[len - 1] == ' ' || ln[len - 1] == '\t'))
	{
		len--;
	}
	ln[len] = 0;
	if (simplify)
	{
		for (k = 1; k < len; k++)
		{
			if (ln[k] == '|' || ln[k] == ' ' || ln[k] == '\t')
			{
				ln[k] = 0;
				return k;
			}
		}
	}
	return len;
}

static int close_input(sirat_fasta *fa)
{
	int z = Z_OK;
	if (fa->fp != NULL)
	{
		z = gzclose((gzFile)fa->fp);
		fa->fp = NULL;
	}
	R_Free(fa->ln.buf);
	fa->ln.cap = 0;
	R_Free(fa->pend);
	return z;
}

static int is_shares(const char *ln)
{
	return strncmp(ln, ">#shares ", 9) == 0;
}

int sirat_fasta_read(const char *path, int simplify, sirat_fasta *fa, char *msg)
{
	char *line;
	int seqlen = 0;
	int seqcap = 0;
	int len;
	int k;
	int bad = 0;
	int open = 0;
	int comment = 0;
	char **sorted;

	memset(fa, 0, sizeof(sirat_fasta));
	fa->fp = gzopen(path, "rb");
	if (fa->fp == NULL)
	{
		snprintf(msg, SIRAT_MSG_LEN, "cannot open the FASTA file '%s'", path);
		return 1;
	}
	while (!bad && (len = sirat_read_line(fa->fp, &fa->ln)) >= 0)
	{
		line = fa->ln.buf;
		if (len == 0)
		{
			continue;
		}
		if (line[0] == '>')
		{
			if (open)
			{
				bad = finish(fa, seqlen, msg);
				seqlen = 0;
				seqcap = 0;
				open = 0;
				if (bad)
				{
					break;
				}
			}
			comment = is_shares(line);
			if (comment)
			{
				continue;
			}
			header_line(line, len, simplify);
			if (line[1] == 0)
			{
				snprintf(msg, SIRAT_MSG_LEN, "every transcript needs a name");
				bad = 1;
				break;
			}
			grow(fa);
			fa->name[fa->n] = R_Calloc(strlen(line + 1) + 1, char);
			strcpy(fa->name[fa->n], line + 1);
			fa->seq[fa->n] = NULL;
			fa->len[fa->n] = 0;
			fa->n++;
			open = 1;
		}
		else
		{
			if (comment)
			{
				continue;
			}
			if (fa->n == 0)
			{
				snprintf(msg, SIRAT_MSG_LEN, "the FASTA file does not start with a '>' header line");
				bad = 1;
				break;
			}
			if (seqlen + len + 1 > seqcap)
			{
				seqcap = 2 * (seqlen + len + 1);
				fa->pend = R_Realloc(fa->pend, seqcap, char);
			}
			for (k = 0; k < len; k++)
			{
				int c = toupper((unsigned char)line[k]);
				if (!isalpha(c))
				{
					continue;
				}
				if (c == 'U')
				{
					c = 'T';
				}
				else if (c != 'A' && c != 'C' && c != 'G' && c != 'T')
				{
					c = 'N';
				}
				fa->pend[seqlen++] = (char)c;
			}
		}
	}
	if (!bad)
	{
		int zerr;
		gzerror(fa->fp, &zerr);
		if (zerr != Z_OK)
		{
			snprintf(msg, SIRAT_MSG_LEN, "the FASTA file '%s' is truncated or corrupt", path);
			bad = 1;
		}
	}
	if (!bad && fa->n == 0)
	{
		snprintf(msg, SIRAT_MSG_LEN, "no transcript found in the FASTA file '%s'", path);
		bad = 1;
	}
	if (!bad && open)
	{
		bad = finish(fa, seqlen, msg);
	}
	if (close_input(fa) != Z_OK && !bad)
	{
		snprintf(msg, SIRAT_MSG_LEN, "the FASTA file '%s' is truncated or corrupt", path);
		bad = 1;
	}
	if (!bad)
	{
		sorted = R_Calloc(fa->n, char *);
		for (k = 0; k < fa->n; k++)
		{
			sorted[k] = fa->name[k];
		}
		qsort(sorted, fa->n, sizeof(char *), cmp_name);
		for (k = 1; k < fa->n; k++)
		{
			if (strcmp(sorted[k - 1], sorted[k]) == 0)
			{
				snprintf(msg, SIRAT_MSG_LEN, "duplicate sequence name was found: '%s'", sorted[k]);
				bad = 1;
				break;
			}
		}
		R_Free(sorted);
	}
	if (bad)
	{
		sirat_fasta_free(fa);
	}
	return bad;
}

int sirat_fasta_headers(const char *path, sirat_fasta *fa, char *msg)
{
	char *line;
	int len;
	int k;
	int bad = 0;
	int zerr;

	memset(fa, 0, sizeof(sirat_fasta));
	fa->fp = gzopen(path, "rb");
	if (fa->fp == NULL)
	{
		snprintf(msg, SIRAT_MSG_LEN, "cannot open the FASTA file '%s'", path);
		return 1;
	}
	while ((len = sirat_read_line(fa->fp, &fa->ln)) >= 0)
	{
		line = fa->ln.buf;
		if (len == 0)
		{
			continue;
		}
		if (line[0] == '>')
		{
			len = header_line(line, len, 0);
			grow(fa);
			fa->name[fa->n] = R_Calloc(len, char);
			strcpy(fa->name[fa->n], line + 1);
			fa->seq[fa->n] = NULL;
			fa->len[fa->n] = 0;
			fa->n++;
		}
		else if (fa->n == 0)
		{
			snprintf(msg, SIRAT_MSG_LEN, "the FASTA file does not start with a '>' header line");
			bad = 1;
			break;
		}
		else
		{
			for (k = 0; k < len; k++)
			{
				if (isalpha((unsigned char)line[k]))
				{
					fa->len[fa->n - 1]++;
				}
			}
		}
	}
	gzerror(fa->fp, &zerr);
	if (!bad && zerr != Z_OK)
	{
		snprintf(msg, SIRAT_MSG_LEN, "the FASTA file '%s' is truncated or corrupt", path);
		bad = 1;
	}
	if (close_input(fa) != Z_OK && !bad)
	{
		snprintf(msg, SIRAT_MSG_LEN, "the FASTA file '%s' is truncated or corrupt", path);
		bad = 1;
	}
	if (!bad && fa->n == 0)
	{
		snprintf(msg, SIRAT_MSG_LEN, "no header found in the FASTA file '%s'", path);
		bad = 1;
	}
	if (bad)
	{
		sirat_fasta_free(fa);
	}
	return bad;
}

void sirat_fasta_append(sirat_fasta *dst, sirat_fasta *src)
{
	int k;
	reserve(dst, dst->n + src->n);
	for (k = 0; k < src->n; k++)
	{
		dst->name[dst->n] = src->name[k];
		dst->seq[dst->n] = src->seq[k];
		dst->len[dst->n] = src->len[k];
		dst->n++;
	}
	R_Free(src->name);
	R_Free(src->seq);
	R_Free(src->len);
	memset(src, 0, sizeof(sirat_fasta));
}

typedef struct
{
	const char *seq;
	int k;
} seq_idx;

static int cmp_seq(const void *a, const void *b)
{
	const seq_idx *x = a;
	const seq_idx *y = b;
	int c = strcmp(x->seq, y->seq);
	if (c != 0)
	{
		return c;
	}
	return x->k - y->k;
}

void sirat_fasta_first(const sirat_fasta *fa, int *first)
{
	seq_idx *sorted = R_Calloc(fa->n, seq_idx);
	int k;
	for (k = 0; k < fa->n; k++)
	{
		sorted[k].seq = fa->seq[k];
		sorted[k].k = k;
	}
	qsort(sorted, fa->n, sizeof(seq_idx), cmp_seq);
	for (k = 0; k < fa->n; k++)
	{
		if (k > 0 && strcmp(sorted[k - 1].seq, sorted[k].seq) == 0)
		{
			first[sorted[k].k] = first[sorted[k - 1].k];
		}
		else
		{
			first[sorted[k].k] = sorted[k].k;
		}
	}
	R_Free(sorted);
}

void sirat_fasta_free(sirat_fasta *fa)
{
	int k;
	close_input(fa);
	for (k = 0; k < fa->n; k++)
	{
		R_Free(fa->name[k]);
		R_Free(fa->seq[k]);
	}
	R_Free(fa->name);
	R_Free(fa->seq);
	R_Free(fa->len);
	memset(fa, 0, sizeof(sirat_fasta));
}
