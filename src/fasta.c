/*
 * fasta.c -- read a transcript FASTA file (plain or gzipped) into memory.
 *
 * Role in the simulator. The whole transcriptome is held in memory as one sirat_fasta: names in
 * file order, upper-cased sequences and their lengths. The lengths feed the fragment sampler
 * (fragment.c), the sequences are what fragments, reads and GC fractions are cut from, and the names
 * label the transcripts in the output. sirat_fasta_first finds transcripts with identical
 * sequences, whose fragments cannot be told apart.
 *
 * Format accepted:
 *   - a header line starts with '>'; trailing spaces and tabs are removed; the name is the rest of
 *     the line, or, with simplify, the part before the first space, tab or '|' (e.g.
 *     ">ENST0001.1|ENSG...|..." gives "ENST0001.1");
 *   - a header line starting with ">#shares " is the shares line of a background file and is
 *     skipped, with any lines under it; any other header, ">#..." included, starts a record;
 *   - all following non-header lines up to the next header are concatenated into the sequence;
 *     letters are upper-cased, U is read as T and any other letter but A, C, G, T, N (IUPAC codes)
 *     as N, and characters that are not letters (gaps, '*', spaces) are dropped;
 *   - lines may have any length; trailing carriage returns (Windows line ends), blank lines and a
 *     missing final newline are accepted;
 *   - errors: a file that cannot be opened, text before the first header, an empty name, a
 *     transcript without sequence, no transcript at all, or a name used twice.
 * gzopen reads uncompressed files transparently, so one code path serves both.
 *
 * Memory. While a file is read, the open gzFile, the line buffer and the sequence of the open
 * transcript are held in the sirat_fasta itself (fp, ln, pend), not in locals, so that
 * sirat_fasta_free releases them too. An R allocation that fails (R_Calloc, R_Realloc) jumps out
 * of the reader; the entry points in R_exports.c then free the sirat_fasta (run_held), and nothing
 * leaks.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <ctype.h>
#include <zlib.h>
#include <R.h>
#include "SIRAT.h"

/*
 * sirat_read_line -- read one line of any length from a (possibly gzipped) file.
 * Input: fp, a gzFile passed as void *; ln, a line buffer that is grown as needed (start with
 * {NULL, 0}; the caller frees ln->buf).
 * Return: the line length after removing all trailing '\n' and '\r' characters (0 for a blank
 * line), or -1 at end of file.
 * Side effect: ln->buf holds the zero-terminated line; ln->buf and ln->cap may be reallocated.
 * Method: gzgets fills the free part of the buffer and stops after a newline or when the buffer is
 * full. The line is complete when it ends with '\n', or when gzgets stopped before filling the
 * buffer (end of file without a final newline). Otherwise the buffer was too small: its capacity is
 * doubled (starting from 4096) and reading continues where it stopped, so a line of n characters
 * costs O(n) time in total.
 */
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

/*
 * reserve -- make room for at least need transcripts in fa: the capacity of the name, sequence and
 * length arrays is doubled (first 1024) until it reaches need, so n transcripts cost O(n) copying
 * overall. fa->cap is updated only after all three arrays have grown, so an allocation error that
 * jumps out leaves fa consistent (each array holds at least fa->cap >= fa->n entries).
 */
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

/* grow -- make room for at least one more transcript in fa (reserve). */
static void grow(sirat_fasta *fa)
{
	reserve(fa, fa->n + 1);
}

/* qsort comparison of two name pointers (strcmp order), used to find duplicated names. */
static int cmp_name(const void *a, const void *b)
{
	return strcmp(*(char * const *)a, *(char * const *)b);
}

/*
 * finish -- close the last transcript fa->n - 1: take over the sequence collected in fa->pend
 * (seqlen characters), shrink it to seqlen + 1 bytes and zero-terminate it.
 * Return: 0, or 1 with a message in msg if the transcript has no sequence.
 * On success the buffer moves from fa->pend to fa->seq and fa->pend becomes NULL, so the caller
 * starts a new buffer for the next transcript; on failure it stays in fa->pend (freed with fa).
 */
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

/*
 * header_line -- prepare the header line in ln (starting with '>', len characters): remove trailing
 * spaces and tabs and, with simplify, cut it at the first space, tab or '|' after the '>'.
 * Return: the new length.
 */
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

/*
 * close_input -- end the reading of fa: close fa->fp and release the line buffer and any pending
 * sequence (all may be empty). Return: the result of gzclose (Z_OK when no file was open).
 */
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

/* is_shares -- whether the header line ln is the shares line of a background file. */
static int is_shares(const char *ln)
{
	return strncmp(ln, ">#shares ", 9) == 0;
}

/*
 * sirat_fasta_read -- read all transcripts of a FASTA file.
 * Input: path, a plain or gzipped FASTA file; simplify, nonzero to cut each name at the first
 * space, tab or '|'.
 * Output: fa filled with n transcripts in file order. Return 0 on success, otherwise 1 with an
 * error message in msg; on failure fa is freed and left empty.
 * Method: a single pass over the lines (sirat_read_line).
 *   - Blank lines are skipped.
 *   - A header line closes the open transcript (finish), if any, and opens a new one, except the
 *     ">#shares " line, which leaves no transcript open, so that the lines under it are skipped.
 *     Trailing spaces and tabs are removed, and with simplify the header is cut at the first space,
 *     tab or '|' after the '>' (header_line); the name is the text after '>' and must not be empty
 *     (a header "> x" is therefore an error when simplified).
 *   - Any other line is upper-cased and appended to the sequence buffer, which grows to twice the
 *     needed size when full (amortised linear time).
 *   - At end of file the last transcript is closed; a zlib error (a truncated or corrupt gzip
 *     file) at the end of input or at gzclose is an error.
 * Unique names: copies of the name pointers are sorted with qsort, so equal names become
 * neighbours, and one pass over neighbouring pairs finds any duplicate in O(n log n) comparisons
 * without a hash table; the first duplicate found is named in msg.
 */
int sirat_fasta_read(const char *path, int simplify, sirat_fasta *fa, char *msg)
{
	char *line;
	int seqlen = 0;
	int seqcap = 0;
	int len;
	int k;
	int bad = 0;
	int open = 0;           /* a transcript is open (its sequence lines follow) */
	int comment = 0;        /* under the ">#shares " line */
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
			/* bases: upper case; A, C, G, T, N kept, U read as T, any other letter (IUPAC codes)
			   as N; characters that are not letters (gaps '-', '.', '*', spaces) are dropped */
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
		/* end of input also comes from a read error, such as a gzip stream cut short or a bad CRC */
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

/*
 * sirat_fasta_headers -- the header lines and sequence lengths of a FASTA file, without keeping
 * the sequences (simBulk reads the shares and the record descriptions of a background file).
 * Input: path, a plain or gzipped FASTA file.
 * Output: fa with n records in file order: name[k] the header line after '>' without trailing
 * spaces and tabs (the ">#shares " line included, with length 0), len[k] the number of bases under
 * it (letters, as kept by sirat_fasta_read), seq[k] NULL.
 * Return 0, or 1 with a message in msg (file not readable, text before the first header,
 * truncated or corrupt file, no header); on failure fa is freed.
 */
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

/*
 * sirat_fasta_append -- move the records of src to the end of dst (the background records of
 * simBulk after the transcripts); names and sequences are moved, not copied, and src is left empty.
 * The room in dst is reserved before any record moves, so an allocation error leaves every record in
 * exactly one of the two tables (each is freed once).
 */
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

/* A sequence with its transcript index, so that the index survives the sort. */
typedef struct
{
	const char *seq;
	int k;
} seq_idx;

/* qsort comparison by sequence (strcmp order), then by index, so that equal sequences form one
   run ordered by transcript index. */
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

/*
 * sirat_fasta_first -- find transcripts with identical sequences.
 * Input: fa, transcripts read by sirat_fasta_read.
 * Output: first[k], 0-based, for k = 0..fa->n - 1: the smallest index j with seq[j] identical to
 * seq[k] (k itself when the sequence is unique). Two transcripts have identical sequences exactly
 * when their first[] values agree.
 * Method, without hashing: sort the pairs (sequence, index) by sequence and then by index, so
 * identical sequences form one run whose first element has the smallest index. Walking the sorted
 * list, an element equal to its predecessor inherits the predecessor's first[], which by induction
 * is the index of the run's first element; an element that differs starts a new run and gets its
 * own index. Cost: O(n log n) string comparisons, each at most as long as the shorter sequence.
 */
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

/*
 * sirat_fasta_free -- release everything allocated by sirat_fasta_read or sirat_fasta_headers,
 * including the reading state of a read that was interrupted by an R error (open file, buffers),
 * and zero fa (so it may be freed again or reused).
 */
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

