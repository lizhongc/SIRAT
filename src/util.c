/*
 * util.c -- growable arrays shared by the engines, PCR pools and bucket files.
 *
 * The buffers are reallocated with realloc (not R_Calloc) because they are grown inside OpenMP
 * regions, where R's allocator must not be called; their owners release them with free().
 */

#include <stdlib.h>
#include <limits.h>
#include "SIRAT.h"

/*
 * sirat_grow -- make the array *p (elements of el bytes, capacity *cap elements) hold at least need
 * elements, doubling the capacity from 64.
 * Inputs: p, cap, need, el. Outputs: *p and *cap updated when the array grows; the contents are kept.
 * Returns 0, or 1 if out of memory or need > INT_MAX / 2 (the doubled int capacity would overflow).
 */
int sirat_grow(void **p, int *cap, int need, size_t el)
{
	void *q;
	int nc;
	if (need <= *cap)
	{
		return 0;
	}
	if (need > INT_MAX / 2)
	{
		return 1;
	}
	nc = *cap ? *cap : 64;
	while (nc < need)
	{
		nc *= 2;
	}
	q = realloc(*p, (size_t)nc * el);
	if (q == NULL)
	{
		return 1;
	}
	*p = q;
	*cap = nc;
	return 0;
}

/*
 * sirat_grow_bytes -- make the byte buffer *p (capacity *cap bytes) hold at least need bytes,
 * doubling the capacity from 64 KiB.
 * Inputs: p, cap, need. Outputs: *p and *cap updated when the buffer grows; the contents are kept.
 * Returns 0, or 1 if out of memory.
 */
int sirat_grow_bytes(unsigned char **p, size_t *cap, size_t need)
{
	size_t nc;
	unsigned char *q;
	if (need <= *cap)
	{
		return 0;
	}
	nc = *cap ? *cap : 65536;
	while (nc < need)
	{
		nc *= 2;
	}
	q = realloc(*p, nc);
	if (q == NULL)
	{
		return 1;
	}
	*p = q;
	*cap = nc;
	return 0;
}
