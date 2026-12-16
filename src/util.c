#include <stdlib.h>
#include <limits.h>
#include "SIRAT.h"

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
