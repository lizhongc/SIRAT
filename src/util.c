#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <sys/stat.h>
#ifdef _WIN32
#include <windows.h>
#include <process.h>
#define SIRAT_PID ((long) _getpid())
#else
#include <unistd.h>
#define SIRAT_PID ((long) getpid())
#endif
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

static char *part_name(const char *name)
{
	size_t n = strlen(name) + 32;
	char *p = malloc(n);
	if (p != NULL)
	{
		snprintf(p, n, "%s.%ld.part", name, SIRAT_PID);
	}
	return p;
}

FILE *sirat_part_open(const char *name, char *msg)
{
	struct stat st;
	char *part;
	FILE *fp;
	if (stat(name, &st) == 0 && S_ISDIR(st.st_mode))
	{
		snprintf(msg, SIRAT_MSG_LEN, "cannot create the output file '%s': it is a directory", name);
		return NULL;
	}
	part = part_name(name);
	if (part == NULL)
	{
		snprintf(msg, SIRAT_MSG_LEN, "out of memory while opening the output files");
		return NULL;
	}
	fp = fopen(part, "wb");
	if (fp == NULL)
	{
		snprintf(msg, SIRAT_MSG_LEN, "cannot create the output file '%s'", part);
	}
	free(part);
	return fp;
}

int sirat_part_publish(const char *name, char *msg)
{
	char *part = part_name(name);
	int bad;
	if (part == NULL)
	{
		snprintf(msg, SIRAT_MSG_LEN, "out of memory while renaming the output files");
		return 1;
	}
#ifdef _WIN32
	bad = !MoveFileExA(part, name, MOVEFILE_REPLACE_EXISTING);
#else
	bad = rename(part, name) != 0;
#endif
	if (bad)
	{
		snprintf(msg, SIRAT_MSG_LEN, "cannot rename '%s' to '%s'", part, name);
	}
	free(part);
	return bad;
}

void sirat_part_remove(const char *name)
{
	char *part = part_name(name);
	if (part != NULL)
	{
		remove(part);
		free(part);
	}
}
