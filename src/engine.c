#include "SIRAT.h"
#ifdef _OPENMP
#include <omp.h>
#endif

int sirat_threads(int want)
{
	int n = 1;
	if (want < 1)
	{
		want = 1;
	}
	#ifdef _OPENMP
	if (omp_in_parallel())
	{
		return 1;
	}
	n = omp_get_num_procs();
	if (omp_get_thread_limit() < n)
	{
		n = omp_get_thread_limit();
	}
	if (want < n)
	{
		n = want;
	}
	#endif
	return n;
}

void sirat_make_streams(sirat_xo *st, long long n, uint64_t seed)
{
	sirat_xo base;
	long long c;
	sirat_xo_seed(&base, seed);
	for (c = 0; c < n; c++)
	{
		st[c] = base;
		sirat_xo_jump(&base);
	}
}

void sirat_chunk_range(long long c, uint64_t size, uint64_t n, uint64_t *first, uint64_t *last)
{
	*first = (uint64_t)c * size;
	*last = *first + size;
	if (*last > n)
	{
		*last = n;
	}
}

int sirat_run_batches(long long nitem, int nslot, sirat_work_fn work, sirat_drain_fn drain, void *ctx, char *msg)
{
	long long b0;
	int bad = 0;
	int j;
	for (b0 = 0; !bad && b0 < nitem; b0 += nslot)
	{
		int nb = (int)((nitem - b0 < nslot) ? nitem - b0 : nslot);
		#ifdef _OPENMP
		#pragma omp parallel for num_threads(nslot) schedule(static, 1)
		#endif
		for (j = 0; j < nb; j++)
		{
			work(ctx, j, b0 + j);
		}
		for (j = 0; !bad && j < nb; j++)
		{
			bad = drain(ctx, j, msg);
		}
		if (!bad && sirat_interrupted())
		{
			snprintf(msg, SIRAT_MSG_LEN, "the simulation was interrupted");
			bad = 1;
		}
	}
	return bad;
}

void sirat_run_dynamic(long long nitem, int nslot, sirat_work_fn work, void *ctx)
{
	long long c;
	#ifdef _OPENMP
	#pragma omp parallel for num_threads(nslot) schedule(dynamic, 1)
	#endif
	for (c = 0; c < nitem; c++)
	{
		int tid = 0;
		#ifdef _OPENMP
		tid = omp_get_thread_num();
		#endif
		work(ctx, tid, c);
	}
}
