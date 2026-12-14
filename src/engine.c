/*
 * engine.c -- the chunked driver shared by every simulation path.
 *
 * Work is cut into items (chunks of read pairs or molecules, or blocks of a bucket). Every item has
 * its own random streams (sirat_make_streams), so its output depends only on its index, never on
 * the thread that runs it. Two loops run the items:
 *   sirat_run_batches  items b0 .. b0 + nb - 1 in parallel, item b0 + j in workspace slot j, then a
 *                      serial drain of the slots in item order (ordered output: the files are the
 *                      same for every thread count);
 *   sirat_run_dynamic  items scheduled dynamically, in the workspace of the running thread (pass 1,
 *                      whose results are per-item values and integer sums).
 */

#include "SIRAT.h"
#ifdef _OPENMP
#include <omp.h>
#endif

/*
 * sirat_threads -- the number of threads actually used for a request of want threads.
 * Input: want, the number asked for by the user (values below 1 count as 1).
 * Returns: 1 when the package is built without OpenMP or when called from inside an existing
 * parallel region (no nested parallelism); otherwise
 *   min(want, number of processors, OpenMP thread limit),
 * which is at least 1. No side effects. Because the output of every engine is independent of the
 * thread count, this cap changes only the speed, never the result.
 */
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

/*
 * sirat_make_streams -- the starting random state of each of n items.
 * Inputs: n, seed. Output: st[c] (c = 0..n-1, allocated by the caller) is the state seeded from seed
 * and jumped c times (c x 2^128 steps), so the streams of different items never overlap.
 */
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

/*
 * sirat_chunk_range -- the range [*first, *last) of chunk c when n elements are cut into chunks of
 * size elements: first = c size, last = min(first + size, n).
 */
void sirat_chunk_range(long long c, uint64_t size, uint64_t n, uint64_t *first, uint64_t *last)
{
	*first = (uint64_t)c * size;
	*last = *first + size;
	if (*last > n)
	{
		*last = n;
	}
}

/*
 * sirat_run_batches -- run nitem items in batches of nslot, with output in item order.
 * Inputs: nitem; nslot, the number of workspace slots (and threads); work(ctx, j, i), which
 * processes item i in slot j and records any failure in the slot (called in parallel, one item per
 * thread, OpenMP static schedule of one item); drain(ctx, j, msg), which, serially and in item
 * order, checks slot j and writes its output, returning 0, or 1 with a message in msg; ctx, passed
 * through.
 * After each batch the main thread checks for a user interrupt (sirat_interrupted).
 * Returns 0, or 1 when a drain failed or the user interrupted, with a message in msg; the remaining
 * items are then not run.
 */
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

/*
 * sirat_run_dynamic -- run nitem items over nslot threads, scheduled dynamically one item at a time.
 * Inputs: nitem, nslot, work(ctx, t, i), which processes item i with the workspace of thread t
 * (0..nslot-1) and records any failure there; ctx, passed through. The caller checks the
 * workspaces afterwards. Use it only when the results do not depend on which thread runs an item.
 */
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
