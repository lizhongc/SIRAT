/* Kernels of the abundance models (R/abundance.R). Plain C, no SEXP. */
#include "SIRAT.h"

/* band_sum: banded quadrature sum. The marginal probability of a count k is
 * P(k) = sum_j W[k, j] g[j], with g the model density on the grid and W the Poisson
 * weights. Row k of W is non-negligible only on a contiguous band of grid points, so
 * the bands are stored one after another in w: row k has len[k] weights, for the grid
 * points start[k], ..., start[k] + len[k] - 1 (0-based).
 * Inputs: g (density on the grid), start and len (K bands), w (concatenated band
 * weights), K (number of rows).
 * Output: p[k] = sum_j w_kj g[start[k] + j], k = 0, ..., K - 1 (p has length K).
 * Equivalent R operation: drop(W %*% g) on the dense matrix W. */
void band_sum(const double *g, const int *start, const int *len, const double *w, int K, double *p)
{
    const double *wptr = w;
    for (int k = 0; k < K; k++)
    {
        const double *gptr = g + start[k];
        double s = 0.0;
        for (int j = 0; j < len[k]; j++)
        {
            s += wptr[j] * gptr[j];
        }
        p[k] = s;
        wptr += len[k];
    }
}
