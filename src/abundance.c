#include "SIRAT.h"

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
