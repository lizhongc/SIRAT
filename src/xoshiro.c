#include <stdint.h>
#include "SIRAT.h"

static inline uint64_t rotl(const uint64_t x, int k)
{
	return (x << k) | (x >> (64 - k));
}

static uint64_t splitmix64(uint64_t *x)
{
	uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
	z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
	z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
	return z ^ (z >> 31);
}

void sirat_xo_seed(sirat_xo *g, uint64_t seed)
{
	int k;
	uint64_t x = seed;
	for (k = 0; k < 4; k++)
	{
		g->s[k] = splitmix64(&x);
	}
}

uint64_t sirat_xo_next(sirat_xo *g)
{
	uint64_t *s = g->s;
	const uint64_t result = rotl(s[1] * 5, 7) * 9;
	const uint64_t t = s[1] << 17;
	s[2] ^= s[0];
	s[3] ^= s[1];
	s[1] ^= s[2];
	s[0] ^= s[3];
	s[2] ^= t;
	s[3] = rotl(s[3], 45);
	return result;
}

void sirat_xo_jump(sirat_xo *g)
{
	static const uint64_t JUMP[] = {0x180ec6d33cfd0abaULL, 0xd5a61266f0c9392cULL, 0xa9582618e03fc9aaULL, 0x39abdc4529b1661cULL};
	uint64_t s0 = 0;
	uint64_t s1 = 0;
	uint64_t s2 = 0;
	uint64_t s3 = 0;
	int i;
	int b;
	for (i = 0; i < 4; i++)
	{
		for (b = 0; b < 64; b++)
		{
			if (JUMP[i] & (UINT64_C(1) << b))
			{
				s0 ^= g->s[0];
				s1 ^= g->s[1];
				s2 ^= g->s[2];
				s3 ^= g->s[3];
			}
			sirat_xo_next(g);
		}
	}
	g->s[0] = s0;
	g->s[1] = s1;
	g->s[2] = s2;
	g->s[3] = s3;
}

double sirat_xo_unif(sirat_xo *g)
{
	return (double)(sirat_xo_next(g) >> 11) * 0x1.0p-53;
}

uint32_t sirat_xo_below(sirat_xo *g, uint32_t n)
{
	uint64_t m = (sirat_xo_next(g) >> 32) * (uint64_t)n;
	uint32_t low = (uint32_t)m;
	if (low < n)
	{
		uint32_t thresh = (uint32_t)(-n) % n;
		while (low < thresh)
		{
			m = (sirat_xo_next(g) >> 32) * (uint64_t)n;
			low = (uint32_t)m;
		}
	}
	return (uint32_t)(m >> 32);
}

int sirat_xo_bit(sirat_xo *g)
{
	return (int)(sirat_xo_next(g) >> 63);
}
