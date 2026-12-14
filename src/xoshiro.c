/*
 * xoshiro.c -- the pseudo-random number generator of the simulator: xoshiro256** with
 * splitmix64 seeding, a jump function for independent streams, and three derived draws
 * (uniform double, unbiased bounded integer, fair bit).
 *
 * Source. xoshiro256** 1.0 and splitmix64 are by David Blackman and Sebastiano Vigna
 * (Blackman and Vigna 2021, "Scrambled linear pseudorandom number generators", ACM Trans. Math.
 * Softw. 47(4); public-domain reference code at https://prng.di.unimi.it/, files
 * xoshiro256starstar.c and splitmix64.c). The arithmetic of next(), jump() and splitmix64 is
 * that of the reference code; tests check known answers from it. The only change is that the
 * state lives in a sirat_xo struct passed by pointer instead of a global variable, so that many
 * generators can run side by side, one per stream.
 *
 * The generator. The state is s = (s0, s1, s2, s3), four 64-bit words (256 bits), never all
 * zero. One step maps s to T(s), where T is a linear map over GF(2) built from xors, a shift and
 * a rotation, and outputs the scrambled word rotl(s1 * 5, 7) * 9 (multiplications modulo 2^64).
 * The characteristic polynomial of T is primitive, so all 2^256 - 1 nonzero states lie on one
 * cycle: the period is 2^256 - 1.
 *
 * Streams and determinism. The simulator never shares one generator between threads. It cuts
 * the work into chunks of fixed size and gives chunk j its own stream: a base state (seeded
 * from one 64-bit seed that the caller derives from R's random numbers) advanced by j jumps of
 * 2^128 steps each (sirat_xo_jump). Consecutive streams therefore start 2^128 steps apart on the
 * same cycle, and two streams can only overlap if one of them uses 2^128 or more draws; a chunk
 * uses vastly fewer. Because the stream of a chunk depends only on the seed and the chunk
 * index, the output is the same whatever the number of threads and whatever the order in which
 * the chunks are run.
 */

#include <stdint.h>
#include "SIRAT.h"

/* Rotate the 64-bit word x left by k bits, 0 < k < 64. */
static inline uint64_t rotl(const uint64_t x, int k)
{
	return (x << k) | (x >> (64 - k));
}

/*
 * splitmix64 -- next output of the splitmix64 generator with 64-bit state *x.
 *
 * Input/side effect: *x is the state and is advanced by one step. Returns a 64-bit output.
 * Used only to expand a 64-bit seed into the 256-bit xoshiro256** state.
 *
 * Method: the state follows the Weyl sequence x <- x + G mod 2^64 with the odd constant
 * G = 0x9e3779b97f4a7c15 (2^64 divided by the golden ratio), so consecutive states are distinct
 * for 2^64 steps. The output is a fixed mixing function of the new state: three rounds of
 * z <- (z xor (z >> a)) * M_i with odd multipliers. Each round is a bijection of 64-bit words
 * (xor with a right shift of itself is invertible, and so is multiplication by an odd number
 * modulo 2^64), so distinct states give distinct outputs, while the mixing spreads every input
 * bit over all output bits.
 */
static uint64_t splitmix64(uint64_t *x)
{
	uint64_t z = (*x += 0x9e3779b97f4a7c15ULL);
	z = (z ^ (z >> 30)) * 0xbf58476d1ce4e5b9ULL;
	z = (z ^ (z >> 27)) * 0x94d049bb133111ebULL;
	return z ^ (z >> 31);
}

/*
 * sirat_xo_seed -- set the generator state from a 64-bit seed.
 *
 * Inputs: g, the generator to set; seed, any 64-bit value. Side effect: overwrites g->s.
 *
 * Method: s0, s1, s2, s3 are four consecutive outputs of splitmix64 started from the seed. This is
 * the seeding recommended by the authors of xoshiro: nearby seeds (for example seed and seed + 1)
 * give unrelated states. The state is never all zero (the forbidden state of xoshiro): the four
 * splitmix64 states are distinct and its output map is a bijection, so the four outputs are
 * distinct and at most one of them is zero.
 */
void sirat_xo_seed(sirat_xo *g, uint64_t seed)
{
	int k;
	uint64_t x = seed;
	for (k = 0; k < 4; k++)
	{
		g->s[k] = splitmix64(&x);
	}
}

/*
 * sirat_xo_next -- next 64-bit output of xoshiro256**.
 *
 * Input: g. Side effect: advances g by one step. Returns the output word.
 *
 * Method: the output is computed from the current state by the "**" scrambler
 * rotl(s1 * 5, 7) * 9 (the two multiplications and the rotation hide the linear structure of the
 * state, which a plain output of s1 would expose to statistical tests). The state is then updated
 * by the linear map T: with t = s1 << 17,
 *   s2 ^= s0; s3 ^= s1; s1 ^= s2; s0 ^= s3; s2 ^= t; s3 = rotl(s3, 45).
 * All 64 output bits are of full quality, so callers may use any subset of them.
 */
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

/*
 * sirat_xo_jump -- advance g by 2^128 steps, as if sirat_xo_next() were called 2^128 times.
 *
 * Input: g. Side effect: g->s becomes T^(2^128) applied to the old state. Used to build streams:
 * a copy of a base state jumped j times is the start of stream j, and streams start 2^128 steps
 * apart (see the file header).
 *
 * Method: the state update is a linear map T on the vector space GF(2)^256, so jumping is the
 * matrix power T^(2^128). Let P(x) be the characteristic polynomial of T (degree 256). By the
 * Cayley-Hamilton theorem P(T) = 0, so T^(2^128) = Q(T) where Q(x) = x^(2^128) mod P(x), a
 * polynomial of degree below 256: Q(x) = sum_i q_i x^i, q_i in {0, 1}, i = 0..255. The constant
 * JUMP holds the 256 coefficients q_i (bit b of JUMP[w] is q_(64 w + b)), precomputed by the
 * authors. Hence
 *   T^(2^128) s = xor over i with q_i = 1 of T^i s.
 * The loop visits i = 0, 1, ..., 255 in that order: when q_i = 1 it xors the current state T^i s
 * into the accumulator, then steps the generator once to get T^(i+1) s. The accumulator is the
 * new state. Cost: 256 calls of sirat_xo_next().
 */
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

/*
 * sirat_xo_unif -- uniform double in [0, 1).
 *
 * Input: g. Side effect: advances g by one step. Returns U = (x >> 11) * 2^-53, where x is the
 * next 64-bit output.
 *
 * Method: x >> 11 keeps the top 53 bits, an integer uniform on {0, ..., 2^53 - 1}; 53 bits is the
 * precision of a double, so the product with 2^-53 is exact. U takes each of the 2^53 values
 * k * 2^-53, k = 0..2^53 - 1, with probability 2^-53: it can be 0 but never 1. Callers that need
 * (0, 1] use 1 - U.
 */
double sirat_xo_unif(sirat_xo *g)
{
	return (double)(sirat_xo_next(g) >> 11) * 0x1.0p-53;
}

/*
 * sirat_xo_below -- uniform integer in {0, ..., n - 1}, exactly unbiased, for 1 <= n <= 2^32 - 1.
 *
 * Inputs: g; n, the number of outcomes. Side effect: advances g by one or more steps. Returns the
 * integer.
 *
 * Method: Lemire's multiply-shift with rejection (Lemire 2019, "Fast random integer generation in
 * an interval", ACM Trans. Model. Comput. Simul. 29(1)). Take a uniform 32-bit x (the top half of
 * the next output) and form the 64-bit product m = x * n. The high half j = floor(x n / 2^32) is in
 * {0, ..., n - 1}; the low half is l = x n mod 2^32. Without rejection j would be slightly biased,
 * because 2^32 is not in general a multiple of n. With t = 2^32 mod n, the draw is rejected and
 * repeated while l < t; otherwise j is returned.
 *
 * Why this is exact: output j comes from the x with x n in the window [j 2^32, (j + 1) 2^32), and
 * the products x n are the multiples of n. A window of 2^32 consecutive integers holds either
 * floor(2^32 / n) or ceil(2^32 / n) multiples of n, hence the bias. Accepting only l >= t keeps
 * the multiples of n in [j 2^32 + t, (j + 1) 2^32), a run of 2^32 - t = n floor(2^32 / n)
 * consecutive integers, which holds exactly floor(2^32 / n) multiples of n whatever j is. So every
 * j has the same number of accepted x and the result is uniform. In total t of the 2^32 values of x
 * are rejected, so a draw is repeated with probability t / 2^32 < n / 2^32.
 *
 * Fast path: t < n, so a draw with l >= n is always accepted, and the costly remainder t is only
 * computed when l < n. In 32-bit unsigned arithmetic -n equals 2^32 - n, and
 * (2^32 - n) mod n = 2^32 mod n = t.
 */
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

/*
 * sirat_xo_bit -- fair random bit, 0 or 1 with probability 1/2 each: the top bit of the next
 * output. Side effect: advances g by one step.
 */
int sirat_xo_bit(sirat_xo *g)
{
	return (int)(sirat_xo_next(g) >> 63);
}
