/* SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 Susi Lehtola */
#include "run_tests.h"
#include "../src/primes.h"

int main(void)
{

    /* First few primes */
    TEST_ASSERT(g_primes[0] == 2);
    TEST_ASSERT(g_primes[1] == 3);
    TEST_ASSERT(g_primes[2] == 5);
    TEST_ASSERT(g_primes[3] == 7);
    TEST_ASSERT(g_primes[4] == 11);

    /* Prime count: pi(20011) >= 2262 */
    TEST_ASSERT(g_nprimes >= 2262);

    /* Index lookup */
    TEST_ASSERT(prime_index_of(2)  == 0);
    TEST_ASSERT(prime_index_of(3)  == 1);
    TEST_ASSERT(prime_index_of(4)  == -1);
    TEST_ASSERT(prime_index_of(97) >= 0);
    TEST_ASSERT(g_primes[prime_index_of(97)] == 97);

    /* Legendre valuations: known values */
    /* v_2(8!) = 7 */
    TEST_ASSERT(legendre_valuation(8, 0) == 7);
    /* v_2(10!) = 8 */
    TEST_ASSERT(legendre_valuation(10, 0) == 8);
    /* v_3(9!) = 4 */
    TEST_ASSERT(legendre_valuation(9, 1) == 4);
    /* v_5(25!) = 6 */
    TEST_ASSERT(legendre_valuation(25, 2) == 6);
    /* v_7(49!) = 8 (floor(49/7)+floor(49/49) = 7+1 = 8) */
    TEST_ASSERT(legendre_valuation(49, 3) == 8);

    /* v_p(0!) = 0, v_p(1!) = 0 */
    TEST_ASSERT(legendre_valuation(0, 0) == 0);
    TEST_ASSERT(legendre_valuation(1, 0) == 0);

    /* v_2(1000!) = 994 */
    TEST_ASSERT(legendre_valuation(1000, 0) == 994);

    /* Factorisation check: 10! = 2^8 * 3^4 * 5^2 * 7^1 */
    TEST_ASSERT(legendre_valuation(10, 0) == 8);  /* 2 */
    TEST_ASSERT(legendre_valuation(10, 1) == 4);  /* 3 */
    TEST_ASSERT(legendre_valuation(10, 2) == 2);  /* 5 */
    TEST_ASSERT(legendre_valuation(10, 3) == 1);  /* 7 */
    TEST_ASSERT(legendre_valuation(10, 4) == 0);  /* 11 > 10 */

    /* Regression: g_pi_table must cover all n <= MAX_FACTORIAL_ARG
     * (including PRIME_SIEVE_LIMIT < n <= MAX_FACTORIAL_ARG). */
    {
        int n;
        TEST_ASSERT((int)g_pi_table[PRIME_SIEVE_LIMIT] == g_nprimes);
        for (n = PRIME_SIEVE_LIMIT; n <= MAX_FACTORIAL_ARG; n++)
            TEST_ASSERT((int)g_pi_table[n] == g_nprimes);
    }

    /* Verify g_spf_pack exactness for every integer 2 .. MAX_FACTORIAL_ARG:
     * repeated smallest-prime-factor steps must yield non-decreasing valid
     * prime indices whose product reconstructs n identically. */
    {
        int n;
        TEST_ASSERT(g_spf_pack[0] == 0);
        TEST_ASSERT(g_spf_pack[1] == 0);
        for (n = 2; n <= MAX_FACTORIAL_ARG; n++) {
            int rem = n;
            int prev_pi = 0;
            long prod = 1;
            while (rem > 1) {
                wignernj_spf_pack_t pk = g_spf_pack[rem];
                int pi = (int)(pk & (wignernj_spf_pack_t)WIGNERNJ_SPF_MASK);
                int q  = (int)(pk >> WIGNERNJ_SPF_SHIFT);
                TEST_ASSERT(pi >= 0 && pi < g_nprimes);
                TEST_ASSERT(pi >= prev_pi);
                TEST_ASSERT(q >= 1 && q < rem);
                prod *= g_primes[pi];
                prev_pi = pi;
                rem = q;
            }
            TEST_ASSERT(prod == (long)n);
        }
    }

    SUMMARY();
}
