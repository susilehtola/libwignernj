/* SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 Susi Lehtola */
#include "run_tests.h"
#include "../src/bigint.h"
#include "../src/wignernj_exact.h"
#include <float.h>

/* Pseudo-random n-word operand; all_ones gives the worst case for carries.
 * Also stores ref = m * a when m != NULL, built one word of a at a time
 * from bigint_mul_u64, i.e. without any big-by-big multiplication. */
static void make_operand(bigint_t *a, int n, int all_ones, uint64_t *state,
                         const bigint_t *m, bigint_t *ref)
{
    int i;
    bigint_t w;
    bigint_init(&w);
    bigint_set_zero(a);
    if (m) bigint_set_zero(ref);
    for (i = 0; i < n; i++) {
        uint64_t d;
        *state ^= *state << 13; *state ^= *state >> 7; *state ^= *state << 17;
        d = all_ones ? UINT64_MAX : *state;
        bigint_mul_prime_pow(a, 2, 64);
        bigint_set_u64(&w, d);
        bigint_add(a, a, &w);
        if (m) {
            bigint_mul_prime_pow(ref, 2, 64);
            bigint_mul_u64(&w, m, d);
            bigint_add(ref, ref, &w);
        }
    }
    bigint_free(&w);
}

int main(void)
{
    bigint_t a, b, r;
    bigint_init(&a); bigint_init(&b); bigint_init(&r);

    /* zero */
    bigint_set_zero(&a);
    TEST_ASSERT(bigint_is_zero(&a));
    TEST_ASSERT(bigint_bit_length(&a) == 0);

    /* set and compare */
    bigint_set_u64(&a, 12);
    bigint_set_u64(&b, 8);
    TEST_ASSERT(!bigint_is_zero(&a));
    TEST_ASSERT(bigint_cmp(&a, &b) > 0);
    TEST_ASSERT(bigint_cmp(&b, &a) < 0);

    /* addition */
    bigint_add(&r, &a, &b);
    TEST_ASSERT(bigint_to_double(&r) == 20.0);

    /* subtraction */
    bigint_sub_signed(&r, &a, &b);
    TEST_ASSERT(bigint_to_double(&r) == 4.0);

    /* mul_u64 */
    bigint_set_u64(&a, 100);
    bigint_mul_u64(&r, &a, 200);
    TEST_ASSERT(bigint_to_double(&r) == 20000.0);

    /* mul (schoolbook) */
    bigint_set_u64(&a, 123456789ULL);
    bigint_set_u64(&b, 987654321ULL);
    bigint_mul(&r, &a, &b);
    TEST_DBL(bigint_to_double(&r), 123456789.0 * 987654321.0);

    /* mul: multi-word × multi-word → multi-word (2^65 * 2^65 = 2^130) */
    bigint_set_u64(&a, 1);
    bigint_mul_prime_pow(&a, 2, 65);        /* a = 2^65 */
    bigint_set_u64(&b, 1);
    bigint_mul_prime_pow(&b, 2, 65);        /* b = 2^65 */
    bigint_mul(&r, &a, &b);                 /* r = 2^130 */
    TEST_NEAR(bigint_to_double(&r), pow(2.0, 130.0), 1e-14);
    TEST_ASSERT(bigint_bit_length(&r) == 131);

    /* mul: zero × anything = zero */
    bigint_set_zero(&a);
    bigint_set_u64(&b, 42);
    bigint_mul(&r, &a, &b);
    TEST_ASSERT(bigint_is_zero(&r));

    /* mul_prime_pow / div_prime_pow round-trip */
    bigint_set_u64(&a, 1);
    bigint_mul_prime_pow(&a, 2, 10);   /* a = 2^10 = 1024 */
    TEST_ASSERT(bigint_to_double(&a) == 1024.0);
    bigint_div_prime_pow(&a, 2, 10);
    TEST_ASSERT(bigint_to_double(&a) == 1.0);

    /* large prime power */
    bigint_set_u64(&a, 1);
    bigint_mul_prime_pow(&a, 3, 40);   /* a = 3^40 */
    {
        double expected = pow(3.0, 40.0);
        TEST_NEAR(bigint_to_double(&a), expected, 1e-12);
    }

    /* div_u64 */
    bigint_set_u64(&a, 100);
    bigint_div_u64(&r, &a, 4);
    TEST_ASSERT(bigint_to_double(&r) == 25.0);

    bigint_set_u64(&a, 1000000ULL);
    bigint_div_u64(&r, &a, 1000);
    TEST_ASSERT(bigint_to_double(&r) == 1000.0);

    /* div_u64: multi-word dividend (2^64 / 2 = 2^63) */
    bigint_set_u64(&a, 1);
    bigint_mul_prime_pow(&a, 2, 64);  /* a = 2^64 */
    bigint_div_u64(&r, &a, 2);
    TEST_NEAR(bigint_to_double(&r), pow(2.0, 63.0), 1e-14);

    /* bigint_div_u64_exact: Hensel-style exact division.  Compare
     * against the generic bigint_div_u64 across a range of dividend
     * sizes and 64-bit divisor shapes.  Both routines must produce
     * identical output for any dividend that is a multiple of d. */
    {
        const uint64_t divisors[] = {
            3ULL,                             /* small odd */
            6ULL,                             /* small even (2*3) */
            123456789ULL,                     /* 32-bit ish */
            0x100000007ULL,                   /* > 2^32, prime-like */
            0xDEADBEEFCAFEBABEULL,            /* > 2^32, mixed */
            0xFFFFFFFFFFFFFFFFULL,            /* 2^64-1 (odd) */
            0x8000000000000000ULL,            /* 2^63 (high power of 2) */
        };
        size_t n_div = sizeof(divisors) / sizeof(divisors[0]);
        size_t k;
        bigint_t base, prod, q1, q2;
        bigint_init(&base); bigint_init(&prod);
        bigint_init(&q1);   bigint_init(&q2);
        /* Build a deliberately multi-word base, then for each divisor
         * compute (base * d) and verify (base * d) / d == base via
         * both code paths. */
        bigint_set_u64(&base, 0xCAFEBABE12345678ULL);
        bigint_mul_prime_pow(&base, 2, 50);
        bigint_mul_u64(&base, &base, 999983);   /* mid-32-bit prime */
        for (k = 0; k < n_div; k++) {
            bigint_mul_u64(&prod, &base, divisors[k]);
            bigint_div_u64      (&q1, &prod, divisors[k]);
            bigint_div_u64_exact(&q2, &prod, divisors[k]);
            TEST_ASSERT(bigint_cmp(&q1, &base) == 0);
            TEST_ASSERT(bigint_cmp(&q2, &base) == 0);
        }
        /* In-place aliasing: r == a must work. */
        bigint_mul_u64(&prod, &base, 0x100000007ULL);
        bigint_div_u64_exact(&prod, &prod, 0x100000007ULL);
        TEST_ASSERT(bigint_cmp(&prod, &base) == 0);
        bigint_free(&base); bigint_free(&prod);
        bigint_free(&q1);   bigint_free(&q2);
    }

    /* div_u64 with a 64-bit divisor (exercises the Algorithm-D path
     * of bigint_div128 on every backend that doesn't have a hardware
     * 128/64 instruction; the x86-64 hardware divq backend handles
     * arbitrary 64-bit divisors directly).  Compute 7 * D / D = 7
     * for D = 0xDEADBEEFCAFEBABE (a representative > 2^32 value). */
    {
        const uint64_t big_d = 0xDEADBEEFCAFEBABEULL;
        bigint_set_u64(&a, big_d);
        bigint_mul_u64(&a, &a, 7);
        bigint_div_u64(&r, &a, big_d);
        TEST_ASSERT(bigint_bit_length(&r) > 0);
        TEST_ASSERT(bigint_to_double(&r) == 7.0);
    }

    /* div_u64 with the largest 64-bit divisor (2^64-1).  Stress-tests
     * the trial-quotient saturation branch of Algorithm D: the high
     * 32 bits of the normalised dividend equal d1, forcing q_hat to
     * the cap 2^32-1, then refinement and add-back as needed. */
    {
        const uint64_t big_d = 0xFFFFFFFFFFFFFFFFULL;
        bigint_set_u64(&a, big_d);
        bigint_mul_u64(&a, &a, 13);
        bigint_div_u64(&r, &a, big_d);
        TEST_ASSERT(bigint_to_double(&r) == 13.0);
    }

    /* div_u64 with a 64-bit divisor whose product with a multi-word
     * dividend yields a non-trivial 96-bit running numerator at the
     * Algorithm-D long-division step boundary.  Computes
     * (2^96 + 1) / 0x100000001 (= 2^32 + 1), which has a known closed
     * form: floor((2^96 + 1) / (2^32 + 1)) = 2^64 - 2^32 + 1, with
     * remainder 0. */
    {
        const uint64_t big_d = 0x100000001ULL;
        bigint_t two_to_96, one;
        bigint_init(&two_to_96); bigint_init(&one);
        bigint_set_u64(&two_to_96, 1);
        bigint_mul_prime_pow(&two_to_96, 2, 96);
        bigint_set_u64(&one, 1);
        bigint_add(&a, &two_to_96, &one);                /* a = 2^96 + 1 */
        bigint_div_u64(&r, &a, big_d);
        /* Expected: 2^64 - 2^32 + 1.  Check via a round-trip. */
        bigint_mul_u64(&b, &r, big_d);
        TEST_ASSERT(bigint_cmp(&a, &b) == 0);
        bigint_free(&two_to_96); bigint_free(&one);
    }

    /* bigint_div_u64 across the Möller-Granlund reciprocal-based limb
     * sweep used when a->size >= 2.  Reconstruct the dividend by
     * mul-then-divide for a range of divisors that cover the path
     * dispatch: d=1 (recip falls through), d=2 (single-bit, s=63),
     * d slightly under 2^32 (portable-fast-path edge), d slightly over
     * 2^32 (engages GM on every backend), and d=2^64-1 (saturation
     * path).  Use a multi-word product so the sweep actually exercises
     * the reciprocal path. */
    {
        const uint64_t divisors[] = {
            1ULL,
            2ULL,
            0xFFFFFFFFULL,
            0x100000001ULL,
            0xDEADBEEFCAFEBABEULL,
            0xFFFFFFFFFFFFFFFFULL,
        };
        size_t k;
        for (k = 0; k < sizeof(divisors)/sizeof(divisors[0]); k++) {
            bigint_set_u64(&a, divisors[k]);
            bigint_mul_u64(&a, &a, 0x123456789ABCDEFULL);
            bigint_mul_u64(&a, &a, 0xFEDCBA9876543210ULL);   /* a is multi-word */
            bigint_div_u64(&r, &a, divisors[k]);
            bigint_mul_u64(&b, &r, divisors[k]);
            TEST_ASSERT(bigint_cmp(&a, &b) == 0);
        }
    }

    /* Single-limb dispatch: a->size == 1 takes the special-case branch
     * in bigint_div_u64 (no reciprocal precompute).  Cover the
     * 0/1-limb edge cases for both small and large divisors. */
    {
        bigint_set_u64(&a, 0xDEADBEEFCAFEBABEULL);
        bigint_div_u64(&r, &a, 0xDEADBEEFCAFEBABEULL);
        TEST_ASSERT(bigint_to_double(&r) == 1.0);

        bigint_set_u64(&a, 12345);
        bigint_div_u64(&r, &a, 7);
        TEST_ASSERT(bigint_to_double(&r) == (double)(uint64_t)(12345u / 7u));
    }

    /* bigint_copy */
    bigint_set_u64(&a, 9999999999ULL);
    bigint_copy(&r, &a);
    TEST_ASSERT(bigint_to_double(&r) == 9999999999.0);
    bigint_set_u64(&a, 1);           /* modify a, r must be independent */
    TEST_ASSERT(bigint_to_double(&r) == 9999999999.0);

    /* bigint_to_long_double */
    bigint_set_u64(&a, 1);
    bigint_mul_prime_pow(&a, 2, 80);   /* a = 2^80 */
    TEST_NEAR((double)bigint_to_long_double(&a), pow(2.0, 80.0), 1e-14);

    /* bit_length */
    bigint_set_u64(&a, 1);
    TEST_ASSERT(bigint_bit_length(&a) == 1);
    bigint_set_u64(&a, 8);
    TEST_ASSERT(bigint_bit_length(&a) == 4);
    bigint_set_u64(&a, UINT64_MAX);
    TEST_ASSERT(bigint_bit_length(&a) == 64);

    /* to_double: exact for small values */
    bigint_set_u64(&a, 1ULL << 52);
    TEST_ASSERT(bigint_to_double(&a) == (double)(1ULL << 52));

    /* to_float */
    bigint_set_u64(&a, 1234567);
    TEST_NEAR(bigint_to_float(&a), 1234567.0f, 1e-6);

    /* large value: 2^100 */
    bigint_set_u64(&a, 1);
    bigint_mul_prime_pow(&a, 2, 100);
    TEST_NEAR(bigint_to_double(&a), pow(2.0, 100.0), 1e-12);

    /* factorial 10! = 3628800 */
    {
        int i;
        bigint_set_u64(&a, 1);
        for (i = 2; i <= 10; i++) bigint_mul_u64(&a, &a, (uint64_t)i);
        TEST_ASSERT(bigint_to_double(&a) == 3628800.0);
    }

    /* round-to-nearest-even: 2^54 - 1 ties between 2^54-2 and 2^54;
     * 2^54-2 has odd stored mantissa (all 52 bits set), 2^54 is even → rounds up */
    {
        bigint_set_u64(&a, 1);
        bigint_mul_prime_pow(&a, 2, 54);  /* a = 2^54 */
        bigint_set_u64(&b, 1);
        bigint_sub_signed(&r, &a, &b);    /* r = 2^54 - 1 */
        TEST_ASSERT(bigint_to_double(&r) == pow(2.0, 54.0));
    }

    /* round-to-nearest-even: 2^53 + 1 ties between 2^53 and 2^53+2;
     * 2^53 has even stored mantissa (all zeros) → rounds down */
    {
        bigint_set_u64(&a, (uint64_t)1 << 53);
        bigint_set_u64(&b, 1);
        bigint_add(&r, &a, &b);           /* r = 2^53 + 1 */
        TEST_ASSERT(bigint_to_double(&r) == pow(2.0, 53.0));
    }

    /* multi-word: 2^64 * 7 + 3  (two words) */
    {
        bigint_set_u64(&a, 1);
        bigint_mul_prime_pow(&a, 2, 64);  /* a = 2^64 */
        bigint_mul_u64(&a, &a, 7);        /* a = 7 * 2^64 */
        bigint_set_u64(&b, 3);
        bigint_add(&r, &a, &b);           /* r = 7 * 2^64 + 3 */
        TEST_NEAR(bigint_to_double(&r), 7.0 * pow(2.0, 64.0) + 3.0, 1e-9);
        TEST_ASSERT(r.size == 2);
    }

    /* bigint_frexp: 2^63 → mantissa 0.5, exp 64 */
    {
        int exp2;
        double m;
        bigint_set_u64(&a, (uint64_t)1 << 63);
        m = bigint_frexp(&a, &exp2);
        TEST_NEAR(m, 0.5, 1e-15);
        TEST_ASSERT(exp2 == 64);
    }

    /* bigint_frexpf: 2^32 → mantissa 0.5f, exp 33 */
    {
        int exp2;
        float m;
        bigint_set_u64(&a, (uint64_t)1 << 32);
        m = bigint_frexpf(&a, &exp2);
        TEST_NEAR((double)m, 0.5, 1e-6);
        TEST_ASSERT(exp2 == 33);
    }

    /* bigint_frexpl: 2^80 → mantissa 0.5L, exp 81 */
    {
        int exp2;
        long double m;
        bigint_set_u64(&a, 1);
        bigint_mul_prime_pow(&a, 2, 80);
        m = bigint_frexpl(&a, &exp2);
        TEST_NEAR((double)m, 0.5, 1e-14);
        TEST_ASSERT(exp2 == 81);
    }

    /* frexp invariant: a == m * 2^exp */
    {
        int exp2;
        double m;
        bigint_set_u64(&a, 123456789012ULL);
        m = bigint_frexp(&a, &exp2);
        TEST_NEAR(m * pow(2.0, (double)exp2), 123456789012.0, 1e-10);
    }

    /* Mantissa rounding overflow: with D = LDBL_MANT_DIG, 2^(D+1) - 1 has
     * D + 1 one bits, so its D leading bits are all ones and the round bit
     * is set; it must round to 2^(D+1).
     * Regression: frexpl must return 0.5 (not 0) with exp = D + 2. */
    {
        int exp2;
        long double m;
        bigint_set_u64(&a, 1);
        bigint_mul_prime_pow(&a, 2, LDBL_MANT_DIG + 1);
        bigint_set_u64(&b, 1);
        bigint_sub_signed(&r, &a, &b);
        m = bigint_frexpl(&r, &exp2);
        TEST_ASSERT(m == 0.5L);
        TEST_ASSERT(exp2 == LDBL_MANT_DIG + 2);
    }
#if LDBL_MANT_DIG > 64
    /* 2^65 - 1 is exact when long double has more than 64 mantissa bits. */
    {
        int exp2;
        long double m;
        bigint_set_u64(&a, 1);
        bigint_mul_prime_pow(&a, 2, 65);
        bigint_set_u64(&b, 1);
        bigint_sub_signed(&r, &a, &b);
        m = bigint_frexpl(&r, &exp2);
        TEST_ASSERT(exp2 == 65);
        TEST_ASSERT(m == 1.0L - ldexpl(1.0L, -65));
    }
#endif

    /* bigint_add aliasing: r == a (Racah sum accumulation pattern) */
    bigint_set_u64(&a, 100);
    bigint_set_u64(&b, 200);
    bigint_add(&a, &a, &b);  /* a = 100 + 200 = 300, result aliases first input */
    TEST_ASSERT(bigint_to_double(&a) == 300.0);

    /* bigint_add aliasing: r == b */
    bigint_set_u64(&a, 7);
    bigint_set_u64(&b, 13);
    bigint_add(&b, &a, &b);  /* b = 7 + 13 = 20 */
    TEST_ASSERT(bigint_to_double(&b) == 20.0);

    /* bigint_sub_signed aliasing: r == a */
    bigint_set_u64(&a, 500);
    bigint_set_u64(&b, 123);
    bigint_sub_signed(&a, &a, &b);  /* a = 500 - 123 = 377 */
    TEST_ASSERT(bigint_to_double(&a) == 377.0);

    /* Multi-word bigint_add / bigint_sub_signed in-place carry/borrow
     * propagation when big has many more limbs than sml (exercises early
     * carry/borrow exit and r == big no-op tail). */
    {
        bigint_t x, y, ref;
        bigint_init(&x); bigint_init(&y); bigint_init(&ref);
        /* x = 2^256 - 1 (four limbs of UINT64_MAX), y = 1 -> x + y = 2^256 */
        bigint_set_u64(&x, 1);
        bigint_mul_prime_pow(&x, 2, 256);
        bigint_set_u64(&y, 1);
        bigint_copy(&ref, &x);
        bigint_sub_signed(&x, &x, &y);     /* four 0xFFFF...FFFF limbs */
        TEST_ASSERT(x.size == 4);
        bigint_add(&x, &x, &y);            /* carry propagates across 4 limbs */
        TEST_ASSERT(bigint_cmp(&x, &ref) == 0);
        /* Now x = 2^256 (5 limbs), add y = 5 in-place (no carry beyond limb 0) */
        bigint_set_u64(&y, 5);
        bigint_add(&x, &x, &y);
        TEST_ASSERT(x.size == 5 && x.words[0] == 5 && x.words[4] == 1);
        bigint_sub_signed(&x, &x, &y);
        TEST_ASSERT(bigint_cmp(&x, &ref) == 0);
        bigint_free(&x); bigint_free(&y); bigint_free(&ref);
    }

    /* Fused bigint_mul_div_u64_exact across 0-limb, 1-limb, limb-growing,
     * and multi-limb operands for odd, even-power-of-2, and mixed 64-bit
     * numerator/denominator pairs. */
    {
        const uint64_t nums[] = {
            0ULL, 1ULL, 2ULL, 7ULL, 64ULL, 999983ULL,
            0x100000007ULL, 0x7FFFFFFFFFFFFFFFULL, 0xFFFFFFFFFFFFFFFEULL
        };
        const uint64_t dens[] = {
            1ULL, 2ULL, 3ULL, 6ULL, 64ULL, 123456789ULL,
            0x100000007ULL, 0x8000000000000000ULL, 0xFFFFFFFFFFFFFFFFULL
        };
        size_t in_i, id_i;
        int sh;
        bigint_t base, work, ref;
        bigint_init(&base); bigint_init(&work); bigint_init(&ref);

        /* Zero input stays zero */
        bigint_set_zero(&work);
        bigint_mul_div_u64_exact(&work, 17, 3);
        TEST_ASSERT(bigint_is_zero(&work));

        for (sh = 0; sh <= 192; sh += 64) {
            for (id_i = 0; id_i < sizeof(dens)/sizeof(dens[0]); id_i++) {
                uint64_t den = dens[id_i];
                /* Build base = (seed * 2^sh) * den so den divides base*num
                 * for every num, while also testing 1-limb cases at sh == 0
                 * when den fits in < 32 bits. */
                bigint_set_u64(&base, 0x13579BDFULL);
                if (sh > 0) bigint_mul_prime_pow(&base, 2, sh);
                bigint_mul_u64(&ref, &base, den);
                for (in_i = 0; in_i < sizeof(nums)/sizeof(nums[0]); in_i++) {
                    uint64_t num = nums[in_i];
                    bigint_t expected;
                    bigint_init(&expected);
                    bigint_mul_u64(&expected, &base, num);
                    bigint_copy(&work, &ref);
                    bigint_mul_div_u64_exact(&work, num, den);
                    TEST_ASSERT(bigint_cmp(&work, &expected) == 0);
                    bigint_free(&expected);
                }
            }
        }
        bigint_free(&base); bigint_free(&work); bigint_free(&ref);
    }

#if LDBL_MANT_DIG == 113
    /* Regression: 128-bit IEEE binary128 long double (arm64/ppc64le/riscv64/s390x)
     * previously double-counted bit (n - 65), turning 2^65 + 3 into 2^65 + 7. */
    {
        bigint_set_u64(&a, 1);
        bigint_mul_prime_pow(&a, 2, 65);
        bigint_set_u64(&b, 3);
        bigint_add(&r, &a, &b);
        TEST_ASSERT(bigint_to_long_double(&r) == ldexpl(1.0L, 65) + 3.0L);
    }
#endif

#ifdef WIGNERNJ_HAVE_QUADMATH
    /* Exact 0.5-ULP IEEE 754 binary128 round-to-nearest-even tests for
     * bigint_to_float128 and bigint_frexp_q (extract_mantissa_128). */
    {
        int exp2;
        __float128 mq;
        /* 1. Multi-word exact: 2^65 + 3 (exact in 113 bits) */
        bigint_set_u64(&a, 1);
        bigint_mul_prime_pow(&a, 2, 65);
        bigint_set_u64(&b, 3);
        bigint_add(&r, &a, &b);
        TEST_ASSERT(bigint_to_float128(&r) == ldexpq(1.0Q, 65) + 3.0Q);

        /* 2. Exact half-ULP tie with even LSB: 2^113 + 1 -> rounds down to 2^113 */
        bigint_set_u64(&a, 1);
        bigint_mul_prime_pow(&a, 2, 113);
        bigint_set_u64(&b, 1);
        bigint_add(&r, &a, &b);
        TEST_ASSERT(bigint_to_float128(&r) == ldexpq(1.0Q, 113));

        /* 3. Exact half-ULP tie with odd LSB: 2^113 + 3 -> rounds up to 2^113 + 4 */
        bigint_set_u64(&b, 3);
        bigint_add(&r, &a, &b);
        TEST_ASSERT(bigint_to_float128(&r) == ldexpq(1.0Q, 113) + 4.0Q);

        /* 4. Half-ULP + sticky bit: 2^114 + 2 + 1 -> rounds up to 2^114 + 4 */
        bigint_set_u64(&a, 1);
        bigint_mul_prime_pow(&a, 2, 114);
        bigint_set_u64(&b, 3);
        bigint_add(&r, &a, &b);
        TEST_ASSERT(bigint_to_float128(&r) == ldexpq(1.0Q, 114) + 4.0Q);

        /* 5. Mantissa overflow carry: 2^114 - 1 -> rounds up to 2^114
         *    (frexp_q must return 0.5Q with exp2 == 115). */
        bigint_set_u64(&b, 1);
        bigint_sub_signed(&r, &a, &b);
        TEST_ASSERT(bigint_to_float128(&r) == ldexpq(1.0Q, 114));
        mq = bigint_frexp_q(&r, &exp2);
        TEST_ASSERT(mq == 0.5Q && exp2 == 115);
        /* Exact values of 49 and 113 bits, and zero. */
        bigint_set_u64(&r, ((uint64_t)1 << 48) + 1);
        TEST_ASSERT(bigint_to_float128(&r) == ldexpq(1.0Q, 48) + 1.0Q);
        bigint_set_u64(&a, 1);
        bigint_mul_prime_pow(&a, 2, 112);
        bigint_set_u64(&b, 1);
        bigint_add(&r, &a, &b);
        TEST_ASSERT(bigint_to_float128(&r) == ldexpq(1.0Q, 112) + 1.0Q);
        bigint_set_zero(&r);
        TEST_ASSERT(bigint_to_float128(&r) == 0.0Q);
    }
#endif

    /* Regression: wignernj_exact_mul_sqrt_int must factor primes above
     * PRIME_SIEVE_LIMIT (previously dropped any residual prime > 20011). */
    {
        wignernj_exact_t ex;
        wignernj_exact_init(&ex);
        bigint_set_u64(&ex.sum, 1);
        bigint_set_u64(&ex.int_num, 1);
        bigint_set_u64(&ex.int_den, 1);
        bigint_set_u64(&ex.sqrt_num, 1);
        bigint_set_u64(&ex.sqrt_den, 1);
        /* 9 * 20021 = 3^2 * 20021 (where 20021 is prime > 20011):
         * int_num must become 3, sqrt_num must become 20021. */
        wignernj_exact_mul_sqrt_int(&ex, 9 * 20021);
        TEST_ASSERT(bigint_to_double(&ex.int_num)  == 3.0);
        TEST_ASSERT(bigint_to_double(&ex.sqrt_num) == 20021.0);
        /* Multiplying by sqrt(20021 * 20021) puts 20021 into int_num. */
        wignernj_exact_mul_sqrt_int(&ex, 20021 * 20021);
        TEST_ASSERT(bigint_to_double(&ex.int_num)  == 3.0 * 20021.0);
        TEST_ASSERT(bigint_to_double(&ex.sqrt_num) == 20021.0);
        wignernj_exact_free(&ex);
    }

    /* Products of large operands, balanced and unbalanced, on both sides of
     * the Karatsuba threshold.  The symbols only reach these sizes at very
     * large j, so the routines are tested directly. */
    {
        static const int sizes[][2] = {
            {31, 31}, {32, 32}, {33, 32}, {40, 100}, {65, 64},
            {129, 127}, {33, 300}, {200, 200}
        };
        uint64_t state = 0x9E3779B97F4A7C15ULL;
        bigint_ws_t ws;
        bigint_t ref;
        size_t k;
        int ones;
        bigint_ws_init(&ws);
        bigint_init(&ref);
        for (k = 0; k < sizeof(sizes) / sizeof(sizes[0]); k++) {
            for (ones = 0; ones < 2; ones++) {
                make_operand(&a, sizes[k][0], ones, &state, NULL, NULL);
                make_operand(&b, sizes[k][1], ones, &state, &a, &ref);
                bigint_mul(&r, &a, &b);
                TEST_ASSERT(bigint_cmp(&r, &ref) == 0);
                bigint_mul_ws(&r, &b, &a, &ws);
                TEST_ASSERT(bigint_cmp(&r, &ref) == 0);
                bigint_mul_ws(&a, &a, &b, &ws);   /* aliased output */
                TEST_ASSERT(bigint_cmp(&a, &ref) == 0);
            }
        }
        bigint_free(&ref);
        bigint_ws_free(&ws);
    }

    /* bigint_div_prime_pow with p == 2: word-aligned, mixed and full shifts */
    {
        static const int shifts[] = {1, 63, 64, 65, 128, 200};
        size_t k;
        for (k = 0; k < sizeof(shifts) / sizeof(shifts[0]); k++) {
            bigint_set_u64(&a, 0xFEDCBA9876543211ULL);
            bigint_mul_prime_pow(&a, 3, 50);
            bigint_copy(&b, &a);
            bigint_mul_prime_pow(&a, 2, shifts[k]);
            bigint_div_prime_pow(&a, 2, shifts[k]);
            TEST_ASSERT(bigint_cmp(&a, &b) == 0);
        }
        bigint_set_u64(&a, 5);
        bigint_div_prime_pow(&a, 2, 64);
        TEST_ASSERT(bigint_is_zero(&a));
    }

    bigint_free(&a); bigint_free(&b); bigint_free(&r);
    SUMMARY();
}
