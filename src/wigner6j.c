/* SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 Susi Lehtola
 *
 * Wigner 6j symbol via the Racah formula with prime-factorized
 * factorials (Dodds & Wiechers, CPC 4, 268 (1972)) and the multiword-
 * integer Racah sum of Johansson & Forssén (doi:10.1137/15M1021908).
 *
 * Racah formula:
 *   {j1 j2 j3}  = Delta(j1,j2,j3)*Delta(j1,j5,j6)*Delta(j4,j2,j6)*Delta(j4,j5,j3)
 *   {j4 j5 j6}
 *     * sum_s (-1)^s (s+1)! / [(s-j1-j2-j3)!(s-j1-j5-j6)!(s-j4-j2-j6)!
 *                               (s-j4-j5-j3)!(j1+j2+j4+j5-s)!
 *                               (j2+j3+j5+j6-s)!(j1+j3+j4+j6-s)!]
 */
#include "wignernj_exact.h"
#include "pfrac.h"
#include "primes.h"
#include "scratch.h"
#include "wignernj.h"
#include <stdint.h>

static int triangle_ok(int ta, int tb, int tc)
{
    int64_t a = ta, b = tb, c = tc;
    int64_t diff;
    if (a < 0 || b < 0 || c < 0) return 0;
    if ((a + b + c) & 1) return 0;
    diff = (a >= b) ? (a - b) : (b - a);
    if (c < diff || c > a + b) return 0;
    return 1;
}

static int selection_rules_6j(int tj1, int tj2, int tj3,
                               int tj4, int tj5, int tj6)
{
    return triangle_ok(tj1, tj2, tj3) &&
           triangle_ok(tj1, tj5, tj6) &&
           triangle_ok(tj4, tj2, tj6) &&
           triangle_ok(tj4, tj5, tj3);
}

/* Summation bounds for the 6j Racah sum.
 * s_min = max(j1+j2+j3, j1+j5+j6, j4+j2+j6, j4+j5+j3)
 * s_max = min(j1+j2+j4+j5, j2+j3+j5+j6, j1+j3+j4+j6)
 * All in half-integer 2x representation.
 */
static void bounds_6j(int tj1, int tj2, int tj3,
                      int tj4, int tj5, int tj6,
                      int *s_min, int *s_max)
{
    int a, b, c, d;
    a = (tj1 + tj2 + tj3) / 2;
    b = (tj1 + tj5 + tj6) / 2;
    c = (tj4 + tj2 + tj6) / 2;
    d = (tj4 + tj5 + tj3) / 2;
    *s_min = a;
    if (b > *s_min) *s_min = b;
    if (c > *s_min) *s_min = c;
    if (d > *s_min) *s_min = d;

    a = (tj1 + tj2 + tj4 + tj5) / 2;
    b = (tj2 + tj3 + tj5 + tj6) / 2;
    c = (tj1 + tj3 + tj4 + tj6) / 2;
    *s_max = a;
    if (b < *s_max) *s_max = b;
    if (c < *s_max) *s_max = c;
}

/*
 * Add all four Delta triangle-coefficient sqrt factors to outer pfrac.
 * Each Delta(a,b,c) contributes:
 *   numerator:   (a+b-c)! (a-b+c)! (-a+b+c)!
 *   denominator: (a+b+c+1)!
 * (all divided by 2 since ta,tb,tc are 2x values)
 */
static void add_delta_sqrt(pfrac_t *outer, int ta, int tb, int tc)
{
    pfrac_mul_factorial(outer, (ta + tb - tc) / 2);
    pfrac_mul_factorial(outer, (ta - tb + tc) / 2);
    pfrac_mul_factorial(outer, (-ta + tb + tc) / 2);
    pfrac_div_factorial(outer, (ta + tb + tc) / 2 + 1);
}

void wigner6j_exact(int tj1, int tj2, int tj3,
                    int tj4, int tj5, int tj6,
                    wignernj_exact_t *out)
{
    int s, s_min, s_max;
    wignernj_scratch_t *scratch;
    bigint_ws_t *ws;
    pfrac_t  *outer, *term0;
    bigint_t *sum_pos, *sum_neg, *scaled;
    size_t mw;

    wignernj_exact_reset(out);

    if (!selection_rules_6j(tj1, tj2, tj3, tj4, tj5, tj6)) {
        out->is_zero = 1;
        return;
    }
    if (tj1 > 2 * MAX_FACTORIAL_ARG || tj2 > 2 * MAX_FACTORIAL_ARG ||
        tj3 > 2 * MAX_FACTORIAL_ARG || tj4 > 2 * MAX_FACTORIAL_ARG ||
        tj5 > 2 * MAX_FACTORIAL_ARG || tj6 > 2 * MAX_FACTORIAL_ARG)
        pfrac_check_factorial_limit(MAX_FACTORIAL_ARG + 1);

    bounds_6j(tj1, tj2, tj3, tj4, tj5, tj6, &s_min, &s_max);
    if (s_min > s_max) { out->is_zero = 1; return; }

    out->sign = 1; /* phase is carried by (-1)^s in the sum */

    /* Every Racah 6j term
     *   T_s = (s+1)! / [(s-a1)!(s-a2)!(s-a3)!(s-a4)!(b1-s)!(b2-s)!(b3-s)!]
     * is an exact positive integer: sum(a_i) == 2*sum(j) == sum(b_u), so the
     * seven non-negative denominator factorial arguments sum identically to s,
     * making T_s = (s+1) * multinomial(s; ...).  Therefore LCM == 1 identically
     * -- no Pass-1 LCM sweep is needed at all!  We factor only the single seed
     * T_{s_min} (whose largest factorial argument is s_min + 1, matching the
     * outer triangle-Delta denominator ceiling) and advance s = s_min .. s_max
     * via the fused integer recurrence bigint_mul_div_u64_exact. */
    mw = bigint_words_for_factorial(s_min + 5);

    scratch  = wignernj_scratch_acquire();
    ws       = &scratch->ws;
    outer    = &scratch->pfracs[0];
    term0    = &scratch->pfracs[1];
    sum_pos  = &scratch->bigints[0];
    sum_neg  = &scratch->bigints[1];
    scaled   = &scratch->bigints[2];

    bigint_ws_reserve(ws, mw);
    pfrac_zero(outer);
    pfrac_zero(term0);

    /* Outer sqrt = product of 4 Delta triangle coefficients */
    add_delta_sqrt(outer, tj1, tj2, tj3);
    add_delta_sqrt(outer, tj1, tj5, tj6);
    add_delta_sqrt(outer, tj4, tj2, tj6);
    add_delta_sqrt(outer, tj4, tj5, tj3);

    /* Seed term T_{s_min}.  Every prime exponent in term0 is >= 0.
     *
     * For the ratio update below, letting M = MAX_FACTORIAL_ARG - 1:
     *   b_u - s <= min(paired triangle sums) <= M,  s + 2 <= 2M + 1,
     *   s + 1 - a_i <= M,
     * so num <= (2M + 1) * M^3 and den <= M^4, both fitting in uint64_t
     * whenever MAX_FACTORIAL_ARG <= 55108. */
#if MAX_FACTORIAL_ARG > 55108
#error "MAX_FACTORIAL_ARG too large for batched 6j ratio update (quadruple product would overflow uint64); regenerate the prime table with a smaller LIMIT in tools/gen_prime_table.py, or split this loop into pairwise mul/div"
#endif
    {
        int ia1 = (tj1 + tj2 + tj3) / 2;
        int ia2 = (tj1 + tj5 + tj6) / 2;
        int ia3 = (tj4 + tj2 + tj6) / 2;
        int ia4 = (tj4 + tj5 + tj3) / 2;
        int ib1 = (tj1 + tj2 + tj4 + tj5) / 2;
        int ib2 = (tj2 + tj3 + tj5 + tj6) / 2;
        int ib3 = (tj1 + tj3 + tj4 + tj6) / 2;

        pfrac_mul_factorial(term0, s_min + 1);
        pfrac_div_factorial(term0, s_min - ia1);
        pfrac_div_factorial(term0, s_min - ia2);
        pfrac_div_factorial(term0, s_min - ia3);
        pfrac_div_factorial(term0, s_min - ia4);
        pfrac_div_factorial(term0, ib1 - s_min);
        pfrac_div_factorial(term0, ib2 - s_min);
        pfrac_div_factorial(term0, ib3 - s_min);

        bigint_reserve(scaled, mw);
        bigint_set_u64(scaled, 1);
        pfrac_bigint_mul_prime_pow_array(scaled, term0->exp,
                                          term0->max_idx, ws);

        bigint_reserve(&out->sum, mw);
        if (s_min == s_max) {
            bigint_copy(&out->sum, scaled);
            out->sum_sign = (s_min & 1) ? -1 : 1;
        } else {
            uint64_t a1 = (uint64_t)ia1, a2 = (uint64_t)ia2;
            uint64_t a3 = (uint64_t)ia3, a4 = (uint64_t)ia4;
            uint64_t b1 = (uint64_t)ib1, b2 = (uint64_t)ib2, b3 = (uint64_t)ib3;

            bigint_set_zero(sum_pos);
            bigint_set_zero(sum_neg);
            bigint_reserve(sum_pos, mw);
            bigint_reserve(sum_neg, mw);

            if ((s_min & 1) == 0) bigint_add(sum_pos, sum_pos, scaled);
            else                  bigint_add(sum_neg, sum_neg, scaled);

            for (s = s_min; s < s_max; s++) {
                uint64_t us  = (uint64_t)s;
                uint64_t num = (us + 2) * (b1 - us) * (b2 - us) * (b3 - us);
                uint64_t den = (us + 1 - a1) * (us + 1 - a2)
                             * (us + 1 - a3) * (us + 1 - a4);
                bigint_mul_div_u64_exact(scaled, num, den);

                if (((s + 1) & 1) == 0) bigint_add(sum_pos, sum_pos, scaled);
                else                    bigint_add(sum_neg, sum_neg, scaled);
            }

            out->sum_sign = bigint_sub_signed(&out->sum, sum_pos, sum_neg);
        }
    }

    bigint_reserve(&out->int_num,  mw);
    bigint_reserve(&out->int_den,  mw);
    bigint_reserve(&out->sqrt_num, mw);
    bigint_reserve(&out->sqrt_den, mw);
    bigint_set_u64(&out->int_num,  1);
    bigint_set_u64(&out->int_den,  1);
    bigint_set_u64(&out->sqrt_num, 1);
    bigint_set_u64(&out->sqrt_den, 1);

    pfrac_to_sqrt_rational_ws(outer,
                               &out->int_num, &out->int_den,
                               &out->sqrt_num, &out->sqrt_den, ws);

    wignernj_scratch_relinquish(scratch);
}

/* ── public API ──────────────────────────────────────────────────────────── */

int wigner6j_max_factorial(int tj1, int tj2, int tj3,
                           int tj4, int tj5, int tj6)
{
    /* Because wigner6j_exact factors only the outer triangle Deltas and
     * the seed term T_{s_min} (all subsequent terms are reached by integer
     * recurrence without consulting the prime table), the exact maximum
     * factorial argument referenced is s_min + 1 = max_triangle + 1. */
    int s_min, s_max;
    if (!selection_rules_6j(tj1, tj2, tj3, tj4, tj5, tj6)) return 1;
    if (tj1 > 2 * MAX_FACTORIAL_ARG || tj2 > 2 * MAX_FACTORIAL_ARG ||
        tj3 > 2 * MAX_FACTORIAL_ARG || tj4 > 2 * MAX_FACTORIAL_ARG ||
        tj5 > 2 * MAX_FACTORIAL_ARG || tj6 > 2 * MAX_FACTORIAL_ARG)
        return MAX_FACTORIAL_ARG + 1;
    bounds_6j(tj1, tj2, tj3, tj4, tj5, tj6, &s_min, &s_max);
    return s_min + 1;
}

float wigner6j_f(int tj1, int tj2, int tj3, int tj4, int tj5, int tj6)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    float result;
    wigner6j_exact(tj1, tj2, tj3, tj4, tj5, tj6, &s->exact);
    result = wignernj_exact_to_float(&s->exact);
    wignernj_scratch_relinquish(s);
    return result;
}

double wigner6j(int tj1, int tj2, int tj3, int tj4, int tj5, int tj6)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    double result;
    wigner6j_exact(tj1, tj2, tj3, tj4, tj5, tj6, &s->exact);
    result = wignernj_exact_to_double(&s->exact);
    wignernj_scratch_relinquish(s);
    return result;
}

long double wigner6j_l(int tj1, int tj2, int tj3, int tj4, int tj5, int tj6)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    long double result;
    wigner6j_exact(tj1, tj2, tj3, tj4, tj5, tj6, &s->exact);
    result = wignernj_exact_to_long_double(&s->exact);
    wignernj_scratch_relinquish(s);
    return result;
}

#ifdef WIGNERNJ_HAVE_QUADMATH
__float128 wigner6j_q(int tj1, int tj2, int tj3, int tj4, int tj5, int tj6)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    __float128 result;
    wigner6j_exact(tj1, tj2, tj3, tj4, tj5, tj6, &s->exact);
    result = wignernj_exact_to_float128(&s->exact);
    wignernj_scratch_relinquish(s);
    return result;
}
#endif

#ifdef WIGNERNJ_HAVE_MPFR
void wigner6j_mpfr(mpfr_t rop, int tj1, int tj2, int tj3,
                               int tj4, int tj5, int tj6, mpfr_rnd_t rnd)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    wigner6j_exact(tj1, tj2, tj3, tj4, tj5, tj6, &s->exact);
    wignernj_exact_to_mpfr(rop, &s->exact, rnd);
    wignernj_scratch_relinquish(s);
}
#endif
