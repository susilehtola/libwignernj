/* SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 Susi Lehtola
 *
 * Wigner 9j symbol via exact prime-factorization arithmetic.
 *
 * Formula (Racah W-coefficient representation):
 *   {j11 j12 j13}
 *   {j21 j22 j23} = (-1)^(tj13+tj22+tj31) * sum_k (2k+1)
 *   {j31 j32 j33}
 *       * {j11 j21 j31} * {j11 j12 j13} * {j22 j21 j23}
 *         {j32 j33  k }   {j23 j33  k }   { k  j12 j32}
 *
 * (Phase exponent is in 2j units; tj values are always integers so the phase
 * is always ±1.)
 *
 * Exactness argument: the product of the three 6j symbols at each k is
 *   sqrt(C) * rational(k) * R1(k) * R2(k) * R3(k)
 * where sqrt(C) is formed by the six k-independent Delta factors (two per 6j):
 *   Δ(j11,j21,j31), Δ(j32,j33,j31), Δ(j11,j12,j13), Δ(j23,j33,j13),
 *   Δ(j22,j21,j23), Δ(j22,j12,j32)
 * and rational(k) = Δ²(j11,j33,k)·Δ²(j21,j32,k)·Δ²(j12,j23,k) is purely
 * rational (each k-dependent Δ appears exactly twice across the three 6j
 * symbols, making it a perfect square and thus rational).  Ri(k) is the
 * Racah integer sum for the i-th 6j.  The 9j therefore has the form
 * sqrt(C) × exact_integer, enabling the same exact pipeline as 3j and 6j.
 *
 * k range: max(|j11-j33|,|j21-j32|,|j12-j23|) <= k <= min(j11+j33,j21+j32,j12+j23)
 */
#include "wignernj_exact.h"
#include "pfrac.h"
#include "primes.h"
#include "scratch.h"
#include "wignernj.h"
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/* ── helpers ─────────────────────────────────────────────────────────────── */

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

static int max3(int a, int b, int c)
{ int m = a; if (b > m) m = b; if (c > m) m = c; return m; }

static int min3(int a, int b, int c)
{ int m = a; if (b < m) m = b; if (c < m) m = c; return m; }

static int selection_rules_9j(int tj11, int tj12, int tj13,
                               int tj21, int tj22, int tj23,
                               int tj31, int tj32, int tj33)
{
    return triangle_ok(tj11, tj12, tj13) &&
           triangle_ok(tj21, tj22, tj23) &&
           triangle_ok(tj31, tj32, tj33) &&
           triangle_ok(tj11, tj21, tj31) &&
           triangle_ok(tj12, tj22, tj32) &&
           triangle_ok(tj13, tj23, tj33);
}

/* Δ(a,b,c) = sqrt[(a+b-c)!(a-b+c)!(-a+b+c)!/(a+b+c+1)!]; add to pfrac. */
static void add_delta_sqrt(pfrac_t *f, int ta, int tb, int tc)
{
    pfrac_mul_factorial(f, (ta + tb - tc) / 2);
    pfrac_mul_factorial(f, (ta - tb + tc) / 2);
    pfrac_mul_factorial(f, (-ta + tb + tc) / 2);
    pfrac_div_factorial(f, (ta + tb + tc) / 2 + 1);
}

/* 1 / Δ²(a,b,c) = (a+b+c+1)! / [(a+b-c)!(a-b+c)!(-a+b+c)!], which is an
 * exact positive integer ((a+b+c+1) times a trinomial coefficient). */
static void add_inv_delta_sq(pfrac_t *f, int ta, int tb, int tc)
{
    pfrac_mul_factorial(f, (ta + tb + tc) / 2 + 1);
    pfrac_div_factorial(f, (ta + tb - tc) / 2);
    pfrac_div_factorial(f, (ta - tb + tc) / 2);
    pfrac_div_factorial(f, (-ta + tb + tc) / 2);
}

/*
 * Exact Racah integer sum for 6j {a b c; d e f} (2j-integer args).
 * Because every 6j Racah term T_s = (s+1) * multinomial(s; ...) is an
 * exact positive integer, its LCM denominator is identically 1.  We
 * therefore factor only the single seed T_{s_min} into term0 and step
 * s = s_min .. s_max via bigint_mul_div_u64_exact in a single pass.
 */
static void racah_6j_sum(int tj1, int tj2, int tj3,
                          int tj4, int tj5, int tj6,
                          bigint_t *sum_out, int *sum_sign_out,
                          pfrac_t *term0,
                          bigint_t *sum_pos, bigint_t *sum_neg,
                          bigint_t *scaled,
                          bigint_ws_t *ws)
{
    int s, s_min, s_max;
    int ia1 = (tj1 + tj2 + tj3) / 2;
    int ia2 = (tj1 + tj5 + tj6) / 2;
    int ia3 = (tj4 + tj2 + tj6) / 2;
    int ia4 = (tj4 + tj5 + tj3) / 2;
    int ib1 = (tj1 + tj2 + tj4 + tj5) / 2;
    int ib2 = (tj2 + tj3 + tj5 + tj6) / 2;
    int ib3 = (tj1 + tj3 + tj4 + tj6) / 2;

    s_min = ia1;
    if (ia2 > s_min) s_min = ia2;
    if (ia3 > s_min) s_min = ia3;
    if (ia4 > s_min) s_min = ia4;

    s_max = ib1;
    if (ib2 < s_max) s_max = ib2;
    if (ib3 < s_max) s_max = ib3;

    if (s_min > s_max) {
        bigint_set_zero(sum_out);
        *sum_sign_out = 1;
        return;
    }

    pfrac_zero(term0);
    pfrac_mul_factorial(term0, s_min + 1);
    pfrac_div_factorial(term0, s_min - ia1);
    pfrac_div_factorial(term0, s_min - ia2);
    pfrac_div_factorial(term0, s_min - ia3);
    pfrac_div_factorial(term0, s_min - ia4);
    pfrac_div_factorial(term0, ib1 - s_min);
    pfrac_div_factorial(term0, ib2 - s_min);
    pfrac_div_factorial(term0, ib3 - s_min);

    bigint_set_u64(scaled, 1);
    pfrac_bigint_mul_prime_pow_array(scaled, term0->exp, term0->max_idx, ws);

    if (s_min == s_max) {
        bigint_copy(sum_out, scaled);
        *sum_sign_out = (s_min & 1) ? -1 : 1;
        return;
    }

#if MAX_FACTORIAL_ARG > 55108
#error "MAX_FACTORIAL_ARG too large for batched 9j inner-Racah ratio update; the wigner6j.c bound applies here too"
#endif
    {
        uint64_t a1 = (uint64_t)ia1, a2 = (uint64_t)ia2;
        uint64_t a3 = (uint64_t)ia3, a4 = (uint64_t)ia4;
        uint64_t b1 = (uint64_t)ib1, b2 = (uint64_t)ib2, b3 = (uint64_t)ib3;

        bigint_set_zero(sum_pos);
        bigint_set_zero(sum_neg);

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
    }

    *sum_sign_out = bigint_sub_signed(sum_out, sum_pos, sum_neg);
}

/* Exact maximum factorial argument referenced by wigner9j_exact for
 * already-validated 9j arguments and computed tk_max. */
static int max_factorial_9j_checked(int tj11, int tj12, int tj13,
                                    int tj21, int tj22, int tj23,
                                    int tj31, int tj32, int tj33,
                                    int tk_max)
{
    int t[9];
    int i, m = 1;
    t[0] = (tj11 + tj21 + tj31) / 2 + 1;
    t[1] = (tj32 + tj33 + tj31) / 2 + 1;
    t[2] = (tj11 + tj12 + tj13) / 2 + 1;
    t[3] = (tj23 + tj33 + tj13) / 2 + 1;
    t[4] = (tj22 + tj21 + tj23) / 2 + 1;
    t[5] = (tj22 + tj12 + tj32) / 2 + 1;
    t[6] = (tj11 + tj33 + tk_max) / 2 + 1;
    t[7] = (tj21 + tj32 + tk_max) / 2 + 1;
    t[8] = (tj12 + tj23 + tk_max) / 2 + 1;
    for (i = 0; i < 9; i++)
        if (t[i] > m) m = t[i];
    return m;
}

/* ── exact 9j ────────────────────────────────────────────────────────────── */

void wigner9j_exact(int tj11, int tj12, int tj13,
                    int tj21, int tj22, int tj23,
                    int tj31, int tj32, int tj33,
                    wignernj_exact_t *out)
{
    int tk, tk_min, tk_max, max_fact;
    wignernj_scratch_t *scratch;
    bigint_ws_t *ws;
    pfrac_t  *outer, *kdep0, *work_pf;
    int      *global_lcm;
    bigint_t *sum_pos, *sum_neg, *scaled, *s1, *s2, *s3, *tmp;
    bigint_t *inner_pos, *inner_neg, *inner_scaled, *kdep_scaled;
    int ss1, ss2, ss3;
    int global_lcm_max;
    size_t mw, mw_prod;

    wignernj_exact_reset(out);

    if (!selection_rules_9j(tj11,tj12,tj13,tj21,tj22,tj23,tj31,tj32,tj33)) {
        out->is_zero = 1;
        return;
    }
    if (tj11 > 2 * MAX_FACTORIAL_ARG || tj12 > 2 * MAX_FACTORIAL_ARG ||
        tj13 > 2 * MAX_FACTORIAL_ARG || tj21 > 2 * MAX_FACTORIAL_ARG ||
        tj22 > 2 * MAX_FACTORIAL_ARG || tj23 > 2 * MAX_FACTORIAL_ARG ||
        tj31 > 2 * MAX_FACTORIAL_ARG || tj32 > 2 * MAX_FACTORIAL_ARG ||
        tj33 > 2 * MAX_FACTORIAL_ARG)
        pfrac_check_factorial_limit(MAX_FACTORIAL_ARG + 1);

    tk_min = max3(abs(tj11 - tj33), abs(tj12 - tj23), abs(tj21 - tj32));
    tk_max = min3(tj11 + tj33,       tj12 + tj23,       tj21 + tj32);
    if (((tk_min + tj11 + tj33) & 1) != 0) tk_min++;
    if (((tk_max + tj11 + tj33) & 1) != 0) tk_max--;
    if (tk_min > tk_max) { out->is_zero = 1; return; }

    out->sign = (((tj13 + tj22 + tj31) & 1) == 0) ? 1 : -1;

    /* Validate the k-dependent factorial ceiling up front before Pass 1
     * indexes g_spf_pack, and size buffers consistently with warmup_to. */
    max_fact = max_factorial_9j_checked(tj11, tj12, tj13,
                                        tj21, tj22, tj23,
                                        tj31, tj32, tj33, tk_max);
    pfrac_check_factorial_limit(max_fact);

    mw      = bigint_words_for_factorial(max_fact + 4);
    mw_prod = 5 * mw;

    scratch       = wignernj_scratch_acquire();
    ws            = &scratch->ws;
    outer         = &scratch->pfracs[0];
    kdep0         = &scratch->pfracs[1];
    work_pf       = &scratch->pfracs[2];
    global_lcm    =  scratch->lcm_exp[0];
    s1            = &scratch->bigints[0];
    s2            = &scratch->bigints[1];
    s3            = &scratch->bigints[2];
    tmp           = &scratch->bigints[3];
    scaled        = &scratch->bigints[4];
    sum_pos       = &scratch->bigints[5];
    sum_neg       = &scratch->bigints[6];
    inner_pos     = &scratch->bigints[7];
    inner_neg     = &scratch->bigints[8];
    inner_scaled  = &scratch->bigints[9];
    kdep_scaled   = &scratch->bigints[10];

    bigint_ws_reserve(ws, mw_prod);
    pfrac_zero(outer);
    pfrac_zero(kdep0);
    wignernj_scratch_lcm_clear(scratch, 0);

    bigint_set_zero(s1);           bigint_reserve(s1,           mw);
    bigint_set_zero(s2);           bigint_reserve(s2,           mw);
    bigint_set_zero(s3);           bigint_reserve(s3,           mw);
    bigint_set_zero(tmp);          bigint_reserve(tmp,          mw_prod);
    bigint_set_zero(scaled);       bigint_reserve(scaled,       mw_prod);
    bigint_set_zero(sum_pos);      bigint_reserve(sum_pos,      mw_prod);
    bigint_set_zero(sum_neg);      bigint_reserve(sum_neg,      mw_prod);
    bigint_set_zero(inner_pos);    bigint_reserve(inner_pos,    mw);
    bigint_set_zero(inner_neg);    bigint_reserve(inner_neg,    mw);
    bigint_set_zero(inner_scaled); bigint_reserve(inner_scaled, mw);
    bigint_set_zero(kdep_scaled);  bigint_reserve(kdep_scaled,  mw_prod);

    /* Outer sqrt: product of the six k-independent Δ factors. */
    add_delta_sqrt(outer, tj11, tj21, tj31);
    add_delta_sqrt(outer, tj32, tj33, tj31);
    add_delta_sqrt(outer, tj11, tj12, tj13);
    add_delta_sqrt(outer, tj23, tj33, tj13);
    add_delta_sqrt(outer, tj22, tj21, tj23);
    add_delta_sqrt(outer, tj22, tj12, tj32);

    /* ── Pass 1: sparse SPF walk of D_kdep(k) = 1 / [Δ²_1 Δ²_2 Δ²_3] ──
     *
     * Because the three inner 6j Racah sums are pure integers (LCM == 1),
     * global_lcm depends ONLY on D_kdep(k), eliminating all 3*n_k
     * Pass-1 racah_6j_sum evaluations.  Furthermore, D_kdep(k+1)/D_kdep(k)
     * is a ratio of 12 small integers <= MAX_FACTORIAL_ARG, so global_lcm
     * is found in O(j log log j) via g_spf_pack. */
    add_inv_delta_sq(kdep0, tj11, tj33, tk_min);
    add_inv_delta_sq(kdep0, tj21, tj32, tk_min);
    add_inv_delta_sq(kdep0, tj12, tj23, tk_min);

    pfrac_copy(work_pf, kdep0);
    global_lcm_max = (int)g_pi_table[max_fact];
    if (kdep0->max_idx > 0)
        memcpy(global_lcm, kdep0->exp, (size_t)kdep0->max_idx * sizeof(int));

    {
        int * restrict c_exp = work_pf->exp;
        int * restrict l_exp = global_lcm;
        for (tk = tk_min; tk < tk_max; tk += 2) {
            int u1 = (tj11 - tj33 + tk) / 2 + 1, v1 = (-tj11 + tj33 + tk) / 2 + 1;
            int w1 = (tj11 + tj33 - tk) / 2,     z1 = (tj11 + tj33 + tk) / 2 + 2;
            int u2 = (tj21 - tj32 + tk) / 2 + 1, v2 = (-tj21 + tj32 + tk) / 2 + 1;
            int w2 = (tj21 + tj32 - tk) / 2,     z2 = (tj21 + tj32 + tk) / 2 + 2;
            int u3 = (tj12 - tj23 + tk) / 2 + 1, v3 = (-tj12 + tj23 + tk) / 2 + 1;
            int w3 = (tj12 + tj23 - tk) / 2,     z3 = (tj12 + tj23 + tk) / 2 + 2;

            pfrac_spf_dec(c_exp, u1); pfrac_spf_dec(c_exp, v1);
            pfrac_spf_dec(c_exp, u2); pfrac_spf_dec(c_exp, v2);
            pfrac_spf_dec(c_exp, u3); pfrac_spf_dec(c_exp, v3);

            pfrac_spf_inc_lcm(c_exp, l_exp, w1);
            pfrac_spf_inc_lcm(c_exp, l_exp, z1);
            pfrac_spf_inc_lcm(c_exp, l_exp, w2);
            pfrac_spf_inc_lcm(c_exp, l_exp, z2);
            pfrac_spf_inc_lcm(c_exp, l_exp, w3);
            pfrac_spf_inc_lcm(c_exp, l_exp, z3);
        }
    }
    if (global_lcm_max > work_pf->max_idx) work_pf->max_idx = global_lcm_max;
    wignernj_scratch_lcm_dirty(scratch, 0, global_lcm_max);

    /* ── Pass 2: accumulate over k with ratio recurrence on kdep_scaled ── */
    pfrac_lcm_scaled_product(kdep_scaled, global_lcm, kdep0->exp, -1,
                              global_lcm_max, ws);

    for (tk = tk_min; tk <= tk_max; tk += 2) {
        racah_6j_sum(tj11,tj21,tj31, tj32,tj33,tk, s1,&ss1, work_pf,
                     inner_pos, inner_neg, inner_scaled, ws);
        if (!bigint_is_zero(s1)) {
            racah_6j_sum(tj11,tj12,tj13, tj23,tj33,tk, s2,&ss2, work_pf,
                         inner_pos, inner_neg, inner_scaled, ws);
            if (!bigint_is_zero(s2)) {
                racah_6j_sum(tj22,tj21,tj23, tk,tj12,tj32, s3,&ss3, work_pf,
                             inner_pos, inner_neg, inner_scaled, ws);
                if (!bigint_is_zero(s3)) {
                    bigint_mul_u64(scaled, kdep_scaled, (uint64_t)(tk + 1));
                    bigint_mul_ws(tmp,    scaled, s1, ws);
                    bigint_mul_ws(scaled, tmp,    s2, ws);
                    bigint_mul_ws(tmp,    scaled, s3, ws);

                    if (ss1 * ss2 * ss3 > 0) bigint_add(sum_pos, sum_pos, tmp);
                    else                     bigint_add(sum_neg, sum_neg, tmp);
                }
            }
        }

        if (tk < tk_max) {
            uint64_t u1 = (uint64_t)((tj11 - tj33 + tk) / 2 + 1);
            uint64_t v1 = (uint64_t)((-tj11 + tj33 + tk) / 2 + 1);
            uint64_t w1 = (uint64_t)((tj11 + tj33 - tk) / 2);
            uint64_t z1 = (uint64_t)((tj11 + tj33 + tk) / 2 + 2);
            uint64_t u2 = (uint64_t)((tj21 - tj32 + tk) / 2 + 1);
            uint64_t v2 = (uint64_t)((-tj21 + tj32 + tk) / 2 + 1);
            uint64_t w2 = (uint64_t)((tj21 + tj32 - tk) / 2);
            uint64_t z2 = (uint64_t)((tj21 + tj32 + tk) / 2 + 2);
            uint64_t u3 = (uint64_t)((tj12 - tj23 + tk) / 2 + 1);
            uint64_t v3 = (uint64_t)((-tj12 + tj23 + tk) / 2 + 1);
            uint64_t w3 = (uint64_t)((tj12 + tj23 - tk) / 2);
            uint64_t z3 = (uint64_t)((tj12 + tj23 + tk) / 2 + 2);

            uint64_t num12 = (u1 * v1) * (u2 * v2);
            uint64_t num3  = (u3 * v3);
            uint64_t den12 = (w1 * z1) * (w2 * z2);
            uint64_t den3  = (w3 * z3);

            bigint_mul_u64(kdep_scaled, kdep_scaled, num12);
            bigint_mul_div_u64_exact(kdep_scaled, num3, den12);
            bigint_div_u64_exact(kdep_scaled, kdep_scaled, den3);
        }
    }

    bigint_reserve(&out->sum, mw_prod);
    out->sum_sign = bigint_sub_signed(&out->sum, sum_pos, sum_neg);

    /* Fold global_lcm^{-1} directly into outer (subtract 2*global_lcm)
     * before materialisation so common primes cancel in pfrac space. */
    {
        int pi;
        int * restrict o_exp = outer->exp;
        const int * restrict l_exp = global_lcm;
        for (pi = 0; pi < global_lcm_max; pi++)
            o_exp[pi] -= 2 * l_exp[pi];
        if (global_lcm_max > outer->max_idx) outer->max_idx = global_lcm_max;
    }

    bigint_reserve(&out->int_num,  mw_prod);
    bigint_reserve(&out->int_den,  mw_prod);
    bigint_reserve(&out->sqrt_num, mw_prod);
    bigint_reserve(&out->sqrt_den, mw_prod);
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

int wigner9j_max_factorial(int tj11, int tj12, int tj13,
                           int tj21, int tj22, int tj23,
                           int tj31, int tj32, int tj33)
{
    /* Exact maximum factorial argument referenced by wigner9j_exact:
     * the largest triangle-Delta denominator (ta+tb+tc)/2 + 1 across
     * the 6 outer triangles and the 3 k-dependent triangles at tk_max. */
    int tk_min, tk_max;
    if (!selection_rules_9j(tj11,tj12,tj13,tj21,tj22,tj23,tj31,tj32,tj33))
        return 1;
    if (tj11 > 2 * MAX_FACTORIAL_ARG || tj12 > 2 * MAX_FACTORIAL_ARG ||
        tj13 > 2 * MAX_FACTORIAL_ARG || tj21 > 2 * MAX_FACTORIAL_ARG ||
        tj22 > 2 * MAX_FACTORIAL_ARG || tj23 > 2 * MAX_FACTORIAL_ARG ||
        tj31 > 2 * MAX_FACTORIAL_ARG || tj32 > 2 * MAX_FACTORIAL_ARG ||
        tj33 > 2 * MAX_FACTORIAL_ARG)
        return MAX_FACTORIAL_ARG + 1;
    tk_min = max3(abs(tj11 - tj33), abs(tj12 - tj23), abs(tj21 - tj32));
    tk_max = min3(tj11 + tj33,       tj12 + tj23,       tj21 + tj32);
    if (((tk_min + tj11 + tj33) & 1) != 0) tk_min++;
    if (((tk_max + tj11 + tj33) & 1) != 0) tk_max--;
    if (tk_min > tk_max) return 1;
    return max_factorial_9j_checked(tj11, tj12, tj13,
                                    tj21, tj22, tj23,
                                    tj31, tj32, tj33, tk_max);
}

float wigner9j_f(int tj11, int tj12, int tj13,
                 int tj21, int tj22, int tj23,
                 int tj31, int tj32, int tj33)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    float result;
    wigner9j_exact(tj11,tj12,tj13, tj21,tj22,tj23, tj31,tj32,tj33, &s->exact);
    result = wignernj_exact_to_float(&s->exact);
    wignernj_scratch_relinquish(s);
    return result;
}

double wigner9j(int tj11, int tj12, int tj13,
                int tj21, int tj22, int tj23,
                int tj31, int tj32, int tj33)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    double result;
    wigner9j_exact(tj11,tj12,tj13, tj21,tj22,tj23, tj31,tj32,tj33, &s->exact);
    result = wignernj_exact_to_double(&s->exact);
    wignernj_scratch_relinquish(s);
    return result;
}

long double wigner9j_l(int tj11, int tj12, int tj13,
                       int tj21, int tj22, int tj23,
                       int tj31, int tj32, int tj33)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    long double result;
    wigner9j_exact(tj11,tj12,tj13, tj21,tj22,tj23, tj31,tj32,tj33, &s->exact);
    result = wignernj_exact_to_long_double(&s->exact);
    wignernj_scratch_relinquish(s);
    return result;
}

#ifdef WIGNERNJ_HAVE_QUADMATH
__float128 wigner9j_q(int tj11, int tj12, int tj13,
                      int tj21, int tj22, int tj23,
                      int tj31, int tj32, int tj33)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    __float128 result;
    wigner9j_exact(tj11,tj12,tj13, tj21,tj22,tj23, tj31,tj32,tj33, &s->exact);
    result = wignernj_exact_to_float128(&s->exact);
    wignernj_scratch_relinquish(s);
    return result;
}
#endif

#ifdef WIGNERNJ_HAVE_MPFR
void wigner9j_mpfr(mpfr_t rop,
                   int tj11, int tj12, int tj13,
                   int tj21, int tj22, int tj23,
                   int tj31, int tj32, int tj33,
                   mpfr_rnd_t rnd)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    wigner9j_exact(tj11,tj12,tj13, tj21,tj22,tj23, tj31,tj32,tj33, &s->exact);
    wignernj_exact_to_mpfr(rop, &s->exact, rnd);
    wignernj_scratch_relinquish(s);
}
#endif
