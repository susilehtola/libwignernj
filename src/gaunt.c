/* SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 Susi Lehtola
 *
 * Gaunt coefficients: integral of three complex spherical harmonics.
 *
 * Phase convention:
 *   Y_l^m is taken in the Condon–Shortley phase, i.e.
 *     Y_l^m(θ,φ) = (-1)^m sqrt[(2l+1)/(4π) · (l-m)!/(l+m)!]
 *                  · P_l^m(cos θ) · e^{i m φ}    (m ≥ 0),
 *     Y_l^{-m}    = (-1)^m (Y_l^m)*,
 *   the convention of Edmonds (1957) and Varshalovich et al. (1988).
 *   The closed-form expression below in terms of two 3j symbols holds
 *   only under this phase convention; users of a different phase must
 *   adjust at the call site.
 *
 * Definition:
 *   G(l1,m1,l2,m2,l3,m3)
 *       = integral Y_{l1}^{m1}(Ω) Y_{l2}^{m2}(Ω) Y_{l3}^{m3}(Ω) dΩ
 *       = sqrt[(2l1+1)(2l2+1)(2l3+1) / (4π)]
 *         * (l1 l2 l3; 0 0 0) * (l1 l2 l3; m1 m2 m3)
 *
 * All l arguments must be non-negative integers; m must satisfy
 * m1+m2+m3=0 and |mi|<=li.  Arguments passed as tl=2*l, tm=2*m.
 *
 * Exact arithmetic path:
 *   The product of the two 3j symbols has the form
 *     (-1)^m3 * sqrt[outer_combined] * R0 * Rm
 *   where outer_combined = [Δ(l1,l2,l3)]² * (l1!)²(l2!)²(l3!)²
 *                          * (l1+m1)!(l1-m1)!(l2+m2)!(l2-m2)!(l3+m3)!(l3-m3)!
 *                          * (2l1+1)(2l2+1)(2l3+1) / 4
 *   and R0, Rm are the Racah integer sums for m=(0,0,0) and m=(m1,m2,m3).
 *   All factorial/integer factors are prime-factored exactly; only 1/sqrt(π)
 *   remains as a floating-point factor at the final conversion step.
 *
 * Phase derivation:
 *   phase_0 = (-1)^(l1-l2),   phase_m = (-1)^(l1-l2-m3)
 *   combined = (-1)^(2(l1-l2)-m3) = (-1)^(-m3) = (-1)^m3.
 */
#include "wignernj_exact.h"
#include "pfrac.h"
#include "primes.h"
#include "scratch.h"
#include "wignernj.h"
#include <stdint.h>
#include <string.h>
#include <math.h>        /* sqrtf, sqrt, sqrtl, acosl */

#ifndef M_PI
#define M_PI 3.14159265358979323846264338327950288
#endif

/* ── helpers ─────────────────────────────────────────────────────────────── */

/* Per-precision finish step: convert the exact tuple to T and divide by
 * sqrt(π).  Shared between {complex, real}-Y Gaunt so that the per-precision
 * π constants live in one place per precision rather than being duplicated
 * across both variants. */
static inline float gaunt_finish_f(const wignernj_exact_t *e)
{
    return wignernj_exact_to_float(e) / sqrtf((float)M_PI);
}
static inline double gaunt_finish_d(const wignernj_exact_t *e)
{
    return wignernj_exact_to_double(e) / sqrt(M_PI);
}
static inline long double gaunt_finish_l(const wignernj_exact_t *e)
{
    return wignernj_exact_to_long_double(e) / sqrtl(acosl(-1.0L));
}

#ifdef WIGNERNJ_HAVE_QUADMATH
static inline __float128 gaunt_finish_q(const wignernj_exact_t *e)
{
    return wignernj_exact_to_float128(e) / sqrtq(M_PIq);
}
#endif

#ifdef WIGNERNJ_HAVE_MPFR
/* In-place /sqrt(π) at the precision of rop.  No-op when rop is zero
 * (selection rules already fired). */
static void gaunt_finish_mpfr(mpfr_t rop, mpfr_rnd_t rnd)
{
    mpfr_t pi;
    if (mpfr_zero_p(rop)) return;
    mpfr_init2(pi, mpfr_get_prec(rop));
    mpfr_const_pi(pi, rnd);
    mpfr_sqrt(pi, pi, rnd);
    mpfr_div(rop, rop, pi, rnd);
    mpfr_clear(pi);
}
#endif

static int gaunt_triangle_ok(int ta, int tb, int tc)
{
    int64_t a = ta, b = tb, c = tc;
    int64_t diff;
    if (a < 0 || b < 0 || c < 0) return 0;
    if ((a + b + c) & 1) return 0;
    diff = (a >= b) ? (a - b) : (b - a);
    if (c < diff || c > a + b) return 0;
    return 1;
}

static int gaunt_selection_rules(int tl1, int tm1, int tl2, int tm2,
                                  int tl3, int tm3)
{
    /* All orbital l and m must be integers (tl = 2*l, tm = 2*m even). */
    if ((tl1 | tl2 | tl3 | tm1 | tm2 | tm3) & 1) return 0;
    if (!gaunt_triangle_ok(tl1, tl2, tl3))       return 0;
    /* Parity selection rule: l1 + l2 + l3 must be even (2*(l1+l2+l3) % 4 == 0). */
    if (((int64_t)tl1 + tl2 + tl3) & 2)          return 0;
    if ((int64_t)tm1 + tm2 + tm3 != 0)           return 0;
    if (tm1 < -tl1 || tm1 > tl1 ||
        tm2 < -tl2 || tm2 > tl2 ||
        tm3 < -tl3 || tm3 > tl3)                 return 0;
    return 1;
}

/*
 * Summation bounds for the 3j Racah sum (same logic as bounds_3j in wigner3j.c).
 */
static void gaunt_racah_bounds(int tj1, int tj2, int tj3, int tm1, int tm2,
                                int *s_min, int *s_max)
{
    int a = (tj2 - tj3 - tm1) / 2;
    int b = (tj1 + tm2 - tj3) / 2;
    int c;
    *s_min = (a > b) ? a : b;
    if (*s_min < 0) *s_min = 0;
    a = (tj1 + tj2 - tj3) / 2;
    b = (tj1 - tm1) / 2;
    c = (tj2 + tm2) / 2;
    *s_max = a;
    if (b < *s_max) *s_max = b;
    if (c < *s_max) *s_max = c;
}

/*
 * Racah integer sum for general-m 3j(j1,j2,j3; m1,m2,m3), no outer sqrt factor.
 * Fills sum_out (LCM-scaled magnitude), sum_sign_out, lcm_exp[0..*lcm_max_io)
 * and the new *lcm_max_io upper bound.  lcm_exp must be zeroed by the caller.
 */
static void gaunt_3j_racah_sum(int tj1, int tj2, int tj3,
                                int tm1, int tm2,
                                bigint_t *sum_out, int *sum_sign_out,
                                int *lcm_exp, int *lcm_max_io,
                                pfrac_t *term0, pfrac_t *cur,
                                bigint_t *sum_pos, bigint_t *sum_neg,
                                bigint_t *scaled,
                                bigint_ws_t *ws)
{
    int s, s_min, s_max;
    int lcm_max = 0;
    int ia, ib, ic, id, ie;

    gaunt_racah_bounds(tj1, tj2, tj3, tm1, tm2, &s_min, &s_max);

    if (s_min > s_max) {
        bigint_set_zero(sum_out);
        *sum_sign_out = 1;
        *lcm_max_io = 0;
        return;
    }

    ia = (tj1 + tj2 - tj3) / 2;
    ib = (tj1 - tm1) / 2;
    ic = (tj2 + tm2) / 2;
    id = (tj3 - tj2 + tm1) / 2;
    ie = (tj3 - tj1 - tm2) / 2;

    /* Seed denominator pfrac D_{s_min}. */
    pfrac_zero(term0);
    pfrac_mul_factorial(term0, s_min);
    pfrac_mul_factorial(term0, ia - s_min);
    pfrac_mul_factorial(term0, ib - s_min);
    pfrac_mul_factorial(term0, ic - s_min);
    pfrac_mul_factorial(term0, id + s_min);
    pfrac_mul_factorial(term0, ie + s_min);

    lcm_max = term0->max_idx;
    if (lcm_max > 0)
        memcpy(lcm_exp, term0->exp, (size_t)lcm_max * sizeof(int));

    if (s_min == s_max) {
        bigint_set_u64(sum_out, 1);
        *sum_sign_out = (s_min & 1) ? -1 : 1;
        *lcm_max_io = lcm_max;
        return;
    }

    /* Pass 1: sparse SPF walk of v_p(D_s) to find LCM. */
    pfrac_copy(cur, term0);
    lcm_max = (int)g_pi_table[(tj1 + tj2 + tj3) / 2];
    {
        int * restrict c_exp = cur->exp;
        int * restrict l_exp = lcm_exp;
        for (s = s_min; s < s_max; s++) {
            pfrac_spf_dec(c_exp, ia - s);
            pfrac_spf_dec(c_exp, ib - s);
            pfrac_spf_dec(c_exp, ic - s);
            pfrac_spf_inc_lcm(c_exp, l_exp, s + 1);
            pfrac_spf_inc_lcm(c_exp, l_exp, id + s + 1);
            pfrac_spf_inc_lcm(c_exp, l_exp, ie + s + 1);
        }
    }
    if (lcm_max > cur->max_idx) cur->max_idx = lcm_max;

    /* Pass 2: incremental walk via fused bigint_mul_div_u64_exact. */
#if MAX_FACTORIAL_ARG > 2642245
#error "MAX_FACTORIAL_ARG too large for batched Gaunt-Pass-2 ratio update (triple product would overflow uint64); regenerate the prime table with a smaller LIMIT in tools/gen_prime_table.py, or replace the batched mul/div in this loop with six single-factor calls"
#endif
    bigint_set_zero(sum_pos);
    bigint_set_zero(sum_neg);
    {
        uint64_t a = (uint64_t)ia, b = (uint64_t)ib, c = (uint64_t)ic;
        uint64_t d = (uint64_t)id, e = (uint64_t)ie;

        pfrac_lcm_scaled_product(scaled, lcm_exp, term0->exp, -1,
                                  lcm_max, ws);
        if ((s_min & 1) == 0) bigint_add(sum_pos, sum_pos, scaled);
        else                  bigint_add(sum_neg, sum_neg, scaled);

        for (s = s_min; s < s_max; s++) {
            uint64_t us  = (uint64_t)s;
            uint64_t num = (a - us) * (b - us) * (c - us);
            uint64_t den = (us + 1) * (d + us + 1) * (e + us + 1);
            bigint_mul_div_u64_exact(scaled, num, den);

            if (((s + 1) & 1) == 0) bigint_add(sum_pos, sum_pos, scaled);
            else                    bigint_add(sum_neg, sum_neg, scaled);
        }
    }

    *sum_sign_out = bigint_sub_signed(sum_out, sum_pos, sum_neg);
    *lcm_max_io = lcm_max;
}

/* ── exact Gaunt (without the 1/sqrt(π) factor) ─────────────────────────── */

/*
 * Fills *out such that G(l1,m1,l2,m2,l3,m3)
 *   = wignernj_exact_to_T(out) / sqrt(π).
 *
 * Uses the exact closed form (l1 l2 l3; 0 0 0) = (-1)^g * Δ(l1,l2,l3) * M_0
 * with integer multinomial M_0 = g! / [(g-l1)!(g-l2)!(g-l3)!], g = (l1+l2+l3)/2.
 * Folding M_0 directly into the outer pfrac cancels (l1!l2!l3!) algebraically
 * and eliminates both the first Racah sum and the big×big sum0*summ product.
 * When m1 == m2 == m3 == 0, both 3j factors equal (-1)^g * Δ * M_0, so no
 * Racah sum is needed at all.
 */
static void gaunt_exact(int tl1, int tm1, int tl2, int tm2, int tl3, int tm3,
                         wignernj_exact_t *out)
{
    int l1, l2, l3, m3, g;
    wignernj_scratch_t *scratch;
    bigint_ws_t *ws;
    pfrac_t  *outer, *term0, *cur;
    int      *lcmm;
    bigint_t *sum_pos, *sum_neg, *scaled;
    size_t mw, mw_prod;
    int lcmm_max = 0;

    wignernj_exact_reset(out);

    if (!gaunt_selection_rules(tl1, tm1, tl2, tm2, tl3, tm3)) {
        out->is_zero = 1;
        return;
    }
    if (tl1 > 2 * MAX_FACTORIAL_ARG || tl2 > 2 * MAX_FACTORIAL_ARG ||
        tl3 > 2 * MAX_FACTORIAL_ARG)
        pfrac_check_factorial_limit(MAX_FACTORIAL_ARG + 1);

    l1 = tl1 / 2;
    l2 = tl2 / 2;
    l3 = tl3 / 2;
    m3 = tm3 / 2;
    g  = (l1 + l2 + l3) / 2;

    mw      = bigint_words_for_factorial((tl1 + tl2 + tl3) / 2 + 5);
    mw_prod = 2 * mw;

    scratch  = wignernj_scratch_acquire();
    ws       = &scratch->ws;
    outer    = &scratch->pfracs[0];
    term0    = &scratch->pfracs[1];
    cur      = &scratch->pfracs[2];
    lcmm     =  scratch->lcm_exp[0];
    sum_pos  = &scratch->bigints[0];
    sum_neg  = &scratch->bigints[1];
    scaled   = &scratch->bigints[2];

    bigint_ws_reserve(ws, mw_prod);
    pfrac_zero(outer);

    /* Δ^4(l1,l2,l3) under sqrt -> Δ^2(l1,l2,l3) outside sqrt */
    pfrac_add_factorial_scaled(outer, l1 + l2 - l3, 2);
    pfrac_add_factorial_scaled(outer, l1 - l2 + l3, 2);
    pfrac_add_factorial_scaled(outer, -l1 + l2 + l3, 2);
    pfrac_add_factorial_scaled(outer, l1 + l2 + l3 + 1, -2);

    if (tm1 == 0 && tm2 == 0) {
        /* m=(0,0,0): product of two identical closed-form 3j symbols -> M_0^2
         * outside sqrt (M_0^4 under sqrt), strictly positive phase. */
        pfrac_add_factorial_scaled(outer, g,       4);
        pfrac_add_factorial_scaled(outer, g - l1, -4);
        pfrac_add_factorial_scaled(outer, g - l2, -4);
        pfrac_add_factorial_scaled(outer, g - l3, -4);

        pfrac_mul_int(outer, tl1 + 1);
        pfrac_mul_int(outer, tl2 + 1);
        pfrac_mul_int(outer, tl3 + 1);
        outer->exp[0] -= 2;
        if (outer->max_idx < 1) outer->max_idx = 1;

        out->sign     = 1;
        out->sum_sign = 1;
        bigint_reserve(&out->sum, 1);
        bigint_set_u64(&out->sum, 1);

        bigint_reserve(&out->int_num,  mw_prod);
        bigint_reserve(&out->int_den,  mw_prod);
        bigint_reserve(&out->sqrt_num, mw_prod);
        bigint_reserve(&out->sqrt_den, mw_prod);
        bigint_set_u64(&out->int_num,  1);
        bigint_set_u64(&out->int_den,  1);
        bigint_set_u64(&out->sqrt_num, 1);
        bigint_set_u64(&out->sqrt_den, 1);
        pfrac_to_sqrt_rational_ws(outer, &out->int_num, &out->int_den,
                                  &out->sqrt_num, &out->sqrt_den, ws);
        wignernj_scratch_relinquish(scratch);
        return;
    }

    /* General m != (0,0,0): fold M_0^2 from the m=0 3j into outer, plus
     * the (l_i ± m_i)! factorials from the general-m 3j. */
    out->sign = (((g + l1 - l2 - m3) & 1) == 0) ? 1 : -1;

    pfrac_add_factorial_scaled(outer, g,       2);
    pfrac_add_factorial_scaled(outer, g - l1, -2);
    pfrac_add_factorial_scaled(outer, g - l2, -2);
    pfrac_add_factorial_scaled(outer, g - l3, -2);

    if (tm1 == 0) {
        pfrac_add_factorial_scaled(outer, l1, 2);
    } else {
        pfrac_mul_factorial(outer, (tl1 + tm1) / 2);
        pfrac_mul_factorial(outer, (tl1 - tm1) / 2);
    }
    if (tm2 == 0) {
        pfrac_add_factorial_scaled(outer, l2, 2);
    } else {
        pfrac_mul_factorial(outer, (tl2 + tm2) / 2);
        pfrac_mul_factorial(outer, (tl2 - tm2) / 2);
    }
    if (tm3 == 0) {
        pfrac_add_factorial_scaled(outer, l3, 2);
    } else {
        pfrac_mul_factorial(outer, (tl3 + tm3) / 2);
        pfrac_mul_factorial(outer, (tl3 - tm3) / 2);
    }

    pfrac_mul_int(outer, tl1 + 1);
    pfrac_mul_int(outer, tl2 + 1);
    pfrac_mul_int(outer, tl3 + 1);
    outer->exp[0] -= 2;
    if (outer->max_idx < 1) outer->max_idx = 1;

    wignernj_scratch_lcm_clear(scratch, 0);
    bigint_reserve(sum_pos,   mw);
    bigint_reserve(sum_neg,   mw);
    bigint_reserve(scaled,    mw);
    bigint_reserve(&out->sum, mw);

    gaunt_3j_racah_sum(tl1, tl2, tl3, tm1, tm2,
                       &out->sum, &out->sum_sign, lcmm, &lcmm_max,
                       term0, cur, sum_pos, sum_neg, scaled, ws);
    wignernj_scratch_lcm_dirty(scratch, 0, lcmm_max);

    if (bigint_is_zero(&out->sum)) {
        out->is_zero = 1;
        wignernj_scratch_relinquish(scratch);
        return;
    }

    /* Fold lcmm^{-1} into outer (subtract 2*lcmm) before bigint materialisation
     * so common factorial primes cancel in pfrac space. */
    {
        int pi;
        int * restrict o_exp = outer->exp;
        const int * restrict l_exp = lcmm;
        for (pi = 0; pi < lcmm_max; pi++)
            o_exp[pi] -= 2 * l_exp[pi];
        if (lcmm_max > outer->max_idx) outer->max_idx = lcmm_max;
    }

    bigint_reserve(&out->int_num,  mw_prod);
    bigint_reserve(&out->int_den,  mw_prod);
    bigint_reserve(&out->sqrt_num, mw_prod);
    bigint_reserve(&out->sqrt_den, mw_prod);
    bigint_set_u64(&out->int_num,  1);
    bigint_set_u64(&out->int_den,  1);
    bigint_set_u64(&out->sqrt_num, 1);
    bigint_set_u64(&out->sqrt_den, 1);
    pfrac_to_sqrt_rational_ws(outer, &out->int_num, &out->int_den,
                              &out->sqrt_num, &out->sqrt_den, ws);

    wignernj_scratch_relinquish(scratch);
}

/* ── Real-spherical-harmonic Gaunt coefficient ──────────────────────────────
 *
 *   G^R(l1,m1,l2,m2,l3,m3)  =  ∫ S_{l1,m1} S_{l2,m2} S_{l3,m3} dΩ
 *
 * with the Condon–Shortley / Wikipedia convention for the real harmonics:
 *
 *   S_{l,0}    = Y_l^0
 *   S_{l,m>0}  = (1/√2)( Y_l^{-m} + (-1)^m Y_l^m )
 *   S_{l,m<0}  = (i/√2)( Y_l^{ m}  - (-1)^|m| Y_l^{-m} )
 *
 * Substituting into the integral expresses the real Gaunt as a small (≤ 2)
 * linear combination of complex Gaunts at the same (l1,l2,l3) but at
 * (s_1 |m_1|, s_2 |m_2|, s_3 |m_3|) for sign assignments s_i ∈ {±1} that
 * satisfy s_1|m_1| + s_2|m_2| + s_3|m_3| = 0.
 *
 * Two further reductions make this run at the cost of *one* complex-Gaunt
 * evaluation:
 *
 *   (a) The (≤ 2) valid sign tuples form a sign-flipped pair (s, -s).  The
 *       complex Gaunt is invariant under simultaneous sign flip of all
 *       m-arguments when l1+l2+l3 is even -- which is required for any
 *       non-zero Gaunt at all -- so both tuples evaluate to the same
 *       G^C.  We therefore compute G^C only once and multiply by the
 *       sum of the two tuple coefficients.
 *
 *   (b) The total coefficient is rational (or rational times √2) with
 *       small numerator and denominator (∈ {0, ±1, ±2} divided by
 *       √2^k where k ∈ {0,2,3} is the number of non-zero |m_i|), and
 *       can be absorbed exactly into the wignernj_exact_t pipeline by
 *       multiplying int_num/int_den/sqrt_den by small integers -- so
 *       last-bit accuracy is preserved.
 *
 * If the ≤ 2 tuple coefficients sum to zero, or if the parity of the
 * |m_i| does not admit a valid sign tuple, the real Gaunt is zero.
 */

/* The integer "tau" part of T(σ, s, a):  T = τ * φ / √2^[a > 0],
 * with φ = 1 (real) or φ = i.  Returns τ ∈ {±1}; sets *has_i to 1 iff φ = i.
 * Argument a is the integer m (not 2m); a >= 0 always. */
static int real_gaunt_T_tau(int sigma, int s, int a, int *has_i)
{
    if (a == 0) {
        *has_i = 0;
        return 1;
    }
    int parity = a & 1;   /* (-1)^a = +1 if a even, -1 if a odd */
    if (sigma > 0) {                /* m_i > 0 */
        *has_i = 0;
        if (s > 0) return parity ? -1 : +1;   /*  T = (-1)^a/√2  */
        else        return +1;                  /*  T =      1/√2  */
    } else {                        /* m_i < 0 */
        *has_i = 1;
        if (s > 0) return parity ? +1 : -1;   /*  T = -i(-1)^a/√2  */
        else        return +1;                  /*  T = +i      /√2  */
    }
}

static void gaunt_real_exact(int tl1, int tm1, int tl2, int tm2,
                              int tl3, int tm3, wignernj_exact_t *out)
{
    wignernj_exact_reset(out);

    /* ℓ and m must be integer-valued, satisfy triangle + even parity,
     * and obey |m_i| <= l_i. */
    if ((tl1 | tl2 | tl3 | tm1 | tm2 | tm3) & 1) {
        out->is_zero = 1;
        return;
    }
    if (!gaunt_triangle_ok(tl1, tl2, tl3) || (((int64_t)tl1 + tl2 + tl3) & 2)) {
        out->is_zero = 1;
        return;
    }
    if (tm1 < -tl1 || tm1 > tl1 ||
        tm2 < -tl2 || tm2 > tl2 ||
        tm3 < -tl3 || tm3 > tl3) {
        out->is_zero = 1;
        return;
    }

    int ta[3] = { tm1 < 0 ? -tm1 : tm1,
                  tm2 < 0 ? -tm2 : tm2,
                  tm3 < 0 ? -tm3 : tm3 };
    int sigma[3] = { (tm1 > 0) - (tm1 < 0),
                     (tm2 > 0) - (tm2 < 0),
                     (tm3 > 0) - (tm3 < 0) };
    int a[3] = { ta[0] / 2, ta[1] / 2, ta[2] / 2 };
    int tl[3] = { tl1, tl2, tl3 };

    /* The phase i^{n_-} (n_- = number of m_i < 0) is the same for every
     * sign tuple.  If n_- is odd the contribution is purely imaginary,
     * hence the real Gaunt vanishes by the reality of the integral. */
    int n_minus = (sigma[0] < 0) + (sigma[1] < 0) + (sigma[2] < 0);
    if (n_minus & 1) {
        out->is_zero = 1;
        return;
    }
    int phase_sign = (n_minus == 2) ? -1 : +1;

    /* Sweep the (≤ 8) sign-tuple candidates.  For each that satisfies
     * Σ s_i a_i = 0, accumulate phase_sign * τ_1 τ_2 τ_3 into total_tau,
     * and remember the first such tuple as the representative for the
     * complex-Gaunt evaluation below. */
    int total_tau     = 0;
    int has_repr      = 0;
    int s_repr[3]     = {1, 1, 1};
    for (int s1_idx = 0; s1_idx < 2; s1_idx++) {
        if (s1_idx == 1 && a[0] == 0) break;
        int s1 = (s1_idx == 0) ? +1 : -1;
        for (int s2_idx = 0; s2_idx < 2; s2_idx++) {
            if (s2_idx == 1 && a[1] == 0) break;
            int s2 = (s2_idx == 0) ? +1 : -1;
            for (int s3_idx = 0; s3_idx < 2; s3_idx++) {
                if (s3_idx == 1 && a[2] == 0) break;
                int s3 = (s3_idx == 0) ? +1 : -1;
                if (s1 * a[0] + s2 * a[1] + s3 * a[2] != 0) continue;

                int s_tup[3] = { s1, s2, s3 };
                int tau_prod = 1;
                int has_i_dummy;
                for (int i = 0; i < 3; i++)
                    tau_prod *= real_gaunt_T_tau(sigma[i], s_tup[i],
                                                 a[i], &has_i_dummy);
                total_tau += phase_sign * tau_prod;
                if (!has_repr) {
                    s_repr[0] = s1;
                    s_repr[1] = s2;
                    s_repr[2] = s3;
                    has_repr  = 1;
                }
            }
        }
    }
    if (!has_repr || total_tau == 0) {
        out->is_zero = 1;
        return;
    }

    /* Evaluate the complex Gaunt at the representative tuple. */
    int p_repr[3] = { s_repr[0] * ta[0],
                      s_repr[1] * ta[1],
                      s_repr[2] * ta[2] };
    gaunt_exact(tl[0], p_repr[0], tl[1], p_repr[1], tl[2], p_repr[2], out);
    if (out->is_zero) return;

    /* Multiply by  total_tau / √2^k  with k = #{i : a_i > 0}.
     * Even k:  pure rational, fold into int_num/int_den.
     * Odd k :  fold the integer part into int_den, the residual 1/√2 into
     *          sqrt_den (representing an extra factor of √(1/2)). */
    int abs_tau = total_tau < 0 ? -total_tau : total_tau;
    if (total_tau < 0) out->sign = -out->sign;
    if (abs_tau != 1)
        bigint_mul_u64(&out->int_num, &out->int_num, (uint64_t)abs_tau);
    int k = (a[0] > 0) + (a[1] > 0) + (a[2] > 0);
    int half_k = k / 2;
    for (int i = 0; i < half_k; i++)
        bigint_mul_u64(&out->int_den, &out->int_den, 2);
    if (k & 1)
        bigint_mul_u64(&out->sqrt_den, &out->sqrt_den, 2);
}

/* ── public API ──────────────────────────────────────────────────────────── */

int gaunt_max_factorial(int tl1, int tm1, int tl2, int tm2,
                        int tl3, int tm3)
{
    int64_t sum;
    (void)tm1; (void)tm2; (void)tm3;
    if (!gaunt_triangle_ok(tl1, tl2, tl3)) return 1;
    sum = ((int64_t)tl1 + tl2 + tl3) / 2 + 1;
    return (sum > MAX_FACTORIAL_ARG + 1) ? (MAX_FACTORIAL_ARG + 1) : (int)sum;
}

int gaunt_real_max_factorial(int tl1, int tm1, int tl2, int tm2,
                             int tl3, int tm3)
{
    /* gaunt_real_exact dispatches to one complex-Gaunt evaluation at
     * (sign-adjusted) m's; same factorial bound. */
    return gaunt_max_factorial(tl1, tm1, tl2, tm2, tl3, tm3);
}

float gaunt_f(int tl1, int tm1, int tl2, int tm2, int tl3, int tm3)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    float result;
    gaunt_exact(tl1, tm1, tl2, tm2, tl3, tm3, &s->exact);
    result = gaunt_finish_f(&s->exact);
    wignernj_scratch_relinquish(s);
    return result;
}

double gaunt(int tl1, int tm1, int tl2, int tm2, int tl3, int tm3)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    double result;
    gaunt_exact(tl1, tm1, tl2, tm2, tl3, tm3, &s->exact);
    result = gaunt_finish_d(&s->exact);
    wignernj_scratch_relinquish(s);
    return result;
}

long double gaunt_l(int tl1, int tm1, int tl2, int tm2, int tl3, int tm3)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    long double result;
    gaunt_exact(tl1, tm1, tl2, tm2, tl3, tm3, &s->exact);
    result = gaunt_finish_l(&s->exact);
    wignernj_scratch_relinquish(s);
    return result;
}

#ifdef WIGNERNJ_HAVE_QUADMATH
__float128 gaunt_q(int tl1, int tm1, int tl2, int tm2, int tl3, int tm3)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    __float128 result;
    gaunt_exact(tl1, tm1, tl2, tm2, tl3, tm3, &s->exact);
    result = gaunt_finish_q(&s->exact);
    wignernj_scratch_relinquish(s);
    return result;
}
#endif

#ifdef WIGNERNJ_HAVE_MPFR
#include "wignernj_mpfr.h"
void gaunt_mpfr(mpfr_t rop, int tl1, int tm1, int tl2, int tm2,
                             int tl3, int tm3, mpfr_rnd_t rnd)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    gaunt_exact(tl1, tm1, tl2, tm2, tl3, tm3, &s->exact);
    wignernj_exact_to_mpfr(rop, &s->exact, rnd);
    wignernj_scratch_relinquish(s);
    gaunt_finish_mpfr(rop, rnd);
}
#endif

/* ── Real-spherical-harmonic Gaunt: public API ──────────────────────────── */

float gaunt_real_f(int tl1, int tm1, int tl2, int tm2, int tl3, int tm3)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    float result;
    gaunt_real_exact(tl1, tm1, tl2, tm2, tl3, tm3, &s->exact);
    result = gaunt_finish_f(&s->exact);
    wignernj_scratch_relinquish(s);
    return result;
}

double gaunt_real(int tl1, int tm1, int tl2, int tm2, int tl3, int tm3)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    double result;
    gaunt_real_exact(tl1, tm1, tl2, tm2, tl3, tm3, &s->exact);
    result = gaunt_finish_d(&s->exact);
    wignernj_scratch_relinquish(s);
    return result;
}

long double gaunt_real_l(int tl1, int tm1, int tl2, int tm2, int tl3, int tm3)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    long double result;
    gaunt_real_exact(tl1, tm1, tl2, tm2, tl3, tm3, &s->exact);
    result = gaunt_finish_l(&s->exact);
    wignernj_scratch_relinquish(s);
    return result;
}

#ifdef WIGNERNJ_HAVE_QUADMATH
__float128 gaunt_real_q(int tl1, int tm1, int tl2, int tm2, int tl3, int tm3)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    __float128 result;
    gaunt_real_exact(tl1, tm1, tl2, tm2, tl3, tm3, &s->exact);
    result = gaunt_finish_q(&s->exact);
    wignernj_scratch_relinquish(s);
    return result;
}
#endif

#ifdef WIGNERNJ_HAVE_MPFR
void gaunt_real_mpfr(mpfr_t rop, int tl1, int tm1, int tl2, int tm2,
                                  int tl3, int tm3, mpfr_rnd_t rnd)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    gaunt_real_exact(tl1, tm1, tl2, tm2, tl3, tm3, &s->exact);
    wignernj_exact_to_mpfr(rop, &s->exact, rnd);
    wignernj_scratch_relinquish(s);
    gaunt_finish_mpfr(rop, rnd);
}
#endif
