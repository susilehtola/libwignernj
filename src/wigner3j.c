/* SPDX-License-Identifier: BSD-3-Clause
 * Copyright (c) 2026 Susi Lehtola
 *
 * Wigner 3j symbol via the Racah formula with prime-factorized
 * factorials (Dodds & Wiechers, CPC 4, 268 (1972)) and the multiword-
 * integer Racah sum of Johansson & Forssén (doi:10.1137/15M1021908).
 *
 * All arguments are passed as 2*j integers (e.g. j=3/2 → tj=3).
 *
 * Racah formula:
 *   (j1 j2 j3)  = (-1)^(j1-j2-m3) * Delta(j1,j2,j3)
 *   (m1 m2 m3)    * sqrt[(j1+m1)!(j1-m1)!(j2+m2)!(j2-m2)!(j3+m3)!(j3-m3)!]
 *                 * sum_s (-1)^s / [s!(j1+j2-j3-s)!(j1-m1-s)!
 *                                    (j2+m2-s)!(j3-j2+m1+s)!(j3-j1-m2+s)!]
 *
 * Delta(a,b,c) = sqrt[(a+b-c)!(a-b+c)!(-a+b+c)! / (a+b+c+1)!]
 */
#include "wignernj_exact.h"
#include "pfrac.h"
#include "primes.h"
#include "scratch.h"
#include "wignernj.h"
#include <stdint.h>
#include <string.h>

/* ── selection rules ─────────────────────────────────────────────────────── */

static int triangle_ok(int ta, int tb, int tc)
{
    int64_t a = ta, b = tb, c = tc;
    int64_t diff;
    if (a < 0 || b < 0 || c < 0) return 0;
    /* ta+tb+tc must be even (so that j-sums are integers) */
    if ((a + b + c) & 1) return 0;
    diff = (a >= b) ? (a - b) : (b - a);
    if (c < diff || c > a + b) return 0;
    return 1;
}

static int selection_rules_3j(int tj1, int tj2, int tj3,
                               int tm1, int tm2, int tm3)
{
    /* triangle (also enforces tj1, tj2, tj3 >= 0) */
    if (!triangle_ok(tj1, tj2, tj3)) return 0;
    /* m conservation */
    if ((int64_t)tm1 + (int64_t)tm2 + (int64_t)tm3 != 0) return 0;
    /* m within j */
    if (tm1 < -tj1 || tm1 > tj1 ||
        tm2 < -tj2 || tm2 > tj2 ||
        tm3 < -tj3 || tm3 > tj3) return 0;
    /* same half-integer type: tmi must have same parity as tji */
    if ((((int64_t)tj1 - tm1) & 1) ||
        (((int64_t)tj2 - tm2) & 1) ||
        (((int64_t)tj3 - tm3) & 1)) return 0;
    return 1;
}

/* ── Racah summation bounds ──────────────────────────────────────────────── */

static void bounds_3j(int tj1, int tj2, int tj3,
                      int tm1, int tm2,
                      int *s_min, int *s_max)
{
    /* All factorial arguments in the Racah sum must be non-negative.
     * Denominator factorials: s!, (j1+j2-j3-s)!, (j1-m1-s)!, (j2+m2-s)!,
     *                         (j3-j2+m1+s)!, (j3-j1-m2+s)!
     * Lower bounds (from last two): s >= j2-j3-m1 and s >= j1+m2-j3
     * Upper bounds (from first four): s <= j1+j2-j3, s <= j1-m1, s <= j2+m2
     * All in 2x representation, divided by 2.
     */
    int a = (tj2 - tj3 - tm1) / 2;   /* lower from (j3-j2+m1+s)! */
    int b = (tj1 + tm2 - tj3) / 2;   /* lower from (j3-j1-m2+s)! */
    *s_min = (a > b) ? a : b;
    if (*s_min < 0) *s_min = 0;

    a = (tj1 + tj2 - tj3) / 2;
    b = (tj1 - tm1) / 2;
    int c = (tj2 + tm2) / 2;
    *s_max = a;
    if (b < *s_max) *s_max = b;
    if (c < *s_max) *s_max = c;
}

/* ── core exact computation ──────────────────────────────────────────────── */

/*
 * Build the outer sqrt factor pfrac_t for the 3j symbol.
 * This represents the argument under the outer sqrt sign:
 *   (j1+j2-j3)!(j1-j2+j3)!(-j1+j2+j3)! * (j1+m1)!(j1-m1)!(j2+m2)!(j2-m2)!(j3+m3)!(j3-m3)!
 *   / (j1+j2+j3+1)!
 */
static void build_outer_sqrt_3j(pfrac_t *outer,
                                 int tj1, int tj2, int tj3,
                                 int tm1, int tm2, int tm3)
{
    pfrac_zero(outer);
    /* Delta numerator factorials */
    pfrac_mul_factorial(outer, (tj1 + tj2 - tj3) / 2);
    pfrac_mul_factorial(outer, (tj1 - tj2 + tj3) / 2);
    pfrac_mul_factorial(outer, (-tj1 + tj2 + tj3) / 2);
    /* m-dependent sqrt numerator factorials */
    if (tm1 == 0) {
        pfrac_add_factorial_scaled(outer, tj1 / 2, 2);
    } else {
        pfrac_mul_factorial(outer, (tj1 + tm1) / 2);
        pfrac_mul_factorial(outer, (tj1 - tm1) / 2);
    }
    if (tm2 == 0) {
        pfrac_add_factorial_scaled(outer, tj2 / 2, 2);
    } else {
        pfrac_mul_factorial(outer, (tj2 + tm2) / 2);
        pfrac_mul_factorial(outer, (tj2 - tm2) / 2);
    }
    if (tm3 == 0) {
        pfrac_add_factorial_scaled(outer, tj3 / 2, 2);
    } else {
        pfrac_mul_factorial(outer, (tj3 + tm3) / 2);
        pfrac_mul_factorial(outer, (tj3 - tm3) / 2);
    }
    /* Delta denominator factorial */
    pfrac_div_factorial(outer, (tj1 + tj2 + tj3) / 2 + 1);
}

void wigner3j_exact(int tj1, int tj2, int tj3,
                    int tm1, int tm2, int tm3,
                    wignernj_exact_t *out)
{
    int s, s_min, s_max;
    wignernj_scratch_t *scratch;
    bigint_ws_t *ws;
    pfrac_t  *outer, *term0, *cur;
    int      *lcm_exp;
    bigint_t *sum_pos, *sum_neg, *scaled;
    size_t mw;
    int lcm_max_idx;

    /* Reset (rather than init) `out`: callers always pass a previously-
     * initialised wignernj_exact_t (either freshly allocated or held in
     * the cached scratch).  Reset preserves the bigint capacities so
     * subsequent reserves are no-ops once they have been sized once. */
    wignernj_exact_reset(out);

    if (!selection_rules_3j(tj1, tj2, tj3, tm1, tm2, tm3)) {
        out->is_zero = 1;
        return;
    }
    if (tj1 > 2 * MAX_FACTORIAL_ARG || tj2 > 2 * MAX_FACTORIAL_ARG ||
        tj3 > 2 * MAX_FACTORIAL_ARG)
        pfrac_check_factorial_limit(MAX_FACTORIAL_ARG + 1);

    /* Closed-form fast path for (j1 j2 j3; 0 0 0): the standard Racah
     * single-sum collapses to the well-known closed form
     *
     *   (j1 j2 j3; 0 0 0)
     *     = (-1)^g * sqrt[Delta^2(j1,j2,j3)]
     *               * g! / [(g-j1)! (g-j2)! (g-j3)!]
     *
     * with g = (j1+j2+j3)/2; the symbol vanishes unless g is integer
     * (i.e. (j1+j2+j3) even).  This skips the entire Racah-sum
     * machinery (Pass~1 LCM build + Pass~2 ratio recurrence) in
     * favour of a single multinomial-coefficient bigint
     * materialisation.  Used directly here and inherited by every
     * Gaunt evaluation (which calls (l1 l2 l3; 0 0 0) once on every
     * call). */
    if (tm1 == 0 && tm2 == 0 && tm3 == 0) {
        int Lhalf = (tj1 + tj2 + tj3) / 4; /* g = (j1+j2+j3)/2 if integer */
        if ((tj1 + tj2 + tj3) & 2) {       /* (j1+j2+j3) odd → vanishes */
            out->is_zero = 1;
            return;
        }
        int j1 = tj1 / 2, j2 = tj2 / 2, j3 = tj3 / 2;
        int g = Lhalf;
        out->sign = (g & 1) ? -1 : +1;

        scratch  = wignernj_scratch_acquire();
        ws       = &scratch->ws;
        outer    = &scratch->pfracs[0];

        mw = bigint_words_for_factorial((tj1 + tj2 + tj3) / 2 + 5);
        bigint_ws_reserve(ws, mw);
        bigint_reserve(&out->int_num,  mw);
        bigint_reserve(&out->int_den,  mw);
        bigint_reserve(&out->sqrt_num, mw);
        bigint_reserve(&out->sqrt_den, mw);

        /* Fold both Delta^2(j1,j2,j3) and [g! / ((g-j1)!(g-j2)!(g-j3)!)]^2
         * into `outer` so common prime powers cancel before materialising
         * a single reduced (int_num, int_den, sqrt_num, sqrt_den) tuple. */
        pfrac_zero(outer);
        pfrac_mul_factorial(outer, (tj1 + tj2 - tj3) / 2);
        pfrac_mul_factorial(outer, (tj1 - tj2 + tj3) / 2);
        pfrac_mul_factorial(outer, (-tj1 + tj2 + tj3) / 2);
        pfrac_div_factorial(outer, (tj1 + tj2 + tj3) / 2 + 1);
        pfrac_add_factorial_scaled(outer, g,       2);
        pfrac_add_factorial_scaled(outer, g - j1, -2);
        pfrac_add_factorial_scaled(outer, g - j2, -2);
        pfrac_add_factorial_scaled(outer, g - j3, -2);

        bigint_set_u64(&out->sum, 1);
        out->sum_sign = +1;

        bigint_set_u64(&out->int_num,  1);
        bigint_set_u64(&out->int_den,  1);
        bigint_set_u64(&out->sqrt_num, 1);
        bigint_set_u64(&out->sqrt_den, 1);
        pfrac_to_sqrt_rational_ws(outer,
                                   &out->int_num, &out->int_den,
                                   &out->sqrt_num, &out->sqrt_den, ws);

        wignernj_scratch_relinquish(scratch);
        return;
    }

    bounds_3j(tj1, tj2, tj3, tm1, tm2, &s_min, &s_max);
    if (s_min > s_max) { out->is_zero = 1; return; }

    /* Overall phase: (-1)^(j1-j2-m3) */
    out->sign = ((((tj1 - tj2 - tm3) / 2) & 1) == 0) ? 1 : -1;

    /* Largest factorial argument is bounded by (tj1+tj2+tj3)/2+1 plus
     * (tji+|tmi|)/2 ≤ tji.  Use a safe upper bound for sizing. */
    mw = bigint_words_for_factorial((tj1 + tj2 + tj3) / 2 + 5);

    /* Acquire the thread's cached scratch and bring every buffer up to
     * the size required by the current call (no-op if it is already
     * big enough from a prior, larger call). */
    scratch  = wignernj_scratch_acquire();
    ws       = &scratch->ws;
    outer    = &scratch->pfracs[0];
    term0    = &scratch->pfracs[1];
    cur      = &scratch->pfracs[2];
    lcm_exp  =  scratch->lcm_exp[0];
    sum_pos  = &scratch->bigints[0];
    sum_neg  = &scratch->bigints[1];
    scaled   = &scratch->bigints[2];

    bigint_ws_reserve(ws, mw);
    pfrac_zero(outer);
    wignernj_scratch_lcm_clear(scratch, 0);

    /* Compute outer sqrt factor (also validates factorial ceiling) */
    build_outer_sqrt_3j(outer, tj1, tj2, tj3, tm1, tm2, tm3);

    {
        int ia = (tj1 + tj2 - tj3) / 2;
        int ib = (tj1 - tm1) / 2;
        int ic = (tj2 + tm2) / 2;
        int id = (tj3 - tj2 + tm1) / 2;
        int ie = (tj3 - tj1 - tm2) / 2;

        /* Build seed denominator pfrac D_{s_min} once. */
        pfrac_zero(term0);
        pfrac_mul_factorial(term0, s_min);
        pfrac_mul_factorial(term0, ia - s_min);
        pfrac_mul_factorial(term0, ib - s_min);
        pfrac_mul_factorial(term0, ic - s_min);
        pfrac_mul_factorial(term0, id + s_min);
        pfrac_mul_factorial(term0, ie + s_min);

        if (s_min == s_max) {
            /* Single-term sum: LCM == D_{s_min}, so scaled == 1.
             * Fold D_{s_min}^{-1} directly into outer (subtract 2*exp) so
             * common factorial primes cancel before bigint materialisation. */
            int pi;
            int t_max = term0->max_idx;
            int * restrict o_exp = outer->exp;
            const int * restrict t_exp = term0->exp;
            for (pi = 0; pi < t_max; pi++)
                o_exp[pi] -= 2 * t_exp[pi];
            if (t_max > outer->max_idx) outer->max_idx = t_max;

            bigint_reserve(&out->sum, 1);
            bigint_set_u64(&out->sum, 1);
            out->sum_sign = (s_min & 1) ? -1 : 1;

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
            return;
        }

        /* ── Pass 1: sparse SPF walk of v_p(D_s) to find LCM ──
         *
         * Every factor in D_s is <= J = (tj1+tj2+tj3)/2, so all touched
         * prime indices are < g_pi_table[J]. */
        pfrac_copy(cur, term0);
        lcm_max_idx = (int)g_pi_table[(tj1 + tj2 + tj3) / 2];
        if (term0->max_idx > 0)
            memcpy(lcm_exp, term0->exp, (size_t)term0->max_idx * sizeof(int));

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
        if (lcm_max_idx > cur->max_idx) cur->max_idx = lcm_max_idx;
        wignernj_scratch_lcm_dirty(scratch, 0, lcm_max_idx);

        /* ── Pass 2: incremental walk of LCM-scaled term values ──
         *
         * scaled_{s+1} = (scaled_s * (a-s)(b-s)(c-s)) / ((s+1)(d+s+1)(e+s+1)),
         * evaluated via the single-pass fused bigint_mul_div_u64_exact. */
#if MAX_FACTORIAL_ARG > 2642245
#error "MAX_FACTORIAL_ARG too large for batched 3j Pass-2 ratio update (triple product would overflow uint64); regenerate the prime table with a smaller LIMIT in tools/gen_prime_table.py, or replace the batched mul/div in this loop with six single-factor calls"
#endif
        bigint_set_zero(sum_pos);
        bigint_set_zero(sum_neg);
        bigint_set_zero(scaled);
        bigint_reserve(sum_pos, mw);
        bigint_reserve(sum_neg, mw);
        bigint_reserve(scaled,  mw);

        {
            uint64_t a = (uint64_t)ia;
            uint64_t b = (uint64_t)ib;
            uint64_t c = (uint64_t)ic;
            uint64_t d = (uint64_t)id;
            uint64_t e = (uint64_t)ie;

            pfrac_lcm_scaled_product(scaled, lcm_exp, term0->exp, -1,
                                      lcm_max_idx, ws);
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
    }

    bigint_reserve(&out->sum, mw);
    out->sum_sign = bigint_sub_signed(&out->sum, sum_pos, sum_neg);

    /* ── Build output bigints from outer sqrt factor and LCM ── */
    /* Reserve before set_u64: bigint_set_u64 calls bigint_ensure(.., 1)
     * which would otherwise grow cap from 0 to 4 first (one realloc),
     * and the subsequent bigint_reserve(.., mw) would then grow
     * 4→mw (a second realloc).  Reserving first collapses the two
     * reallocs into one. */
    /* Fold LCM^{-1} directly into the outer sqrt pfrac (subtracting 2*lcm_exp)
     * BEFORE bigint materialisation: this cancels the Theta(j log j)-bit
     * common factorial primes between outer and LCM in O(pi(j)) integer ops,
     * shrinking both int_num and int_den to Theta(j) bits and eliminating
     * a separate pfrac_bigint_mul_prime_pow_array sweep for LCM. */
    {
        int pi;
        int * restrict o_exp = outer->exp;
        const int * restrict l_exp = lcm_exp;
        for (pi = 0; pi < lcm_max_idx; pi++)
            o_exp[pi] -= 2 * l_exp[pi];
        if (lcm_max_idx > outer->max_idx) outer->max_idx = lcm_max_idx;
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

int wigner3j_max_factorial(int tj1, int tj2, int tj3,
                           int tm1, int tm2, int tm3)
{
    /* The largest factorial referenced in wigner3j_exact is the Δ
     * denominator (j1+j2+j3+1)!.  All m-dependent and Racah-sum
     * factorials have arguments <= (j1+j2+j3)/2.  Clamp to >= 1 so
     * negative/invalid inputs never trigger wignernj_warmup_to(0). */
    int64_t sum;
    (void)tm1; (void)tm2; (void)tm3;
    if (!triangle_ok(tj1, tj2, tj3)) return 1;
    sum = ((int64_t)tj1 + tj2 + tj3) / 2 + 1;
    return (sum > MAX_FACTORIAL_ARG + 1) ? (MAX_FACTORIAL_ARG + 1) : (int)sum;
}

/* The public wrappers compute through the cached wignernj_exact_t held in
 * the thread's scratch.  wigner3j_exact resets it (preserving bigint
 * capacities) before each call, so on every call after the first the
 * output bigints reuse their previously-allocated buffers and no
 * allocation happens.  wignernj_exact_free is therefore not called -- the
 * scratch's destructor takes care of it on thread exit. */

float wigner3j_f(int tj1, int tj2, int tj3, int tm1, int tm2, int tm3)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    float result;
    wigner3j_exact(tj1, tj2, tj3, tm1, tm2, tm3, &s->exact);
    result = wignernj_exact_to_float(&s->exact);
    wignernj_scratch_relinquish(s);
    return result;
}

double wigner3j(int tj1, int tj2, int tj3, int tm1, int tm2, int tm3)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    double result;
    wigner3j_exact(tj1, tj2, tj3, tm1, tm2, tm3, &s->exact);
    result = wignernj_exact_to_double(&s->exact);
    wignernj_scratch_relinquish(s);
    return result;
}

long double wigner3j_l(int tj1, int tj2, int tj3, int tm1, int tm2, int tm3)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    long double result;
    wigner3j_exact(tj1, tj2, tj3, tm1, tm2, tm3, &s->exact);
    result = wignernj_exact_to_long_double(&s->exact);
    wignernj_scratch_relinquish(s);
    return result;
}

#ifdef WIGNERNJ_HAVE_QUADMATH
__float128 wigner3j_q(int tj1, int tj2, int tj3, int tm1, int tm2, int tm3)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    __float128 result;
    wigner3j_exact(tj1, tj2, tj3, tm1, tm2, tm3, &s->exact);
    result = wignernj_exact_to_float128(&s->exact);
    wignernj_scratch_relinquish(s);
    return result;
}
#endif

#ifdef WIGNERNJ_HAVE_MPFR
void wigner3j_mpfr(mpfr_t rop, int tj1, int tj2, int tj3,
                               int tm1, int tm2, int tm3, mpfr_rnd_t rnd)
{
    wignernj_scratch_t *s = wignernj_scratch_acquire();
    wigner3j_exact(tj1, tj2, tj3, tm1, tm2, tm3, &s->exact);
    wignernj_exact_to_mpfr(rop, &s->exact, rnd);
    wignernj_scratch_relinquish(s);
}
#endif
