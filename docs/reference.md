# libwignernj — Reference Manual

## Overview

**libwignernj** computes Wigner 3j, 6j, and 9j symbols, Clebsch-Gordan
coefficients, Racah W-coefficients, Fano X-coefficients, and Gaunt
coefficients.  All intermediate arithmetic is exact integer arithmetic
using a prime-factorization representation; floating-point conversion
happens only at the final step.  Results are accurate to within a few
units in the last place (ulp) of the chosen output precision.

Algorithm: prime factorization of factorials (Dodds & Wiechers, *Comput.
Phys. Commun.* **4**, 268, 1972;
[doi:10.1016/0010-4655(72)90019-7](https://doi.org/10.1016/0010-4655(72)90019-7);
refined in subsequent work) combined with the multiword-integer Racah
sum of Johansson & Forssén, *SIAM J. Sci. Comput.* **38**(1),
A376–A384, 2016
([doi:10.1137/15M1021908](https://doi.org/10.1137/15M1021908)).

If libwignernj contributes to published work, please cite S. Lehtola,
*libwignernj: a reusable C/C++/Fortran/Python library for exact Wigner
symbols and related coefficients*, Comput. Phys. Commun. **329**,
110342 (2026),
[doi:10.1016/j.cpc.2026.110342](https://doi.org/10.1016/j.cpc.2026.110342).
A machine-readable `CITATION.cff` is provided at the repository root.

---

## Building

```sh
# Minimal build (shared library + tests)
cmake -B build && cmake --build build
ctest --test-dir build

# All features
cmake -B build \
    -DWIGNERNJ_BUILD_FORTRAN=ON \
    -DWIGNERNJ_BUILD_CXX_TESTS=ON \
    -DWIGNERNJ_BUILD_QUADMATH=ON \
    -DWIGNERNJ_BUILD_MPFR=ON \
    -DWIGNERNJ_BUILD_PYTHON=ON
cmake --build build

# Python package (self-contained, no prior CMake build needed)
pip install -e .
python -m pytest tests/python/
```

### CMake options

| Option | Default | Description |
|---|---|---|
| `BUILD_SHARED_LIBS` | `ON`; the parent's setting inside another project | Shared library (`.so` / `.dylib` / `.dll`) |
| `WIGNERNJ_BUILD_FORTRAN` | `ON` | Fortran 90 interface (`libwignernj_f03`) |
| `WIGNERNJ_BUILD_TESTS` | `ON`; `OFF` inside another project | C and Fortran test suite |
| `WIGNERNJ_BUILD_CXX_TESTS` | `ON`; `OFF` inside another project | C++ header tests |
| `WIGNERNJ_BUILD_EXAMPLES` | `ON`; `OFF` inside another project | Build and run the language-binding example programs as ctest tests |
| `WIGNERNJ_BUILD_LTO` | `ON` | Link-time optimisation; auto-disabled if the toolchain does not support it (and on MSVC, where it conflicts with `WINDOWS_EXPORT_ALL_SYMBOLS`) |
| `WIGNERNJ_BUILD_PYTHON` | `OFF` | CPython extension module (dynamically linked against `libwignernj`) |
| `WIGNERNJ_BUILD_QUADMATH` | `OFF` | libquadmath / IEEE 754 binary128 (`__float128`) interface (requires GCC, Clang, or Intel ICC/ICX on Linux/macOS) |
| `WIGNERNJ_BUILD_MPFR` | `OFF` | MPFR arbitrary-precision interface (requires libmpfr) |
| `WIGNERNJ_BUILD_FLINT` | `OFF` | FLINT/GMP/MPFR bigint backend (sub-quadratic multiplication; replaces the in-tree schoolbook + Karatsuba bigint, requires libflint, libgmp, and libmpfr) |
| `WIGNERNJ_BUILD_COVERAGE` | `OFF` | Build with `--coverage -O0` for lcov / Codecov (gcc, clang) |
| `WIGNERNJ_INSTALL_MODDIR` | `${CMAKE_INSTALL_INCLUDEDIR}/wignernj/fortran` | Install directory for the Fortran `.mod` files; relative to `CMAKE_INSTALL_PREFIX`, or absolute |

### Linking

```sh
# pkg-config
pkg-config --cflags --libs libwignernj

# pkg-config, Fortran interface (also finds the .mod directory)
pkg-config --cflags --libs libwignernj_f03

# Manual
-lwignernj -lm

# With libquadmath interface
-lwignernj -lquadmath -lm

# With MPFR interface
-lwignernj -lmpfr -lm

# With Fortran interface
-I<module directory> -lwignernj_f03 -lwignernj -lm
```

From CMake, link `wignernj::wignernj`, or `wignernj::wignernj_f03` for
Fortran.  The names are the same with `find_package(wignernj)`,
`add_subdirectory()`, and `FetchContent`.  Inside another project,
libwignernj uses that project's `CMAKE_BUILD_TYPE`; choose `Release` for
full speed.

---

## Argument convention

Every coupling-coefficient routine (3j, 6j, 9j, Clebsch-Gordan, Racah W,
Fano X, Gaunt, real-Gaunt) takes its angular-momentum arguments as
**twice their value** so that half-integers are represented as odd
integers and all arguments are plain C `int`:

| Physical value | Argument |
|---|---|
| j = 0 | tj = 0 |
| j = 1/2 | tj = 1 |
| j = 1 | tj = 2 |
| j = 3/2 | tj = 3 |
| m = −1/2 | tm = −1 |

This convention applies to the C, C++, and Fortran `bind(c)` interfaces.
The Fortran convenience wrappers and the Python interface also accept
real-valued half-integers directly.

The single exception is `wignernj_real_ylm_in_complex_ylm`, whose argument
is always an integer orbital angular momentum and is therefore taken as
plain `l` rather than `2*l`.

---

## Coefficients

### Wigner 3j symbol

```
( j1  j2  j3 )
( m1  m2  m3 )
```

**Selection rules** (returns 0 if any is violated):
- m1 + m2 + m3 = 0
- |mi| ≤ ji for each i
- Triangle inequality: |j1 − j2| ≤ j3 ≤ j1 + j2
- j1 + j2 + j3 is a non-negative integer (sum is integer)

**Special values:**

```
( j  j  0 )  =  (−1)^(j−m) / sqrt(2j+1)
( m −m  0 )
```

---

### Wigner 6j symbol

```
{ j1  j2  j3 }
{ j4  j5  j6 }
```

**Selection rules** (returns 0 if any is violated):

Each of the four triples must satisfy the triangle inequality and have
integer sum:

- (j1, j2, j3)
- (j1, j5, j6)
- (j4, j2, j6)
- (j4, j5, j3)

**Special value:**

```
{ j1  j1   0  }  =  (−1)^(j1+j2+j12) / sqrt[(2j1+1)(2j2+1)]
{ j2  j2  j12 }     (if j1, j2, j12 satisfy the triangle condition)
```

---

### Wigner 9j symbol

```
{ j11  j12  j13 }
{ j21  j22  j23 }   (arguments in row-major order)
{ j31  j32  j33 }
```

**Selection rules** (returns 0 if any is violated):

Each row and each column must satisfy the triangle inequality:

- Rows: (j11, j12, j13), (j21, j22, j23), (j31, j32, j33)
- Columns: (j11, j21, j31), (j12, j22, j32), (j13, j23, j33)

---

### Clebsch-Gordan coefficient

```
<j1 m1; j2 m2 | J M>
```

Related to the 3j symbol by:

```
<j1 m1; j2 m2 | J M> = (−1)^(j1−j2+M) sqrt(2J+1) * ( j1  j2   J )
                                                       ( m1  m2  −M )
```

**Selection rules:**
- m1 + m2 = M
- |mi| ≤ ji, |M| ≤ J
- Triangle inequality: |j1 − j2| ≤ J ≤ j1 + j2
- j1 + j2 + J is a non-negative integer

---

### Racah W-coefficient

```
W(j1 j2 J j3; j12 j23)
```

Related to the 6j symbol by:

```
W(j1 j2 J j3; j12 j23) = (−1)^(j1+j2+J+j3) * { j1   j2   j12 }
                                                  { j3   J    j23 }
```

The same selection rules as the 6j symbol apply.

---

### Fano X-coefficient

```
X(j1 j2 j12; j3 j4 j34; j13 j24 J)
```

A normalisation variant of the 9j symbol used in the analysis of
polarisation correlations (Fano 1953; Edmonds 1957 §6.4):

```
X(j1 j2 j12; j3 j4 j34; j13 j24 J)
  = sqrt[(2j12+1)(2j34+1)(2j13+1)(2j24+1)]
    * { j1   j2   j12 }
      { j3   j4   j34 }
      { j13  j24  J   }
```

The same selection rules as the 9j symbol apply.

---

### Gaunt coefficient

```
G(l1,m1,l2,m2,l3,m3) = ∫ Y_{l1}^{m1}(Ω) Y_{l2}^{m2}(Ω) Y_{l3}^{m3}(Ω) dΩ
```

In terms of 3j symbols:

```
G = sqrt[(2l1+1)(2l2+1)(2l3+1) / (4π)]
    * ( l1  l2  l3 ) * ( l1  l2  l3 )
      (  0   0   0 )   ( m1  m2  m3 )
```

**Selection rules:**
- m1 + m2 + m3 = 0
- |mi| ≤ li for each i
- l1 + l2 + l3 is even (parity)
- Triangle inequality: |l1 − l2| ≤ l3 ≤ l1 + l2
- All li must be non-negative integers (tli = 2*li is always even)

---

## C API

Include `wignernj.h`.  Link with `-lwignernj -lm`.

All functions return 0 (exactly) for selection-rule violations.

### Wigner 3j

```c
float       wigner3j_f(int tj1, int tj2, int tj3, int tm1, int tm2, int tm3);
double      wigner3j  (int tj1, int tj2, int tj3, int tm1, int tm2, int tm3);
long double wigner3j_l(int tj1, int tj2, int tj3, int tm1, int tm2, int tm3);
```

### Wigner 6j

```c
float       wigner6j_f(int tj1, int tj2, int tj3, int tj4, int tj5, int tj6);
double      wigner6j  (int tj1, int tj2, int tj3, int tj4, int tj5, int tj6);
long double wigner6j_l(int tj1, int tj2, int tj3, int tj4, int tj5, int tj6);
```

### Wigner 9j

Arguments are in row-major order: first row, then second row, then third row.

```c
float       wigner9j_f(int tj11, int tj12, int tj13,
                       int tj21, int tj22, int tj23,
                       int tj31, int tj32, int tj33);
double      wigner9j  (int tj11, int tj12, int tj13,
                       int tj21, int tj22, int tj23,
                       int tj31, int tj32, int tj33);
long double wigner9j_l(int tj11, int tj12, int tj13,
                       int tj21, int tj22, int tj23,
                       int tj31, int tj32, int tj33);
```

### Clebsch-Gordan

```c
float       clebsch_gordan_f(int tj1, int tm1, int tj2, int tm2, int tJ, int tM);
double      clebsch_gordan  (int tj1, int tm1, int tj2, int tm2, int tJ, int tM);
long double clebsch_gordan_l(int tj1, int tm1, int tj2, int tm2, int tJ, int tM);
```

### Racah W

```c
float       racah_w_f(int tj1, int tj2, int tJ, int tj3, int tj12, int tj23);
double      racah_w  (int tj1, int tj2, int tJ, int tj3, int tj12, int tj23);
long double racah_w_l(int tj1, int tj2, int tJ, int tj3, int tj12, int tj23);
```

### Fano X

```c
float       fano_x_f(int tj1, int tj2, int tj12,
                     int tj3, int tj4, int tj34,
                     int tj13, int tj24, int tJ);
double      fano_x  (int tj1, int tj2, int tj12,
                     int tj3, int tj4, int tj34,
                     int tj13, int tj24, int tJ);
long double fano_x_l(int tj1, int tj2, int tj12,
                     int tj3, int tj4, int tj34,
                     int tj13, int tj24, int tJ);
```

### Gaunt

```c
float       gaunt_f(int tl1, int tm1, int tl2, int tm2, int tl3, int tm3);
double      gaunt  (int tl1, int tm1, int tl2, int tm2, int tl3, int tm3);
long double gaunt_l(int tl1, int tm1, int tl2, int tm2, int tl3, int tm3);
```

### Real Gaunt

The same integral over three real spherical harmonics `S_{l,m}`, in the
Wikipedia / Condon–Shortley construction described in `wignernj.h`.  The
`m` selection rule differs from the complex case: `m1 + m2 + m3 = 0` is
not required.

```c
float       gaunt_real_f(int tl1, int tm1, int tl2, int tm2, int tl3, int tm3);
double      gaunt_real  (int tl1, int tm1, int tl2, int tm2, int tl3, int tm3);
long double gaunt_real_l(int tl1, int tm1, int tl2, int tm2, int tl3, int tm3);
```

### Real ↔ complex Y_lm basis-overlap matrix

```c
void        wignernj_real_ylm_in_complex_ylm_f(int l, wignernj_cfloat_t   *C_out);
void        wignernj_real_ylm_in_complex_ylm  (int l, wignernj_cdouble_t  *C_out);
void        wignernj_real_ylm_in_complex_ylm_l(int l, wignernj_cldouble_t *C_out);
```

Fills a column-major `(2l+1) × (2l+1)` unitary `C` with entries
`C[m_r, m_c] = <Y_l^{m_c} | S_{l, m_r}>`, equivalently the
basis-vector relation
```
S_{l,m_r} = sum_{m_c} C[m_r, m_c] Y_l^{m_c},
```
where the `S_{l,m}` are the real spherical harmonics in the
Wikipedia / Condon–Shortley construction (same convention as
`gaunt_real`).

The buffer layout is column-major with leading dimension `2l+1` and
interleaved `(re, im)` in each complex slot.  The element type
`wignernj_c{float,double,ldouble}_t` is a typedef shim defined in
`wignernj.h` that maps to the native complex type on every supported
toolchain: `T _Complex` on gcc/clang/Apple-Clang/Intel-icx, `_Tcomplex`
on MSVC C, and a layout-compatible `struct {T _pair[2];}` in C++.  All
three representations have identical memory layout per C99 §6.2.5/13
and C++11 [complex.numbers]/4, so a caller holding `T _Complex *` or
`std::complex<T> *` (via the C++ wrapper) needs no cast in the
common case.

Because `C` encodes the basis-vector relation `S = C Y` rather than a
coefficient-vector transformation, the corresponding operator-matrix
similarity transform is
`O_real = conj(C) @ O_complex @ transpose(C)`
(applying `C` to a complex coefficient vector does **not** produce
the real coefficient vector — that would need `conj(C)`).  Each row
has at most two non-zero entries (`1` at `m_r = 0`; otherwise two of
magnitude `1/sqrt(2)`).  See `examples/{c,cpp,fortran,python}/real_basis_lz.*`
for worked parallel examples (one per language binding) that build
the orbital `l_z` matrix in the real-Y basis from its diagonal
complex-basis form.

### Example (C)

```c
#include "wignernj.h"
#include <stdio.h>

int main(void)
{
    /* (1  1  0)  = -1/sqrt(3) */
    /* (0  0  0)               */
    double v = wigner3j(2, 2, 0,  0, 0, 0);
    printf("%.15g\n", v);   /* -0.577350269189626 */

    /* Clebsch-Gordan <1/2, 1/2; 1/2, -1/2 | 1, 0> = 1/sqrt(2) */
    double c = clebsch_gordan(1, 1,  1, -1,  2, 0);
    printf("%.15g\n", c);   /* 0.707106781186548 */

    /* Gaunt G(1,0,1,0,2,0) */
    double g = gaunt(2, 0,  2, 0,  4, 0);
    printf("%.15g\n", g);

    return 0;
}
```

### Per-thread caches and warmup

By default, every symbol evaluation lazily allocates a small set of
per-thread caches on first use: a `bigint_t` scratch for the multiword
sums, and a per-`N` factorial-decomposition table that records the
prime exponents of every `N!` referenced.  Subsequent calls in the
same thread reuse both, so the steady-state cost of a hot loop is
allocation-free.  The caches require thread-local storage (one of
`__thread`, `_Thread_local`, or MSVC `__declspec(thread)`); on a
toolchain that exposes none of these, libwignernj falls back to
allocating fresh scratch on every call.

The header exposes three small helpers for explicit cache control:

```c
void wignernj_warmup_to(int N_max);
int  wignernj_max_factorial_arg(void);
void wignernj_thread_cleanup(void);
```

- **`wignernj_warmup_to(N_max)`** pre-grows both per-thread caches
  (the Racah-pipeline scratch buffers and the factorial-decomposition
  cache) to fit any symbol evaluation whose worst-case factorial
  argument is bounded by `N_max`, so every subsequent evaluation in
  this thread within that bound runs allocation-free.  Pass `0` (or
  any value `>= wignernj_max_factorial_arg()`) to size the caches to
  the absolute default-build ceiling (j1+j2+j3 ≤ 20019 for 3j / 6j /
  CG / Racah W / Gaunt; equal-j ≤ 5004 for 9j and Fano X), at a memory
  cost of ~1.5 MB scratch + ~95 MB factorial cache per thread.  The
  per-symbol `wigner*_max_factorial` companions (see below) compute
  the precise `N_max` for a given input.  No-op when thread-local
  storage is unavailable.
- **`wignernj_max_factorial_arg()`** returns the absolute ceiling
  (the largest `N` for which `N!` can be factored against the
  compiled-in prime table).  Equal to `MAX_FACTORIAL_ARG` from
  `src/prime_table_macros.h`.
- **`wignernj_thread_cleanup()`** releases every per-thread cache
  held by the calling thread.  After this call, the next symbol
  evaluation in this thread re-enters the lazy-init path.  Useful
  in worker-pool architectures where a thread may spend long
  intervals not computing symbols and the caches occupy memory
  that should be released.

The eight per-symbol companions
`wigner3j_max_factorial`, `wigner6j_max_factorial`, …,
`gaunt_real_max_factorial` return the largest factorial argument
that the corresponding symbol would reference for a given set of
inputs, so a workload-specific warmup can be sized exactly:

```c
int N = wigner3j_max_factorial(tj1, tj2, tj3, tm1, tm2, tm3);
wignernj_warmup_to(N);
```

Calling these helpers is purely an optimisation; correctness is
unchanged whether or not they are called, and they are harmless to
call more than once.

---

## C++ API

Include `wignernj.hpp`.  The wrapper is header-only, but every function
forwards to the C library, so link with `-lwignernj -lm`.  Requires C++11.

### Integer-argument form

```cpp
#include "wignernj.hpp"

// Default precision is double
double v3 = wignernj::symbol3j<double>(2, 2, 0,  0, 0, 0);
float  v6 = wignernj::symbol6j<float> (2, 2, 2,  2, 2, 2);
long double v9 = wignernj::symbol9j<long double>(
                     2,2,2, 2,2,2, 2,2,2);

double cg = wignernj::cg<double>    (1, 1,  1, -1,  2, 0);
double rw = wignernj::racahw<double>(2, 2,  4,  2,  4, 4);
double ga = wignernj::gaunt<double> (2, 0,  2,  0,  4, 0);
```

### Real-valued form

Accepts integer or half-integer `double` arguments. Throws
`std::invalid_argument` if an argument is not a half-integer.

```cpp
// j = 1/2 written as 0.5
double v = wignernj::symbol3j(0.5, 0.5, 1.0,  0.5, -0.5, 0.0);

// Explicit precision template
float  f = wignernj::symbol3j<float>(1.0, 1.0, 0.0,  0.0, 0.0, 0.0);
```

### Available functions

| Function | Arguments |
|---|---|
| `wignernj::symbol3j<T>(...)` | `(tj1,tj2,tj3, tm1,tm2,tm3)` |
| `wignernj::symbol6j<T>(...)` | `(tj1,tj2,tj3, tj4,tj5,tj6)` |
| `wignernj::symbol9j<T>(...)` | `(tj11..tj33)` row-major |
| `wignernj::cg<T>(...)` | `(tj1,tm1, tj2,tm2, tJ,tM)` |
| `wignernj::racahw<T>(...)` | `(tj1,tj2,tJ, tj3,tj12,tj23)` |
| `wignernj::fanox<T>(...)` | `(tj1,tj2,tj12, tj3,tj4,tj34, tj13,tj24,tJ)` |
| `wignernj::gaunt<T>(...)` | `(tl1,tm1, tl2,tm2, tl3,tm3)` |
| `wignernj::gauntreal<T>(...)` | `(tl1,tm1, tl2,tm2, tl3,tm3)` |
| `wignernj::real_ylm_in_complex_ylm<T>(l, C_out)` | fill `std::complex<T>*` |
| `wignernj::real_ylm_in_complex_ylm<T>(l)` | returns `std::vector<std::complex<T>>` |

`T` is `float`, `double`, or `long double`.

---

## libquadmath API

Build with `-DWIGNERNJ_BUILD_QUADMATH=ON` (requires GCC, Clang, or Intel
ICC/ICX with `__float128` support; not available on Apple Clang or
MSVC).  Include `wignernj_quadmath.h` in addition to `wignernj.h`.  Link
with `-lwignernj -lquadmath -lm`.

```c
#include "wignernj.h"
#include "wignernj_quadmath.h"

__float128 v = wigner6j_q(4, 4, 4, 4, 4, 4);
```

### Function signatures

```c
__float128 wigner3j_q(int tj1, int tj2, int tj3,
                      int tm1, int tm2, int tm3);
__float128 wigner6j_q(int tj1, int tj2, int tj3,
                      int tj4, int tj5, int tj6);
__float128 wigner9j_q(int tj11, int tj12, int tj13,
                      int tj21, int tj22, int tj23,
                      int tj31, int tj32, int tj33);
__float128 clebsch_gordan_q(int tj1, int tm1, int tj2, int tm2,
                            int tJ,  int tM);
__float128 racah_w_q(int tj1, int tj2, int tJ,
                     int tj3, int tj12, int tj23);
__float128 fano_x_q(int tj1, int tj2, int tj12,
                    int tj3, int tj4, int tj34,
                    int tj13, int tj24, int tJ);
__float128 gaunt_q     (int tl1, int tm1, int tl2, int tm2, int tl3, int tm3);
__float128 gaunt_real_q(int tl1, int tm1, int tl2, int tm2, int tl3, int tm3);
void       wignernj_real_ylm_in_complex_ylm_q(int l, wignernj_cfloat128_t *C_out);
```

The Fortran `wignernj` module exposes the same routines (and real-valued
convenience wrappers `w3jq`, `w6jq`, `w9jq`, `wcgq`, `wracahwq`,
`wfanoxq`, `wgauntq`, `wgaunt_realq`) returning `real(real128)`.

C++ callers get the same `wignernj::symbol3j<T>()` / `cg<T>()` / ...
template surface at `T = __float128` by including `wignernj_quadmath.hpp`
in addition to `wignernj.hpp`:

```cpp
#include "wignernj_quadmath.hpp"
__float128 v = wignernj::symbol3j<__float128>(2, 2, 0, 0, 0, 0);
```

`std::complex<__float128>` is not portable across standard libraries
(libc++ does not provide it), so the real-to-complex Y_lm basis-matrix
overload takes the C-side `wignernj_cfloat128_t *` directly:

```cpp
wignernj_cfloat128_t C[(2*l+1)*(2*l+1)];
wignernj::real_ylm_in_complex_ylm(l, C);
// or vector form:
std::vector<wignernj_cfloat128_t> Cv = wignernj::real_ylm_in_complex_ylm_q(l);
```

Each intermediate bigint is converted with exact 0.5-ULP IEEE 754
round-to-nearest-even to the 113-bit binary128 significand, so final
quad-precision results are accurate to within a few ulp.

---

## MPFR API

Build with `-DWIGNERNJ_BUILD_MPFR=ON` (requires libmpfr ≥ 4).
Include `wignernj_mpfr.h` in addition to `wignernj.h`.
Link with `-lwignernj -lmpfr -lm`.

The precision of the result is determined by the precision set on `rop`
before calling.  The rounding mode `rnd` is applied to each elementary
floating-point operation.

```c
#include "wignernj.h"
#include "wignernj_mpfr.h"

mpfr_t v;
mpfr_init2(v, 512);          /* 512-bit precision */

wigner3j_mpfr(v,
    4, 4, 0,                 /* tj1, tj2, tj3 */
    2, -2, 0,                /* tm1, tm2, tm3 */
    MPFR_RNDN);
/* v now holds (-1)^(j-m)/sqrt(2j+1) at 512-bit precision */

mpfr_clear(v);
```

### Function signatures

```c
void wigner3j_mpfr(mpfr_t rop,
                   int tj1, int tj2, int tj3,
                   int tm1, int tm2, int tm3,
                   mpfr_rnd_t rnd);

void wigner6j_mpfr(mpfr_t rop,
                   int tj1, int tj2, int tj3,
                   int tj4, int tj5, int tj6,
                   mpfr_rnd_t rnd);

void wigner9j_mpfr(mpfr_t rop,
                   int tj11, int tj12, int tj13,
                   int tj21, int tj22, int tj23,
                   int tj31, int tj32, int tj33,
                   mpfr_rnd_t rnd);

void clebsch_gordan_mpfr(mpfr_t rop,
                         int tj1, int tm1,
                         int tj2, int tm2,
                         int tJ,  int tM,
                         mpfr_rnd_t rnd);

void racah_w_mpfr(mpfr_t rop,
                  int tj1, int tj2, int tJ, int tj3,
                  int tj12, int tj23,
                  mpfr_rnd_t rnd);

void fano_x_mpfr(mpfr_t rop,
                 int tj1, int tj2, int tj12,
                 int tj3, int tj4, int tj34,
                 int tj13, int tj24, int tJ,
                 mpfr_rnd_t rnd);

void gaunt_mpfr(mpfr_t rop,
                int tl1, int tm1,
                int tl2, int tm2,
                int tl3, int tm3,
                mpfr_rnd_t rnd);

void gaunt_real_mpfr(mpfr_t rop,
                     int tl1, int tm1,
                     int tl2, int tm2,
                     int tl3, int tm3,
                     mpfr_rnd_t rnd);

/* Real <-> complex Y_lm basis transformation at MPFR precision.
 * Fills two parallel column-major mpfr_t arrays of length (2l+1)^2
 * (real and imaginary parts).  Each mpfr_t in both arrays must be
 * mpfr_init2'd by the caller before the call. */
void wignernj_real_ylm_in_complex_ylm_mpfr(int l,
                                     mpfr_t *C_re,
                                     mpfr_t *C_im,
                                     mpfr_rnd_t rnd);
```

All functions set `rop` to zero for selection-rule violations.

---

## Python API

```sh
pip install -e .           # build and install in-place
python -m pytest tests/python/
```

```python
import wignernj

# Direct integer j/m form (no factor-of-2 encoding in Python)
wignernj.wigner3j(1, 1, 0,  0, 0, 0)          # -1/sqrt(3) ≈ -0.5774
wignernj.wigner6j(1, 1, 1,  1, 1, 1)          # 1/6
wignernj.wigner9j(1, 1, 1,  1, 1, 1,  1, 1, 1)

# Real half-integer form
wignernj.wigner3j(0.5, 0.5, 1.0,  0.5, -0.5, 0.0)

# fractions.Fraction form
from fractions import Fraction
wignernj.wigner3j(Fraction(1,2), Fraction(1,2), 1,
                Fraction(1,2), Fraction(-1,2), 0)

# Clebsch-Gordan, Racah W, Fano X, Gaunt
wignernj.clebsch_gordan(0.5, 0.5,  0.5, -0.5,  1, 0)
wignernj.racah_w(1, 1,  2,  1,  2, 2)
wignernj.fano_x(1, 1, 2,  1, 1, 2,  2, 2, 4)
wignernj.gaunt(2, 1,  2, -1,  2, 0)
```

The optional `precision=` keyword selects the IEEE 754 precision used
before returning a Python `float`:

| Value | Type | Digits |
|---|---|---|
| `'float'` | 32-bit binary32 (promoted to Python `float`) | ~7 |
| `'double'` | 64-bit binary64 (default) | ~15 |

```python
wignernj.gaunt(2, 1,  2, -1,  2, 0, precision='float')
```

Returns `0.0` for selection-rule violations (not an error).
Raises `ValueError` for non-half-integer or non-finite arguments,
`TypeError` for `bool` or non-numeric arguments, and `OverflowError`
for integers outside the C `int` twice-j range.

---

## Fortran API

Build with `-DWIGNERNJ_BUILD_FORTRAN=ON`.  Link with `-lwignernj_f03 -lwignernj -lm`.

The `wignernj` module provides two layers:

### Convenience wrappers (recommended)

Accept `real(8)` j/m arguments directly:

```fortran
use wignernj
real(8) :: v

! Wigner 3j
v = w3j(1.0d0, 1.0d0, 0.0d0,  0.0d0, 0.0d0, 0.0d0)

! Wigner 6j
v = w6j(1.0d0, 1.0d0, 2.0d0,  1.0d0, 1.0d0, 2.0d0)

! Wigner 9j
v = w9j(1.0d0, 1.0d0, 2.0d0, &
        1.0d0, 1.0d0, 2.0d0, &
        2.0d0, 2.0d0, 4.0d0)

! Clebsch-Gordan <1/2, 1/2; 1/2, -1/2 | 1, 0>
v = wcg(0.5d0, 0.5d0,  0.5d0, -0.5d0,  1.0d0, 0.0d0)

! Racah W
v = wracahw(1.0d0, 1.0d0, 2.0d0, 1.0d0,  2.0d0, 2.0d0)

! Gaunt
v = wgaunt(1.0d0, 0.0d0,  1.0d0, 0.0d0,  2.0d0, 0.0d0)
```

On invalid input (non-half-integer argument), the wrappers write a
diagnostic to stderr and return 0.

### Raw `bind(c)` interfaces

Use the `2*j` integer convention directly.  Available in `float`,
`double`, and (where supported by the compiler) `long double`:

```fortran
use wignernj
real(8) :: v
v = wigner3j(2, 2, 0,  0, 0, 0)   ! (1 1 0; 0 0 0)
v = wigner6j(2, 2, 2,  2, 2, 2)
```

The `long double` interfaces (`wigner3j_l`, `wigner6j_l`, etc.) are
conditionally compiled and only available with gfortran or Cray Fortran
(`c_long_double > 0`).

---

## Accuracy and precision

### Fixed-width outputs

Each exact integer factor is converted to floating-point with
round-to-nearest-even using the correct number of mantissa bits
(`DBL_MANT_DIG = 53` for `double`).  The few multiplications, divisions
and square roots that then combine the factors each add a rounding error,
so the result is not always the nearest representable number: over about
310,000 random non-zero symbols with j ≤ 100, compared with binary128, the
mean error is about 0.5 ulp and the largest below 5 ulp in `float`,
`double` and x86-64 `long double` alike.

The `long double` functions use `LDBL_MANT_DIG` bits:
- 64 bits on x86-64 with glibc (80-bit extended precision)
- 53 bits on MSVC and most ARM targets (same as `double`)
- 113 bits on AArch64/POWER with glibc (128-bit quad precision)

The `float` functions use 24 bits (`FLT_MANT_DIG = 24`).

### MPFR output

The result is computed exactly in integer arithmetic up to the bigint
multiply and LCM scaling; the final `sqrt` and division are performed in
MPFR at the caller's requested precision.  The total rounding error is at
most a few ULP at the requested precision.

### Selection-rule zeros

Functions return exactly 0 (not a small float) when selection rules are
violated.  No computation is performed for zero results.

---

## Limitations

### Angular momentum range (correctness)

All intermediate factorials are factored by trial division against a prime
table sieved up to `PRIME_SIEVE_LIMIT` (default 20011).  A factorial argument
`n` that has a prime factor larger than `PRIME_SIEVE_LIMIT` would be silently
mis-factored, so `MAX_FACTORIAL_ARG` is set to `(smallest prime above
PRIME_SIEVE_LIMIT) - 1`; for the default sieve limit, the next prime is 20021,
giving `MAX_FACTORIAL_ARG = 20020`.

The prime list (`g_primes`), prime-counting lookup table (`g_pi_table`,
covering `0..MAX_FACTORIAL_ARG`), and packed smallest-prime-factor table
(`g_spf_pack`) are hard-coded into the compiled library (~9 kB, ~40 kB, and
~80 kB respectively, totalling ~129 kB at the default sieve limit) rather than
built at run time.  `g_pi_table` doubles as the inverse-lookup index
`prime_index_of()`, so the library does not ship a separate `g_prime_index`
table.  This is a deliberate design choice: it means the library has **no
caller-side initialization step**, is safely usable from concurrent threads
with no initialization race, and lets the tables live in read-only program
data.

The binding factorial argument in each coefficient is the triangle-coefficient
denominator `(j1+j2+j3+1)!`.  The resulting default-build limits on the sum of
angular momenta are:

| Symbol | Binding factorial | Limit on sum | Equal-j limit |
|---|---|---|---|
| 3j, 6j, CG, Racah W, complex Gaunt, real Gaunt | `(j1+j2+j3+1)!` | j1+j2+j3 ≤ 20019 | **j ≤ 6673** |
| 9j, Fano X | `(4j+1)!` (k-dependent Δ at k = k_max) | 4j ≤ 20019 | **j ≤ 5004** |

These limits apply to the sum of the three largest angular momenta appearing
in any single triangle.  Symbols with very unequal arguments can involve
larger individual `j` values as long as no triangle sum exceeds 20019.

Exceeding these limits causes the library to print a diagnostic to stderr
and call `abort()`.  The check is unconditional (not gated on `NDEBUG`).
The ceiling is **not architectural**: it is determined by the size of the
compile-time prime table (`PRIME_SIEVE_LIMIT` in the auto-generated
`src/prime_table_macros.h`) and can be raised by regenerating the table
with a larger `LIMIT` in `tools/gen_prime_table.py` and rebuilding
the library; `MAX_FACTORIAL_ARG` in the same header is derived from the
sieve limit so the two stay in sync automatically.

### Performance scaling

The Racah summation has O(j) terms for 3j and 6j; the 9j outer loop over the
intermediate quantum number k adds another factor of O(j), so the *number* of
sum terms is O(j) for 3j/6j and O(j²) for 9j.

The intermediate bigints grow **linearly** in j, so each elementary bigint
operation (`bigint_mul_div_u64_exact`, `bigint_add` on the running
accumulator) costs O(j).  The measured growth rates are ≤ 3·j bits for the
3j Racah terms, ≈ 9.5·j bits for the 6j tuple, and ≈ 40·j bits for the 9j
tuple, constant across j = 32…2048.  In the 6j Racah sum the `(s+1)!`
numerator makes every term integral (`LCM == 1`), and in the 3j / Gaunt Racah
sums the LCM denominator `L` divides `(j1+j2-j3)!(j1-j2+j3)!(-j1+j2+j3)!`
so every scaled term `L / D_t` is bounded by a product of three binomial
coefficients (≤ 2^(j1+j2+j3)) and folding `-2 * lcm_exp` into `outer` cancels
the Θ(j ln j) Stirling terms identically before bigint materialisation.

Combining the term count with the per-operation cost, the end-to-end cost per
symbol is

- **3j, 6j, CG, Racah W, complex / real Gaunt:** O(j²) (and O(j / log j) for
  all-zero-m 3j / Gaunt via their closed-form paths)
- **9j, Fano X:** O(j³) — O(j) values of k, each running three Racah sums of
  O(j) terms on Θ(j)-bit accumulators.  Fano X delegates to the 9j pipeline
  and inherits its cost exactly.

The three big×big products combining the per-k partial sums are O(j)-bit ×
O(j)-bit, i.e. O(j^1.58) under the Karatsuba path, so they never dominate the
Racah sums; this is why the effective exponent approaches 3 from below rather
than sitting on it.

Approximate wall-clock times on a single modern x86-64 P-core:

| Symbol | j ~ 100 | j ~ 1000 | j ~ 4000–5000 |
|---|---|---|---|
| 3j | ~ 9 µs | ~ 0.15 ms | ~ 1.7–2.5 ms |
| 6j | ~ 5.5 µs | ~ 0.76 ms | ~ 15–23 ms |
| 9j | ~ 3 ms | ~ 1.5–2 s | ~ 3–5 min |

The 9j is by far the most expensive, being a sum over O(j) intermediate k of
three 6j-shaped Racah sums.  At the highest 9j angular momenta the prime table
supports (j ~ 5000) a single evaluation takes on the order of a few minutes.

Note that the *measured* log-log slopes below j ~ 200 are well under these
asymptotic exponents (≈ 1.3 for 3j and 6j, ≈ 2.2 for 9j), because the bigints
are still only a handful of 64-bit words there and the O(j) per-operation
factor has not fully engaged.  The asymptotic exponents are reached higher up
(j = 200 → 4000).

### Argument type

All C API arguments are plain `int`.  Selection-rule arithmetic widens to
64-bit `int64_t` internally so arbitrary negative or extreme `int` inputs
(`INT_MIN`, `INT_MAX`) never trigger signed integer overflow.

### Thread safety

Every public function is fully thread-safe and reentrant with no caller-side
initialization step: the prime and smallest-prime-factor tables live in
read-only static data, and the Racah scratch workspace and factorial cache
are stored in thread-local storage (falling back to per-call heap allocation
when TLS is unavailable).

---

## License

BSD 3-Clause — see [LICENSE](../LICENSE).

Copyright (c) 2026 Susi Lehtola.
