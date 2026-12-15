//! R's floating-point arithmetic, where it differs from Rust's: reductions, `exp()`, `sin()`,
//! `^` and `round()`; and doubles written as text (`as.character()`).
//!
//! R accumulates `sum()` and `mean()` of doubles in `long double`: 80-bit on x86_64 Linux
//! and Windows, 128-bit on aarch64 Linux, plain double on macOS arm64. `mean()` then makes a
//! second pass to correct the rounding of the first (`real_mean` in R's `summary.c`). So R
//! itself gives slightly different results on different platforms, and a plain left-to-right
//! `f64` sum differs from all of them in the last bits.
//!
//! The reductions use compensated (double-double) arithmetic, which, like R's extended
//! accumulator, gives the double nearest to the exact result in almost every case.
//! TECHNICAL.md, "Summation", has the differences measured against R.
//!
//! R's `exp()` and `sin()` of a vector, and its `^`, special-case some arguments before they
//! call the C library (`exp`, `sin`, `pow`; R 4.6.1, `src/main/arithmetic.c`), so they
//! can differ from C's `exp`, `sin` and `pow` in the last bit. C's `exp`, `log`, `sin`, `pow`
//! and `log10` themselves (`c_exp` and the others) are glibc's, as R's reference platform
//! rounds them, on every target (the crate-private `glibc` module; TECHNICAL.md, "Maths
//! library").

/// Neumaier's compensated summation: the rounded sum and the rounding error it lost.
fn compensated_sum(xs: impl IntoIterator<Item = f64>) -> (f64, f64) {
    let mut sum = 0.0_f64;
    let mut compensation = 0.0_f64;
    for x in xs {
        let t = sum + x;
        compensation += if sum.abs() >= x.abs() {
            (sum - t) + x
        } else {
            (x - t) + sum
        };
        sum = t;
    }
    (sum, compensation)
}

/// R's `sum(x)` of doubles. Infinite and NaN values propagate as in R.
pub(crate) fn sum(xs: impl IntoIterator<Item = f64>) -> f64 {
    let (s, c) = compensated_sum(xs);
    if s.is_finite() { s + c } else { s }
}

/// R's `cumsum(x)` of doubles (`rcumsum` in R 4.6.1's `cum.c`): a running sum in `long
/// double`, each partial sum rounded to a double. NaN and infinite values propagate as in R.
pub(crate) fn cumsum(xs: &[f64]) -> Vec<f64> {
    let mut sum = 0.0_f64;
    let mut compensation = 0.0_f64;
    xs.iter()
        .map(|&x| {
            let t = sum + x;
            compensation += if sum.abs() >= x.abs() {
                (sum - t) + x
            } else {
                (x - t) + sum
            };
            sum = t;
            if sum.is_finite() {
                sum + compensation
            } else {
                sum
            }
        })
        .collect()
}

/// R's `prod(x, na.rm = TRUE)` of doubles (`rprod` in R 4.6.1's `summary.c`): the product of
/// the elements that are not NaN (1 for none), accumulated in `long double` and rounded to a
/// double.
///
/// The accumulator is a double-double, as for [`sum`]: it gives the double nearest the exact
/// product in almost every case, where R's 80-bit accumulator rounds each partial product to
/// 64 bits (TECHNICAL.md, "Summation"). A partial product beyond the double range is infinite
/// here; R's long double holds it.
pub(crate) fn prod_na_rm(xs: impl IntoIterator<Item = f64>) -> f64 {
    let (mut hi, mut lo) = (1.0_f64, 0.0_f64);
    for x in xs {
        if x.is_nan() {
            continue;
        }
        let p = hi * x;
        if !p.is_finite() || !hi.is_finite() {
            // infinite (or Inf * 0): no rounding error left to carry
            hi = p;
            lo = 0.0;
            continue;
        }
        // hi * x exactly, as p + e; then the low part times x
        let e = hi.mul_add(x, -p);
        let low = lo.mul_add(x, e);
        hi = p + low;
        lo = low - (hi - p);
    }
    if hi.is_finite() { hi + lo } else { hi }
}

/// R's `mean(x)` of doubles; NaN for an empty slice, as in R. Rcpp's sugar `mean()` (Rcpp
/// 1.1.2, `sugar/functions/mean.h`) makes the same two passes in `long double`: GA's selection
/// ([`crate::ga::ls_selection`]) takes Rcpp's `mean()`, and its summary R's.
pub fn mean(xs: &[f64]) -> f64 {
    #[allow(clippy::cast_precision_loss)] // exact below 2^53 elements
    let n = xs.len() as f64;
    let (s, c) = compensated_sum(xs.iter().copied());
    if !s.is_finite() {
        return s / n;
    }
    let q = s / n;
    // The remainder (s + c) - q n, with q n computed exactly by the fused multiply-add: the
    // correction R's second pass makes with its long double accumulator.
    let r = (-q).mul_add(n, s) + c;
    q + r / n
}

/// R's `exp(x)` for an element of a vector (R 4.6.1, `arithmetic.c`: `math1_ari` with `Rexp`):
/// 1 at 0, `1 + x` where `|x| <= sqrt(DBL_EPSILON)` (2^-26), and C's `exp(x)` elsewhere.
///
/// `1 + x` is not always the double nearest `exp(x)`: `exp(-2^-26)` is `1 - 2^-26 + 2^-53`,
/// one unit in the last place above `1 - 2^-26`. Byte-compiled R code (TropFishR's
/// functions) calls C's `exp` directly for a length-1 argument (`FastMath1` in R's `eval.c`),
/// without this shortcut: use [`c_exp`] there.
#[inline]
pub(crate) fn exp(x: f64) -> f64 {
    // math1_ari: if (x == arg) y = res, with arg = 0, res = 1
    if x == 0.0 {
        return 1.0;
    }
    // Rexp: (fabs(x) <= sqrt(DBL_EPSILON)) ? 1. + x : exp(x)
    if x.abs() <= f64::EPSILON.sqrt() {
        1.0 + x
    } else {
        c_exp(x)
    }
}

/// R's `sin(x)` for an element of a vector (R 4.6.1, `arithmetic.c`: `math1_ari` with `Rsin`):
/// +0 at +0 and -0, `x` where `|x| <= sqrt(3 DBL_EPSILON)`, and C's `sin(x)` elsewhere.
///
/// Byte-compiled R code calls C's `sin` directly for a length-1 argument (`math1funs` in R's
/// `eval.c`), which keeps the sign of -0: use [`c_sin`] there.
#[inline]
pub(crate) fn sin(x: f64) -> f64 {
    // math1_ari: if (x == arg) y = res, with arg = 0, res = 0 (so sin(-0) is +0)
    if x == 0.0 {
        return 0.0;
    }
    // Rsin: f_x_x(x, sin, sqrt(3. * DBL_EPSILON)), x itself where |x| <= that bound
    if x.abs() <= (3.0 * f64::EPSILON).sqrt() {
        x
    } else {
        c_sin(x)
    }
}

/// R's `sin(x)` for an element of a vector ([`sin`]) and C's `sin(x)` (byte code's, for a
/// length-1 argument), with C's sine computed once: `(R's, C's)`.
pub(crate) fn sin_r_and_c(x: f64) -> (f64, f64) {
    let c = c_sin(x);
    // the shortcuts of sin(): +0 at +0 and -0, x where |x| <= sqrt(3 DBL_EPSILON)
    let r = if x == 0.0 {
        0.0
    } else if x.abs() <= (3.0 * f64::EPSILON).sqrt() {
        x
    } else {
        c
    };
    (r, c)
}

/// R's `x ^ y` for doubles (R 4.6.1: `R_POW` in `arithmetic.h`, `R_pow` in `arithmetic.c`),
/// for the vectorised operator and the byte-code one alike.
///
/// Small integer powers are multiplied out: `x * x` for `y = 2`, `x * x * x` for `y = 3` and
/// `x * x * x * x` for `y = 4` where `-11 <= x <= 11`, which can differ from C's `pow` in the
/// last bit. Otherwise C's `pow` for finite arguments ([`c_pow`]; R uses `powl` only on
/// 64-bit Windows), and R's own rules for zero, NaN and infinite ones, which differ from IEEE
/// `pow` in places: `(-1) ^ Inf` is NaN (IEEE: 1), `(-Inf) ^ 0.5` is NaN (IEEE: Inf).
#[allow(clippy::float_cmp)] // R_pow compares its arguments exactly
#[inline]
pub(crate) fn pow(x: f64, y: f64) -> f64 {
    // R_POW: y == 2.0 ? x * x : R_pow(x, y); R_pow checks y == 2 first as well
    if y == 2.0 {
        return x * x;
    }
    if x == 1.0 || y == 0.0 {
        return 1.0;
    }
    if x == 0.0 {
        return if y > 0.0 {
            0.0
        } else if y < 0.0 {
            f64::INFINITY
        } else {
            y // NaN
        };
    }
    if (-11.0..=11.0).contains(&x) {
        if y == 4.0 {
            return x * x * x * x;
        }
        if y == 3.0 {
            return x * x * x;
        }
    }
    if x.is_finite() && y.is_finite() {
        return c_pow(x, y);
    }
    if x.is_nan() || y.is_nan() {
        return x + y;
    }
    if !x.is_finite() {
        if x > 0.0 {
            // Inf ^ y
            return if y < 0.0 { 0.0 } else { f64::INFINITY };
        }
        // (-Inf) ^ n for an integer n; R's myfmod(y, 2.) is y % 2 for the integers here
        // (y > 0, since y == 0 and y < 0 returned above or below)
        if y.is_finite() && y == y.floor() {
            return if y < 0.0 {
                0.0
            } else if y % 2.0 != 0.0 {
                x
            } else {
                -x
            };
        }
    }
    if !y.is_finite() && x >= 0.0 {
        return if y > 0.0 {
            // y == +Inf
            if x >= 1.0 { f64::INFINITY } else { 0.0 }
        } else if x < 1.0 {
            // y == -Inf
            f64::INFINITY
        } else {
            0.0
        };
    }
    // all other cases: (-Inf) ^ {+-Inf, non-integer}; (negative) ^ {+-Inf}
    f64::NAN
}

/// Whether this platform's C library is the one R's reference platform runs: glibc on x86_64
/// Linux with FMA and AVX2, where glibc picks the FMA builds that [`crate::glibc`] follows. There
/// the C library is called (2 to 3 times as fast as the port, whose fused multiply-adds are
/// calls of `fma` without the `fma` target feature) and gives the same results
/// (`glibc::tests::port_is_bit_identical_to_the_system_glibc`, in CI); elsewhere the port.
#[cfg(all(target_arch = "x86_64", target_os = "linux", target_env = "gnu"))]
#[inline]
fn system_libm_is_rs() -> bool {
    std::arch::is_x86_feature_detected!("fma") && std::arch::is_x86_feature_detected!("avx2")
}

#[cfg(not(all(target_arch = "x86_64", target_os = "linux", target_env = "gnu")))]
#[inline]
const fn system_libm_is_rs() -> bool {
    false
}

/// C's `pow(x, y)` as R's reference platform rounds it: glibc's (TECHNICAL.md, "Maths
/// library"; [`crate::glibc`]).
///
/// `pow(x, 1)` is `x` without the call. The VBGF's `^(1/D)` makes it the commonest call by far
/// (`D = 1`), and glibc computes it as `exp(1 * log(x))`, which rounds to `x` itself: its error
/// before the last rounding is under 0.01 ulp, and no argument tried gives anything else
/// (`glibc::tests::pow_of_x_and_1_is_x`). Without it the score takes 1.8 times as long.
///
/// The C library's `pow` is called through [`std::hint::black_box`], out of reach of LLVM's
/// rewrites of `pow` with a constant base: optimised builds turned `pow(10.0, y)` into
/// `exp10(y)`, which can round differently, and `fESP = 10^(ESP/ASP)/10` differed from R's in a
/// release build (#14). The port is plain Rust, which LLVM does not rewrite.
#[allow(clippy::float_cmp)] // y == 1 exactly
#[allow(clippy::disallowed_methods)] // the system C library, where it is glibc's FMA build
#[inline]
pub(crate) fn c_pow(x: f64, y: f64) -> f64 {
    if y == 1.0 {
        return x;
    }
    if system_libm_is_rs() {
        std::hint::black_box(x).powf(y)
    } else {
        crate::glibc::pow(x, y)
    }
}

/// C's `exp(x)` as R's reference platform rounds it: glibc's ([`crate::glibc`]). R calls it for
/// a length-1 argument in byte-compiled code (TropFishR's functions), and through [`exp`] for a
/// vector.
#[allow(clippy::disallowed_methods)] // the system C library, where it is glibc's FMA build
#[inline]
pub(crate) fn c_exp(x: f64) -> f64 {
    if system_libm_is_rs() {
        x.exp()
    } else {
        crate::glibc::exp(x)
    }
}

/// C's `log(x)` as R's reference platform rounds it: glibc's ([`crate::glibc`]).
#[allow(clippy::disallowed_methods)] // the system C library, where it is glibc's FMA build
#[inline]
pub(crate) fn c_log(x: f64) -> f64 {
    if system_libm_is_rs() {
        x.ln()
    } else {
        crate::glibc::log(x)
    }
}

/// C's `sin(x)` as R's reference platform rounds it: glibc's ([`crate::glibc`]). R calls it for
/// a length-1 argument in byte-compiled code, and through [`sin`] for a vector.
#[allow(clippy::disallowed_methods)] // the system C library, where it is glibc's FMA build
#[inline]
pub(crate) fn c_sin(x: f64) -> f64 {
    if system_libm_is_rs() {
        x.sin()
    } else {
        crate::glibc::sin(x)
    }
}

/// C's `log10(x)` as R's reference platform rounds it: glibc's ([`crate::glibc`]).
#[allow(clippy::disallowed_methods)] // the system C library, where it is glibc's FMA build
#[inline]
pub(crate) fn c_log10(x: f64) -> f64 {
    if system_libm_is_rs() {
        x.log10()
    } else {
        crate::glibc::log10(x)
    }
}

/// C's `cos(x)` as R's reference platform rounds it: glibc's ([`crate::glibc`]).
#[allow(clippy::disallowed_methods)] // the system C library, where it is glibc's FMA build
#[inline]
pub(crate) fn c_cos(x: f64) -> f64 {
    if system_libm_is_rs() {
        x.cos()
    } else {
        crate::glibc::cos(x)
    }
}

/// C's `tan(x)` as R's reference platform rounds it: glibc's ([`crate::glibc`]).
#[allow(clippy::disallowed_methods)] // the system C library, where it is glibc's FMA build
#[inline]
pub(crate) fn c_tan(x: f64) -> f64 {
    if system_libm_is_rs() {
        x.tan()
    } else {
        crate::glibc::tan(x)
    }
}

/// C's `expm1(x)`, `exp(x) - 1`, as R's reference platform rounds it: glibc's
/// ([`crate::glibc`]).
#[allow(clippy::disallowed_methods)] // the system C library, where it is glibc's FMA build
#[inline]
pub(crate) fn c_expm1(x: f64) -> f64 {
    if system_libm_is_rs() {
        x.exp_m1()
    } else {
        crate::glibc::expm1(x)
    }
}

/// C's `log1p(x)`, `log(1 + x)`, as R's reference platform rounds it: glibc's
/// ([`crate::glibc`]).
#[allow(clippy::disallowed_methods)] // the system C library, where it is glibc's FMA build
#[inline]
pub(crate) fn c_log1p(x: f64) -> f64 {
    if system_libm_is_rs() {
        x.ln_1p()
    } else {
        crate::glibc::log1p(x)
    }
}

/// C's `log2(x)` as R's reference platform rounds it: glibc's ([`crate::glibc`]).
#[allow(clippy::disallowed_methods)] // the system C library, where it is glibc's FMA build
#[inline]
pub(crate) fn c_log2(x: f64) -> f64 {
    if system_libm_is_rs() {
        x.log2()
    } else {
        crate::glibc::log2(x)
    }
}

/// The C library's maths functions as methods of `f64`, so that a ported expression reads as
/// the C or R it ports (`(-x.c_exp()).c_log1p()` for `log1p(-exp(x))`): each method is the
/// `c_*` function of the same name, glibc's rounding on every target. Use these, not `f64`'s
/// own `exp`, `ln`, ..., which call the platform's C library (clippy's `disallowed-methods`,
/// in the crate's `clippy.toml`).
pub(crate) trait CMath {
    /// [`c_exp`].
    fn c_exp(self) -> f64;
    /// [`c_log`] (`f64::ln`).
    fn c_log(self) -> f64;
    /// [`c_log10`].
    fn c_log10(self) -> f64;
    /// [`c_log2`].
    fn c_log2(self) -> f64;
    /// [`c_log1p`] (`f64::ln_1p`).
    fn c_log1p(self) -> f64;
    /// [`c_expm1`] (`f64::exp_m1`).
    fn c_expm1(self) -> f64;
    /// [`c_sin`].
    fn c_sin(self) -> f64;
    /// [`c_cos`].
    fn c_cos(self) -> f64;
    /// [`c_tan`].
    fn c_tan(self) -> f64;
    /// [`c_pow`] (`f64::powf`).
    fn c_pow(self, y: f64) -> f64;
}

impl CMath for f64 {
    #[inline]
    fn c_exp(self) -> f64 {
        c_exp(self)
    }
    #[inline]
    fn c_log(self) -> f64 {
        c_log(self)
    }
    #[inline]
    fn c_log10(self) -> f64 {
        c_log10(self)
    }
    #[inline]
    fn c_log2(self) -> f64 {
        c_log2(self)
    }
    #[inline]
    fn c_log1p(self) -> f64 {
        c_log1p(self)
    }
    #[inline]
    fn c_expm1(self) -> f64 {
        c_expm1(self)
    }
    #[inline]
    fn c_sin(self) -> f64 {
        c_sin(self)
    }
    #[inline]
    fn c_cos(self) -> f64 {
        c_cos(self)
    }
    #[inline]
    fn c_tan(self) -> f64 {
        c_tan(self)
    }
    #[inline]
    fn c_pow(self, y: f64) -> f64 {
        c_pow(self, y)
    }
}

/// R's `seq(from, to, length.out = n)` for finite double `from` and `to` (R 4.6.1,
/// `seq.default`):
///
/// - `n <= 2`: `c(from, to)[seq_len(n)]`, so `from` alone for 1 and nothing for 0;
/// - `from == to`: `rep.int(from, n)`;
/// - otherwise `c(from, from + seq_len(n - 2) * (del/n1), to)`, with `del <- to - from` and
///   `n1 <- n - 1`; when `del` overflows, the same on `from/4` and `to/4`, times 4.
#[allow(clippy::float_cmp)] // seq.default compares from == to exactly
pub(crate) fn seq_length_out(from: f64, to: f64, n: u32) -> Vec<f64> {
    if n <= 2 {
        // as.vector(c(from, to))[seq_len(length.out)]
        return [from, to][..n as usize].to_vec();
    }
    if from == to {
        return vec![from; n as usize];
    }
    let n1 = f64::from(n - 1);
    let del = to - from;
    if del.is_finite() {
        let mut x = vec![from];
        x.extend((1..n - 1).map(|i| from + f64::from(i) * (del / n1)));
        x.push(to);
        x
    } else {
        // from <- from/4; to <- to/4; c(from, from + seq_len(...) * ((to - from)/n1), to) * 4
        let (from, to) = (from / 4.0, to / 4.0);
        let mut x = vec![from];
        x.extend((1..n - 1).map(|i| from + f64::from(i) * ((to - from) / n1)));
        x.push(to);
        x.into_iter().map(|v| v * 4.0).collect()
    }
}

/// R's `round(x, digits)` for doubles (R 4.6.1, `src/nmath/fround.c`: `fround`, which
/// `do_Math2` calls for `round()`).
///
/// Not `(x * 10^d).round() / 10^d`: R takes `x` rounded down and up to `digits` decimals,
/// `floor(x * 10^d) / 10^d` and `ceil(x * 10^d) / 10^d`, and returns the nearer of the two
/// doubles to `x`, the one with the even last digit when they are equally near. So
/// `round(0.1235, 3)` is 0.124 (the double 0.1235 is a little above the half), and the sign
/// of a result rounded to 0 is kept (`round(-0.0001, 3)` is -0). `digits = 0` rounds half to
/// even ([`f64::round_ties_even`], C's `nearbyint`).
#[allow(clippy::float_cmp, clippy::cast_possible_truncation)] // fround compares exactly; dig is small
pub(crate) fn round(x: f64, digits: f64) -> f64 {
    // MAX_DIGITS = DBL_MAX_10_EXP + DBL_DIG; max10e = DBL_MAX_10_EXP
    const MAX10E: i32 = f64::MAX_10_EXP;
    const MAX_DIGITS: f64 = (f64::MAX_10_EXP + f64::DIGITS as i32) as f64;
    if x.is_nan() || digits.is_nan() {
        return x + digits;
    }
    if !x.is_finite() {
        return x;
    }
    if digits > MAX_DIGITS || x == 0.0 {
        return x;
    } else if digits < f64::from(-MAX10E) {
        return 0.0;
    } else if digits == 0.0 {
        return x.round_ties_even();
    }

    // int dig = (int)floor(digits + 0.5)
    let dig = (digits + 0.5).floor() as i32;
    let (sgn, x) = if x < 0.0 { (-1.0, -x) } else { (1.0, x) };
    // l10x = M_LOG10_2*(0.5 + logb(x)), ~= log10(x)
    let l10x = std::f64::consts::LOG10_2 * (0.5 + logb(x));
    if l10x + f64::from(dig) > f64::from(f64::DIGITS) {
        // rounding to so many digits that no rounding is needed
        return sgn * x;
    }
    let (i10, xd, xu) = if dig <= MAX10E {
        let pow10 = pow_di(10.0, dig);
        let x10 = x * pow10;
        let i10 = x10.floor();
        (i10, i10 / pow10, x10.ceil() / pow10)
    } else {
        // |x| << 1, around 10^-305
        let e10 = dig - MAX10E;
        let p10 = pow_di(10.0, e10);
        let pow10 = pow_di(10.0, MAX10E);
        let x10 = (x * pow10) * p10;
        let i10 = x10.floor();
        (i10, i10 / pow10 / p10, x10.ceil() / pow10 / p10)
    };
    let du = xu - x;
    let dd = x - xd;
    // fmod(i10, 2.) == 1: i10 >= 0, so Rust's % is C's fmod here
    sgn * if du < dd || (i10 % 2.0 == 1.0 && du == dd) {
        xu
    } else {
        xd
    }
}

/// C's `logb(x)` for a finite, positive `x`: its binary exponent, `floor(log2(x))`, for
/// subnormal numbers too.
fn logb(x: f64) -> f64 {
    let bits = x.to_bits();
    // the biased exponent is at most 2047, so it fits an i32
    let biased = i32::try_from((bits >> 52) & 0x7ff).unwrap_or(0);
    if biased == 0 {
        // subnormal: x = m 2^-1074, with m < 2^52
        let m = bits & ((1 << 52) - 1);
        f64::from(63 - i32::try_from(m.leading_zeros()).unwrap_or(0) - 1074)
    } else {
        f64::from(biased - 1023)
    }
}

/// R's `R_pow_di(x, n)` (R 4.6.1, `arithmetic.c`, line 255): `x ^ n` for an integer `n`, by
/// repeated squaring, for a finite `x`.
fn pow_di(mut x: f64, mut n: i32) -> f64 {
    let mut xn = 1.0;
    if n != 0 {
        let is_neg = n < 0;
        if is_neg {
            n = -n;
        }
        loop {
            if n & 1 != 0 {
                xn *= x;
            }
            n >>= 1;
            if n != 0 {
                x *= x;
            } else {
                break;
            }
        }
        if is_neg {
            xn = 1.0 / xn;
        }
    }
    xn
}

/// A key for R's `as.character(x)` of a double: two doubles get the same key where R gives
/// them the same string, as `factor()` and `aggregate()` group them.
///
/// The key is R's string itself, [`crate::rformat::as_character`]: R 4.6.1 (`coerceToString` in
/// `coerce.c`, which sets `R_print.digits` to `DBL_DIG`, and `StringFromReal` in
/// `printutils.c`) writes `x` with up to 15 significant digits and drops trailing zeros, so
/// `0.1 + 0.2` and `0.3` are both `"0.3"`. It counts the digits from `x` scaled by a power of
/// ten in x87 long double (`scientific` in `format.c`), which rounds twice: within about 2^-64
/// of halfway between two 15-digit decimals it writes 14 digits (`7.395866935114495` is
/// `"7.3958669351145"`, not 7.39586693511449), and the key follows R.
pub(crate) fn as_character_key(x: f64) -> String {
    crate::rformat::as_character(x)
}

/// R's `as.numeric(as.character(x))` for a double: `x` rounded to (at most) 15 significant
/// digits by [`as_character_key`], read back by R's `R_strtod` ([`crate::rformat::as_numeric`]),
/// which divides the digits by the power of ten in x87 long double and rounds again to double:
/// `"2.05766728597088"` reads as 2.0576672859708802, one unit in the last place above the
/// nearest double.
pub(crate) fn as_numeric_as_character(x: f64) -> f64 {
    crate::rformat::as_numeric(&as_character_key(x)).unwrap_or(f64::NAN)
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant: these check bit-for-bit results
#[allow(clippy::disallowed_methods)] // they compare C's functions with the platform's
mod tests {
    #[test]
    fn prod_na_rm_skips_nan_and_rounds_once() {
        assert_eq!(prod_na_rm([2.0, f64::NAN, 3.0]), 6.0);
        assert_eq!(prod_na_rm(std::iter::empty()), 1.0);
        assert_eq!(prod_na_rm([f64::NAN]), 1.0);
        assert_eq!(prod_na_rm([f64::INFINITY, 2.0]), f64::INFINITY);
        assert!(prod_na_rm([f64::INFINITY, 0.0]).is_nan());
        // (1 + 2^-27)^2 (1 - 2^-27)^2 = (1 - 2^-54)^2 = 1 - 2^-53 + 2^-108: the nearest double
        // is 1 - 2^-53, which the long double accumulator keeps; multiplying in double
        // rounds 1 - 2^-54 to 1 on the way
        let e = 2f64.powi(-27);
        let x = prod_na_rm([1.0 + e, 1.0 + e, 1.0 - e, 1.0 - e]);
        assert_eq!(x, 1.0 - 2f64.powi(-53));
        assert_eq!((1.0 + e) * (1.0 + e) * (1.0 - e) * (1.0 - e), 1.0);
    }

    use super::*;

    #[test]
    fn sin_r_and_c_are_rs_and_cs_sine() {
        let tiny = (3.0 * f64::EPSILON).sqrt();
        for x in [
            0.0,
            -0.0,
            tiny,
            -tiny,
            tiny.next_up(),
            1e-12,
            0.5,
            -2.0,
            1e6,
            f64::INFINITY,
            f64::NAN,
        ] {
            let (r, c) = sin_r_and_c(x);
            assert_eq!(r.to_bits(), sin(x).to_bits(), "R's sin({x})");
            assert_eq!(c.to_bits(), x.sin().to_bits(), "C's sin({x})");
        }
    }

    #[test]
    fn sum_is_compensated() {
        // A naive left-to-right sum gives 0.
        assert_eq!(sum([1e16, 1.0, -1e16]), 1.0);
        assert_eq!(sum([0.1, 0.2, 0.3]), 0.6);
        assert_eq!(sum(std::iter::empty()), 0.0);
    }

    #[test]
    fn sum_propagates_non_finite_values_like_r() {
        assert_eq!(sum([1.0, f64::INFINITY]), f64::INFINITY);
        assert!(sum([f64::INFINITY, f64::NEG_INFINITY]).is_nan());
        assert!(sum([1.0, f64::NAN]).is_nan());
    }

    #[test]
    fn cumsum_keeps_a_compensated_running_sum() {
        // a plain running sum gives 0 for the last
        assert_eq!(cumsum(&[1e16, 1.0, -1e16]), [1e16, 1e16, 1.0]);
        assert_eq!(cumsum(&[0.1, 0.2, 0.3]), [0.1, 0.30000000000000004, 0.6]);
        assert!(cumsum(&[]).is_empty());
        let c = cumsum(&[1.0, f64::NAN, 2.0]);
        assert!(c[0] == 1.0 && c[1].is_nan() && c[2].is_nan());
    }

    #[test]
    fn mean_is_correctly_rounded() {
        assert_eq!(mean(&[1.0, 2.0, 4.0]), 7.0 / 3.0);
        assert_eq!(mean(&[0.1, 0.2, 0.3]), 0.2);
        assert_eq!(mean(&[3.0]), 3.0);
        assert!(mean(&[]).is_nan());
    }

    const EPS_26: f64 = 1.0 / 67_108_864.0; // 2^-26 = sqrt(DBL_EPSILON)

    #[test]
    fn exp_takes_one_plus_x_for_tiny_arguments() {
        assert_eq!(exp(0.0), 1.0);
        assert_eq!(exp(-0.0), 1.0);
        // C's exp(-2^-26) is 1 - 2^-26 + 2^-53; R's exp() of a vector gives 1 - 2^-26.
        assert_eq!(exp(-EPS_26), 1.0 - EPS_26);
        assert_eq!((-EPS_26).exp(), 1.0 - EPS_26 + EPS_26 * EPS_26 / 2.0);
        assert_eq!(exp(EPS_26), 1.0 + EPS_26);
        // Beyond 2^-26, C's exp.
        let x = 1.5 * EPS_26;
        assert_eq!(exp(-x), (-x).exp());
        assert_eq!(exp(1.0), 1.0_f64.exp());
        assert_eq!(exp(f64::NEG_INFINITY), 0.0);
        assert!(exp(f64::NAN).is_nan());
    }

    #[test]
    fn sin_takes_x_for_tiny_arguments_and_drops_the_sign_of_zero() {
        assert!(sin(-0.0).is_sign_positive());
        assert!((-0.0_f64).sin().is_sign_negative());
        let bound = (3.0 * f64::EPSILON).sqrt();
        assert_eq!(sin(1e-9), 1e-9);
        assert_eq!(sin(-bound), -bound);
        assert_eq!(sin(1.0), 1.0_f64.sin());
        assert!(sin(f64::INFINITY).is_nan());
    }

    #[test]
    fn pow_multiplies_small_integer_powers() {
        let x = 1.1;
        assert_eq!(pow(x, 2.0), x * x);
        assert_eq!(pow(x, 3.0), x * x * x);
        assert_eq!(pow(x, 4.0), x * x * x * x);
        assert_eq!(pow(-11.0, 3.0), -1331.0);
        // Beyond |x| <= 11, C's pow.
        assert_eq!(pow(12.5, 3.0), 12.5_f64.powf(3.0));
        assert_eq!(pow(x, 1.0), x);
        assert_eq!(pow(x, 0.5), x.powf(0.5));
        assert!(pow(-0.5, 0.5).is_nan());
    }

    #[test]
    fn pow_follows_r_for_zero_nan_and_infinity() {
        assert_eq!(pow(1.0, f64::NAN), 1.0);
        assert_eq!(pow(f64::NAN, 0.0), 1.0);
        assert_eq!(pow(0.0, 0.5), 0.0);
        assert!(pow(-0.0, 1.0).is_sign_positive()); // IEEE pow gives -0
        assert_eq!(pow(0.0, -1.0), f64::INFINITY);
        assert!(pow(0.0, f64::NAN).is_nan());
        assert!(pow(2.0, f64::NAN).is_nan());
        assert_eq!(pow(f64::INFINITY, -1.0), 0.0);
        assert_eq!(pow(f64::INFINITY, 0.5), f64::INFINITY);
        assert_eq!(pow(f64::NEG_INFINITY, 3.0), f64::NEG_INFINITY);
        assert_eq!(pow(f64::NEG_INFINITY, 1.0), f64::NEG_INFINITY);
        assert_eq!(pow(f64::NEG_INFINITY, 2.0), f64::INFINITY);
        assert_eq!(pow(f64::NEG_INFINITY, -1.0), 0.0);
        assert!(pow(f64::NEG_INFINITY, 0.5).is_nan()); // IEEE: Inf
        assert_eq!(pow(2.0, f64::INFINITY), f64::INFINITY);
        assert_eq!(pow(0.5, f64::INFINITY), 0.0);
        assert_eq!(pow(0.5, f64::NEG_INFINITY), f64::INFINITY);
        assert_eq!(pow(2.0, f64::NEG_INFINITY), 0.0);
        assert!(pow(-1.0, f64::INFINITY).is_nan()); // IEEE: 1
        assert!(pow(-2.0, f64::NEG_INFINITY).is_nan());
    }

    #[test]
    fn round_takes_the_nearer_of_the_doubles_rounded_down_and_up() {
        // Values from R 4.6.1, round(x, 3.0).
        assert_eq!(round(0.1235, 3.0), 0.124); // the double 0.1235 is above the half
        assert_eq!(round(0.12345, 3.0), 0.123);
        assert_eq!(round(0.0005, 3.0), 0.0);
        assert_eq!(round(0.0015, 3.0), 0.002);
        assert_eq!(round(0.0025, 3.0), 0.002);
        assert_eq!(round(2.675, 3.0), 2.675);
        assert_eq!(round(1.0005, 3.0), 1.0);
        assert_eq!(round(0.5, 3.0), 0.5);
        assert_eq!(round(1e-310, 3.0), 0.0);
        // A negative value rounded to 0 keeps its sign.
        assert!(round(-0.0001, 3.0).is_sign_negative());
        assert_eq!(round(-0.0001, 3.0), 0.0);
        assert_eq!(round(-2.6755, 3.0), -round(2.6755, 3.0));
    }

    #[test]
    fn round_with_other_digits_and_special_values() {
        assert_eq!(round(2.5, 0.0), 2.0); // nearbyint: half to even
        assert_eq!(round(3.5, 0.0), 4.0);
        assert_eq!(round(1234.5, -2.0), 1200.0);
        assert_eq!(round(1e300, 3.0), 1e300); // no rounding needed
        assert_eq!(round(0.1, 400.0), 0.1);
        assert_eq!(round(123.0, -400.0), 0.0);
        assert_eq!(round(f64::INFINITY, 3.0), f64::INFINITY);
        assert!(round(f64::NAN, 3.0).is_nan());
        assert!(round(1.0, f64::NAN).is_nan());
    }

    #[test]
    fn logb_and_pow_di_follow_c_and_r() {
        assert_eq!(logb(1.0), 0.0);
        assert_eq!(logb(0.75), -1.0);
        assert_eq!(logb(1024.0), 10.0);
        assert_eq!(logb(f64::MIN_POSITIVE), -1022.0);
        assert_eq!(logb(f64::from_bits(1)), -1074.0); // the smallest subnormal
        assert_eq!(logb(f64::from_bits(3)), -1073.0);
        assert_eq!(pow_di(10.0, 3), 1000.0);
        assert_eq!(pow_di(10.0, -2), 1.0 / 100.0);
        assert_eq!(pow_di(10.0, 0), 1.0);
    }

    #[test]
    fn as_character_groups_doubles_by_15_significant_digits() {
        assert_eq!(as_character_key(0.1 + 0.2), as_character_key(0.3));
        assert_eq!(
            as_character_key(9.999_999_999_999_998),
            as_character_key(10.0)
        );
        assert_eq!(
            as_character_key(10.000_000_000_000_002),
            as_character_key(10.0)
        );
        assert_ne!(
            as_character_key(10.000_000_000_000_1),
            as_character_key(10.0)
        );
        // Ties at the 15th digit round to even, as R's sprintf does: R gives "1e+14",
        // "100000000000002" and "123456789012344" (R 4.6.1).
        assert_eq!(
            as_character_key(100_000_000_000_000.5),
            as_character_key(1e14)
        );
        assert_eq!(
            as_character_key(100_000_000_000_001.5),
            as_character_key(100_000_000_000_002.0)
        );
        assert_eq!(
            as_character_key(123_456_789_012_344.5),
            as_character_key(123_456_789_012_344.0)
        );
        assert_eq!(as_numeric_as_character(15.750_000_000_000_002), 15.75);
        assert_eq!(as_numeric_as_character(f64::INFINITY), f64::INFINITY);
        assert!(as_numeric_as_character(f64::NAN).is_nan());
        assert_eq!(as_character_key(-0.0), as_character_key(0.0));
    }

    /// R 4.6.1 on x86_64 (reference cases `lfqcreate_long_double_*`): `scientific` scales by
    /// 10^14 in long double and rounds twice, so near a 15-digit tie R writes 14 digits where
    /// correct rounding writes 15, and groups the double with other neighbours.
    #[test]
    fn as_character_key_rounds_twice_as_r() {
        // Just below the tie 7.395866935114495: correctly rounded 7.39586693511449, but R
        // writes "7.3958669351145", the text of 7.3958669351145.
        let x = 7.395_866_935_114_495;
        assert_eq!(format!("{x:.14e}"), "7.39586693511449e0");
        assert_eq!(as_character_key(x), "7.3958669351145");
        assert_eq!(as_character_key(x), as_character_key(7.395_866_935_114_5));
        // Just above the tie 6.909040758077305: correctly rounded 6.90904075807731, the text
        // of 6.90904075807731, but R writes "6.9090407580773".
        let x = 6.909_040_758_077_305;
        assert_eq!(format!("{x:.14e}"), "6.90904075807731e0");
        assert_eq!(as_character_key(x), "6.9090407580773");
        assert_ne!(as_character_key(x), as_character_key(6.909_040_758_077_31));
    }

    /// R 4.6.1 on x86_64 (`lfqcreate_long_double_plus`, `lfqmodify_long_double_plus`):
    /// `R_strtod` divides the digits by 10^14 in long double and rounds again, one ulp above the
    /// nearest double to the decimal; the plus group round-trips to that double.
    #[test]
    #[allow(clippy::excessive_precision)] // R's value, written with %.17g
    fn as_numeric_as_character_reads_as_r() {
        let pg = 2.057_667_285_970_880_2;
        assert_ne!("2.05766728597088".parse::<f64>(), Ok(pg));
        assert_eq!(as_character_key(pg), "2.05766728597088");
        assert_eq!(as_numeric_as_character(pg), pg);
        assert_eq!(as_numeric_as_character(2.057_667_285_970_88), pg);
    }
}
