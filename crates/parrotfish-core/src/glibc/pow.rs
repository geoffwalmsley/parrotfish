//! glibc 2.39's `pow` (`sysdeps/ieee754/dbl-64/e_pow.c`), as its x86_64 FMA build
//! (`__ieee754_pow_fma`) computes it.
//!
//! Ported from the GNU C Library: Copyright (C) 2018-2024 Free Software Foundation, Inc. Licensed
//! under the LGPL 2.1 or later; see the licence in [`super`].

use super::exp::{SIGN_BIAS, exp_inline};
use super::pow_log_data::TAB as T;
use super::{invalid, oflow, top12, uflow};

/// `__pow_log_data.ln2hi` and `ln2lo`.
const LN2_HI: f64 = f64::from_bits(0x3fe62e42fefa3800);
const LN2_LO: f64 = f64::from_bits(0x3d2ef35793c76730);
/// `__pow_log_data.poly` (A[0] to A[6]), scaled as in `e_pow_log_data.c`.
const A: [f64; 7] = [
    f64::from_bits(0xbfe0000000000000),
    f64::from_bits(0xbfe5555555555560),
    f64::from_bits(0x3fe0000000000006),
    f64::from_bits(0x3fe999999959554e),
    f64::from_bits(0xbfe555555529a47a),
    f64::from_bits(0xbff2495b9b4845e9),
    f64::from_bits(0x3ff0002b8b263fc3),
];
/// `OFF`: z is in [OFF, 2 OFF).
const OFF: u64 = 0x3fe6955500000000;
/// 0x1p52.
const P52: f64 = f64::from_bits((52 + 1023) << 52);
/// The bits of 1.0 and of +Inf.
const ONE: u64 = 0x3ff0000000000000;
const INF: u64 = 0x7ff0000000000000;

/// `log_inline(ix, &tail)`: `(y, tail)` with y + tail = log(x), where `ix` is the bits of x,
/// normalized in the subnormal range using the sign bit for the exponent.
fn log_inline(ix: u64) -> (f64, f64) {
    // x = 2^k z; where z is in range [OFF,2*OFF) and exact.
    let tmp = ix.wrapping_sub(OFF);
    let i = ((tmp >> (52 - 7)) % 128) as usize;
    // arithmetic shift
    let k = ((tmp as i64) >> 52) as i32;
    let iz = ix.wrapping_sub(tmp & (0xfff << 52));
    let z = f64::from_bits(iz);
    let kd = f64::from(k);

    // log(x) = k*Ln2 + log(c) + log1p(z/c-1).
    let (invc, logc, logctail) = T[i];

    // __FP_FAST_FMA: r = __builtin_fma (z, invc, -1.0)
    let r = z.mul_add(invc, -1.0);

    // k*Ln2 + log(c) + r.
    let t1 = kd.mul_add(LN2_HI, logc);
    let t2 = t1 + r;
    let lo1 = kd.mul_add(LN2_LO, logctail);
    let lo2 = t1 - t2 + r;

    // Evaluation is optimized assuming superscalar pipelined execution.
    let ar = A[0] * r; // A[0] = -0.5.
    let ar2 = r * ar;
    let ar3 = r * ar2;
    // k*Ln2 + log(c) + r + A[0]*r*r; __FP_FAST_FMA: lo3 = __builtin_fma (ar, r, -ar2)
    let hi = t2 + ar2;
    let lo3 = ar.mul_add(r, -ar2);
    let lo4 = t2 - hi + ar2;

    // p = log1p(r) - r - A[0]*r*r
    //   = ar3 * (A[1] + r * A[2] + ar2 * (A[3] + r * A[4] + ar2 * (A[5] + r * A[6])))
    let q = ar2.mul_add(
        ar2.mul_add(r.mul_add(A[6], A[5]), r.mul_add(A[4], A[3])),
        r.mul_add(A[2], A[1]),
    );
    // lo = lo1 + lo2 + lo3 + lo4 + p: the product p fused into the last addition
    let lo = ar3.mul_add(q, lo1 + lo2 + lo3 + lo4);
    let y = hi + lo;
    let tail = hi - y + lo;
    (y, tail)
}

/// `checkint(iy)`: 0 if the non-zero finite double of bits `iy` is not an integer, 1 if it is
/// odd, 2 if even.
fn checkint(iy: u64) -> u32 {
    let e = (iy >> 52 & 0x7ff) as i32;
    if e < 0x3ff {
        return 0;
    }
    if e > 0x3ff + 52 {
        return 2;
    }
    let bit = 1u64 << (0x3ff + 52 - e);
    if iy & (bit - 1) != 0 {
        return 0;
    }
    if iy & bit != 0 {
        return 1;
    }
    2
}

/// `zeroinfnan(i)`: whether `i` is the bits of 0, infinity or NaN.
fn zeroinfnan(i: u64) -> bool {
    (i << 1).wrapping_sub(1) >= (INF << 1) - 1
}

/// `issignaling_inline(x)` (`math_config.h`): whether x is a signaling NaN (x86_64: the quiet
/// bit clear).
fn issignaling(x: f64) -> bool {
    let ix = x.to_bits();
    (ix ^ 0x0008000000000000) << 1 > 0x7ff8000000000000 << 1
}

/// glibc's `pow(x, y)` (`__pow` of `e_pow.c`; `__ieee754_pow_fma` on x86_64 with FMA).
pub(crate) fn pow(x: f64, y: f64) -> f64 {
    let mut sign_bias = 0;
    let mut ix = x.to_bits();
    let iy = y.to_bits();
    let mut topx = top12(x);
    let topy = top12(y);
    if topx.wrapping_sub(0x001) >= 0x7ff - 0x001
        || (topy & 0x7ff).wrapping_sub(0x3be) >= 0x43e - 0x3be
    {
        // Note: if |y| > 1075 * ln2 * 2^53 ~= 0x1.749p62 then pow(x,y) = inf/0
        // and if |y| < 2^-54 / 1075 ~= 0x1.e7b6p-65 then pow(x,y) = +-1.
        // Special cases: (x < 0x1p-126 or inf or nan) or
        // (|y| < 0x1p-65 or |y| >= 0x1p63 or nan).
        if zeroinfnan(iy) {
            if iy << 1 == 0 {
                return if issignaling(x) { x + y } else { 1.0 };
            }
            if ix == ONE {
                return if issignaling(y) { x + y } else { 1.0 };
            }
            if ix << 1 > INF << 1 || iy << 1 > INF << 1 {
                return x + y;
            }
            if ix << 1 == ONE << 1 {
                return 1.0;
            }
            if (ix << 1 < ONE << 1) == (iy >> 63 == 0) {
                return 0.0; // |x|<1 && y==inf or |x|>1 && y==-inf.
            }
            return y * y;
        }
        if zeroinfnan(ix) {
            let mut x2 = x * x;
            if ix >> 63 != 0 && checkint(iy) == 1 {
                x2 = -x2;
                sign_bias = 1;
            }
            if ix << 1 == 0 && iy >> 63 != 0 {
                // __math_divzero (sign_bias)
                return if sign_bias != 0 {
                    f64::NEG_INFINITY
                } else {
                    f64::INFINITY
                };
            }
            return if iy >> 63 != 0 { 1.0 / x2 } else { x2 };
        }
        // Here x and y are non-zero finite.
        if ix >> 63 != 0 {
            // Finite x < 0.
            let yint = checkint(iy);
            if yint == 0 {
                return invalid(x);
            }
            if yint == 1 {
                sign_bias = SIGN_BIAS;
            }
            ix &= 0x7fffffffffffffff;
            topx &= 0x7ff;
        }
        if (topy & 0x7ff).wrapping_sub(0x3be) >= 0x43e - 0x3be {
            // Note: sign_bias == 0 here because y is not odd.
            if ix == ONE {
                return 1.0;
            }
            if (topy & 0x7ff) < 0x3be {
                // |y| < 2^-65, x^y ~= 1 + y*log(x).
                return if ix > ONE { 1.0 + y } else { 1.0 - y };
            }
            return if (ix > ONE) == (topy < 0x800) {
                oflow(0)
            } else {
                uflow(0)
            };
        }
        if topx == 0 {
            // Normalize subnormal x so exponent becomes negative.
            ix = (x * P52).to_bits();
            ix &= 0x7fffffffffffffff;
            ix = ix.wrapping_sub(52 << 52);
        }
    }

    let (hi, lo) = log_inline(ix);
    // __FP_FAST_FMA: ehi = y * hi; elo = y * lo + __builtin_fma (y, hi, -ehi), the y * lo fused
    let ehi = y * hi;
    let elo = y.mul_add(lo, y.mul_add(hi, -ehi));
    exp_inline(ehi, elo, sign_bias)
}
