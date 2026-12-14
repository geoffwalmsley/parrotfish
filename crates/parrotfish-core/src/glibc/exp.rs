//! glibc 2.39's `exp` (`sysdeps/ieee754/dbl-64/e_exp.c`), as its x86_64 FMA build
//! (`__ieee754_exp_fma`) computes it; and the `exp_inline` of `e_pow.c`, which `pow` ends with.
//!
//! Ported from the GNU C Library: Copyright (C) 2018-2024 Free Software Foundation, Inc. Licensed
//! under the LGPL 2.1 or later; see the licence in [`super`].

use super::exp_data::TAB as T;
use super::{oflow, top12, uflow};

/// `EXP_TABLE_BITS`: the table has N = 2^7 entries.
const TABLE_BITS: u32 = 7;
/// `N`.
const N: u64 = 1 << TABLE_BITS;
/// `__exp_data.invln2N`: N / ln 2.
const INV_LN2_N: f64 = f64::from_bits(0x40671547652b82fe);
/// `__exp_data.negln2hiN` and `negln2loN`: -ln 2 / N, in two parts.
const NEG_LN2_HI_N: f64 = f64::from_bits(0xbf762e42fefa0000);
const NEG_LN2_LO_N: f64 = f64::from_bits(0xbd0cf79abc9e3b3a);
/// `__exp_data.shift`: 0x1.8p52, for rounding to an integer.
const SHIFT: f64 = f64::from_bits(0x4338000000000000);
/// `__exp_data.poly`: C2 to C5.
const C2: f64 = f64::from_bits(0x3fdffffffffffdbd);
const C3: f64 = f64::from_bits(0x3fc555555555543c);
const C4: f64 = f64::from_bits(0x3fa55555cf172b91);
const C5: f64 = f64::from_bits(0x3f81111167a4d017);

/// 0x1p1009 and 0x1p-1022.
const P1009: f64 = f64::from_bits((1009 + 1023) << 52);
const PM1022: f64 = f64::from_bits(1 << 52);

/// `top12(0x1p-54)`, `top12(512.0)` and `top12(1024.0)`.
const TOP_TINY: u32 = 0x3c9;
const TOP_512: u32 = 0x408;
const TOP_1024: u32 = 0x409;

/// `specialcase(tmp, sbits, ki)` of `e_exp.c` (`signed_scale = false`) and of `e_pow.c`
/// (`true`, where the scale may be negative): `scale * (1 + tmp)` without intermediate
/// rounding, where it may overflow or underflow.
fn specialcase(tmp: f64, sbits: u64, ki: u64, signed_scale: bool) -> f64 {
    if ki & 0x8000_0000 == 0 {
        // k > 0, the exponent of scale might have overflowed by <= 460.
        let scale = f64::from_bits(sbits.wrapping_sub(1009 << 52));
        // y = 0x1p1009 * (scale + scale * tmp): one fused multiply-add
        return scale.mul_add(tmp, scale) * P1009;
    }
    // k < 0, need special care in the subnormal range.
    let sbits = sbits.wrapping_add(1022 << 52);
    let scale = f64::from_bits(sbits);
    // scale * tmp has two uses here, so it is rounded on its own
    let scale_tmp = scale * tmp;
    let mut y = scale + scale_tmp;
    if (if signed_scale { y.abs() } else { y }) < 1.0 {
        // Round y to the right precision before scaling it into the subnormal range.
        let one = if signed_scale && y < 0.0 { -1.0 } else { 1.0 };
        let lo = scale - y + scale_tmp;
        let hi = one + y;
        let lo = one - hi + y + lo;
        y = (hi + lo) - one;
        if y == 0.0 {
            // e_exp.c: avoid -0.0 with downward rounding; e_pow.c: fix the sign of 0
            y = if signed_scale {
                f64::from_bits(sbits & 0x8000_0000_0000_0000)
            } else {
                0.0
            };
        }
    }
    y * PM1022
}

/// glibc's `exp(x)` (`__exp` of `e_exp.c`; `__ieee754_exp_fma` on x86_64 with FMA).
pub(crate) fn exp(x: f64) -> f64 {
    let mut abstop = top12(x) & 0x7ff;
    if abstop.wrapping_sub(TOP_TINY) >= TOP_512 - TOP_TINY {
        if abstop.wrapping_sub(TOP_TINY) >= 0x8000_0000 {
            // Avoid spurious underflow for tiny x. Note: 0 is common input.
            return 1.0 + x;
        }
        if abstop >= TOP_1024 {
            if x.to_bits() == f64::NEG_INFINITY.to_bits() {
                return 0.0;
            }
            if abstop >= 0x7ff {
                return 1.0 + x;
            }
            return if x.to_bits() >> 63 != 0 {
                uflow(0)
            } else {
                oflow(0)
            };
        }
        // Large x is special cased below.
        abstop = 0;
    }
    let (tmp, sbits, ki) = exp_core(x, None, 0);
    if abstop == 0 {
        return specialcase(tmp, sbits, ki, false);
    }
    let scale = f64::from_bits(sbits);
    // scale + scale * tmp
    scale.mul_add(tmp, scale)
}

/// The arithmetic `exp` and `exp_inline` share: `(tmp, sbits, ki)`, where exp(x + xtail) ~=
/// scale (1 + tmp), `sbits` the bits of the scale (with `sign_bias` added to its exponent's
/// top) and `ki` the k of the reduction.
#[inline]
fn exp_core(x: f64, xtail: Option<f64>, sign_bias: u64) -> (f64, u64, u64) {
    // exp(x) = 2^(k/N) * exp(r), with exp(r) in [2^(-1/2N),2^(1/2N)].
    // x = ln2/N*k + r, with int k and r in [-ln2/2N, ln2/2N].
    // z = InvLn2N * x; kd = z + Shift: fused
    let kd = x.mul_add(INV_LN2_N, SHIFT);
    let ki = kd.to_bits();
    let kd = kd - SHIFT;
    // r = x + kd * NegLn2hiN + kd * NegLn2loN: two fused multiply-adds
    let r = kd.mul_add(NEG_LN2_LO_N, kd.mul_add(NEG_LN2_HI_N, x));
    // r += xtail (pow only)
    let r = xtail.map_or(r, |xtail| xtail + r);
    // 2^(k/N) ~= scale * (1 + tail).
    let idx = 2 * (ki % N) as usize;
    let top = ki.wrapping_add(sign_bias) << (52 - TABLE_BITS);
    let tail = f64::from_bits(T[idx]);
    // This is only a valid scale when -1023*N < k < 1024*N.
    let sbits = T[idx + 1].wrapping_add(top);
    // exp(x) = 2^(k/N) * exp(r) ~= scale + scale * (tail + exp(r) - 1).
    let r2 = r * r;
    // tmp = tail + r + r2 * (C2 + r * C3) + r2 * r2 * (C4 + r * C5)
    let tmp = (r2 * r2).mul_add(r.mul_add(C5, C4), r2.mul_add(r.mul_add(C3, C2), r + tail));
    (tmp, sbits, ki)
}

/// `SIGN_BIAS` of `e_pow.c`: `0x800 << EXP_TABLE_BITS`, added to `ki` to set the sign bit of
/// the scale.
pub(super) const SIGN_BIAS: u32 = 0x800 << TABLE_BITS;

/// `exp_inline(x, xtail, sign_bias)` of `e_pow.c`: `sign * exp(x + xtail)`, where `|xtail| <
/// 2^-8/N` and `|xtail| <= |x|`; `sign_bias` is [`SIGN_BIAS`] (negative) or 0.
pub(super) fn exp_inline(x: f64, xtail: f64, sign_bias: u32) -> f64 {
    let mut abstop = top12(x) & 0x7ff;
    if abstop.wrapping_sub(TOP_TINY) >= TOP_512 - TOP_TINY {
        if abstop.wrapping_sub(TOP_TINY) >= 0x8000_0000 {
            // Avoid spurious underflow for tiny x. Note: 0 is common input.
            let one = 1.0 + x;
            return if sign_bias != 0 { -one } else { one };
        }
        if abstop >= TOP_1024 {
            // Note: inf and nan are already handled.
            return if x.to_bits() >> 63 != 0 {
                uflow(sign_bias)
            } else {
                oflow(sign_bias)
            };
        }
        // Large x is special cased below.
        abstop = 0;
    }
    let (tmp, sbits, ki) = exp_core(x, Some(xtail), u64::from(sign_bias));
    if abstop == 0 {
        return specialcase(tmp, sbits, ki, true);
    }
    let scale = f64::from_bits(sbits);
    scale.mul_add(tmp, scale)
}
