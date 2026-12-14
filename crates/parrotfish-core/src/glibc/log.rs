//! glibc 2.39's `log` (`sysdeps/ieee754/dbl-64/e_log.c`), as its x86_64 FMA build
//! (`__ieee754_log_fma`) computes it.
//!
//! Ported from the GNU C Library: Copyright (C) 2018-2024 Free Software Foundation, Inc. Licensed
//! under the LGPL 2.1 or later; see the licence in [`super`].

use super::invalid;
use super::log_data::TAB as T;

/// `__log_data.ln2hi` and `ln2lo`.
const LN2_HI: f64 = f64::from_bits(0x3fe62e42fefa3800);
const LN2_LO: f64 = f64::from_bits(0x3d2ef35793c76730);
/// `__log_data.poly` (A[0] to A[4]).
const A: [f64; 5] = [
    f64::from_bits(0xbfe0000000000001),
    f64::from_bits(0x3fd555555551305b),
    f64::from_bits(0xbfcfffffffeb4590),
    f64::from_bits(0x3fc999b324f10111),
    f64::from_bits(0xbfc55575e506c89f),
];
/// `__log_data.poly1` (B[0] to B[10]), for x close to 1.
const B: [f64; 11] = [
    f64::from_bits(0xbfe0000000000000),
    f64::from_bits(0x3fd5555555555577),
    f64::from_bits(0xbfcffffffffffdcb),
    f64::from_bits(0x3fc999999995dd0c),
    f64::from_bits(0xbfc55555556745a7),
    f64::from_bits(0x3fc24924a344de30),
    f64::from_bits(0xbfbfffffa4423d65),
    f64::from_bits(0x3fbc7184282ad6ca),
    f64::from_bits(0xbfb999eb43b068ff),
    f64::from_bits(0x3fb78182f7afd085),
    f64::from_bits(0xbfb5521375d145cd),
];
/// `OFF`: z is in [OFF, 2 OFF).
const OFF: u64 = 0x3fe6000000000000;
/// `LO` and `HI`: the bits of 1 - 0x1p-4 and 1 + 0x1.09p-4.
const LO: u64 = 0x3fee000000000000;
const HI: u64 = 0x3ff1090000000000;
/// 0x1p27 and 0x1p52.
const P27: f64 = f64::from_bits((27 + 1023) << 52);
const P52: f64 = f64::from_bits((52 + 1023) << 52);

/// glibc's `log(x)` (`__log` of `e_log.c`; `__ieee754_log_fma` on x86_64 with FMA).
pub(crate) fn log(x: f64) -> f64 {
    let mut ix = x.to_bits();
    let top = (ix >> 48) as u32;

    if ix.wrapping_sub(LO) < HI - LO {
        // Handle close to 1.0 inputs separately.
        // Fix sign of zero with downward rounding when x==1.
        if ix == 1f64.to_bits() {
            return 0.0;
        }
        let r = x - 1.0;
        let r2 = r * r;
        let r3 = r * r2;
        // y = r3 * (B[1] + r * B[2] + r2 * B[3]
        //           + r3 * (B[4] + r * B[5] + r2 * B[6]
        //                   + r3 * (B[7] + r * B[8] + r2 * B[9] + r3 * B[10]))),
        // fused as GCC does: the r3 * (...) of each level is a fused multiply-add
        let p1 = r2.mul_add(B[3], r.mul_add(B[2], B[1]));
        let p2 = r2.mul_add(B[6], r.mul_add(B[5], B[4]));
        let p3 = r3.mul_add(B[10], r2.mul_add(B[9], r.mul_add(B[8], B[7])));
        let poly = p3.mul_add(r3, p2).mul_add(r3, p1);
        // Worst-case error is around 0.507 ULP.
        // w = r * 0x1p27; rhi = r + w - w: both fused
        let rhi = (-r).mul_add(P27, r.mul_add(P27, r));
        let rlo = r - rhi;
        // w = rhi * rhi * B[0] (B[0] == -0.5); hi = r + w; lo = r - hi + w: fused
        let rhi2 = rhi * rhi;
        let hi = rhi2.mul_add(B[0], r);
        let lo = rhi2.mul_add(B[0], r - hi);
        // lo += B[0] * rlo * (rhi + r)
        let lo = (B[0] * rlo).mul_add(r + rhi, lo);
        // y = r3 * (...); y += lo; y += hi
        let y = r3.mul_add(poly, lo);
        return hi + y;
    }
    if top.wrapping_sub(0x0010) >= 0x7ff0 - 0x0010 {
        // x < 0x1p-1022 or inf or nan.
        if ix << 1 == 0 {
            // __math_divzero (1)
            return f64::NEG_INFINITY;
        }
        if ix == f64::INFINITY.to_bits() {
            // log(inf) == inf.
            return x;
        }
        if (top & 0x8000) != 0 || (top & 0x7ff0) == 0x7ff0 {
            return invalid(x);
        }
        // x is subnormal, normalize it.
        ix = (x * P52).to_bits();
        ix = ix.wrapping_sub(52 << 52);
    }

    // x = 2^k z; where z is in range [OFF,2*OFF) and exact.
    // The range is split into N subintervals.
    // The ith subinterval contains z and c is near its center.
    let tmp = ix.wrapping_sub(OFF);
    let i = ((tmp >> (52 - 7)) % 128) as usize;
    // arithmetic shift
    let k = ((tmp as i64) >> 52) as i32;
    let iz = ix.wrapping_sub(tmp & (0xfff << 52));
    let (invc, logc) = T[i];
    let z = f64::from_bits(iz);

    // log(x) = log1p(z/c-1) + log(c) + k*Ln2.
    // r ~= z/c - 1, |r| < 1/(2*N); __FP_FAST_FMA: r = __builtin_fma (z, invc, -1.0)
    let r = z.mul_add(invc, -1.0);
    let kd = f64::from(k);

    // hi + lo = r + log(c) + k*Ln2.
    let w = kd.mul_add(LN2_HI, logc);
    let hi = w + r;
    let lo = kd.mul_add(LN2_LO, w - hi + r);

    // log(x) = lo + (log1p(r) - r) + hi.
    let r2 = r * r;
    // y = lo + r2 * A[0] + r * r2 * (A[1] + r * A[2] + r2 * (A[3] + r * A[4])) + hi
    let p = r2.mul_add(r.mul_add(A[4], A[3]), r.mul_add(A[2], A[1]));
    (r * r2).mul_add(p, r2.mul_add(A[0], lo)) + hi
}
