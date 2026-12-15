//! glibc 2.39's `log2` (`sysdeps/ieee754/dbl-64/e_log2.c`), as its x86_64 FMA build
//! (`__log2_fma`, `sysdeps/x86_64/fpu/multiarch/e_log2-fma.c`) computes it: with
//! `__FP_FAST_FMA`, so the source's own `__builtin_fma` paths.
//!
//! Ported from the GNU C Library: Copyright (C) 2018-2024 Free Software Foundation, Inc. Licensed
//! under the LGPL 2.1 or later; see the licence in [`super`].

use super::invalid;
use super::log2_data::TAB as T;

/// `__log2_data.invln2hi` and `invln2lo`.
const INV_LN2_HI: f64 = f64::from_bits(0x3ff7154765200000);
const INV_LN2_LO: f64 = f64::from_bits(0x3de705fc2eefa200);
/// `__log2_data.poly` (A[0] to A[5]).
const A: [f64; 6] = [
    f64::from_bits(0xbfe71547652b8339),
    f64::from_bits(0x3fdec709dc3a04be),
    f64::from_bits(0xbfd7154764702ffb),
    f64::from_bits(0x3fd2776c50034c48),
    f64::from_bits(0xbfcec7b328ea92bc),
    f64::from_bits(0x3fca6225e117f92e),
];
/// `__log2_data.poly1` (B[0] to B[9]), for x close to 1.
const B: [f64; 10] = [
    f64::from_bits(0xbfe71547652b82fe),
    f64::from_bits(0x3fdec709dc3a03f7),
    f64::from_bits(0xbfd71547652b7c3f),
    f64::from_bits(0x3fd2776c50f05be4),
    f64::from_bits(0xbfcec709dd768fe5),
    f64::from_bits(0x3fca61761ec4e736),
    f64::from_bits(0xbfc7153fbc64a79b),
    f64::from_bits(0x3fc484d154f01b4a),
    f64::from_bits(0xbfc289e4a72c383c),
    f64::from_bits(0x3fc0b32f285aee66),
];
const OFF: u64 = 0x3fe6000000000000;
/// `asuint64 (1.0 - 0x1.5b51p-5)` and `asuint64 (1.0 + 0x1.6ab2p-5)`.
const LO: u64 = 0x3fee_a4af_0000_0000;
const HI: u64 = 0x3ff0_b559_0000_0000;
/// 0x1p52.
const P52: f64 = f64::from_bits((52 + 1023) << 52);

/// glibc's `log2(x)` (`__log2` of `e_log2.c`; `__log2_fma` on x86_64 with FMA).
pub(crate) fn log2(x: f64) -> f64 {
    let mut ix = x.to_bits();
    let top = (ix >> 48) as u32;

    if ix.wrapping_sub(LO) < HI - LO {
        // Handle close to 1.0 inputs separately.
        // Fix sign of zero with downward rounding when x==1.
        if ix == 1f64.to_bits() {
            return 0.0;
        }
        let r = x - 1.0;
        // hi = r * InvLn2hi; lo = r * InvLn2lo + __builtin_fma (r, InvLn2hi, -hi): fused
        let hi = r * INV_LN2_HI;
        let lo = r.mul_add(INV_LN2_LO, r.mul_add(INV_LN2_HI, -hi));
        let r2 = r * r; // rounding error: 0x1p-62.
        let r4 = r2 * r2;
        // p = r2 * (B[0] + r * B[1]); y = hi + p; lo += hi - y + p: GCC fuses r2 * (...) into
        // both sums, and r * B[1] into its own
        let b01 = r.mul_add(B[1], B[0]);
        let y = b01.mul_add(r2, hi);
        let lo = lo + b01.mul_add(r2, hi - y);
        // lo += r4 * (B[2] + r * B[3] + r2 * (B[4] + r * B[5])
        //             + r4 * (B[6] + r * B[7] + r2 * (B[8] + r * B[9]))): every product fused
        let q1 = r.mul_add(B[5], B[4]).mul_add(r2, r.mul_add(B[3], B[2]));
        let q2 = r.mul_add(B[9], B[8]).mul_add(r2, r.mul_add(B[7], B[6]));
        let lo = q2.mul_add(r4, q1).mul_add(r4, lo);
        return y + lo;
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
    let i = ((tmp >> (52 - 6)) % 64) as usize;
    // arithmetic shift
    let k = ((tmp as i64) >> 52) as i32;
    let iz = ix.wrapping_sub(tmp & (0xfff << 52));
    let (invc, logc) = T[i];
    let z = f64::from_bits(iz);
    let kd = f64::from(k);

    // log2(x) = log2(z/c) + log2(c) + k.
    // r ~= z/c - 1, |r| < 1/(2*N); __FP_FAST_FMA: r = __builtin_fma (z, invc, -1.0)
    let r = z.mul_add(invc, -1.0);
    // t1 = r * InvLn2hi; t2 = r * InvLn2lo + __builtin_fma (r, InvLn2hi, -t1): fused
    let t1 = r * INV_LN2_HI;
    let t2 = r.mul_add(INV_LN2_LO, r.mul_add(INV_LN2_HI, -t1));

    // hi + lo = r/ln2 + log2(c) + k.
    let t3 = kd + logc;
    let hi = t3 + t1;
    let lo = t3 - hi + t1 + t2;

    // log2(r+1) = r/ln2 + r^2*poly(r).
    let r2 = r * r; // rounding error: 0x1p-54/N^2.
    let r4 = r2 * r2;
    // p = A[0] + r * A[1] + r2 * (A[2] + r * A[3]) + r4 * (A[4] + r * A[5]): every product fused
    let p = r
        .mul_add(A[5], A[4])
        .mul_add(r4, r.mul_add(A[3], A[2]).mul_add(r2, r.mul_add(A[1], A[0])));
    // y = lo + r2 * p + hi: fused
    r2.mul_add(p, lo) + hi
}
