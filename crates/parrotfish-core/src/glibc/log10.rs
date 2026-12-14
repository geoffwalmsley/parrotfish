//! glibc 2.39's `log10` (`__ieee754_log10` of `sysdeps/ieee754/dbl-64/e_log10.c`, from fdlibm),
//! a plain SSE2 build on x86_64 (no fused operations) around the FMA build of `log`.
//!
//! Ported from the GNU C Library: Copyright (C) 1993 by Sun Microsystems, Inc., with Sun's
//! permission notice. Licensed under the LGPL 2.1 or later; see the licence in [`super`].

use super::log::log;

const TWO54: f64 = 1.80143985094819840000e+16; // 0x4350000000000000
const IVLN10: f64 = 4.34294481903251816668e-01; // 0x3FDBCB7B1526E50E
const LOG10_2HI: f64 = 3.01029995663611771306e-01; // 0x3FD34413509F6000
const LOG10_2LO: f64 = 3.69423907715893078616e-13; // 0x3D59FEF311F12B36

/// glibc's `log10(x)` (`__ieee754_log10`; glibc's wrapper `__log10` only adds `errno`).
pub(crate) fn log10(x: f64) -> f64 {
    let mut x = x;
    let mut hx = x.to_bits() as i64;
    let mut k: i32 = 0;
    if hx < 0x0010000000000000 {
        // x < 2**-1022
        if hx & 0x7fffffffffffffff == 0 {
            return -TWO54 / x.abs(); // log(+-0)=-inf
        }
        if hx < 0 {
            return (x - x) / (x - x); // log(-#) = NaN
        }
        k -= 54;
        x *= TWO54; // subnormal number, scale up x
        hx = x.to_bits() as i64;
    }
    // scale up resulted in a NaN number
    if hx as u64 >= 0x7ff0000000000000 {
        return x + x;
    }
    k += ((hx >> 52) - 1023) as i32;
    // i = ((uint64_t) k & UINT64_C(0x8000000000000000)) >> 63: 1 if k < 0
    let i = i64::from(k < 0);
    hx = (hx & 0x000fffffffffffff) | ((0x3ff - i) << 52);
    let y = (i64::from(k) + i) as f64;
    x = f64::from_bits(hx as u64);
    let z = y * LOG10_2LO + IVLN10 * log(x);
    z + y * LOG10_2HI
}
