//! glibc 2.39's `sin` and `cos` (`sysdeps/ieee754/dbl-64/s_sin.c`, IBM Accurate Mathematical
//! Library), as their x86_64 FMA builds (`__sin_fma`, `__cos_fma`) compute them, with the
//! constants of `usncs.h`.
//!
//! Ported from the GNU C Library: Copyright (C) 2001-2024 Free Software Foundation, Inc. (IBM
//! Accurate Mathematical Library, written by International Business Machines Corp.) Licensed under
//! the LGPL 2.1 or later; see the licence in [`super`].

use super::branred::branred;
use super::sincostab::SINCOSTAB;

// usncs.h
const S1: f64 = f64::from_bits(0xbfc5555555555555); // -0x1.5555555555555p-3
const S2: f64 = f64::from_bits(0x3f81111111110ece); // 0x1.1111111110ECEp-7
const S3: f64 = f64::from_bits(0xbf2a01a019db08b8); // -0x1.A01A019DB08B8p-13
const S4: f64 = f64::from_bits(0x3ec71de27b9a7ed9); // 0x1.71DE27B9A7ED9p-19
const S5: f64 = f64::from_bits(0xbe5addffc2fcdf59); // -0x1.ADDFFC2FCDF59p-26
const BIG: f64 = f64::from_bits(0x42c8000000000000); // 0x1.8p45
const HP0: f64 = f64::from_bits(0x3ff921fb54442d18); // 0x1.921FB54442D18p0
const HP1: f64 = f64::from_bits(0x3c91a62633145c07); // 0x1.1A62633145C07p-54
const MP1: f64 = f64::from_bits(0x3ff921fb58000000); // 0x1.921FB58000000p0
const MP2: f64 = f64::from_bits(0xbe4dde973c000000); // -0x1.DDE973C000000p-27
const PP3: f64 = f64::from_bits(0xbc8cb3b398000000); // -0x1.CB3B398000000p-55
const PP4: f64 = f64::from_bits(0xbacd747f23e32ed7); // -0x1.d747f23e32ed7p-83
const HPINV: f64 = f64::from_bits(0x3fe45f306dc9c883); // 0x1.45F306DC9C883p-1
const TOINT: f64 = f64::from_bits(0x4338000000000000); // 0x1.8p52

// s_sin.c
const SN3: f64 = -1.66666666666664880952546298448555E-01;
const SN5: f64 = 8.33333214285722277379541354343671E-03;
const CS2: f64 = 4.99999999999999999999950396842453E-01;
const CS4: f64 = -4.16666666666664434524222570944589E-02;
const CS6: f64 = 1.38888874007937613028114285595617E-03;

/// `TAYLOR_SIN(xx, x, dx)`: x - x^3/3! + x^5/5! - x^7/7! + x^9/9! - dx*x^2/2 + dx, as `t =
/// ((POLYNOMIAL (xx) * x - 0.5 * dx) * xx + dx); res = x + t`, every product fused.
#[inline]
fn taylor_sin(xx: f64, x: f64, dx: f64) -> f64 {
    // POLYNOMIAL(xx) = ((((s5 * xx + s4) * xx + s3) * xx + s2) * xx) + s1
    let poly = S5
        .mul_add(xx, S4)
        .mul_add(xx, S3)
        .mul_add(xx, S2)
        .mul_add(xx, S1);
    let t = xx.mul_add(poly.mul_add(x, -(0.5 * dx)), dx);
    x + t
}

/// `SINCOS_TABLE_LOOKUP(u, sn, ssn, cs, ccs)`: the table entry `k = u.i[LOW_HALF] << 2`.
#[inline]
fn table(u: f64) -> (f64, f64, f64, f64) {
    // the low word of u = big + |x| (|x| < 0.855469) is at most 109
    let k = ((u.to_bits() as u32) << 2) as usize;
    (
        f64::from_bits(SINCOSTAB[k]),
        f64::from_bits(SINCOSTAB[k + 1]),
        f64::from_bits(SINCOSTAB[k + 2]),
        f64::from_bits(SINCOSTAB[k + 3]),
    )
}

/// `do_cos(x, dx)`: cos(x + dx) from the sine and cosine of the nearest table point.
#[inline]
fn do_cos(x: f64, dx: f64) -> f64 {
    let dx = if x < 0.0 { -dx } else { dx };
    let u = BIG + x.abs();
    let x = x.abs() - (u - BIG) + dx;
    let xx = x * x;
    // s = x + x * xx * (sn3 + xx * sn5)
    let s = (x * xx).mul_add(xx.mul_add(SN5, SN3), x);
    // c = xx * (cs2 + xx * (cs4 + xx * cs6))
    let c = xx * xx.mul_add(xx.mul_add(CS6, CS4), CS2);
    let (sn, ssn, cs, ccs) = table(u);
    // cor = (ccs - s * ssn - cs * c) - sn * s
    let cor = (-s).mul_add(sn, (-c).mul_add(cs, (-s).mul_add(ssn, ccs)));
    cs + cor
}

/// `do_sin(x, dx)`: sin(x + dx), by the Taylor series where |x| < 0.126 and from the sine and
/// cosine of the nearest table point elsewhere.
#[inline]
fn do_sin(x: f64, dx: f64) -> f64 {
    let xold = x;
    // Max ULP is 0.501 if |x| < 0.126, otherwise ULP is 0.518.
    if x.abs() < 0.126 {
        return taylor_sin(x * x, x, dx);
    }
    let dx = if x <= 0.0 { -dx } else { dx };
    let u = BIG + x.abs();
    let x = x.abs() - (u - BIG);
    let xx = x * x;
    // s = x + (dx + x * xx * (sn3 + xx * sn5))
    let s = x + (x * xx).mul_add(xx.mul_add(SN5, SN3), dx);
    // c = x * dx + xx * (cs2 + xx * (cs4 + xx * cs6))
    let c = x.mul_add(dx, xx * xx.mul_add(xx.mul_add(CS6, CS4), CS2));
    let (sn, ssn, cs, ccs) = table(u);
    // cor = (ssn + s * ccs - sn * c) + cs * s
    let cor = s.mul_add(cs, (-c).mul_add(sn, s.mul_add(ccs, ssn)));
    (sn + cor).copysign(xold)
}

/// `reduce_sincos(x, &a, &da)`: `(n, a, da)` with x = n pi/2 + (a + da), for |x| < 105414350.
#[inline]
fn reduce_sincos(x: f64) -> (u32, f64, f64) {
    // t = (x * hpinv + toint): fused
    let t = x.mul_add(HPINV, TOINT);
    let xn = t - TOINT;
    // y = (x - xn * mp1) - xn * mp2: fused
    let y = (-xn).mul_add(MP2, (-xn).mul_add(MP1, x));
    let n = (t.to_bits() as u32) & 3;
    // t1 = xn * pp3; t2 = y - t1; db = (y - t2) - t1: the product fused into both
    let t2 = (-xn).mul_add(PP3, y);
    let db = (-PP3).mul_add(xn, y - t2);
    // t1 = xn * pp4; b = t2 - t1; db += (t2 - b) - t1: likewise
    let b = (-xn).mul_add(PP4, t2);
    let db = db + (-xn).mul_add(PP4, t2 - b);
    (n, b, db)
}

/// `do_sincos(a, da, n)`: sin or cos of (a + da) for the quadrant n.
#[inline]
fn do_sincos(a: f64, da: f64, n: u32) -> f64 {
    let retval = if n & 1 != 0 {
        do_cos(a, da)
    } else {
        do_sin(a, da)
    };
    if n & 2 != 0 { -retval } else { retval }
}

/// glibc's `sin(x)` (`__sin` of `s_sin.c`; `__sin_fma` on x86_64 with FMA).
pub(crate) fn sin(x: f64) -> f64 {
    // the high word of x, without its sign
    let k = ((x.to_bits() >> 32) as u32) & 0x7fffffff;
    if k < 0x3e500000 {
        // if x->0 =>sin(x)=x
        x
    } else if k < 0x3feb6000 {
        // 2^-26 < |x| < 0.855469
        do_sin(x, 0.0)
    } else if k < 0x400368fd {
        // 0.855469 < |x| < 2.426265
        let t = HP0 - x.abs();
        do_cos(t, HP1).copysign(x)
    } else if k < 0x419921fb {
        // 2.426265 < |x| < 105414350
        let (n, a, da) = reduce_sincos(x);
        do_sincos(a, da, n)
    } else if k < 0x7ff00000 {
        // 105414350 < |x| < 2^1024
        let (n, a, da) = branred(x);
        do_sincos(a, da, n)
    } else {
        // |x| > 2^1024: NaN
        x / x
    }
}

/// glibc's `cos(x)` (`__cos` of `s_sin.c`; `__cos_fma` on x86_64 with FMA). Its disassembly fuses
/// the same operations of `do_sin`, `do_cos` and `reduce_sincos` as `__sin_fma`'s.
pub(crate) fn cos(x: f64) -> f64 {
    // the high word of x, without its sign
    let k = ((x.to_bits() >> 32) as u32) & 0x7fffffff;
    if k < 0x3e400000 {
        // |x|<2^-27 => cos(x)=1
        1.0
    } else if k < 0x3feb6000 {
        // 2^-27 < |x| < 0.855469
        do_cos(x, 0.0)
    } else if k < 0x400368fd {
        // 0.855469  <|x|<2.426265
        let y = HP0 - x.abs();
        let a = y + HP1;
        let da = (y - a) + HP1;
        do_sin(a, da)
    } else if k < 0x419921fb {
        // 2.426265<|x|< 105414350
        let (n, a, da) = reduce_sincos(x);
        do_sincos(a, da, n + 1)
    } else if k < 0x7ff00000 {
        // 105414350 <|x| <2^1024
        let (n, a, da) = branred(x);
        do_sincos(a, da, n + 1)
    } else {
        // |x| > 2^1024: NaN
        x / x
    }
}
