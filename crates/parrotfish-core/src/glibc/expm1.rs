//! glibc 2.39's `expm1` (`sysdeps/ieee754/dbl-64/s_expm1.c`, from fdlibm), as its x86_64 FMA
//! build (`__expm1_fma`, `sysdeps/x86_64/fpu/multiarch/s_expm1-fma.c`) computes it.
//!
//! Ported from the GNU C Library: Copyright (C) 1993 by Sun Microsystems, Inc., with Sun's
//! permission notice. Licensed under the LGPL 2.1 or later; see the licence in [`super`].

const HUGE: f64 = 1.0e+300;
const TINY: f64 = 1.0e-300;
const O_THRESHOLD: f64 = 7.09782712893383973096e+02; // 0x40862E42, 0xFEFA39EF
const LN2_HI: f64 = 6.93147180369123816490e-01; // 0x3fe62e42, 0xfee00000
const LN2_LO: f64 = 1.90821492927058770002e-10; // 0x3dea39ef, 0x35793c76
const INVLN2: f64 = 1.44269504088896338700e+00; // 0x3ff71547, 0x652b82fe
// scaled coefficients related to expm1 (Q[0] is one)
const Q1: f64 = -3.33333333333331316428e-02; // BFA11111 111110F4
const Q2: f64 = 1.58730158725481460165e-03; // 3F5A01A0 19FE5585
const Q3: f64 = -7.93650757867487942473e-05; // BF14CE19 9EAADBB7
const Q4: f64 = 4.00821782732936239552e-06; // 3ED0CFCA 86E65239
const Q5: f64 = -2.01099218183624371326e-07; // BE8AFDB7 6E09C32D

/// `SET_HIGH_WORD(y, GET_HIGH_WORD(y) + (k << 20))`: k added to y's exponent.
#[inline]
fn add_to_exponent(y: f64, k: i32) -> f64 {
    let high = ((y.to_bits() >> 32) as u32).wrapping_add((k << 20) as u32);
    f64::from_bits((u64::from(high) << 32) | (y.to_bits() & 0xffff_ffff))
}

/// glibc's `expm1(x)` (`__expm1`; `__expm1_fma` on x86_64 with FMA).
pub(crate) fn expm1(x: f64) -> f64 {
    let mut x = x;
    let mut hx = (x.to_bits() >> 32) as u32;
    let xsb = hx & 0x80000000; // sign bit of x
    hx &= 0x7fffffff; // high word of |x|

    // filter out huge and non-finite argument
    if hx >= 0x4043687A {
        // if |x|>=56*ln2
        if hx >= 0x40862E42 {
            // if |x|>=709.78...
            if hx >= 0x7ff00000 {
                let low = x.to_bits() as u32;
                return if ((hx & 0xfffff) | low) != 0 {
                    x + x // NaN
                } else if xsb == 0 {
                    x // exp(+-inf)={inf,-1}
                } else {
                    -1.0
                };
            }
            if x > O_THRESHOLD {
                return HUGE * HUGE; // overflow
            }
        }
        if xsb != 0 {
            // x < -56*ln2, return -1.0 with inexact
            return TINY - 1.0;
        }
    }

    // argument reduction
    let k: i32;
    let mut c = 0.0;
    if hx > 0x3fd62e42 {
        // if  |x| > 0.5 ln2
        let (hi, lo);
        if hx < 0x3FF0A2B2 {
            // and |x| < 1.5 ln2
            if xsb == 0 {
                hi = x - LN2_HI;
                lo = LN2_LO;
                k = 1;
            } else {
                hi = x + LN2_HI;
                lo = -LN2_LO;
                k = -1;
            }
        } else {
            // k = invln2 * x + ((xsb == 0) ? 0.5 : -0.5): not fused
            k = (INVLN2 * x + if xsb == 0 { 0.5 } else { -0.5 }) as i32;
            let t = f64::from(k);
            hi = (-t).mul_add(LN2_HI, x); // t*ln2_hi is exact here: fused
            lo = t * LN2_LO;
        }
        x = hi - lo;
        c = (hi - x) - lo;
    } else if hx < 0x3c900000 {
        // when |x|<2**-54, return x: x - (t - (huge + x)), t - (huge + x) is +0
        return x;
    } else {
        k = 0;
    }

    // x is now in primary range
    let hfx = 0.5 * x;
    let hxs = x * hfx;
    // R1 = one + hxs * Q[1]; R2 = Q[2] + hxs * Q[3]; R3 = Q[4] + hxs * Q[5]: fused
    let r1_ = hxs.mul_add(Q1, 1.0);
    let h2 = hxs * hxs;
    let r2_ = hxs.mul_add(Q3, Q2);
    let h4 = h2 * h2;
    let r3_ = hxs.mul_add(Q5, Q4);
    // r1 = R1 + h2 * R2 + h4 * R3: both products fused
    let r1 = h4.mul_add(r3_, h2.mul_add(r2_, r1_));
    // t = 3.0 - r1 * hfx: fused
    let t = (-r1).mul_add(hfx, 3.0);
    // e = hxs * ((r1 - t) / (6.0 - x * t)): x * t fused
    let e = (r1 - t) / (-x).mul_add(t, 6.0) * hxs;
    if k == 0 {
        // x - (x * e - hxs): fused
        return x - x.mul_add(e, -hxs); // c is 0
    }
    // e = (x * (e - c) - c): fused
    let e = x.mul_add(e - c, -c);
    let e = e - hxs;
    if k == -1 {
        // 0.5 * (x - e) - 0.5: fused
        return 0.5_f64.mul_add(x - e, -0.5);
    }
    if k == 1 {
        return if x < -0.25 {
            -2.0 * (e - (x + 0.5))
        } else {
            // one + 2.0 * (x - e): fused
            (x - e).mul_add(2.0, 1.0)
        };
    }
    if k <= -2 || k > 56 {
        // suffice to return exp(x)-1
        let y = 1.0 - (e - x);
        return add_to_exponent(y, k) - 1.0;
    }
    if k < 20 {
        let t = f64::from_bits(u64::from((0x3ff00000 - (0x200000 >> k)) as u32) << 32); // t=1-2^-k
        let y = t - (e - x);
        add_to_exponent(y, k)
    } else {
        let t = f64::from_bits(u64::from(((0x3ff - k) << 20) as u32) << 32); // 2^-k
        let y = x - (e + t);
        let y = y + 1.0;
        add_to_exponent(y, k)
    }
}
