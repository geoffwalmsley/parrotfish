//! glibc 2.39's `log1p` (`sysdeps/ieee754/dbl-64/s_log1p.c`, from fdlibm), as its x86_64 FMA
//! build (`__log1p_fma`, `sysdeps/x86_64/fpu/multiarch/s_log1p-fma.c`) computes it. glibc's
//! wrapper `log1p` (`w_log1p.c`) only adds `errno`.
//!
//! Ported from the GNU C Library: Copyright (C) 1993 by Sun Microsystems, Inc., with Sun's
//! permission notice. Licensed under the LGPL 2.1 or later; see the licence in [`super`].

const LN2_HI: f64 = 6.93147180369123816490e-01; // 3fe62e42 fee00000
const LN2_LO: f64 = 1.90821492927058770002e-10; // 3dea39ef 35793c76
const TWO54: f64 = 1.80143985094819840000e+16; // 43500000 00000000
const LP1: f64 = 6.666666666666735130e-01; // 3FE55555 55555593
const LP2: f64 = 3.999999999940941908e-01; // 3FD99999 9997FA04
const LP3: f64 = 2.857142874366239149e-01; // 3FD24924 94229359
const LP4: f64 = 2.222219843214978396e-01; // 3FCC71C5 1D8E78AF
const LP5: f64 = 1.818357216161805012e-01; // 3FC74664 96CB03DE
const LP6: f64 = 1.531383769920937332e-01; // 3FC39A09 D078C69F
const LP7: f64 = 1.479819860511658591e-01; // 3FC2F112 DF3E5244

/// `SET_HIGH_WORD(u, high)`.
#[inline]
fn with_high_word(u: f64, high: u32) -> f64 {
    f64::from_bits((u64::from(high) << 32) | (u.to_bits() & 0xffff_ffff))
}

/// glibc's `log1p(x)` (`__log1p`; `__log1p_fma` on x86_64 with FMA).
pub(crate) fn log1p(x: f64) -> f64 {
    let hx = (x.to_bits() >> 32) as i32;
    let ax = hx & 0x7fffffff;

    let mut k: i32 = 1;
    let mut f = 0.0;
    let mut hu: i32 = 0;
    let mut c = 0.0;
    if hx < 0x3FDA827A {
        // x < 0.41422
        if ax >= 0x3ff00000 {
            // x <= -1.0
            return if x == -1.0 {
                -TWO54 / 0.0 // log1p(-1)=-inf
            } else {
                (x - x) / (x - x) // log1p(x<-1)=NaN
            };
        }
        if ax < 0x3e200000 {
            // |x| < 2**-29
            if ax < 0x3c900000 {
                // |x| < 2**-54
                return x;
            }
            // x - x * x * 0.5: fused
            return (-(x * x)).mul_add(0.5, x);
        }
        if hx > 0 || hx <= 0xbfd2bec3_u32 as i32 {
            // -0.2929<x<0.41422
            k = 0;
            f = x;
            hu = 1;
        }
    } else if hx >= 0x7ff00000 {
        return x + x;
    }
    if k != 0 {
        let mut u;
        if hx < 0x43400000 {
            u = 1.0 + x;
            hu = (u.to_bits() >> 32) as i32;
            k = (hu >> 20) - 1023;
            c = if k > 0 { 1.0 - (u - x) } else { x - (u - 1.0) }; // correction term
            c /= u;
        } else {
            u = x;
            hu = (u.to_bits() >> 32) as i32;
            k = (hu >> 20) - 1023;
            c = 0.0;
        }
        hu &= 0x000fffff;
        if hu < 0x6a09e {
            u = with_high_word(u, (hu | 0x3ff00000) as u32); // normalize u
        } else {
            k += 1;
            u = with_high_word(u, (hu | 0x3fe00000) as u32); // normalize u/2
            hu = (0x00100000 - hu) >> 2;
        }
        f = u - 1.0;
    }
    let hfsq = 0.5 * f * f;
    if hu == 0 {
        // |f| < 2**-20
        let kd = f64::from(k);
        if f == 0.0 {
            if k == 0 {
                return 0.0;
            }
            // c += k * ln2_lo; return k * ln2_hi + c: both fused
            c = kd.mul_add(LN2_LO, c);
            return kd.mul_add(LN2_HI, c);
        }
        // R = hfsq * (1.0 - 0.66666666666666666 * f): fused
        let r = (-f).mul_add(0.66666666666666666, 1.0) * hfsq;
        if k == 0 {
            return f - r;
        }
        // k * ln2_hi - ((R - (k * ln2_lo + c)) - f): both products fused
        return kd.mul_add(LN2_HI, -((r - kd.mul_add(LN2_LO, c)) - f));
    }
    let s = f / (2.0 + f);
    let z = s * s;
    let z2 = z * z;
    // R2 = Lp[2] + z * Lp[3]; R3 = Lp[4] + z * Lp[5]; R4 = Lp[6] + z * Lp[7]: fused
    let r2 = z.mul_add(LP3, LP2);
    let z4 = z2 * z2;
    let r3 = z.mul_add(LP5, LP4);
    let z6 = z4 * z2;
    let r4 = z.mul_add(LP7, LP6);
    // R = R1 + z2 * R2 + z4 * R3 + z6 * R4 with R1 = z * Lp[1]: z * Lp[1] + (z2 * R2) fused, then
    // the other two products
    let r = z6.mul_add(r4, z4.mul_add(r3, z.mul_add(LP1, z2 * r2)));
    if k == 0 {
        return f - (hfsq - s * (hfsq + r));
    }
    let kd = f64::from(k);
    // k * ln2_hi - ((hfsq - (s * (hfsq + R) + (k * ln2_lo + c))) - f): both k products fused
    kd.mul_add(
        LN2_HI,
        -((hfsq - (s * (hfsq + r) + kd.mul_add(LN2_LO, c))) - f),
    )
}
