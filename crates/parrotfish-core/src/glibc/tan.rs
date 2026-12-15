//! glibc 2.39's `tan` (`sysdeps/ieee754/dbl-64/s_tan.c`, IBM Accurate Mathematical Library), as
//! its x86_64 FMA build (`__tan_fma`, `sysdeps/x86_64/fpu/multiarch/s_tan-fma.c`) computes it,
//! with the constants of `utan.h`, the table of `utan.tbl` and the macros of `dla.h` (`EADD`,
//! and `DIV2` with `MUL12` as `DLA_FMS`, a fused multiply-subtract).
//!
//! The source repeats the same steps for each of its three range reductions; the disassembly
//! fuses the same operations in each copy, which the port writes once (`small`, `table`, `cot`).
//!
//! Ported from the GNU C Library: Copyright (C) 2001-2024 Free Software Foundation, Inc. (IBM
//! Accurate Mathematical Library, written by International Business Machines Corp.) Licensed under
//! the LGPL 2.1 or later; see the licence in [`super`].

use super::branred::branred;
use super::utan_tbl::XFG;

// utan.h
// polynomial I
const D3: f64 = f64::from_bits(0x3fd5555555555555); // 0.333...
const D5: f64 = f64::from_bits(0x3fc11111111107c6); // 0.133...
const D7: f64 = f64::from_bits(0x3faba1ba1cdb8745);
const D9: f64 = f64::from_bits(0x3f9664ed49cfc666);
const D11: f64 = f64::from_bits(0x3f82385a3cf2e4ea);
// polynomial III
const E0: f64 = f64::from_bits(0x3fd5555555554dbd);
const E1: f64 = f64::from_bits(0x3fc11112e0a6b45f);
// constants
const MFFTNHF: f64 = f64::from_bits(0xc02f000000000000); // -15.5
const G1: f64 = f64::from_bits(0x3e4b096c00000000); // 1.259e-8
const G2: f64 = f64::from_bits(0x3faf212d00000000); // 0.0608
const G3: f64 = f64::from_bits(0x3fe92f1a00000000); // 0.787
const G4: f64 = f64::from_bits(0x4039000000000000); // 25.0
const G5: f64 = f64::from_bits(0x4197d78400000000); // 1e8
const GY2: f64 = f64::from_bits(0x3faf212d00000000); // 0.0608
const MP1: f64 = f64::from_bits(0x3ff921fb58000000);
const MP2: f64 = f64::from_bits(0xbe4dde973c000000);
const MP3: f64 = f64::from_bits(0xbc8cb3b399d747f2);
const PP3: f64 = f64::from_bits(0xbc8cb3b398000000);
const PP4: f64 = f64::from_bits(0xbacd747f23e32ed7);
const HPINV: f64 = f64::from_bits(0x3fe45f306dc9c883);
const TOINT: f64 = f64::from_bits(0x4338000000000000);

/// `EADD(x, y, z, zz)`: `z = x + y` and its rounding error `zz`.
#[inline]
fn eadd(x: f64, y: f64) -> (f64, f64) {
    let z = x + y;
    let zz = if x.abs() > y.abs() {
        (x - z) + y
    } else {
        (y - z) + x
    };
    (z, zz)
}

/// `d3 + x2 * (d5 + x2 * (d7 + x2 * (d9 + x2 * d11)))`, every product fused.
#[inline]
fn poly1(x2: f64) -> f64 {
    x2.mul_add(D11, D9)
        .mul_add(x2, D7)
        .mul_add(x2, D5)
        .mul_add(x2, D3)
}

/// `xfg[i]`: (`xi`, `Fi`, `Gi`) of the table point `i = (int) (mfftnhf + 256 * y)` (the
/// product fused).
#[inline]
fn xfg(y: f64) -> (f64, f64, f64) {
    let i = 256.0_f64.mul_add(y, MFFTNHF) as usize;
    let e = XFG[i];
    (
        f64::from_bits(e[0]),
        f64::from_bits(e[1]),
        f64::from_bits(e[2]),
    )
}

/// `pz = z + z * z2 * (e0 + z2 * e1)`: both products into z fused.
#[inline]
fn pz(z: f64) -> f64 {
    let z2 = z * z;
    (z * z2).mul_add(z2.mul_add(E1, E0), z)
}

/// Cases (VI), (VIII) and (X): `0 < |y| <= 0.0608` after the reduction to `a + da`, `n` odd for
/// `-cot`.
#[inline]
fn small(a: f64, da: f64, n: bool) -> f64 {
    let a2 = a * a;
    // t2 = da + a * a2 * t2: fused
    let t2 = (a * a2).mul_add(poly1(a2), da);
    if !n {
        // tan
        return a + t2;
    }
    // -cot: EADD (a, t2, b, db); DIV2 (1.0, 0.0, b, db, c, dc, t1, t2, t3, t4)
    let (b, db) = eadd(a, t2);
    let c = 1.0 / b;
    // MUL12 (c, b, u, uu): u = c * b; uu = DLA_FMS (c, b, u)
    let u = c * b;
    let uu = c.mul_add(b, -u);
    // cc = ((((1.0 - u) - uu) + 0.0) - c * db) / b: c * db fused
    let cc = (-db).mul_add(c, ((1.0 - u) - uu) + 0.0) / b;
    let z = c + cc;
    let zz = (c - z) + cc;
    // y = c + dc; retval = -y
    -(z + zz)
}

/// Cases (VII), (IX) and (XI): `0.0608 < |y| <= 0.787` after the reduction to `ya + yya` (|a +
/// da|), with `sy` the sign of a.
#[inline]
fn table(ya: f64, yya: f64, sy: f64, n: bool) -> f64 {
    let (xi, fi, gi) = xfg(ya);
    let z0 = ya - xi;
    let z = z0 + yya;
    let pz = pz(z);
    if n {
        // -cot
        let t2 = pz * (fi + gi) / (fi + pz);
        let y = gi - t2;
        -sy * y
    } else {
        // tan
        let t2 = pz * (gi + fi) / (gi - pz);
        let y = fi + t2;
        sy * y
    }
}

/// The cases after a range reduction to `a + da` with `n` the parity of the quadrant.
#[inline]
fn reduced(a: f64, da: f64, n: bool) -> f64 {
    let (ya, yya, sy) = if a < 0.0 {
        (-a, -da, -1.0)
    } else {
        (a, da, 1.0)
    };
    if ya <= GY2 {
        small(a, da, n)
    } else {
        table(ya, yya, sy, n)
    }
}

/// glibc's `tan(x)` (`__tan` of `s_tan.c`; `__tan_fma` on x86_64 with FMA).
pub(crate) fn tan(x: f64) -> f64 {
    let ux = (x.to_bits() >> 32) as u32;
    // x=+-INF, x=NaN
    if (ux & 0x7ff00000) == 0x7ff00000 {
        return x - x;
    }

    let w = if x < 0.0 { -x } else { x };

    // (I) The case abs(x) <= 1.259e-8
    if w <= G1 {
        return x;
    }

    // (II) The case 1.259e-8 < abs(x) <= 0.0608
    if w <= G2 {
        let x2 = x * x;
        // t2 *= x * x2; y = x + t2: fused
        return (x * x2).mul_add(poly1(x2), x);
    }

    // (III) The case 0.0608 < abs(x) <= 0.787
    if w <= G3 {
        let (xi, fi, gi) = xfg(w);
        let z = w - xi;
        let s = if x < 0.0 { -1.0 } else { 1.0 };
        let pz = pz(z);
        let t2 = pz * (gi + fi) / (gi - pz);
        let y = fi + t2;
        return s * y;
    }

    // (---) The case 0.787 < abs(x) <= 25
    if w <= G4 {
        // Range reduction by algorithm i
        let t = x.mul_add(HPINV, TOINT);
        let xn = t - TOINT;
        // t1 = (x - xn * mp1) - xn * mp2: fused
        let t1 = (-xn).mul_add(MP2, (-xn).mul_add(MP1, x));
        let n = (t.to_bits() as u32) & 1 != 0;
        // da = xn * mp3; a = t1 - da; da = (t1 - a) - da: the product fused into both
        let a = (-xn).mul_add(MP3, t1);
        let da = (-xn).mul_add(MP3, t1 - a);
        return reduced(a, da, n);
    }

    // (---) The case 25 < abs(x) <= 1e8
    if w <= G5 {
        // Range reduction by algorithm ii
        let t = x.mul_add(HPINV, TOINT);
        let xn = t - TOINT;
        let t1 = (-xn).mul_add(MP2, (-xn).mul_add(MP1, x));
        let n = (t.to_bits() as u32) & 1 != 0;
        // da = xn * pp3; t = t1 - da; da = (t1 - t) - da: the product fused into both
        let t = (-xn).mul_add(PP3, t1);
        let da = (-xn).mul_add(PP3, t1 - t);
        // t1 = xn * pp4; a = t - t1; da = ((t - a) - t1) + da: likewise
        let a = (-xn).mul_add(PP4, t);
        let da = (-xn).mul_add(PP4, t - a) + da;
        let (a, da) = eadd(a, da);
        return reduced(a, da, n);
    }

    // (---) The case 1e8 < abs(x) < 2**1024
    // Range reduction by algorithm iii
    let (n, a, da) = branred(x);
    let (a, da) = eadd(a, da);
    reduced(a, da, n & 1 != 0)
}
