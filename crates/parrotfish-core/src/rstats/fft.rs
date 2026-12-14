//! R's `fft(z, inverse)` for a complex vector whose length is a power of two (R 4.6.1,
//! `src/library/stats/src/fourier.c`, `fft`, and `fft.c`, `fft_factor` and `fft_work`:
//! Singleton's mixed-radix transform as Ross Ihaka translated it to C).
//!
//! KernSmooth's `bkfe` and ks's `symconv.1d` convolve with `fft()` on vectors padded to a
//! power of two, which `fft_factor` splits into factors of 4 and 2 only. This module ports the
//! code those reach, statement for statement: the factorisation, the transforms for factors 2
//! and 4 (with their rotation factors, the sines and cosines updated by Singleton's
//! recurrence and recomputed every 32 steps), and the permutation for square factors of a
//! single series. The transforms for factors 3, 5 and other odd factors, the rotation of odd
//! factors and the permutation for square-free factors are never reached with a power of two
//! and are not ported.
//!
//! R calls `fft_work(&z[0].r, &z[0].i, 1, n, 1, isn, ...)` on the interleaved complex vector
//! with `isn = -2` (forward) or `2` (inverse), so the real and imaginary parts are a stride of
//! 2 apart and every index moves in steps of `inc = 2`; [`fft_pow2`] keeps that layout and
//! indexing, 1-based as Singleton's Fortran, so the arithmetic and its order are R's. The
//! inverse is not scaled by `1/n`, as R's.

#![allow(
    clippy::many_single_char_names, // Singleton's names
    clippy::similar_names,
    clippy::too_many_lines,
    clippy::cast_possible_truncation,
    clippy::cast_possible_wrap,
    clippy::cast_sign_loss
)]

use std::f64::consts::FRAC_PI_4;

/// `fft_factor(n, ...)`'s factors `nfac[0..m_fac]` and the number of square factors `kt`, for
/// `n >= 2` (`fft.c`, lines 680-768).
fn fft_factor(n: i32) -> (Vec<i32>, usize) {
    let mut nfac: Vec<i32> = Vec::with_capacity(20);
    let mut k = n; // k := remaining unfactored factor of n
    // extract 4^2 = 16 separately ==> at most one remaining factor 2^2 = 4, done below
    while k % 16 == 0 {
        nfac.push(4);
        k /= 16;
    }
    // extract 3^2, 5^2, ...
    let mut kchanged = false;
    let mut sqrtk = f64::from(k).sqrt() as i32;
    let mut j = 3;
    while j <= sqrtk {
        let jj = j * j;
        while k % jj == 0 {
            nfac.push(j);
            k /= jj;
            kchanged = true;
        }
        if kchanged {
            kchanged = false;
            sqrtk = f64::from(k).sqrt() as i32;
        }
        j += 2;
    }
    let kt;
    if k <= 4 {
        kt = nfac.len();
        if k != 1 {
            nfac.push(k);
        }
    } else {
        if k % 4 == 0 {
            nfac.push(2);
            k /= 4;
        }
        // all square factors out now, but k >= 5 still
        kt = nfac.len();
        let mut j = 2;
        loop {
            if k % j == 0 {
                nfac.push(j);
                k /= j;
            }
            j = ((j + 1) / 2) * 2 + 1;
            if j > k {
                break;
            }
        }
    }
    // the square factors again, in reverse order
    for j in (0..kt).rev() {
        nfac.push(nfac[j]);
    }
    (nfac, kt)
}

/// The labels of `fftmx`'s `goto`s on the path of factors 2 and 4.
#[derive(Clone, Copy)]
enum Label {
    Start,
    L60,
    L70,
    L80,
    L120,
    L130,
    L140,
    L150,
    L160,
    L170,
    L180,
    L190,
    L200,
    Fin,
}

/// R's `fft(z, inverse)` in place, for `z` the interleaved real and imaginary parts of `n`
/// complex values (`z[2 k]`, `z[2 k + 1]`), `n` a power of two: `fftmx(a, b, n, n, n, isn,
/// m, kt, ...)` with `isn = -2` forward and `2` inverse (`fft.c`, lines 121-660).
///
/// # Panics
/// If `n` is not a power of two: the other factors are not ported.
pub(crate) fn fft_pow2(z: &mut [f64], inverse: bool) {
    let n = z.len() / 2;
    assert!(
        z.len().is_multiple_of(2) && n.is_power_of_two(),
        "fft_pow2: the length must be a power of two"
    );
    // fourier.c: if (LENGTH(z) > 1) { ... }
    if n <= 1 {
        return;
    }
    let n = i32::try_from(n).expect("fft_pow2: n fits an int, as in R");
    let isn: i32 = if inverse { 2 } else { -2 };
    let (nfac, kt) = fft_factor(n);
    let m = nfac.len();

    // a[k] and b[k], 1-based: a = &z[0].r and b = &z[0].i, each decremented
    let ia = |k: i32| (k - 1) as usize;
    let ib = |k: i32| k as usize;

    let ntot = n;
    let nspan = n;
    let inc = isn.abs();
    let nt = inc * ntot;
    let ks = inc * nspan;
    let mut rad = FRAC_PI_4; // = pi/4 =^= 45 degrees
    if isn <= 0 {
        // s72 and s120 (factors 5 and 3) are not needed
        rad = -rad;
    }
    // (no scaling by 1/n: SCALING is not defined)
    let mut kspan = ks;
    let nn = nt - inc;
    let jc = ks / n;
    // sin, cos values are re-initialized each lim steps
    let lim = 32;
    let klim = lim * jc;
    let mut i: usize = 0;

    let (mut dr, mut cd, mut sd) = (0.0_f64, 0.0_f64, 0.0_f64);
    let (mut c1, mut c2, mut c3) = (0.0_f64, 0.0_f64, 0.0_f64);
    let (mut s1, mut s2, mut s3) = (0.0_f64, 0.0_f64, 0.0_f64);
    let (mut ak, mut bk);
    let (mut akp, mut akm, mut ajp, mut ajm) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let (mut bkp, mut bkm, mut bjp, mut bjm) = (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let (mut k1, mut k2, mut k3) = (0_i32, 0_i32, 0_i32);
    let mut kk = 0_i32;
    let mut mm = 0_i32;

    // compute fourier transform
    let mut label = Label::Start;
    loop {
        match label {
            Label::Start => {
                dr = (8.0 * f64::from(jc)) / f64::from(kspan);
                cd = (0.5 * dr * rad).sin();
                cd = 2.0 * cd * cd;
                sd = (dr * rad).sin();
                kk = 1;
                i += 1;
                if nfac[i - 1] == 2 {
                    // transform for factor of 2 (including rotation factor)
                    kspan /= 2;
                    k1 = kspan + 2;
                    loop {
                        loop {
                            k2 = kk + kspan;
                            ak = z[ia(k2)];
                            bk = z[ib(k2)];
                            z[ia(k2)] = z[ia(kk)] - ak;
                            z[ib(k2)] = z[ib(kk)] - bk;
                            z[ia(kk)] += ak;
                            z[ib(kk)] += bk;
                            kk = k2 + kspan;
                            if kk > nn {
                                break;
                            }
                        }
                        kk -= nn;
                        if kk > jc {
                            break;
                        }
                    }
                    label = if kk > kspan { Label::Fin } else { Label::L60 };
                } else {
                    // L110: transform for factor of 4
                    assert!(
                        nfac[i - 1] == 4,
                        "fft_pow2: only factors 2 and 4 are ported"
                    );
                    kspan /= 4;
                    label = Label::L120;
                }
            }
            Label::L60 => {
                c1 = 1.0 - cd;
                s1 = sd;
                mm = (k1 / 2).min(klim);
                label = Label::L80;
            }
            Label::L70 => {
                ak = c1 - (cd * c1 + sd * s1);
                s1 = (sd * c1 - cd * s1) + s1;
                // rounded arithmetic (TRUNCATED_ARITHMETIC is not defined): c1 = ak
                c1 = ak;
                label = Label::L80;
            }
            Label::L80 => {
                loop {
                    k2 = kk + kspan;
                    ak = z[ia(kk)] - z[ia(k2)];
                    bk = z[ib(kk)] - z[ib(k2)];
                    z[ia(kk)] += z[ia(k2)];
                    z[ib(kk)] += z[ib(k2)];
                    z[ia(k2)] = c1 * ak - s1 * bk;
                    z[ib(k2)] = s1 * ak + c1 * bk;
                    kk = k2 + kspan;
                    if kk >= nt {
                        break;
                    }
                }
                k2 = kk - nt;
                c1 = -c1;
                kk = k1 - k2;
                if kk > k2 {
                    label = Label::L80;
                    continue;
                }
                kk += jc;
                if kk <= mm {
                    label = Label::L70;
                    continue;
                }
                if kk >= k2 {
                    k1 = k1 + inc + inc;
                    kk = (k1 - kspan) / 2 + jc;
                    label = if kk <= jc + jc {
                        Label::L60
                    } else {
                        Label::Start
                    };
                    continue;
                }
                // s1 = ((kk-1)/jc)*dr*rad: an integer division first
                s1 = f64::from((kk - 1) / jc) * dr * rad;
                c1 = s1.cos();
                s1 = s1.sin();
                mm = (k1 / 2).min(mm + klim);
                label = Label::L80;
            }
            Label::L120 => {
                c1 = 1.0;
                s1 = 0.0;
                mm = kspan.min(klim);
                label = Label::L150;
            }
            Label::L130 => {
                c2 = c1 - (cd * c1 + sd * s1);
                s1 = (sd * c1 - cd * s1) + s1;
                c1 = c2;
                label = Label::L140;
            }
            Label::L140 => {
                c2 = c1 * c1 - s1 * s1;
                s2 = c1 * s1 * 2.0;
                c3 = c2 * c1 - s2 * s1;
                s3 = c2 * s1 + s2 * c1;
                label = Label::L150;
            }
            Label::L150 => {
                k1 = kk + kspan;
                k2 = k1 + kspan;
                k3 = k2 + kspan;
                akp = z[ia(kk)] + z[ia(k2)];
                akm = z[ia(kk)] - z[ia(k2)];
                ajp = z[ia(k1)] + z[ia(k3)];
                ajm = z[ia(k1)] - z[ia(k3)];
                z[ia(kk)] = akp + ajp;
                ajp = akp - ajp;
                bkp = z[ib(kk)] + z[ib(k2)];
                bkm = z[ib(kk)] - z[ib(k2)];
                bjp = z[ib(k1)] + z[ib(k3)];
                bjm = z[ib(k1)] - z[ib(k3)];
                z[ib(kk)] = bkp + bjp;
                bjp = bkp - bjp;
                if isn < 0 {
                    label = Label::L180;
                    continue;
                }
                akp = akm - bjm;
                akm += bjm;
                bkp = bkm + ajm;
                bkm -= ajm;
                label = if s1 == 0.0 { Label::L190 } else { Label::L160 };
            }
            Label::L160 => {
                z[ia(k1)] = akp * c1 - bkp * s1;
                z[ib(k1)] = akp * s1 + bkp * c1;
                z[ia(k2)] = ajp * c2 - bjp * s2;
                z[ib(k2)] = ajp * s2 + bjp * c2;
                z[ia(k3)] = akm * c3 - bkm * s3;
                z[ib(k3)] = akm * s3 + bkm * c3;
                kk = k3 + kspan;
                label = if kk <= nt { Label::L150 } else { Label::L170 };
            }
            Label::L170 => {
                kk = kk - nt + jc;
                label = if kk <= mm {
                    Label::L130
                } else if kk < kspan {
                    Label::L200
                } else {
                    kk = kk - kspan + inc;
                    if kk <= jc {
                        Label::L120
                    } else if kspan == jc {
                        Label::Fin
                    } else {
                        Label::Start
                    }
                };
            }
            Label::L180 => {
                akp = akm + bjm;
                akm -= bjm;
                bkp = bkm - ajm;
                bkm += ajm;
                label = if s1 == 0.0 { Label::L190 } else { Label::L160 };
            }
            Label::L190 => {
                z[ia(k1)] = akp;
                z[ib(k1)] = bkp;
                z[ia(k2)] = ajp;
                z[ib(k2)] = bjp;
                z[ia(k3)] = akm;
                z[ib(k3)] = bkm;
                kk = k3 + kspan;
                label = if kk <= nt { Label::L150 } else { Label::L170 };
            }
            Label::L200 => {
                s1 = f64::from((kk - 1) / jc) * dr * rad;
                c1 = s1.cos();
                s1 = s1.sin();
                mm = kspan.min(mm + klim);
                label = Label::L140;
            }
            Label::Fin => break,
        }
    }

    // L_fin: permute the results to normal order; permutation for square factors of n
    if kt == 0 {
        // L440: 2*kt+1 >= m for a power of two (m <= 1 here), so nothing is left to permute
        debug_assert!(m <= 1);
        return;
    }
    // np[1..], 1-based
    let mut np = vec![0_i32; m + kt + 3];
    np[1] = ks;
    let mut k = kt + kt + 1;
    if m < k {
        k -= 1;
    }
    np[k + 1] = jc;
    let mut j = 1;
    while j < k {
        np[j + 1] = np[j] / nfac[j - 1];
        np[k] = np[k + 1] * nfac[j - 1];
        j += 1;
        k -= 1;
    }
    // (k3 = np[k+1] only becomes jc for the square-free permutation, never needed here)
    kspan = np[2];
    kk = jc + 1;
    k2 = kspan + 1;
    let mut j: usize = 1;

    // permutation for single-variate transform (n == ntot)
    'l370: loop {
        loop {
            z.swap(ia(kk), ia(k2));
            z.swap(ib(kk), ib(k2));
            kk += inc;
            k2 += kspan;
            if k2 >= ks {
                break;
            }
        }
        'l380: loop {
            loop {
                k2 -= np[j];
                j += 1;
                k2 += np[j + 1];
                if k2 <= np[j] {
                    break;
                }
            }
            j = 1;
            loop {
                if kk < k2 {
                    continue 'l370;
                }
                kk += inc;
                k2 += kspan;
                if k2 >= ks {
                    break;
                }
            }
            if kk < ks {
                continue 'l380;
            }
            break 'l370;
        }
    }
    // L440: if (2*kt+1 >= m) return; with only factors 2 and 4, m is 2 kt or 2 kt + 1, so the
    // permutation for square-free factors is never needed
    debug_assert!(2 * kt + 1 >= m);
}

/// R's `fft()` of a real vector, `x` padded to a power of two: the interleaved real and
/// imaginary parts (`fft()` coerces a double vector to complex, with imaginary parts 0).
pub(crate) fn fft_real(x: &[f64]) -> Vec<f64> {
    let mut z = Vec::with_capacity(2 * x.len());
    for &v in x {
        z.push(v);
        z.push(0.0);
    }
    fft_pow2(&mut z, false);
    z
}

/// R's `x * y` of two complex vectors as C99's `*` (`complex_binary`, `TIMESOP`): `(ar br - ai
/// bi) + (ar bi + ai br) i`, as GCC expands it for finite values (no fused multiply-add on
/// x86_64).
pub(crate) fn complex_mul(x: &[f64], y: &[f64]) -> Vec<f64> {
    x.chunks_exact(2)
        .zip(y.chunks_exact(2))
        .flat_map(|(a, b)| [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]])
        .collect()
}

#[cfg(test)]
#[allow(clippy::float_cmp, clippy::cast_precision_loss)]
mod tests {
    use super::*;

    #[test]
    fn factors_as_fft_factor() {
        // 512 = 4^2 * 2 * 4^2, 1024 = 4^5, 2048 = 4 * 2 * 2 * 2 * 4 with 4^2 * 2^2 square
        assert_eq!(fft_factor(512), (vec![4, 4, 2, 4, 4], 2));
        assert_eq!(fft_factor(1024), (vec![4, 4, 4, 4, 4], 2));
        assert_eq!(fft_factor(2048), (vec![4, 4, 2, 2, 2, 4, 4], 3));
        assert_eq!(fft_factor(8), (vec![2, 2, 2], 1));
        assert_eq!(fft_factor(4), (vec![4], 0));
        assert_eq!(fft_factor(2), (vec![2], 0));
    }

    /// The discrete Fourier transform by its definition, in long sums.
    fn dft(x: &[f64], inverse: bool) -> Vec<f64> {
        let n = x.len() / 2;
        let sign = if inverse { 1.0 } else { -1.0 };
        let mut out = vec![0.0; 2 * n];
        for k in 0..n {
            let (mut re, mut im) = (0.0, 0.0);
            for j in 0..n {
                let t = sign * 2.0 * std::f64::consts::PI * ((j * k) % n) as f64 / n as f64;
                let (s, c) = t.sin_cos();
                re += x[2 * j] * c - x[2 * j + 1] * s;
                im += x[2 * j] * s + x[2 * j + 1] * c;
            }
            out[2 * k] = re;
            out[2 * k + 1] = im;
        }
        out
    }

    #[test]
    fn transforms_match_the_definition() {
        for n in [2_usize, 4, 8, 16, 32, 64, 128, 256, 512, 1024, 2048] {
            let x: Vec<f64> = (0..2 * n)
                .map(|i| ((i * 7919) % 101) as f64 / 13.0 - 3.0)
                .collect();
            for inverse in [false, true] {
                let mut z = x.clone();
                fft_pow2(&mut z, inverse);
                let want = dft(&x, inverse);
                for (a, b) in z.iter().zip(&want) {
                    assert!((a - b).abs() < 1e-9 * n as f64, "n = {n}: {a} vs {b}");
                }
            }
        }
    }

    #[test]
    fn small_transforms_by_hand() {
        // R: fft(c(1, 2, 3, 4)) is 10+0i, -2+2i, -2+0i, -2-2i
        let z = fft_real(&[1.0, 2.0, 3.0, 4.0]);
        assert_eq!(z, vec![10.0, 0.0, -2.0, 2.0, -2.0, 0.0, -2.0, -2.0]);
        // and the inverse, unscaled
        let mut w = z;
        fft_pow2(&mut w, true);
        assert_eq!(w, vec![4.0, 0.0, 8.0, 0.0, 12.0, 0.0, 16.0, 0.0]);
    }
}
