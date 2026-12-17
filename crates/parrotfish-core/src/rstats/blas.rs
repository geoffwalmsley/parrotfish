//! The reference BLAS routines R's `lm()` calls through LINPACK's `dqrdc2` and `dqrsl`, and
//! LAPACK's `dpotri` through `chol2inv()`: `dnrm2`, `ddot`, `daxpy` and `dscal`, for unit
//! strides. `smooth.spline()` calls `ddot` and `daxpy` through LINPACK's `dpbfa` and `dpbsl`.
//!
//! Ported from R 4.6.1's own BLAS (`src/extra/blas/blas.f` and `blas2.f90`), which is netlib's
//! reference BLAS of LAPACK 3.12: the R reference image links R to the same netlib 3.12.0
//! (reference/r/Dockerfile). The order of the operations is the order of the Fortran, which
//! gfortran keeps for the x86_64 baseline (no fused multiply-add). Optimised BLAS (OpenBLAS,
//! Accelerate, MKL) sum in other orders, so R linked to one of them can differ in the last bits
//! (TECHNICAL.md, "Linear algebra").

/// `DDOT(N, DX, 1, DY, 1)`: the first `M = MOD(N, 5)` products one by one, then five at a time,
/// each group added left to right to the running sum.
pub(crate) fn ddot(dx: &[f64], dy: &[f64]) -> f64 {
    let n = dx.len().min(dy.len());
    let mut dtemp = 0.0_f64;
    if n == 0 {
        return 0.0;
    }
    let m = n % 5;
    for i in 0..m {
        dtemp += dx[i] * dy[i];
    }
    if n < 5 {
        return dtemp;
    }
    let mut i = m;
    while i < n {
        // DTEMP = DTEMP + DX(I)*DY(I) + DX(I+1)*DY(I+1) + ... + DX(I+4)*DY(I+4)
        dtemp = dtemp
            + dx[i] * dy[i]
            + dx[i + 1] * dy[i + 1]
            + dx[i + 2] * dy[i + 2]
            + dx[i + 3] * dy[i + 3]
            + dx[i + 4] * dy[i + 4];
        i += 5;
    }
    dtemp
}

/// `DDOT(N, DX, INCX, DY, INCY)` for strides other than 1: one product at a time.
pub(crate) fn ddot_strided(dx: impl Iterator<Item = f64>, dy: impl Iterator<Item = f64>) -> f64 {
    let mut dtemp = 0.0_f64;
    for (x, y) in dx.zip(dy) {
        dtemp += x * y;
    }
    dtemp
}

/// `DAXPY(N, DA, DX, 1, DY, 1)`: `dy += da * dx`, nothing when `da` is 0.
#[allow(clippy::float_cmp)] // the Fortran compares exactly
pub(crate) fn daxpy(da: f64, dx: &[f64], dy: &mut [f64]) {
    if da == 0.0 {
        return;
    }
    // Unrolled by 4 in the Fortran; each element is DY(I) + DA*DX(I) either way.
    for (y, &x) in dy.iter_mut().zip(dx) {
        *y += da * x;
    }
}

/// `DSCAL(N, DA, DX, 1)`: `dx = da * dx`, nothing when `da` is 1.
#[allow(clippy::float_cmp)] // the Fortran compares exactly
pub(crate) fn dscal(da: f64, dx: &mut [f64]) {
    if da == 1.0 {
        return;
    }
    for x in dx {
        *x *= da; // DX(I) = DA*DX(I)
    }
}

/// `DNRM2(N, X, 1)`: the Euclidean norm by Blue's algorithm (Anderson 2017, LAPACK 3.10 and
/// later): squares of mid-sized values summed as they are, tiny and huge ones scaled.
pub(crate) fn dnrm2(x: &[f64]) -> f64 {
    // tsml = 2^ceiling((minexponent - 1) / 2), tbig = 2^floor((maxexponent - digits + 1) / 2),
    // ssml = 2^-floor((minexponent - digits) / 2), sbig = 2^-ceiling((maxexponent + digits - 1) / 2)
    let tsml = 2.0_f64.powi(-511);
    let tbig = 2.0_f64.powi(486);
    let ssml = 2.0_f64.powi(537);
    let sbig = 2.0_f64.powi(-538);
    let max_n = f64::MAX;
    if x.is_empty() {
        return 0.0;
    }
    let mut notbig = true;
    let (mut asml, mut amed, mut abig) = (0.0_f64, 0.0_f64, 0.0_f64);
    for &xi in x {
        let ax = xi.abs();
        if ax > tbig {
            abig += (ax * sbig) * (ax * sbig);
            notbig = false;
        } else if ax < tsml {
            if notbig {
                asml += (ax * ssml) * (ax * ssml);
            }
        } else {
            amed += ax * ax;
        }
    }
    let (scl, sumsq);
    if abig > 0.0 {
        if amed > 0.0 || amed > max_n || amed.is_nan() {
            abig += (amed * sbig) * sbig;
        }
        scl = 1.0 / sbig;
        sumsq = abig;
    } else if asml > 0.0 {
        if amed > 0.0 || amed > max_n || amed.is_nan() {
            let amed = amed.sqrt();
            let asml = asml.sqrt() / ssml;
            let (ymin, ymax) = if asml > amed {
                (amed, asml)
            } else {
                (asml, amed)
            };
            scl = 1.0;
            // ymax**2*( one + (ymin/ymax)**2 )
            sumsq = (ymax * ymax) * (1.0 + (ymin / ymax) * (ymin / ymax));
        } else {
            scl = 1.0 / ssml;
            sumsq = asml;
        }
    } else {
        scl = 1.0;
        sumsq = amed;
    }
    scl * sumsq.sqrt()
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant
mod tests {
    use super::*;

    #[test]
    fn ddot_adds_groups_of_five_left_to_right() {
        let x = [1e16, 1.0, -1e16, 1.0, 1.0, 1.0, 1.0];
        let ones = [1.0; 7];
        // M = 2: (0 + 1e16) + 1 = 1e16 (the 1 is lost); then
        // ((((1e16 + -1e16) + 1) + 1) + 1) + 1 = 4, where a pairwise sum would keep 5
        assert_eq!(ddot(&x, &ones), 4.0);
        assert_eq!(ddot(&[], &[]), 0.0);
        assert_eq!(ddot(&[3.0], &[2.0]), 6.0);
    }

    #[test]
    fn dnrm2_of_mid_sized_values_is_the_root_of_the_plain_sum() {
        assert_eq!(dnrm2(&[3.0, 4.0]), 5.0);
        assert_eq!(dnrm2(&[]), 0.0);
        assert_eq!(dnrm2(&[0.0, 0.0]), 0.0);
        // tiny and huge values are scaled, not lost
        assert!((dnrm2(&[3e-300, 4e-300]) / 5e-300 - 1.0).abs() < 4.0 * f64::EPSILON);
        assert!((dnrm2(&[3e300, 4e300]) / 5e300 - 1.0).abs() < 4.0 * f64::EPSILON);
    }

    #[test]
    fn daxpy_and_dscal_skip_their_identities() {
        let mut y = [1.0, f64::NAN];
        daxpy(0.0, &[f64::INFINITY, 1.0], &mut y);
        assert_eq!(y[0], 1.0);
        let mut x = [f64::NAN, 2.0];
        dscal(1.0, &mut x);
        assert!(x[0].is_nan());
        dscal(3.0, &mut x[1..]);
        assert_eq!(x[1], 6.0);
    }
}
