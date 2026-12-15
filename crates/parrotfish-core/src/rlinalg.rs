//! R's dense linear algebra on small matrices, for the kernel density of the bootstrap summary
//! (`ks::Hpi` and `ks::kde`, [`crate::ks`]): `%*%`, `var()`, `chol()`, `chol2inv()`, `det()`,
//! `backsolve()`, `eigen()` and `svd()` of a symmetric matrix.
//!
//! R 4.6.1 calls the BLAS and LAPACK for these (`src/main/array.c`, `src/modules/lapack/
//! Lapack.c`), and the R reference image links the reference BLAS and LAPACK 3.12.0
//! (TECHNICAL.md, "Linear algebra"). `%*%`, `chol()` (`dpotrf`, which takes the recursive
//! `dpotrf2` below 64 columns), `chol2inv()` (`dpotri`: `dtrti2`, `dlauu2`), `det()`
//! (`dgetrf`, which takes `dgetrf2`) and `backsolve()` (`dtrsm`) follow the Fortran's order of
//! operations, so they give R's results to the last bit. `var()` follows R's `cov.c`, with its
//! long double sums. `eigen()` (`dsyevr`) and `svd()` (`dgesdd`) are not ported: a cyclic
//! Jacobi rotation gives the same eigenvalues and vectors to within a few units in the last
//! place, not R's bits (TECHNICAL.md, "Kernel density").
//!
//! Matrices are stored by column, as in R.

// The Fortran's indexed loops and exact comparisons (`aii != 1`) are kept as written, so
// the port reads side by side with it.
#![allow(clippy::needless_range_loop, clippy::float_cmp)]

use crate::rnum;
use crate::rnum::CMath;

/// A matrix of doubles, stored by column (R's layout).
#[derive(Debug, Clone, PartialEq)]
pub(crate) struct Matrix {
    pub nrow: usize,
    pub ncol: usize,
    pub data: Vec<f64>,
}

impl Matrix {
    pub fn zeros(nrow: usize, ncol: usize) -> Self {
        Self {
            nrow,
            ncol,
            data: vec![0.0; nrow * ncol],
        }
    }

    /// R's `diag(n)`.
    pub fn identity(n: usize) -> Self {
        let mut m = Self::zeros(n, n);
        for i in 0..n {
            m.data[i + i * n] = 1.0;
        }
        m
    }

    /// A matrix from its columns.
    pub fn from_columns(columns: &[Vec<f64>]) -> Self {
        let nrow = columns.first().map_or(0, Vec::len);
        let mut data = Vec::with_capacity(nrow * columns.len());
        for c in columns {
            debug_assert_eq!(c.len(), nrow);
            data.extend_from_slice(c);
        }
        Self {
            nrow,
            ncol: columns.len(),
            data,
        }
    }

    pub fn get(&self, i: usize, j: usize) -> f64 {
        self.data[i + j * self.nrow]
    }

    pub fn set(&mut self, i: usize, j: usize, v: f64) {
        self.data[i + j * self.nrow] = v;
    }

    pub fn column(&self, j: usize) -> &[f64] {
        &self.data[j * self.nrow..(j + 1) * self.nrow]
    }

    /// `t(x)`.
    pub fn t(&self) -> Self {
        let mut m = Self::zeros(self.ncol, self.nrow);
        for j in 0..self.ncol {
            for i in 0..self.nrow {
                m.set(j, i, self.get(i, j));
            }
        }
        m
    }

    /// `a * x` for a scalar `a`.
    pub fn scale(&self, a: f64) -> Self {
        Self {
            nrow: self.nrow,
            ncol: self.ncol,
            data: self.data.iter().map(|&x| a * x).collect(),
        }
    }
}

/// R's `x %*% y` for doubles without NaN or infinite values (`matprod` in `array.c`, which
/// then calls the BLAS: `dgemv` for a vector, `dgemm` otherwise). The reference BLAS adds the
/// products `x[i, l] * y[l, j]` to a zero, one `l` after the other, for all three, so this is
/// that sum. (With a NaN or an infinite value R takes `simple_matprod`, the same plain sum.)
pub(crate) fn matmul(x: &Matrix, y: &Matrix) -> Matrix {
    assert_eq!(x.ncol, y.nrow, "matmul: non-conformable");
    let mut z = Matrix::zeros(x.nrow, y.ncol);
    for j in 0..y.ncol {
        for l in 0..x.ncol {
            // dgemm: TEMP = ALPHA*B(L,J); C(I,J) = C(I,J) + TEMP*A(I,L)
            let temp = y.get(l, j);
            for i in 0..x.nrow {
                z.data[i + j * x.nrow] += temp * x.get(i, l);
            }
        }
    }
    z
}

/// R's `var(x)` of a matrix without missing values (`cov_na_1` in R 4.6.1's
/// `src/library/stats/src/cov.c`, with `use = "everything"`): the means in two passes and the
/// cross-products summed in long double, divided by `n - 1`.
///
/// R's long double arithmetic is emulated: the means are [`rnum::mean`] (R's two passes), and
/// each cross-product `(x - xm) * (y - ym)` is summed exactly (the differences and products
/// split into exact parts) and rounded once, the double nearest R's 80-bit sum in all but rare
/// cases. NaN for fewer than two rows.
pub(crate) fn var(x: &Matrix) -> Matrix {
    let n = x.nrow;
    let ncx = x.ncol;
    let mut ans = Matrix::zeros(ncx, ncx);
    if n <= 1 {
        ans.data.fill(f64::NAN);
        return ans;
    }
    // MEAN_: tmp = sum / n, then tmp + sum(xx - tmp) / n in long double, stored as a double
    let means: Vec<f64> = (0..ncx).map(|i| rnum::mean(x.column(i))).collect();
    #[allow(clippy::cast_precision_loss)] // a count of resamples
    let n1 = (n - 1) as f64;
    for i in 0..ncx {
        for j in 0..=i {
            // sum += (LDOUBLE)(xx[k] - xxm) * (yy[k] - yym); ANS = (double)(sum / n1)
            let (xx, yy) = (x.column(i), x.column(j));
            let (xxm, yym) = (means[i], means[j]);
            let mut terms = Vec::with_capacity(4 * n);
            for (&a, &b) in xx.iter().zip(yy) {
                let (ah, al) = two_diff(a, xxm);
                let (bh, bl) = two_diff(b, yym);
                let p = ah * bh;
                terms.push(p);
                terms.push(ah.mul_add(bh, -p));
                terms.push(ah * bl);
                terms.push(al * bh);
            }
            // sum / n1 in long double, then rounded: the quotient of the exact sum, corrected
            // by its remainder as rnum::mean does
            let (hi, lo) = neumaier(&terms);
            let q = hi / n1;
            let v = q + ((-q).mul_add(n1, hi) + lo) / n1;
            ans.set(j, i, v);
            ans.set(i, j, v);
        }
    }
    ans
}

/// Neumaier's compensated sum: the rounded sum and the error it lost.
fn neumaier(xs: &[f64]) -> (f64, f64) {
    let (mut sum, mut c) = (0.0_f64, 0.0_f64);
    for &x in xs {
        let t = sum + x;
        c += if sum.abs() >= x.abs() {
            (sum - t) + x
        } else {
            (x - t) + sum
        };
        sum = t;
    }
    (sum, c)
}

/// `a - b` as the rounded difference and its exact rounding error (Knuth's two-sum).
fn two_diff(a: f64, b: f64) -> (f64, f64) {
    let s = a - b;
    let bb = s - a;
    let err = (a - (s - bb)) + (-b - bb);
    (s, err)
}

/// LAPACK's `dpotrf2` (upper): the Cholesky factor `U` of `A = U'U` in the upper triangle of
/// `a` (`n` by `n`, leading dimension `lda`, starting at `off`), recursively. Returns the order
/// of the first leading minor that is not positive (`INFO`), or 0.
fn dpotrf2(a: &mut [f64], lda: usize, off: usize, n: usize) -> usize {
    let at = |i: usize, j: usize| off + i + j * lda;
    if n == 1 {
        let a11 = a[at(0, 0)];
        if a11 <= 0.0 || a11.is_nan() {
            return 1;
        }
        a[at(0, 0)] = a11.sqrt();
        return 0;
    }
    let n1 = n / 2;
    let n2 = n - n1;
    let info = dpotrf2(a, lda, off, n1);
    if info != 0 {
        return info;
    }
    // DTRSM('L', 'U', 'T', 'N', N1, N2, ONE, A11, A12): A12 := inv(U11') A12
    for j in 0..n2 {
        for i in 0..n1 {
            let mut temp = a[at(i, n1 + j)];
            for k in 0..i {
                temp -= a[at(k, i)] * a[at(k, n1 + j)];
            }
            temp /= a[at(i, i)];
            a[at(i, n1 + j)] = temp;
        }
    }
    // DSYRK('U', 'T', N2, N1, -ONE, A12, ONE, A22): A22 := A22 - A12' A12 (upper)
    for j in 0..n2 {
        for i in 0..=j {
            let mut temp = 0.0;
            for l in 0..n1 {
                temp += a[at(l, n1 + i)] * a[at(l, n1 + j)];
            }
            // C(I,J) = ALPHA*TEMP + BETA*C(I,J)
            a[at(n1 + i, n1 + j)] = -temp + a[at(n1 + i, n1 + j)];
        }
    }
    let info = dpotrf2(a, lda, off + n1 + n1 * lda, n2);
    if info != 0 {
        return info + n1;
    }
    0
}

/// R's `chol(x)` (`La_chol` in `Lapack.c`): the lower triangle zeroed, then LAPACK's
/// `dpotrf("U")`, which takes `dpotrf2` for fewer than 64 columns. `Err(k)`: "the leading
/// minor of order k is not positive".
pub(crate) fn chol(x: &Matrix) -> Result<Matrix, usize> {
    let n = x.nrow;
    let mut a = x.clone();
    for j in 0..n {
        for i in (j + 1)..n {
            a.set(i, j, 0.0);
        }
    }
    match dpotrf2(&mut a.data, n, 0, n) {
        0 => Ok(a),
        info => Err(info),
    }
}

/// R's `chol2inv(x)` (`La_chol2inv` in `Lapack.c`): the inverse of `R'R` from the upper
/// triangle `R`, by LAPACK's `dpotri` (`dtrti2`, then `dlauu2`, as LAPACK takes them for fewer
/// than 64 columns), the lower triangle copied from the upper. `Err(i)`: "element (i, i) is
/// zero, so the inverse cannot be computed".
pub(crate) fn chol2inv(x: &Matrix) -> Result<Matrix, usize> {
    let n = x.ncol;
    let mut a = Matrix::zeros(n, n);
    for j in 0..n {
        for i in 0..=j {
            a.set(i, j, x.get(i, j));
        }
    }
    // dtrtri: a zero on the diagonal stops
    for i in 0..n {
        if a.get(i, i) == 0.0 {
            return Err(i + 1);
        }
    }
    let p = n;
    let d = &mut a.data;
    // dtrti2 (upper, non-unit)
    for j in 0..p {
        d[j + j * p] = 1.0 / d[j + j * p];
        let ajj = -d[j + j * p];
        // dtrmv('Upper', 'No transpose', 'Non-unit', j-1, A, A(1, j))
        for jj in 0..j {
            let temp = d[jj + j * p];
            if temp != 0.0 {
                for i in 0..jj {
                    d[i + j * p] += temp * d[i + jj * p];
                }
                d[jj + j * p] *= d[jj + jj * p];
            }
        }
        // dscal(j-1, ajj, A(1, j))
        for i in 0..j {
            d[i + j * p] *= ajj;
        }
    }
    // dlauu2 (upper): A = U U'
    for i in 0..p {
        let aii = d[i + i * p];
        if i + 1 < p {
            // A(i,i) = ddot(n-i+1, A(i,i), lda, A(i,i), lda): along row i, strided
            let mut s = 0.0;
            for j in i..p {
                s += d[i + j * p] * d[i + j * p];
            }
            d[i + i * p] = s;
            // dgemv('No transpose', i-1, n-i, ONE, A(1,i+1), lda, A(i,i+1), lda, AII, A(1,i), 1)
            // y := beta*y first (beta = AII), then y += x(j) * A(:, j) for each column j
            if aii != 1.0 {
                for r in 0..i {
                    d[r + i * p] = if aii == 0.0 { 0.0 } else { aii * d[r + i * p] };
                }
            }
            for j in (i + 1)..p {
                let temp = d[i + j * p];
                for r in 0..i {
                    d[r + i * p] += temp * d[r + j * p];
                }
            }
        } else {
            // dscal(i, aii, A(1, i))
            for r in 0..=i {
                d[r + i * p] *= aii;
            }
        }
    }
    for j in 0..n {
        for i in (j + 1)..n {
            a.data[i + j * n] = a.data[j + i * n];
        }
    }
    Ok(a)
}

/// LAPACK's `dgetrf2`: the LU decomposition of the `m` by `n` block of `a` at `off` (leading
/// dimension `lda`), with partial pivoting, recursively; `ipiv` gets the pivot rows (1-based,
/// relative to the block). Returns `INFO`: the first zero pivot, or 0.
fn dgetrf2(a: &mut [f64], lda: usize, off: usize, m: usize, n: usize, ipiv: &mut [usize]) -> usize {
    let at = |i: usize, j: usize| off + i + j * lda;
    if m == 1 {
        ipiv[0] = 1;
        return usize::from(a[at(0, 0)] == 0.0);
    }
    if n == 1 {
        // I = IDAMAX(M, A(1,1), 1): the first largest |A(i,1)|
        let mut imax = 0;
        let mut dmax = a[at(0, 0)].abs();
        for i in 1..m {
            if a[at(i, 0)].abs() > dmax {
                imax = i;
                dmax = a[at(i, 0)].abs();
            }
        }
        ipiv[0] = imax + 1;
        if a[at(imax, 0)] == 0.0 {
            return 1;
        }
        if imax != 0 {
            a.swap(at(0, 0), at(imax, 0));
        }
        let a11 = a[at(0, 0)];
        if a11.abs() >= f64::MIN_POSITIVE {
            // DSCAL(M-1, ONE / A(1,1), A(2,1), 1)
            let r = 1.0 / a11;
            for i in 1..m {
                a[at(i, 0)] *= r;
            }
        } else {
            for i in 1..m {
                a[at(i, 0)] /= a11;
            }
        }
        return 0;
    }
    let n1 = m.min(n) / 2;
    let n2 = n - n1;
    let mut info = 0;
    let iinfo = dgetrf2(a, lda, off, m, n1, &mut ipiv[..n1]);
    if info == 0 && iinfo > 0 {
        info = iinfo;
    }
    // DLASWP(N2, A(1,N1+1), LDA, 1, N1, IPIV, 1)
    for i in 0..n1 {
        let ip = ipiv[i] - 1;
        if ip != i {
            for j in 0..n2 {
                a.swap(at(i, n1 + j), at(ip, n1 + j));
            }
        }
    }
    // DTRSM('L', 'L', 'N', 'U', N1, N2, ONE, A, LDA, A(1,N1+1), LDA)
    for j in 0..n2 {
        for k in 0..n1 {
            let bkj = a[at(k, n1 + j)];
            if bkj != 0.0 {
                for i in (k + 1)..n1 {
                    a[at(i, n1 + j)] -= bkj * a[at(i, k)];
                }
            }
        }
    }
    // DGEMM('N', 'N', M-N1, N2, N1, -ONE, A(N1+1,1), LDA, A(1,N1+1), LDA, ONE, A(N1+1,N1+1))
    for j in 0..n2 {
        for l in 0..n1 {
            let temp = -a[at(l, n1 + j)];
            for i in 0..(m - n1) {
                a[at(n1 + i, n1 + j)] += temp * a[at(n1 + i, l)];
            }
        }
    }
    let iinfo = dgetrf2(a, lda, at(n1, n1), m - n1, n2, &mut ipiv[n1..]);
    if info == 0 && iinfo > 0 {
        info = iinfo + n1;
    }
    for p in &mut ipiv[n1..m.min(n)] {
        *p += n1;
    }
    // DLASWP(N1, A(1,1), LDA, N1+1, MIN(M,N), IPIV, 1)
    for i in n1..m.min(n) {
        let ip = ipiv[i] - 1;
        if ip != i {
            for j in 0..n1 {
                a.swap(at(i, j), at(ip, j));
            }
        }
    }
    info
}

/// R's `det(x)`: `determinant(x, logarithm = TRUE)` (`det_ge_real` in `Lapack.c`: LAPACK's
/// `dgetrf`, which takes `dgetrf2`; the modulus is the sum of `log(|U[i,i]|)`, in double), then
/// `sign * exp(modulus)`. A singular matrix has modulus `-Inf`, so `det` 0.
pub(crate) fn det(x: &Matrix) -> f64 {
    let n = x.nrow;
    let mut a = x.data.clone();
    let mut ipiv = vec![0; n];
    let info = dgetrf2(&mut a, n, 0, n, n, &mut ipiv);
    let (modulus, sign) = if info > 0 {
        (f64::NEG_INFINITY, 1.0)
    } else {
        let mut sign = 1.0;
        for (i, &p) in ipiv.iter().enumerate() {
            if p != i + 1 {
                sign = -sign;
            }
        }
        let mut modulus = 0.0;
        for i in 0..n {
            let dii = a[i * (n + 1)];
            modulus += dii.abs().c_log();
            if dii < 0.0 {
                sign = -sign;
            }
        }
        (modulus, sign)
    };
    // c(z$sign * exp(z$modulus)): exp of a length-1 vector (rnum::exp)
    sign * rnum::exp(modulus)
}

/// R's `backsolve(r, x, transpose = TRUE)` for an upper triangular `r` (`do_backsolve` in
/// `array.c`: `dtrsm('L', 'U', 'T', 'N')`): solves `t(r) y = x` for each column of `x`. A zero
/// on the diagonal stops R ("singular matrix in 'backsolve'"); `r` comes from `chol()` here and
/// has none.
pub(crate) fn backsolve_t(r: &Matrix, x: &Matrix) -> Matrix {
    let m = r.ncol;
    let mut b = x.clone();
    for j in 0..b.ncol {
        for i in 0..m {
            let mut temp = b.get(i, j);
            for k in 0..i {
                temp -= r.get(k, i) * b.get(k, j);
            }
            temp /= r.get(i, i);
            b.set(i, j, temp);
        }
    }
    b
}

/// The eigenvalues of a symmetric matrix, largest first, and their eigenvectors (by column), as
/// R's `eigen(x, symmetric = TRUE)` returns them, by cyclic Jacobi rotations (not LAPACK's
/// `dsyevr`: the same values and vectors to within a few units in the last place). Only the
/// upper triangle of `x` is read, as LAPACK does.
pub(crate) fn sym_eigen(x: &Matrix) -> (Vec<f64>, Matrix) {
    let n = x.nrow;
    let mut a = Matrix::zeros(n, n);
    for j in 0..n {
        for i in 0..=j {
            a.set(i, j, x.get(i, j));
            a.set(j, i, x.get(i, j));
        }
    }
    let mut v = Matrix::identity(n);
    for _sweep in 0..100 {
        let mut off = 0.0;
        for j in 0..n {
            for i in 0..j {
                off += a.get(i, j) * a.get(i, j);
            }
        }
        if off == 0.0 {
            break;
        }
        for p in 0..n {
            for q in (p + 1)..n {
                let apq = a.get(p, q);
                if apq == 0.0 {
                    continue;
                }
                let app = a.get(p, p);
                let aqq = a.get(q, q);
                // Rutishauser's rotation: theta = (aqq - app) / (2 apq), t = sign / (|theta| +
                // sqrt(theta^2 + 1))
                let theta = (aqq - app) / (2.0 * apq);
                let t = if theta.abs() > 1e150 {
                    0.5 / theta
                } else {
                    theta.signum() / (theta.abs() + theta.mul_add(theta, 1.0).sqrt())
                };
                let c = 1.0 / t.mul_add(t, 1.0).sqrt();
                let s = t * c;
                if t == 0.0 {
                    a.set(p, q, 0.0);
                    a.set(q, p, 0.0);
                    continue;
                }
                for k in 0..n {
                    let akp = a.get(k, p);
                    let akq = a.get(k, q);
                    a.set(k, p, c * akp - s * akq);
                    a.set(k, q, s * akp + c * akq);
                }
                for k in 0..n {
                    let apk = a.get(p, k);
                    let aqk = a.get(q, k);
                    a.set(p, k, c * apk - s * aqk);
                    a.set(q, k, s * apk + c * aqk);
                }
                a.set(p, q, 0.0);
                a.set(q, p, 0.0);
                for k in 0..n {
                    let vkp = v.get(k, p);
                    let vkq = v.get(k, q);
                    v.set(k, p, c * vkp - s * vkq);
                    v.set(k, q, s * vkp + c * vkq);
                }
            }
        }
    }
    let mut order: Vec<usize> = (0..n).collect();
    order.sort_by(|&i, &j| a.get(j, j).total_cmp(&a.get(i, i)));
    let values = order.iter().map(|&i| a.get(i, i)).collect();
    let mut vectors = Matrix::zeros(n, n);
    for (c, &i) in order.iter().enumerate() {
        for k in 0..n {
            vectors.set(k, c, v.get(k, i));
        }
    }
    (values, vectors)
}

/// `ks`'s `matrix.sqrt(A)` (ks 1.15.3, `R/prelim.R`) of a symmetric positive semi-definite
/// matrix: `svd(A)`, then `u %*% diag(sqrt(d)) %*% t(v)`. For such a matrix `u = v` are its
/// eigenvectors and `d` its eigenvalues, from [`sym_eigen`]; the products are R's `%*%`.
/// `ks` stops ("Matrix square root is not defined") for a negative singular value, which
/// `svd()` never gives, so neither does this: a negative eigenvalue (rounding) is taken by
/// its size, as the singular value.
pub(crate) fn matrix_sqrt(a: &Matrix) -> Matrix {
    if a.nrow == 1 && a.ncol == 1 {
        return Matrix {
            nrow: 1,
            ncol: 1,
            data: vec![a.data[0].sqrt()],
        };
    }
    let (d, u) = sym_eigen(a);
    let n = d.len();
    let mut ds = Matrix::zeros(n, n);
    for (i, &di) in d.iter().enumerate() {
        ds.set(i, i, di.abs().sqrt());
    }
    // a negative eigenvalue: svd's v is -u in that column
    let mut v = u.clone();
    for (i, &di) in d.iter().enumerate() {
        if di < 0.0 {
            for k in 0..n {
                v.set(k, i, -v.get(k, i));
            }
        }
    }
    matmul(&matmul(&u, &ds), &v.t())
}

#[cfg(test)]
mod tests {
    #![allow(clippy::float_cmp)]

    use super::*;

    fn m(nrow: usize, ncol: usize, data: &[f64]) -> Matrix {
        Matrix {
            nrow,
            ncol,
            data: data.to_vec(),
        }
    }

    #[test]
    fn matmul_is_r_s() {
        // matrix(1:6, 2) %*% matrix(1:6, 3) = matrix(c(22, 28, 49, 64), 2)
        let a = m(2, 3, &[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
        let b = m(3, 2, &[1.0, 2.0, 3.0, 4.0, 5.0, 6.0]);
        assert_eq!(matmul(&a, &b).data, [22.0, 28.0, 49.0, 64.0]);
    }

    #[test]
    fn var_chol_chol2inv_and_det_by_hand() {
        // var(cbind(c(1, 2, 4), c(2, 1, 3))): means 7/3 and 2
        let x = m(3, 2, &[1.0, 2.0, 4.0, 2.0, 1.0, 3.0]);
        let v = var(&x);
        assert!((v.get(0, 0) - 7.0 / 3.0).abs() < 1e-15);
        assert!((v.get(0, 1) - 1.0).abs() < 1e-15 && v.get(0, 1) == v.get(1, 0));
        assert_eq!(v.get(1, 1), 1.0);

        // chol(matrix(c(4, 2, 2, 3), 2)) = matrix(c(2, 0, 1, sqrt(2)), 2)
        let a = m(2, 2, &[4.0, 2.0, 2.0, 3.0]);
        let u = chol(&a).unwrap();
        assert_eq!(u.data, [2.0, 0.0, 1.0, 2.0_f64.sqrt()]);
        // chol2inv: solve(a) = matrix(c(3, -2, -2, 4), 2) / 8
        let inv = chol2inv(&u).unwrap();
        for (got, want) in inv.data.iter().zip([3.0, -2.0, -2.0, 4.0]) {
            assert!((got - want / 8.0).abs() < 1e-15);
        }
        assert_eq!(inv.get(0, 1), inv.get(1, 0));
        // det(a) = 8, as exp(log(4) + log(2)), and with a row swap
        assert!((det(&a) - 8.0).abs() < 1e-14);
        let b = m(2, 2, &[1.0, 3.0, 2.0, 4.0]);
        assert!((det(&b) + 2.0).abs() < 1e-14);
        // a singular matrix: modulus -Inf, det 0
        assert_eq!(det(&m(2, 2, &[1.0, 2.0, 2.0, 4.0])), 0.0);
        // not positive definite: the leading minor of order 2
        assert_eq!(chol(&m(2, 2, &[1.0, 2.0, 2.0, 1.0])), Err(2));
    }

    #[test]
    fn chol_of_a_larger_matrix_recurses() {
        // A = U'U for U = upper(c(2, 1, 1; 0, 3, 1; 0, 0, 4)) and a 5 x 5 one
        let u = m(3, 3, &[2.0, 0.0, 0.0, 1.0, 3.0, 0.0, 1.0, 1.0, 4.0]);
        let a = matmul(&u.t(), &u);
        assert_eq!(chol(&a).unwrap(), u);
        let x = m(
            7,
            5,
            &[
                1.0, 2.0, 0.5, 3.0, 1.5, 2.5, 4.0, 0.3, 1.2, 2.2, 0.7, 3.3, 1.9, 0.4, 2.0, 0.1,
                1.4, 2.8, 0.6, 3.1, 1.1, 0.9, 1.8, 2.7, 3.6, 0.2, 1.3, 2.4, 1.0, 0.0, 2.0, 1.0,
                3.0, 0.5, 1.5,
            ],
        );
        let s = var(&x);
        let r = chol(&s).unwrap();
        let back = matmul(&r.t(), &r);
        for (a, b) in back.data.iter().zip(&s.data) {
            assert!((a - b).abs() < 1e-14);
        }
        let inv = chol2inv(&r).unwrap();
        let id = matmul(&inv, &s);
        for i in 0..5 {
            for j in 0..5 {
                let want = if i == j { 1.0 } else { 0.0 };
                assert!((id.get(i, j) - want).abs() < 1e-12);
            }
        }
        // det: the product of the eigenvalues
        let (values, _) = sym_eigen(&s);
        let prod: f64 = values.iter().product();
        assert!((det(&s) - prod).abs() < 1e-12 * prod.abs());
    }

    #[test]
    fn eigen_and_matrix_sqrt() {
        let a = m(2, 2, &[2.0, 1.0, 1.0, 2.0]);
        let (values, vectors) = sym_eigen(&a);
        assert!((values[0] - 3.0).abs() < 1e-15 && (values[1] - 1.0).abs() < 1e-15);
        assert!((vectors.get(0, 0).abs() - 0.5_f64.sqrt()).abs() < 1e-15);
        let r = matrix_sqrt(&a);
        let back = matmul(&r, &r);
        for (x, y) in back.data.iter().zip(&a.data) {
            assert!((x - y).abs() < 1e-15);
        }
    }

    #[test]
    fn backsolve_solves_the_transpose() {
        // t(U) y = x for U = matrix(c(2, 0, 1, 3), 2): y = (1, 1) for x = (2, 4)
        let u = m(2, 2, &[2.0, 0.0, 1.0, 3.0]);
        let x = m(2, 1, &[2.0, 4.0]);
        assert_eq!(backsolve_t(&u, &x).data, [1.0, 1.0]);
    }
}
