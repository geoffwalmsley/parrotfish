//! The C and Fortran under R's `smooth.spline()` and `predict.smooth.spline()` (R 4.6.1,
//! `src/library/stats/src/`: `sbart.c`, `sgram.f`, `stxwx.f`, `sslvrg.f`, `sinerp.f`,
//! `bsplvd.f` with `bsplvb`, `bvalue.f`; `src/appl/`: `interv.c`, and LINPACK's `dpbfa.f` and
//! `dpbsl.f`), for a given `spar` and the generalised cross-validation criterion, which is what
//! `smooth.spline(x, y, spar = )` runs.
//!
//! Each routine keeps the Fortran's variable names and its order of operations: the loops
//! accumulate in plain doubles, left to right, as gfortran compiles them for the x86_64
//! baseline (no fused multiply-add). Arrays are indexed from 1 as in the Fortran, either
//! through a closure (`t(i)` is `t[i - 1]`) or in local arrays with an unused element 0, so
//! the lines read side by side with the source.

// The Fortran's indexed loops, with the counters it steps beside them (`jp1mid`, `jk`), are
// kept as written, so the port reads side by side with it.
#![allow(
    clippy::needless_range_loop,
    clippy::explicit_counter_loop,
    clippy::manual_memcpy
)]

use super::blas::{daxpy, ddot};
use crate::rnum;

/// The order of the B-splines: cubic splines, `k = 4` in every call.
const K: usize = 4;

/// `interv(xt, n, x, 0, 0, ilo, mflag)` (`src/appl/interv.c`): `findInterval2` with
/// `rightmost_closed`, `all_inside` and `left_open` all false. Returns `left`, the largest `i`
/// in `1..=n` with `xt(i) <= x`, and `mflag`: `(0, -1)` for `x < xt(1)`, `(i, 0)` for `xt(i) <=
/// x < xt(i + 1)`, `(n, 1)` for `xt(n) <= x`.
///
/// `ilo` is where the search starts (the last call's result); the result does not depend on
/// it for a non-decreasing `xt`.
pub(super) fn interv(xt: &[f64], n: usize, x: f64, ilo: usize) -> (usize, i32) {
    let xt = |i: usize| xt[i - 1];
    if n == 0 {
        return (0, 0);
    }
    let mut ilo = ilo;
    if ilo == 0 {
        // if(ilo <= 0) { if (X_smlr(xt[1])) left_boundary; ilo = 1; }
        if x < xt(1) {
            return (0, -1);
        }
        ilo = 1;
    }
    let mut ihi = ilo + 1;
    if ihi >= n {
        if x >= xt(n) {
            return (n, 1); // right_boundary
        }
        if n <= 1 {
            return (0, -1); // x < xt[1]: left_boundary
        }
        ilo = n - 1;
        ihi = n;
    }

    if x < xt(ihi) {
        if x >= xt(ilo) {
            return (ilo, 0); // `lucky': same interval as last time
        }
        // now x < xt[ilo]. decrease ilo to capture x
        let mut istep = 1;
        let mut captured = false;
        loop {
            ihi = ilo;
            // ilo = ihi - istep; if (ilo <= 1) break;
            if ihi <= istep + 1 {
                break;
            }
            ilo = ihi - istep;
            if x >= xt(ilo) {
                captured = true; // goto L50
                break;
            }
            istep *= 2;
        }
        if !captured {
            ilo = 1;
            if x < xt(1) {
                return (0, -1);
            }
        }
    } else {
        // now x >= xt[ihi]. increase ihi to capture x
        let mut istep = 1;
        let mut captured = false;
        loop {
            ilo = ihi;
            ihi = ilo + istep;
            if ihi >= n {
                break;
            }
            if x < xt(ihi) {
                captured = true; // goto L50
                break;
            }
            istep *= 2;
        }
        if !captured {
            if x >= xt(n) {
                return (n, 1);
            }
            ihi = n;
        }
    }

    // L50: now xt[ilo] <= x < xt[ihi]. narrow the interval.
    loop {
        let middle = usize::midpoint(ilo, ihi);
        if middle == ilo {
            return (ilo, 0);
        }
        if x >= xt(middle) {
            ilo = middle;
        } else {
            ihi = middle;
        }
    }
}

/// `bsplvb`'s `jmax`: the largest order its `deltal` and `deltar` hold.
const JMAX: usize = 20;

/// What `bsplvb` keeps between calls (`save j,deltal,deltar`), so that a call with `index = 2`
/// carries on from the order the last call reached.
pub(super) struct Bsplvb {
    j: usize,
    deltal: [f64; JMAX + 1],
    deltar: [f64; JMAX + 1],
}

impl Bsplvb {
    /// `data j/1/`.
    pub(super) fn new() -> Self {
        Self {
            j: 1,
            deltal: [0.0; JMAX + 1],
            deltar: [0.0; JMAX + 1],
        }
    }

    /// `bsplvb(t, lent, jhigh, index, x, left, biatx)` (`bsplvd.f`): the values at `x` of the
    /// B-splines of order `max(jhigh, (j + 1) * (index - 1))` that do not vanish on `(t(left),
    /// t(left + 1))`, by de Boor's recurrence. `index = 1` starts from order 1, `index = 2`
    /// from the order of the last call. `biatx` is indexed from 1.
    fn bsplvb(
        &mut self,
        t: &[f64],
        jhigh: usize,
        index: usize,
        x: f64,
        left: usize,
        biatx: &mut [f64; K + 1],
    ) {
        let t = |i: usize| t[i - 1];
        if index != 2 {
            self.j = 1;
            biatx[1] = 1.0;
            if self.j >= jhigh {
                return;
            }
        }
        loop {
            // 20 jp1 = j + 1
            let j = self.j;
            let jp1 = j + 1;
            self.deltar[j] = t(left + j) - x;
            self.deltal[j] = x - t(left + 1 - j);
            let mut saved = 0.0;
            for i in 1..=j {
                let term = biatx[i] / (self.deltar[i] + self.deltal[jp1 - i]);
                biatx[i] = saved + self.deltar[i] * term;
                saved = self.deltal[jp1 - i] * term;
            }
            biatx[jp1] = saved;
            self.j = jp1;
            // if (j .lt. jhigh) go to 20
            if self.j >= jhigh {
                break;
            }
        }
    }

    /// `bsplvd(t, lent, k, x, left, a, dbiatx, nderiv)` (`bsplvd.f`) for `k = 4`: the values and
    /// the derivatives below the `nderiv`-th, at `x`, of the four cubic B-splines that do not
    /// vanish on `(t(left), t(left + 1))`. `dbiatx[m][i]` is the Fortran's `dbiatx(i, m)`, the
    /// `(m - 1)`-st derivative of the `(left - 4 + i)`-th B-spline; `a` is its work array.
    pub(super) fn bsplvd(
        &mut self,
        t: &[f64],
        x: f64,
        left: usize,
        a: &mut [[f64; K + 1]; K + 1],
        dbiatx: &mut [[f64; K + 1]; K + 1],
        nderiv: usize,
    ) {
        let k = K;
        // mhigh = max0(min0(nderiv,k),1)
        let mhigh = nderiv.clamp(1, k);
        let kp1 = k + 1;
        self.bsplvb(t, kp1 - mhigh, 1, x, left, &mut dbiatx[1]);
        if mhigh == 1 {
            return;
        }
        // the first column of dbiatx always contains the b-spline values for the current
        // order. these are stored in column k+1-current order before bsplvb is called to put
        // values for the next higher order on top of it.
        let mut ideriv = mhigh;
        for _m in 2..=mhigh {
            let mut jp1mid = 1;
            for j in ideriv..=k {
                dbiatx[ideriv][j] = dbiatx[1][jp1mid];
                jp1mid += 1;
            }
            ideriv -= 1;
            self.bsplvb(t, kp1 - ideriv, 2, x, left, &mut dbiatx[1]);
        }

        // a(.,j) contains the b-coeffs for the j-th of the k b-splines of interest here;
        // a[i][j] is the Fortran's a(j, i)
        let mut jlow = 1;
        for i in 1..=k {
            for j in jlow..=k {
                a[i][j] = 0.0;
            }
            jlow = i;
            a[i][i] = 1.0;
        }

        let t = |i: usize| t[i - 1];
        for m in 2..=mhigh {
            let kp1mm = kp1 - m;
            #[allow(clippy::cast_precision_loss)] // fkp1mm = dble(kp1mm), at most 3
            let fkp1mm = kp1mm as f64;
            let mut il = left;
            let mut i = k;
            // for j=1,...,k, construct b-coeffs of (m-1)st derivative of b-splines from those
            // for preceding derivative by differencing and store again in a(.,j)
            for _ldummy in 1..=kp1mm {
                let factor = fkp1mm / (t(il + kp1mm) - t(il));
                for j in 1..=i {
                    // a(i,j) = (a(i,j) - a(i-1,j))*factor
                    a[j][i] = (a[j][i] - a[j][i - 1]) * factor;
                }
                il -= 1;
                i -= 1;
            }
            // for i=1,...,k, combine b-coeffs a(.,i) with b-spline values stored in
            // dbiatx(.,m) to get value of (m-1)st derivative of i-th b-spline at x
            for i in 1..=k {
                let mut sum = 0.0;
                let jlow = i.max(m);
                for j in jlow..=k {
                    // sum = a(j,i)*dbiatx(j,m) + sum
                    sum += a[i][j] * dbiatx[m][j];
                }
                dbiatx[m][i] = sum;
            }
        }
    }
}

/// `bvalue(t, bcoef, n, k, x, jderiv)` (`bvalue.f`): the `jderiv`-th derivative at `x` of the
/// spline of order `k` with knots `t` (`n + k` of them) and B-spline coefficients `bcoef`,
/// continuous from the right; at the right end (`x == t(n + 1) == t(n + k)`) the value from
/// the left. 0 for `jderiv >= k`, and for an `x` outside the knots (where R warns "bvalue()
/// mflag != 0: should never happen!"; the callers pass no such `x`).
///
/// `i` is the Fortran's saved `i` (`data i/1/`): the knot interval of the last call, where
/// the search for this one starts.
pub(super) fn bvalue(
    t: &[f64],
    bcoef: &[f64],
    n: usize,
    k: usize,
    x: f64,
    jderiv: usize,
    i: &mut usize,
) -> f64 {
    const KMAX: usize = 20;
    let nk = n + k;
    let tt = |j: usize| t[j - 1];
    let mut aj = [0.0_f64; KMAX + 1];
    let mut dm = [0.0_f64; KMAX + 1];
    let mut dp = [0.0_f64; KMAX + 1];

    if jderiv >= k {
        return 0.0;
    }

    // find i s.t. 1 <= i < n+k and t(i) < t(i+1) and t(i) <= x < t(i+1)
    #[allow(clippy::float_cmp)] // the Fortran compares exactly
    if x != tt(n + 1) || tt(n + 1) != tt(nk) {
        let (left, mflag) = interv(t, nk, x, *i);
        *i = left;
        if mflag != 0 {
            // call rwarn('bvalue()  mflag != 0: should never happen!')
            return 0.0;
        }
    } else {
        *i = n;
    }
    let i = *i;

    // if k = 1 (and jderiv = 0), bvalue = bcoef(i).
    let km1 = k - 1;
    if km1 == 0 {
        return bcoef[i - 1];
    }

    // store the k b-spline coefficients relevant for the knot interval (t(i),t(i+1)) in
    // aj(1),...,aj(k) and compute dm(j) = x - t(i+1-j), dp(j) = t(i+j) - x, j=1,...,k-1.
    // set any of the aj not obtainable from input to zero. set any t.s not obtainable equal
    // to t(1) or to t(n+k) appropriately.
    let mut jcmin = 1;
    if i >= k {
        // imk = i - k >= 0
        for j in 1..=km1 {
            dm[j] = x - tt(i + 1 - j);
        }
    } else {
        // jcmin = 1 - imk
        jcmin = 1 + k - i;
        for j in 1..=i {
            dm[j] = x - tt(i + 1 - j);
        }
        for j in i..=km1 {
            aj[k - j] = 0.0;
            dm[j] = dm[i];
        }
    }

    let mut jcmax = k;
    if n >= i {
        // nmi = n - i >= 0
        for j in 1..=km1 {
            dp[j] = tt(i + j) - x;
        }
    } else {
        // jcmax = k + nmi
        jcmax = k + n - i;
        for j in 1..=jcmax {
            dp[j] = tt(i + j) - x;
        }
        for j in jcmax..=km1 {
            aj[j + 1] = 0.0;
            dp[j] = dp[jcmax];
        }
    }

    for jc in jcmin..=jcmax {
        // aj(jc) = bcoef(imk + jc)
        aj[jc] = bcoef[i + jc - k - 1];
    }

    // difference the coefficients jderiv times.
    for j in 1..=jderiv {
        let kmj = k - j;
        #[allow(clippy::cast_precision_loss)] // fkmj = dble(kmj), at most 3
        let fkmj = kmj as f64;
        let mut ilo = kmj;
        for jj in 1..=kmj {
            aj[jj] = ((aj[jj + 1] - aj[jj]) / (dm[ilo] + dp[jj])) * fkmj;
            ilo -= 1;
        }
    }

    // compute value at x in (t(i),t(i+1)) of jderiv-th derivative, given its relevant
    // b-spline coeffs in aj(1),...,aj(k-jderiv).
    if jderiv != km1 {
        for j in (jderiv + 1)..=km1 {
            let kmj = k - j;
            let mut ilo = kmj;
            for jj in 1..=kmj {
                aj[jj] = (aj[jj + 1] * dm[ilo] + aj[jj] * dp[jj]) / (dm[ilo] + dp[jj]);
                ilo -= 1;
            }
        }
    }
    aj[1]
}

/// The four non-zero diagonals of a symmetric banded matrix, each of length `nk`: element `i`
/// of diagonal `d` is the matrix's `(i, i + d)`.
pub(super) struct Bands {
    pub(super) d0: Vec<f64>,
    pub(super) d1: Vec<f64>,
    pub(super) d2: Vec<f64>,
    pub(super) d3: Vec<f64>,
}

impl Bands {
    fn zeros(nk: usize) -> Self {
        Self {
            d0: vec![0.0; nk],
            d1: vec![0.0; nk],
            d2: vec![0.0; nk],
            d3: vec![0.0; nk],
        }
    }
}

/// `sgram(sg0, sg1, sg2, sg3, tb, nb)` (`sgram.f`): the penalty matrix SIGMA, whose `(i, j)`
/// element is the integral of `B''(i, .) B''(j, .)` over the knots `tb`, as its four upper
/// diagonals. On each knot interval the second derivatives are linear; the integral of their
/// product takes the Fortran's `.3330d0` for a third.
///
/// The first four knots are equal (`smooth.spline` repeats the first `x` three times), so
/// `interv` gives `ileft >= 4` for every knot and the Fortran's branches for `ileft` 3, 2 and
/// 1 are not reached; they are not ported.
pub(super) fn sgram(tb: &[f64], nb: usize) -> Bands {
    let t = |i: usize| tb[i - 1];
    // Initialise the sigma vectors
    let mut sg = Bands::zeros(nb);
    let mut st = Bsplvb::new();
    let mut work = [[0.0; K + 1]; K + 1];
    let mut vnikx = [[0.0; K + 1]; K + 1];
    let mut yw1 = [0.0_f64; K + 1];
    let mut yw2 = [0.0_f64; K + 1];

    let mut ileft = 1;
    for i in 1..=nb {
        // Calculate a linear approximation to the second derivative of the non-zero
        // B-splines over the interval [tb(i),tb(i+1)].
        ileft = interv(tb, nb + 1, t(i), ileft).0;
        debug_assert!(ileft >= 4, "sgram: the first four knots must be equal");

        // Left end second derivatives
        st.bsplvd(tb, t(i), ileft, &mut work, &mut vnikx, 3);
        // Put values into yw1
        for ii in 1..=4 {
            yw1[ii] = vnikx[3][ii];
        }

        // Right end second derivatives
        st.bsplvd(tb, t(i + 1), ileft, &mut work, &mut vnikx, 3);
        // Slope*(length of interval) in Linear Approximation to B''
        for ii in 1..=4 {
            yw2[ii] = vnikx[3][ii] - yw1[ii];
        }

        // Calculate Contributions to the sigma vectors
        let wpt = t(i + 1) - t(i);
        // wpt*(yw1(ii)*yw1(jj) + (yw2(ii)*yw1(jj) + yw2(jj)*yw1(ii))*0.5d0
        //      + yw2(ii)*yw2(jj)*0.3330d0)
        let term = |ii: usize, jj: usize| {
            wpt * (yw1[ii] * yw1[jj]
                + (yw2[ii] * yw1[jj] + yw2[jj] * yw1[ii]) * 0.5
                + yw2[ii] * yw2[jj] * 0.3330)
        };
        // if(ileft.ge.4)
        for ii in 1..=4 {
            // sg0(ileft-4+ii), then sg1, sg2 and sg3 of the same index where jj <= 4
            let at = ileft - 4 + ii - 1;
            sg.d0[at] += term(ii, ii);
            if ii <= 3 {
                sg.d1[at] += term(ii, ii + 1);
            }
            if ii <= 2 {
                sg.d2[at] += term(ii, ii + 2);
            }
            if ii == 1 {
                sg.d3[at] += term(ii, ii + 3);
            }
        }
    }
    sg
}

/// `stxwx(x, z, w, k, xknot, n, y, hs0, hs1, hs2, hs3)` (`stxwx.f`): `X' W^2 z` (returned
/// first) and the four upper diagonals of `X' W^2 X`, for the B-spline design matrix `X` of
/// the points `x` on the knots `xknot`; `w` holds the square roots of the weights.
pub(super) fn stxwx(
    x: &[f64],
    z: &[f64],
    w: &[f64],
    k: usize,
    xknot: &[f64],
    n: usize,
) -> (Vec<f64>, Bands) {
    // Initialise the output vectors
    let mut y = vec![0.0_f64; n];
    let mut hs = Bands::zeros(n);
    let mut st = Bsplvb::new();
    let mut work = [[0.0; K + 1]; K + 1];
    let mut vnikx = [[0.0; K + 1]; K + 1];

    // Compute X' W^2 X -> hs0,hs1,hs2,hs3 and X' W^2 Z -> y
    let mut ileft = 1;
    let eps = 0.1e-9;
    for i in 0..k {
        let (left, mflag) = interv(xknot, n + 1, x[i], ileft);
        ileft = left;
        if mflag == 1 {
            if x[i] <= xknot[ileft - 1] + eps {
                ileft -= 1;
            } else {
                return (y, hs);
            }
        }
        st.bsplvd(xknot, x[i], ileft, &mut work, &mut vnikx, 1);
        let v = vnikx[1];
        // w(i)**2
        let w2 = w[i] * w[i];

        // j = ileft-4+1
        let j = ileft - 4;
        y[j] += w2 * z[i] * v[1];
        hs.d0[j] += w2 * (v[1] * v[1]);
        hs.d1[j] += w2 * v[1] * v[2];
        hs.d2[j] += w2 * v[1] * v[3];
        hs.d3[j] += w2 * v[1] * v[4];
        // j = ileft-4+2
        let j = ileft - 4 + 1;
        y[j] += w2 * z[i] * v[2];
        hs.d0[j] += w2 * (v[2] * v[2]);
        hs.d1[j] += w2 * v[2] * v[3];
        hs.d2[j] += w2 * v[2] * v[4];
        // j = ileft-4+3
        let j = ileft - 4 + 2;
        y[j] += w2 * z[i] * v[3];
        hs.d0[j] += w2 * (v[3] * v[3]);
        hs.d1[j] += w2 * v[3] * v[4];
        // j = ileft-4+4
        let j = ileft - 4 + 3;
        y[j] += w2 * z[i] * v[4];
        hs.d0[j] += w2 * (v[4] * v[4]);
    }
    (y, hs)
}

/// A banded matrix as LINPACK stores it, for three diagonals above the main one: `abd[j -
/// 1][r - 1]` is the Fortran's `abd(r, j)`, and row 4 the main diagonal.
type Banded = Vec<[f64; 4]>;

/// LINPACK's `dpbfa(abd, lda, n, m, info)` (`src/appl/dpbfa.f`) for `m = 3`: the Cholesky
/// factor `R` (`A = R'R`) of a symmetric positive definite band matrix, in place. Returns
/// `info`: 0, or the order of the leading minor that is not positive definite.
fn dpbfa(abd: &mut Banded, n: usize) -> usize {
    const M: usize = 3;
    for j in 1..=n {
        let mut s = 0.0;
        let mut ik = M + 1;
        let mut jk = j.saturating_sub(M).max(1);
        // mu = max(m+2-j,1)
        let mu = (M + 2).saturating_sub(j).max(1);
        for k in mu..=M {
            // t = abd(k,j) - ddot(k-mu,abd(ik,jk),1,abd(mu,j),1)
            let len = k - mu;
            let column_jk = abd[jk - 1];
            let column_j = abd[j - 1];
            let mut t = abd[j - 1][k - 1]
                - ddot(
                    &column_jk[ik - 1..ik - 1 + len],
                    &column_j[mu - 1..mu - 1 + len],
                );
            t /= abd[jk - 1][M];
            abd[j - 1][k - 1] = t;
            s += t * t;
            ik -= 1;
            jk += 1;
        }
        s = abd[j - 1][M] - s;
        // ......exit
        if s <= 0.0 {
            return j;
        }
        abd[j - 1][M] = s.sqrt();
    }
    0
}

/// LINPACK's `dpbsl(abd, lda, n, m, b)` (`src/appl/dpbsl.f`) for `m = 3`: solves `A x = b`
/// with the factor of [`dpbfa`], in place.
fn dpbsl(abd: &Banded, n: usize, b: &mut [f64]) {
    const M: usize = 3;
    // solve trans(r)*y = b
    for k in 1..=n {
        let lm = (k - 1).min(M);
        let la = M + 1 - lm;
        let lb = k - lm;
        let t = ddot(&abd[k - 1][la - 1..la - 1 + lm], &b[lb - 1..lb - 1 + lm]);
        b[k - 1] = (b[k - 1] - t) / abd[k - 1][M];
    }
    // solve r*x = y
    for kb in 1..=n {
        let k = n + 1 - kb;
        let lm = (k - 1).min(M);
        let la = M + 1 - lm;
        let lb = k - lm;
        b[k - 1] /= abd[k - 1][M];
        let t = -b[k - 1];
        daxpy(
            t,
            &abd[k - 1][la - 1..la - 1 + lm],
            &mut b[lb - 1..lb - 1 + lm],
        );
    }
}

/// `sinerp(abd, ld4, nk, p1ip, p2ip, ldnk, 0)` (`sinerp.f`), pass 1: the inner products
/// between the columns of `R^-1` that lie within the band, where `R` is the factor in `abd`
/// (Elden's trick). `p1ip` has `abd`'s layout.
fn sinerp(abd: &Banded, nk: usize) -> Banded {
    let abd = |r: usize, j: usize| abd[j - 1][r - 1];
    let mut p1ip: Banded = vec![[0.0; 4]; nk];
    let (mut c1, mut c2, mut c3) = (0.0_f64, 0.0_f64, 0.0_f64);
    let mut wjm3 = [0.0_f64; 3];
    let mut wjm2 = [0.0_f64; 2];
    let mut wjm1 = [0.0_f64; 1];
    for i in 1..=nk {
        let j = nk - i + 1;
        let c0 = 1.0 / abd(4, j);
        if j + 3 <= nk {
            c1 = abd(1, j + 3) * c0;
            c2 = abd(2, j + 2) * c0;
            c3 = abd(3, j + 1) * c0;
        } else if j + 2 == nk {
            c1 = 0.0;
            c2 = abd(2, j + 2) * c0;
            c3 = abd(3, j + 1) * c0;
        } else if j + 1 == nk {
            c1 = 0.0;
            c2 = 0.0;
            c3 = abd(3, j + 1) * c0;
        } else if j == nk {
            c1 = 0.0;
            c2 = 0.0;
            c3 = 0.0;
        }
        let p = &mut p1ip[j - 1];
        p[0] = 0.0 - (c1 * wjm3[0] + c2 * wjm3[1] + c3 * wjm3[2]);
        p[1] = 0.0 - (c1 * wjm3[1] + c2 * wjm2[0] + c3 * wjm2[1]);
        p[2] = 0.0 - (c1 * wjm3[2] + c2 * wjm2[1] + c3 * wjm1[0]);
        // c0**2 + c1**2*wjm3(1) + 2d0*c1*c2*wjm3(2) + 2d0*c1*c3*wjm3(3) + c2**2*wjm2(1)
        //   + 2d0*c2*c3*wjm2(2) + c3**2*wjm1(1)
        p[3] = c0 * c0
            + (c1 * c1) * wjm3[0]
            + 2.0 * c1 * c2 * wjm3[1]
            + 2.0 * c1 * c3 * wjm3[2]
            + (c2 * c2) * wjm2[0]
            + 2.0 * c2 * c3 * wjm2[1]
            + (c3 * c3) * wjm1[0];
        wjm3[0] = wjm2[0];
        wjm3[1] = wjm2[1];
        wjm3[2] = p[1];
        wjm2[0] = wjm1[0];
        wjm2[1] = p[2];
        wjm1[0] = p[3];
    }
    p1ip
}

/// What [`sslvrg`] computes for one `lambda`.
struct Sslvrg {
    /// The B-spline coefficients; `X'Wy`, unsolved, when `info` is not 0.
    coef: Vec<f64>,
    /// The smooth at the data points; zeros when `info` is not 0.
    sz: Vec<f64>,
    /// The leverages; zeros when `info` is not 0.
    lev: Vec<f64>,
    /// The generalised cross-validation criterion; 0 when `info` is not 0.
    crit: f64,
    /// `dpbfa`'s `info`.
    info: usize,
}

/// `sslvrg(penalt, dofoff, x, y, w, ssw, n, knot, nk, coef, sz, lev, crit, icrit, lambda, xwy,
/// hs0, ..., sg0, ..., abd, p1ip, p2ip, ld4, ldnk, info)` (`sslvrg.f`) for `icrit = 1`: the
/// smoothing spline for the smoothing parameter `lambda`, its leverages and the generalised
/// cross-validation criterion. The other criteria (ordinary cross-validation, matching `df`)
/// are for `smooth.spline(cv = TRUE)` and `df = `, which are not ported.
#[allow(clippy::too_many_arguments)] // the Fortran's arguments
fn sslvrg(
    penalt: f64,
    dofoff: f64,
    x: &[f64],
    y: &[f64],
    w: &[f64],
    ssw: f64,
    n: usize,
    knot: &[f64],
    nk: usize,
    lambda: f64,
    xwy: &[f64],
    hs: &Bands,
    sg: &Bands,
) -> Sslvrg {
    let mut ileft = 1;
    let eps = 1e-11;

    // compute the coefficients coef() of estimated smooth
    let mut coef = xwy.to_vec();
    // R passes scratch = double(...): the elements of abd that are not set are 0
    let mut abd: Banded = vec![[0.0; 4]; nk];
    for i in 1..=nk {
        // abd(4,i) = hs0(i)+lambda*sg0(i)
        abd[i - 1][3] = hs.d0[i - 1] + lambda * sg.d0[i - 1];
    }
    for i in 1..nk {
        // abd(3,i+1) = hs1(i)+lambda*sg1(i)
        abd[i][2] = hs.d1[i - 1] + lambda * sg.d1[i - 1];
    }
    for i in 1..nk - 1 {
        // abd(2,i+2) = hs2(i)+lambda*sg2(i)
        abd[i + 1][1] = hs.d2[i - 1] + lambda * sg.d2[i - 1];
    }
    for i in 1..nk - 2 {
        // abd(1,i+3) = hs3(i)+lambda*sg3(i)
        abd[i + 2][0] = hs.d3[i - 1] + lambda * sg.d3[i - 1];
    }

    let mut sz = vec![0.0_f64; n];
    let mut lev = vec![0.0_f64; n];
    // factorize banded matrix abd (into upper triangular):
    let info = dpbfa(&mut abd, nk);
    if info != 0 {
        // matrix could not be factorized -> ier := info
        return Sslvrg {
            coef,
            sz,
            lev,
            crit: 0.0,
            info,
        };
    }
    // solve linear system (from factorized abd):
    dpbsl(&abd, nk, &mut coef);

    // Value of smooth at the data points
    let mut i_saved = 1;
    for i in 0..n {
        let xv = x[i];
        sz[i] = bvalue(knot, &coef, nk, K, xv, 0, &mut i_saved);
    }

    // Compute the criterion function if requested (icrit > 0): Get Leverages First
    let p1ip = sinerp(&abd, nk);
    let p1ip = |r: usize, j: usize| p1ip[j - 1][r - 1];
    let mut st = Bsplvb::new();
    let mut work = [[0.0; K + 1]; K + 1];
    let mut vnikx = [[0.0; K + 1]; K + 1];
    for i in 0..n {
        let mut xv = x[i];
        let (left, mflag) = interv(knot, nk + 1, xv, ileft);
        ileft = left;
        if mflag == -1 {
            ileft = 4;
            xv = knot[4 - 1] + eps;
        } else if mflag == 1 {
            ileft = nk;
            xv = knot[nk] - eps; // knot(nk+1) - eps
        }
        let j = ileft - 3;
        st.bsplvd(knot, xv, ileft, &mut work, &mut vnikx, 1);
        let b0 = vnikx[1][1];
        let b1 = vnikx[1][2];
        let b2 = vnikx[1][3];
        let b3 = vnikx[1][4];
        lev[i] = (p1ip(4, j) * (b0 * b0)
            + 2.0 * p1ip(3, j) * b0 * b1
            + 2.0 * p1ip(2, j) * b0 * b2
            + 2.0 * p1ip(1, j) * b0 * b3
            + p1ip(4, j + 1) * (b1 * b1)
            + 2.0 * p1ip(3, j + 1) * b1 * b2
            + 2.0 * p1ip(2, j + 1) * b1 * b3
            + p1ip(4, j + 2) * (b2 * b2)
            + 2.0 * p1ip(3, j + 2) * b2 * b3
            + p1ip(4, j + 3) * (b3 * b3))
            * (w[i] * w[i]);
    }

    // Evaluate Criterion: Generalized CV (icrit .eq. 1)
    let mut df = 0.0;
    let mut rss = ssw;
    let mut sumw = 0.0;
    // w(i) are sqrt( wt[i] ) weights scaled in ../R/smspline.R such that sumw = number of
    // observations with w(i) > 0
    for i in 0..n {
        // rss = rss + ((y(i)-sz(i))*w(i))**2
        let r = (y[i] - sz[i]) * w[i];
        rss += r * r;
        df += lev[i];
        sumw += w[i] * w[i];
    }
    // crit = (rss/sumw)/((1d0-(dofoff + penalt*df)/sumw)**2)
    let d = 1.0 - (dofoff + penalt * df) / sumw;
    let crit = (rss / sumw) / (d * d);

    Sslvrg {
        coef,
        sz,
        lev,
        crit,
        info,
    }
}

/// What [`sbart`] returns: `rbart`'s outputs that `smooth.spline` reads.
pub(super) struct Sbart {
    /// `coef`: the B-spline coefficients (`X'Wy`, unsolved, when `ier` is not 0).
    pub(super) coef: Vec<f64>,
    /// `ty`: the smooth at the data points (zeros when `ier` is not 0).
    pub(super) ty: Vec<f64>,
    /// `lev`: the leverages (zeros when `ier` is not 0).
    pub(super) lev: Vec<f64>,
    /// `crit`: the generalised cross-validation criterion (0 when `ier` is not 0).
    pub(super) crit: f64,
    /// `parms[["low"]]`: `lambda`.
    pub(super) lambda: f64,
    /// `parms[["ratio"]]`: `tr(X'WX) / tr(SIGMA)`.
    pub(super) ratio: f64,
    /// `ier`: 0, or `dpbfa`'s `info` where the matrix could not be factorised.
    pub(super) ier: usize,
}

/// `rbart` (`qsbart.f`) and `sbart` (`sbart.c`) with `spar` supplied (`ispar = 1`, `isetup =
/// 0`) and the generalised cross-validation criterion (`icrit = 1`): the cubic smoothing
/// spline of the points `(xs, ys)` with weights `ws`, on the knots `knot` (`nk + 4` of them).
///
/// `lambda = ratio * R_pow(16., spar * 6. - 2.)`, with `ratio` the sum of `X'WX`'s main
/// diagonal over that of SIGMA's, both from the third element to the third from last.
/// `ws` is replaced by its square roots, as the C does.
#[allow(clippy::too_many_arguments)] // the C's arguments
pub(super) fn sbart(
    penalt: f64,
    dofoff: f64,
    xs: &[f64],
    ys: &[f64],
    ws: &mut [f64],
    ssw: f64,
    n: usize,
    knot: &[f64],
    nk: usize,
    spar: f64,
) -> Sbart {
    // trevor fixed this 4/19/88: sbart, i.e. stxwx() and sslvrg(), use the square of the
    // weights; the following rectifies that
    for w in ws.iter_mut() {
        if *w > 0.0 {
            *w = w.sqrt();
        }
    }

    // SIGMA[i,j] := Int B''(i,t) B''(j,t) dt {B(k,.) = k-th B-spline}
    let sg = sgram(knot, nk);
    let (xwy, hs) = stxwx(xs, ys, ws, n, knot, nk);
    // Compute ratio := tr(X' W X) / tr(SIGMA)
    let (mut t1, mut t2) = (0.0_f64, 0.0_f64);
    // for (i = 3 - 1; i < (*nk - 3); ++i)
    for i in 2..nk - 3 {
        t1 += hs.d0[i];
        t2 += sg.d0[i];
    }
    let ratio = t1 / t2;

    // SSPLINE_COMP(*spar): *lspar = ratio * R_pow(16., (_SPAR_) * 6. - 2.)
    let lspar = ratio * rnum::pow(16.0, spar * 6.0 - 2.0);
    let fit = sslvrg(
        penalt, dofoff, xs, ys, ws, ssw, n, knot, nk, lspar, &xwy, &hs, &sg,
    );
    Sbart {
        coef: fit.coef,
        ty: fit.sz,
        lev: fit.lev,
        crit: fit.crit,
        lambda: lspar,
        ratio,
        ier: fit.info,
    }
}

#[cfg(test)]
mod tests {
    #![allow(clippy::float_cmp)]

    use super::*;

    #[test]
    fn interv_finds_the_interval_from_any_start() {
        let xt = [0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0];
        let n = xt.len();
        for ilo in 0..=n + 3 {
            assert_eq!(interv(&xt, n, -0.1, ilo), (0, -1), "ilo {ilo}");
            assert_eq!(interv(&xt, n, 0.0, ilo), (4, 0), "ilo {ilo}");
            assert_eq!(interv(&xt, n, 0.1, ilo), (4, 0), "ilo {ilo}");
            assert_eq!(interv(&xt, n, 0.25, ilo), (5, 0), "ilo {ilo}");
            // a repeated knot: the last of them
            assert_eq!(interv(&xt, n, 0.5, ilo), (7, 0), "ilo {ilo}");
            assert_eq!(interv(&xt, n, 0.99, ilo), (8, 0), "ilo {ilo}");
            // at and beyond the last knot: n, with mflag 1
            assert_eq!(interv(&xt, n, 1.0, ilo), (n, 1), "ilo {ilo}");
            assert_eq!(interv(&xt, n, 2.0, ilo), (n, 1), "ilo {ilo}");
        }
        assert_eq!(interv(&[], 0, 1.0, 1), (0, 0));
        assert_eq!(interv(&[1.0], 1, 0.5, 1), (0, -1));
        assert_eq!(interv(&[1.0], 1, 1.0, 1), (1, 1));
    }

    /// Uniform knots 0, 1, 2, ...: the cubic B-spline is 1/6, 2/3, 1/6 at its inner knots, and
    /// its derivatives there are -1/2, 0, 1/2 and 1, -2, 1.
    #[test]
    fn bsplvd_gives_the_uniform_cubic_b_spline_by_hand() {
        let t: Vec<f64> = (0..12).map(f64::from).collect();
        let mut st = Bsplvb::new();
        let mut a = [[0.0; K + 1]; K + 1];
        let mut d = [[0.0; K + 1]; K + 1];
        // at the knot t(5) = 4, on the interval (t(5), t(6))
        st.bsplvd(&t, 4.0, 5, &mut a, &mut d, 3);
        let close = |a: f64, b: f64| (a - b).abs() < 1e-15;
        let want = [
            [1.0 / 6.0, 2.0 / 3.0, 1.0 / 6.0, 0.0],
            [-0.5, 0.0, 0.5, 0.0],
            [1.0, -2.0, 1.0, 0.0],
        ];
        for (m, row) in want.iter().enumerate() {
            for (i, &value) in row.iter().enumerate() {
                assert!(close(d[m + 1][i + 1], value), "derivative {m}, spline {i}");
            }
        }
        // values only (nderiv = 1), in the middle of the interval: 1/48, 23/48, 23/48, 1/48
        st.bsplvd(&t, 4.5, 5, &mut a, &mut d, 1);
        for (i, want) in [1.0, 23.0, 23.0, 1.0].into_iter().enumerate() {
            assert!(close(d[1][i + 1], want / 48.0));
        }
        // the B-splines sum to 1
        assert!(close(d[1][1] + d[1][2] + d[1][3] + d[1][4], 1.0));
    }

    /// With every coefficient 1 the spline is 1 (the B-splines sum to 1) and its derivatives 0;
    /// with the coefficients of a straight line (the knot averages) it is the line.
    #[test]
    fn bvalue_reproduces_constants_and_lines() {
        let knot = [0.0, 0.0, 0.0, 0.0, 0.25, 0.5, 0.75, 1.0, 1.0, 1.0, 1.0];
        let nk = knot.len() - 4;
        let ones = vec![1.0; nk];
        // the coefficient of B-spline i for f(x) = x: (t(i+1) + t(i+2) + t(i+3)) / 3
        let line: Vec<f64> = (0..nk)
            .map(|i| (knot[i + 1] + knot[i + 2] + knot[i + 3]) / 3.0)
            .collect();
        let mut i = 1;
        for x in [0.0, 0.1, 0.25, 0.6, 0.75, 0.99, 1.0] {
            assert!((bvalue(&knot, &ones, nk, 4, x, 0, &mut i) - 1.0).abs() < 1e-15);
            assert!(bvalue(&knot, &ones, nk, 4, x, 1, &mut i).abs() < 1e-14);
            assert!((bvalue(&knot, &line, nk, 4, x, 0, &mut i) - x).abs() < 1e-15);
            assert!((bvalue(&knot, &line, nk, 4, x, 1, &mut i) - 1.0).abs() < 1e-14);
            assert!(bvalue(&knot, &line, nk, 4, x, 2, &mut i).abs() < 1e-12);
            // jderiv >= k
            assert_eq!(bvalue(&knot, &line, nk, 4, x, 4, &mut i), 0.0);
        }
        // at the right end the interval is the last one (i = n), not beyond it
        assert_eq!(i, nk);
        // outside the knots: 0 (R warns; smooth.spline's callers never ask)
        assert_eq!(bvalue(&knot, &ones, nk, 4, -0.5, 0, &mut i), 0.0);
        assert_eq!(bvalue(&knot, &ones, nk, 4, 1.5, 0, &mut i), 0.0);
    }

    /// A 5 x 5 band matrix by hand: `A = R'R` with `R` the bidiagonal matrix of 2s on the
    /// diagonal and 1s above it.
    #[test]
    fn dpbfa_and_dpbsl_factor_and_solve_a_band_matrix() {
        let n = 5;
        // A: diagonal 4, 5, 5, 5, 5; first off-diagonal 2
        let mut abd: Banded = (0..n)
            .map(|j| {
                [
                    0.0,
                    0.0,
                    if j > 0 { 2.0 } else { 0.0 },
                    if j > 0 { 5.0 } else { 4.0 },
                ]
            })
            .collect();
        assert_eq!(dpbfa(&mut abd, n), 0);
        for (j, column) in abd.iter().enumerate() {
            assert_eq!(column[3], 2.0);
            assert_eq!(column[2], if j > 0 { 1.0 } else { 0.0 });
        }
        // A x = b for x = 1, 2, 3, 4, 5
        let mut b = [8.0, 18.0, 27.0, 36.0, 33.0];
        dpbsl(&abd, n, &mut b);
        assert_eq!(b, [1.0, 2.0, 3.0, 4.0, 5.0]);

        // not positive definite: the second leading minor
        let mut abd: Banded = vec![[0.0, 0.0, 2.0, 1.0]; 3];
        assert_eq!(dpbfa(&mut abd, 3), 2);
    }
}
