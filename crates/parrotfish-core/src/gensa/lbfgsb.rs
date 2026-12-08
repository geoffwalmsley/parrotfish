//! L-BFGS-B, as GenSA 1.1.15 runs it for its local search.
//!
//! A port of `Utils::setulb` and the routines it calls in GenSA's `src/Utils.cpp` (a C
//! translation of L-BFGS-B 2.1 by Zhu, Byrd, Lu and Nocedal, as R's `src/appl/lbfgsb.c`), with
//! R's LINPACK `dpofa` (with R's tolerance, `src/appl/dpofa.f`) and `dtrsl`
//! (`src/appl/dtrsl.f`), and the BLAS `ddot`, `dcopy`, `dscal` and `daxpy` it calls. Only what
//! GenSA uses is kept: every variable bounded on both sides (`nbd = 2`), no printing
//! (`iprint = -1`), no timing.
//!
//! The arithmetic follows the C line for line, in its order of operations, with its 1-based
//! indices: vectors carry an unused element 0, and `m(i, j)` addresses column-major matrices as
//! the C's `a[i + j * a_dim1]` after its offset adjustment. The reverse-communication interface
//! is kept too: [`Lbfgsb::setulb`] returns to the caller to evaluate the function and its
//! gradient (`Task::FgStart`, `Task::FgLnsrch`) or after each iteration (`Task::NewX`), exactly
//! where the C returns, so GenSA's count of calls (`itSoftMax`) stops it at the same point.

// The C's indexed loops, exact comparisons (`stp == 1.`, `gd >= 0.`) and constants are kept
// as written, so the port reads side by side with it.
#![allow(
    clippy::needless_range_loop,
    clippy::float_cmp,
    clippy::excessive_precision
)]

/// What [`Lbfgsb::setulb`] asks of its caller, or why it stopped (the C's `task` string).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub(crate) enum Task {
    /// `"START"`: the first call.
    Start,
    /// `"FG_START"`: evaluate f and g at x, the starting point.
    FgStart,
    /// `"FG_LNSRCH"`: evaluate f and g at x, a point of the line search.
    FgLnsrch,
    /// `"NEW_X"`: an iteration is complete.
    NewX,
    /// `"CONVERGENCE: NORM OF PROJECTED GRADIENT <= PGTOL"`.
    ConvergenceGradient,
    /// `"CONVERGENCE: REL_REDUCTION_OF_F <= FACTR*EPSMCH"`.
    ConvergenceReduction,
    /// `"ERROR: ABNORMAL_TERMINATION_IN_LNSRCH"`.
    AbnormalLineSearch,
    /// `"RESTART_FROM_LNSRCH"` (set inside an iteration, never returned).
    RestartFromLineSearch,
    /// `"ERROR: ..."` from `errclb`: invalid input.
    InputError,
}

/// The line search's `task` (`csave`): `"START"`, `"FG"`, `"CONVERGENCE"`, `"WARNING: ..."`
/// or `"ERROR: ..."`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum LineTask {
    Start,
    Fg,
    Convergence,
    Warning,
    Error,
    /// GenSA's `setulb` resets `csave` to `""` on every call; `dcsrch` only tests it for
    /// `"START"`, so this behaves as any other value.
    Empty,
}

/// The saved state of `dcsrch` (its `isave` and `dsave`).
#[derive(Debug, Clone, Default)]
struct Dcsrch {
    brackt: bool,
    stage: i32,
    ginit: f64,
    gtest: f64,
    gx: f64,
    gy: f64,
    finit: f64,
    fx: f64,
    fy: f64,
    stx: f64,
    sty: f64,
    stmin: f64,
    stmax: f64,
    width: f64,
    width1: f64,
}

/// 0-based position of element (i, j), 1-based, of a column-major matrix with leading
/// dimension `ld`: the C's `a[i + j * a_dim1]` after `a -= 1 + a_dim1`.
#[inline]
fn m(i: usize, j: usize, ld: usize) -> usize {
    (i - 1) + (j - 1) * ld
}

/// BLAS `ddot`: `sum(x[xo + k] * y[yo + k])`, k = 0..n, accumulated left to right (the
/// reference BLAS unrolls by 5 without changing the order; OpenBLAS's kernels sum short
/// vectors in order too).
fn ddot(n: usize, x: &[f64], xo: usize, y: &[f64], yo: usize) -> f64 {
    let mut s = 0.0;
    for k in 0..n {
        s += x[xo + k] * y[yo + k];
    }
    s
}

/// BLAS `daxpy`: `y[yo + k] += a * x[xo + k]`, without a fused multiply-add.
fn daxpy(n: usize, a: f64, x: &[f64], xo: usize, y: &mut [f64], yo: usize) {
    if a == 0.0 {
        return; // the reference BLAS returns at once when da == 0
    }
    for k in 0..n {
        y[yo + k] += a * x[xo + k];
    }
}

/// LINPACK `dpofa` as R modified it (2002-05-20): the Cholesky factor of the upper triangle
/// of the n x n matrix at `a[o..]` (leading dimension `lda`), stopping with `info = j` when
/// `s <= 1e-14 * |a(j,j)|`.
fn dpofa(a: &mut [f64], o: usize, lda: usize, n: usize) -> i32 {
    const EPS: f64 = 1e-14;
    let at = |i: usize, j: usize| o + m(i, j, lda);
    for j in 1..=n {
        let mut s = 0.0;
        for k in 1..j {
            let mut t = a[at(k, j)] - ddot(k - 1, a, at(1, k), a, at(1, j));
            t /= a[at(k, k)];
            a[at(k, j)] = t;
            s += t * t;
        }
        s = a[at(j, j)] - s;
        if s <= EPS * a[at(j, j)].abs() {
            return i32::try_from(j).unwrap_or(i32::MAX);
        }
        a[at(j, j)] = s.sqrt();
    }
    0
}

/// LINPACK `dtrsl` for an upper triangular `t` (n x n at `t[o..]`, leading dimension `ldt`):
/// `job = 1` solves `t * x = b`, `job = 11` solves `trans(t) * x = b`, overwriting `b`
/// (1-based, `b[1..=n]`). Returns `info`: the first zero on the diagonal, or 0.
fn dtrsl(t: &[f64], o: usize, ldt: usize, n: usize, b: &mut [f64], job: u32) -> i32 {
    let at = |i: usize, j: usize| o + m(i, j, ldt);
    for info in 1..=n {
        if t[at(info, info)] == 0.0 {
            return i32::try_from(info).unwrap_or(i32::MAX);
        }
    }
    match job {
        // Case 2 (job = 01): t * x = b, t upper triangular.
        1 => {
            b[n] /= t[at(n, n)];
            for jj in 2..=n {
                let j = n - jj + 1;
                let temp = -b[j + 1];
                // daxpy(j, temp, t(1, j+1), 1, b(1), 1)
                if temp != 0.0 {
                    for k in 1..=j {
                        b[k] += temp * t[at(k, j + 1)];
                    }
                }
                b[j] /= t[at(j, j)];
            }
        }
        // Case 4 (job = 11): trans(t) * x = b.
        11 => {
            b[1] /= t[at(1, 1)];
            for j in 2..=n {
                let mut s = 0.0;
                for k in 1..j {
                    s += t[at(k, j)] * b[k];
                }
                b[j] -= s;
                b[j] /= t[at(j, j)];
            }
        }
        _ => unreachable!("dtrsl job {job} is not used"),
    }
    0
}

/// L-BFGS-B's state between calls of [`Lbfgsb::setulb`]: the workspace (`wa`, `iwa`) and what
/// `mainlb` saves in `lsave`, `isave` and `dsave`, with GenSA's settings.
#[derive(Debug, Clone)]
pub(crate) struct Lbfgsb {
    n: usize,
    /// Number of corrections kept (GenSA: 5).
    mm: usize,
    factr: f64,
    pgtol: f64,
    /// Bounds, 1-based.
    l: Vec<f64>,
    u: Vec<f64>,
    nbd: Vec<i32>,
    /// x, g, 1-based copies of the caller's.
    x: Vec<f64>,
    g: Vec<f64>,
    // workspace
    ws: Vec<f64>,
    wy: Vec<f64>,
    sy: Vec<f64>,
    ss: Vec<f64>,
    wt: Vec<f64>,
    wn: Vec<f64>,
    snd: Vec<f64>,
    z: Vec<f64>,
    r: Vec<f64>,
    d: Vec<f64>,
    t: Vec<f64>,
    wa: Vec<f64>,
    indx: Vec<usize>,
    iwhere: Vec<i32>,
    indx2: Vec<usize>,
    // lsave
    prjctd: bool,
    cnstnd: bool,
    boxed: bool,
    updatd: bool,
    // isave
    nintol: i32,
    iback: i32,
    nskip: i32,
    head: usize,
    col: usize,
    itail: usize,
    iter: i32,
    iupdat: usize,
    nint: i32,
    nfgv: i32,
    info: i32,
    ifun: i32,
    iword: i32,
    nfree: usize,
    nact: usize,
    ileave: usize,
    nenter: usize,
    // dsave
    theta: f64,
    fold: f64,
    tol: f64,
    dnorm: f64,
    epsmch: f64,
    gd: f64,
    stpmx: f64,
    sbgnrm: f64,
    stp: f64,
    gdold: f64,
    dtd: f64,
    // the line search
    csave: LineTask,
    ls: Dcsrch,
    task: Task,
}

/// Where `mainlb` goes next (its labels).
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
enum Label {
    L111,
    L222,
    L333,
    L444,
    L555,
    L666,
    L777,
    Return,
}

impl Lbfgsb {
    /// A new problem with bounds `l <= x <= u` (0-based slices of length n), `m` corrections,
    /// and the stopping tolerances `factr` and `pgtol`. Every variable has both bounds
    /// (`nbd = 2`), as in GenSA's `smoothSearch`.
    pub(crate) fn new(l: &[f64], u: &[f64], mm: usize, factr: f64, pgtol: f64) -> Self {
        let n = l.len();
        let one_based = |v: &[f64]| std::iter::once(0.0).chain(v.iter().copied()).collect();
        Lbfgsb {
            n,
            mm,
            factr,
            pgtol,
            l: one_based(l),
            u: one_based(u),
            nbd: vec![2; n + 1],
            x: vec![0.0; n + 1],
            g: vec![0.0; n + 1],
            ws: vec![0.0; n * mm],
            wy: vec![0.0; n * mm],
            sy: vec![0.0; mm * mm],
            ss: vec![0.0; mm * mm],
            wt: vec![0.0; mm * mm],
            wn: vec![0.0; 4 * mm * mm],
            snd: vec![0.0; 4 * mm * mm],
            z: vec![0.0; n + 1],
            r: vec![0.0; n + 1],
            d: vec![0.0; n + 1],
            t: vec![0.0; n + 1],
            wa: vec![0.0; 8 * mm + 1],
            indx: vec![0; n + 1],
            iwhere: vec![0; n + 1],
            indx2: vec![0; n + 1],
            prjctd: false,
            cnstnd: false,
            boxed: false,
            updatd: false,
            nintol: 0,
            iback: 0,
            nskip: 0,
            head: 1,
            col: 0,
            itail: 0,
            iter: 0,
            iupdat: 0,
            nint: 0,
            nfgv: 0,
            info: 0,
            ifun: 0,
            iword: 0,
            nfree: n,
            nact: 0,
            ileave: 0,
            nenter: 0,
            theta: 1.0,
            fold: 0.0,
            tol: 0.0,
            dnorm: 0.0,
            epsmch: f64::EPSILON,
            gd: 0.0,
            stpmx: 0.0,
            sbgnrm: 0.0,
            stp: 0.0,
            gdold: 0.0,
            dtd: 0.0,
            csave: LineTask::Empty,
            ls: Dcsrch::default(),
            task: Task::Start,
        }
    }

    /// `setulb`: one step of the reverse-communication loop. `x` and `g` are 0-based, length
    /// n; `f` and `g` must hold the function and gradient at `x` when the previous call asked
    /// for them. Returns the new task.
    pub(crate) fn setulb(&mut self, x: &mut [f64], f: &mut f64, g: &mut [f64]) -> Task {
        // GenSA's setulb resets csave to "" on every call.
        self.csave = LineTask::Empty;
        self.x[1..].copy_from_slice(x);
        self.g[1..].copy_from_slice(g);
        self.mainlb(f);
        x.copy_from_slice(&self.x[1..]);
        g.copy_from_slice(&self.g[1..]);
        self.task
    }

    /// Resets the limited-memory matrix: `info = 0; col = 0; head = 1; theta = 1.; iupdat =
    /// 0; updatd = FALSE_;`
    fn refresh(&mut self) {
        self.info = 0;
        self.col = 0;
        self.head = 1;
        self.theta = 1.0;
        self.iupdat = 0;
        self.updatd = false;
    }

    /// `mainlb`.
    fn mainlb(&mut self, f: &mut f64) {
        let n = self.n;
        let mut label;
        let mut wrk = false;
        if self.task == Task::Start {
            self.epsmch = f64::EPSILON;
            self.fold = 0.0;
            self.dnorm = 0.0;
            self.gd = 0.0;
            self.sbgnrm = 0.0;
            self.stp = 0.0;
            self.stpmx = 0.0;
            self.gdold = 0.0;
            self.dtd = 0.0;
            self.col = 0;
            self.head = 1;
            self.theta = 1.0;
            self.iupdat = 0;
            self.updatd = false;
            self.iback = 0;
            self.itail = 0;
            self.ifun = 0;
            self.iword = 0;
            self.nact = 0;
            self.ileave = 0;
            self.nenter = 0;
            self.iter = 0;
            self.nfgv = 0;
            self.nint = 0;
            self.nintol = 0;
            self.nskip = 0;
            self.nfree = n;
            self.tol = self.factr * self.epsmch;
            self.info = 0;
            if self.errclb() {
                self.task = Task::InputError;
                return;
            }
            self.active();
            self.task = Task::FgStart;
            return;
        }
        label = match self.task {
            Task::FgLnsrch => Label::L666,
            Task::NewX => Label::L777,
            Task::FgStart => Label::L111,
            // GenSA never calls again after a stop.
            _ => return,
        };
        loop {
            match label {
                Label::L111 => {
                    self.nfgv = 1;
                    self.sbgnrm = self.projgr();
                    if self.sbgnrm <= self.pgtol {
                        self.task = Task::ConvergenceGradient;
                        label = Label::Return;
                        continue;
                    }
                    label = Label::L222;
                }
                Label::L222 => {
                    self.iword = -1;
                    if !self.cnstnd && self.col > 0 {
                        let (x, z) = (&self.x, &mut self.z);
                        z[1..=n].copy_from_slice(&x[1..=n]);
                        wrk = self.updatd;
                        self.nint = 0;
                        label = Label::L333;
                        continue;
                    }
                    self.info = self.cauchy();
                    if self.info != 0 {
                        self.refresh();
                        label = Label::L222;
                        continue;
                    }
                    self.nintol += self.nint;
                    wrk = self.freev();
                    self.nact = n - self.nfree;
                    label = Label::L333;
                }
                Label::L333 => {
                    if self.nfree == 0 || self.col == 0 {
                        label = Label::L555;
                        continue;
                    }
                    if wrk {
                        self.info = self.formk();
                    }
                    if self.info != 0 {
                        self.refresh();
                        label = Label::L222;
                        continue;
                    }
                    self.info = self.cmprlb();
                    if self.info != 0 {
                        label = Label::L444;
                        continue;
                    }
                    self.info = self.subsm();
                    label = Label::L444;
                }
                Label::L444 => {
                    if self.info != 0 {
                        self.refresh();
                        label = Label::L222;
                        continue;
                    }
                    label = Label::L555;
                }
                Label::L555 => {
                    for i in 1..=n {
                        self.d[i] = self.z[i] - self.x[i];
                    }
                    label = Label::L666;
                }
                Label::L666 => {
                    self.lnsrlb(f);
                    if self.info != 0 || self.iback >= 20 {
                        self.x[1..=n].copy_from_slice(&self.t[1..=n]);
                        self.g[1..=n].copy_from_slice(&self.r[1..=n]);
                        *f = self.fold;
                        if self.col == 0 {
                            if self.info == 0 {
                                self.info = -9;
                                self.nfgv -= 1;
                                self.ifun -= 1;
                                self.iback -= 1;
                            }
                            self.task = Task::AbnormalLineSearch;
                            self.iter += 1;
                            label = Label::Return;
                        } else {
                            if self.info == 0 {
                                self.nfgv -= 1;
                            }
                            self.refresh();
                            self.task = Task::RestartFromLineSearch;
                            label = Label::L222;
                        }
                    } else if self.task == Task::FgLnsrch {
                        label = Label::Return;
                    } else {
                        self.iter += 1;
                        self.sbgnrm = self.projgr();
                        label = Label::Return;
                    }
                }
                Label::L777 => {
                    if self.sbgnrm <= self.pgtol {
                        self.task = Task::ConvergenceGradient;
                        label = Label::Return;
                        continue;
                    }
                    let d1 = self.fold.abs();
                    let d2 = f.abs();
                    let d1 = if d1 >= d2 { d1 } else { d2 };
                    let ddum = if d1 >= 1.0 { d1 } else { 1.0 };
                    if self.fold - *f <= self.tol * ddum {
                        self.task = Task::ConvergenceReduction;
                        if self.iback >= 10 {
                            self.info = -5;
                        }
                        label = Label::Return;
                        continue;
                    }
                    for i in 1..=n {
                        self.r[i] = self.g[i] - self.r[i];
                    }
                    let rr = ddot(n, &self.r, 1, &self.r, 1);
                    let (dr, ddum);
                    if self.stp == 1.0 {
                        dr = self.gd - self.gdold;
                        ddum = -self.gdold;
                    } else {
                        dr = (self.gd - self.gdold) * self.stp;
                        for i in 1..=n {
                            self.d[i] *= self.stp; // dscal
                        }
                        ddum = -self.gdold * self.stp;
                    }
                    if dr <= self.epsmch * ddum {
                        self.nskip += 1;
                        self.updatd = false;
                        label = Label::L222; // L888
                        continue;
                    }
                    self.updatd = true;
                    self.iupdat += 1;
                    self.matupd(rr, dr);
                    self.info = self.formt();
                    if self.info != 0 {
                        self.refresh();
                    }
                    label = Label::L222;
                }
                Label::Return => return,
            }
        }
    }

    /// `errclb`: true when the input is invalid (n or m not positive, factr negative, l > u).
    fn errclb(&self) -> bool {
        let mut bad = self.n == 0 || self.mm == 0 || self.factr < 0.0;
        for i in 1..=self.n {
            if !(0..=3).contains(&self.nbd[i]) || (self.nbd[i] == 2 && self.l[i] > self.u[i]) {
                bad = true;
            }
        }
        bad
    }

    /// `active`: projects x onto the box and initialises `iwhere`.
    fn active(&mut self) {
        let n = self.n;
        self.prjctd = false;
        self.cnstnd = false;
        self.boxed = true;
        for i in 1..=n {
            if self.nbd[i] > 0 {
                if self.nbd[i] <= 2 && self.x[i] <= self.l[i] {
                    if self.x[i] < self.l[i] {
                        self.prjctd = true;
                        self.x[i] = self.l[i];
                    }
                } else if self.nbd[i] >= 2 && self.x[i] >= self.u[i] && self.x[i] > self.u[i] {
                    self.prjctd = true;
                    self.x[i] = self.u[i];
                }
            }
        }
        for i in 1..=n {
            if self.nbd[i] != 2 {
                self.boxed = false;
            }
            if self.nbd[i] == 0 {
                self.iwhere[i] = -1;
            } else {
                self.cnstnd = true;
                if self.nbd[i] == 2 && self.u[i] - self.l[i] <= 0.0 {
                    self.iwhere[i] = 3;
                } else {
                    self.iwhere[i] = 0;
                }
            }
        }
    }

    /// `projgr`: the infinity norm of the projected gradient.
    fn projgr(&self) -> f64 {
        let mut sbgnrm = 0.0;
        for i in 1..=self.n {
            let mut gi = self.g[i];
            if self.nbd[i] != 0 {
                if gi < 0.0 {
                    if self.nbd[i] >= 2 {
                        let d1 = self.x[i] - self.u[i];
                        if gi < d1 {
                            gi = d1;
                        }
                    }
                } else if self.nbd[i] <= 2 {
                    let d1 = self.x[i] - self.l[i];
                    if gi > d1 {
                        gi = d1;
                    }
                }
            }
            let d1 = gi.abs();
            if sbgnrm < d1 {
                sbgnrm = d1;
            }
        }
        sbgnrm
    }

    /// `bmv`: the product of the 2m x 2m middle matrix of the compact L-BFGS formula with the
    /// 2col vector `v` (1-based, `v[1..=2col]`), into `p` (1-based). Returns `info`.
    fn bmv(mm: usize, sy: &[f64], wt: &[f64], col: usize, v: &[f64], p: &mut [f64]) -> i32 {
        if col == 0 {
            return 0;
        }
        let s = |i: usize, j: usize| sy[m(i, j, mm)];
        p[col + 1] = v[col + 1];
        for i in 2..=col {
            let i2 = col + i;
            let mut sum = 0.0;
            for k in 1..i {
                sum += s(i, k) * v[k] / s(k, k);
            }
            p[i2] = v[i2] + sum;
        }
        let mut b = vec![0.0; col + 1];
        b[1..=col].copy_from_slice(&p[col + 1..=2 * col]);
        let info = dtrsl(wt, 0, mm, col, &mut b, 11);
        p[col + 1..=2 * col].copy_from_slice(&b[1..=col]);
        if info != 0 {
            return info;
        }
        for i in 1..=col {
            p[i] = v[i] / s(i, i).sqrt();
        }
        let info = dtrsl(wt, 0, mm, col, &mut b, 1);
        p[col + 1..=2 * col].copy_from_slice(&b[1..=col]);
        if info != 0 {
            return info;
        }
        for i in 1..=col {
            p[i] = -p[i] / s(i, i).sqrt();
        }
        for i in 1..=col {
            let mut sum = 0.0;
            for k in i + 1..=col {
                sum += s(k, i) * p[col + k] / s(i, i);
            }
            p[i] += sum;
        }
        0
    }

    /// `cauchy`: the generalized Cauchy point, into `z`. `wa` holds p (1..2m), c (2m+1..4m),
    /// wbp (4m+1..6m) and v (6m+1..8m). Returns `info`.
    fn cauchy(&mut self) -> i32 {
        let n = self.n;
        let mm = self.mm;
        let theta = self.theta;
        let col = self.col;
        let head = self.head;
        let (po, co, wbpo, vo) = (0, 2 * mm, 4 * mm, 6 * mm);
        if self.sbgnrm <= 0.0 {
            self.z[1..=n].copy_from_slice(&self.x[1..=n]);
            return 0;
        }
        let mut bnded = true;
        let mut nfree = n + 1;
        let mut nbreak = 0usize;
        let mut ibkmin = 0usize;
        let mut bkmin = 0.0;
        let col2 = 2 * col;
        let mut f1 = 0.0;
        let (mut tl, mut tu) = (0.0, 0.0);
        for i in 1..=col2 {
            self.wa[po + i] = 0.0;
        }
        for i in 1..=n {
            let neggi = -self.g[i];
            if self.iwhere[i] != 3 && self.iwhere[i] != -1 {
                if self.nbd[i] <= 2 {
                    tl = self.x[i] - self.l[i];
                }
                if self.nbd[i] >= 2 {
                    tu = self.u[i] - self.x[i];
                }
                let xlower = self.nbd[i] <= 2 && tl <= 0.0;
                let xupper = self.nbd[i] >= 2 && tu <= 0.0;
                self.iwhere[i] = 0;
                if xlower {
                    if neggi <= 0.0 {
                        self.iwhere[i] = 1;
                    }
                } else if xupper {
                    if neggi >= 0.0 {
                        self.iwhere[i] = 2;
                    }
                } else if neggi.abs() <= 0.0 {
                    self.iwhere[i] = -3;
                }
            }
            let mut pointr = head;
            if self.iwhere[i] != 0 && self.iwhere[i] != -1 {
                self.d[i] = 0.0;
            } else {
                self.d[i] = neggi;
                f1 -= neggi * neggi;
                for j in 1..=col {
                    self.wa[po + j] += self.wy[m(i, pointr, n)] * neggi;
                    self.wa[po + col + j] += self.ws[m(i, pointr, n)] * neggi;
                    pointr = pointr % mm + 1;
                }
                if self.nbd[i] <= 2 && self.nbd[i] != 0 && neggi < 0.0 {
                    nbreak += 1;
                    self.indx2[nbreak] = i;
                    self.t[nbreak] = tl / (-neggi);
                    if nbreak == 1 || self.t[nbreak] < bkmin {
                        bkmin = self.t[nbreak];
                        ibkmin = nbreak;
                    }
                } else if self.nbd[i] >= 2 && neggi > 0.0 {
                    nbreak += 1;
                    self.indx2[nbreak] = i;
                    self.t[nbreak] = tu / neggi;
                    if nbreak == 1 || self.t[nbreak] < bkmin {
                        bkmin = self.t[nbreak];
                        ibkmin = nbreak;
                    }
                } else {
                    nfree -= 1;
                    self.indx2[nfree] = i;
                    if neggi.abs() > 0.0 {
                        bnded = false;
                    }
                }
            }
        }
        if theta != 1.0 {
            for j in 1..=col {
                self.wa[po + col + j] *= theta; // dscal
            }
        }
        self.z[1..=n].copy_from_slice(&self.x[1..=n]);
        if nbreak == 0 && nfree == n + 1 {
            return 0;
        }
        for j in 1..=col2 {
            self.wa[co + j] = 0.0;
        }
        let mut f2 = -theta * f1;
        let f2_org = f2;
        if col > 0 {
            let p: Vec<f64> = self.wa[po..=po + col2].to_vec();
            let mut v = vec![0.0; col2 + 1];
            let info = Self::bmv(mm, &self.sy, &self.wt, col, &p, &mut v);
            self.wa[vo + 1..=vo + col2].copy_from_slice(&v[1..=col2]);
            if info != 0 {
                return info;
            }
            f2 -= ddot(col2, &self.wa, vo + 1, &self.wa, po + 1);
        }
        let mut dtm = -f1 / f2;
        let mut tsum = 0.0;
        self.nint = 1;
        // 'L999: skips the step along d (the C's goto L999)
        let mut to_l999 = false;
        if nbreak > 0 {
            let mut nleft = nbreak;
            let mut iter = 1usize;
            let mut tj = 0.0;
            loop {
                // L777
                let tj0 = tj;
                let ibp;
                if iter == 1 {
                    tj = bkmin;
                    ibp = self.indx2[ibkmin];
                } else {
                    if iter == 2 && ibkmin != nbreak {
                        self.t[ibkmin] = self.t[nbreak];
                        self.indx2[ibkmin] = self.indx2[nbreak];
                    }
                    hpsolb(nleft, &mut self.t, &mut self.indx2, iter - 2);
                    tj = self.t[nleft];
                    ibp = self.indx2[nleft];
                }
                let dt = tj - tj0;
                if dtm < dt {
                    break; // goto L888
                }
                tsum += dt;
                nleft -= 1;
                iter += 1;
                let dibp = self.d[ibp];
                self.d[ibp] = 0.0;
                let zibp;
                if dibp > 0.0 {
                    zibp = self.u[ibp] - self.x[ibp];
                    self.z[ibp] = self.u[ibp];
                    self.iwhere[ibp] = 2;
                } else {
                    zibp = self.l[ibp] - self.x[ibp];
                    self.z[ibp] = self.l[ibp];
                    self.iwhere[ibp] = 1;
                }
                if nleft == 0 && nbreak == n {
                    dtm = dt;
                    to_l999 = true;
                    break;
                }
                self.nint += 1;
                let dibp2 = dibp * dibp;
                f1 += dt * f2 + dibp2 - theta * dibp * zibp;
                f2 -= theta * dibp2;
                if col > 0 {
                    // daxpy(col2, dt, p, c)
                    {
                        let p: Vec<f64> = self.wa[po..=po + col2].to_vec();
                        daxpy(col2, dt, &p, 1, &mut self.wa, co + 1);
                    }
                    let mut pointr = head;
                    for j in 1..=col {
                        self.wa[wbpo + j] = self.wy[m(ibp, pointr, n)];
                        self.wa[wbpo + col + j] = theta * self.ws[m(ibp, pointr, n)];
                        pointr = pointr % mm + 1;
                    }
                    let wbp: Vec<f64> = self.wa[wbpo..=wbpo + col2].to_vec();
                    let mut v = vec![0.0; col2 + 1];
                    let info = Self::bmv(mm, &self.sy, &self.wt, col, &wbp, &mut v);
                    self.wa[vo + 1..=vo + col2].copy_from_slice(&v[1..=col2]);
                    if info != 0 {
                        return info;
                    }
                    let wmc = ddot(col2, &self.wa, co + 1, &self.wa, vo + 1);
                    let wmp = ddot(col2, &self.wa, po + 1, &self.wa, vo + 1);
                    let wmw = ddot(col2, &self.wa, wbpo + 1, &self.wa, vo + 1);
                    daxpy(col2, -dibp, &wbp, 1, &mut self.wa, po + 1);
                    f1 += dibp * wmc;
                    f2 += 2.0 * dibp * wmp - dibp2 * wmw;
                }
                let d1 = self.epsmch * f2_org;
                if f2 < d1 {
                    f2 = d1;
                }
                if nleft > 0 {
                    dtm = -f1 / f2;
                    continue; // goto L777
                } else if bnded {
                    // the C also sets f1 = f2 = 0, which nothing reads afterwards
                    dtm = 0.0;
                } else {
                    dtm = -f1 / f2;
                }
                break;
            }
        }
        if !to_l999 {
            // L888
            if dtm <= 0.0 {
                dtm = 0.0;
            }
            tsum += dtm;
            let d = self.d.clone();
            daxpy(n, tsum, &d, 1, &mut self.z, 1);
        }
        // L999
        if col > 0 {
            let p: Vec<f64> = self.wa[po..=po + col2].to_vec();
            daxpy(col2, dtm, &p, 1, &mut self.wa, co + 1);
        }
        0
    }

    /// `freev`: the free variables at the Cauchy point (`indx`, `nfree`), and those entering
    /// and leaving the free set (`indx2`, `nenter`, `ileave`). Returns `wrk`.
    fn freev(&mut self) -> bool {
        let n = self.n;
        self.nenter = 0;
        self.ileave = n + 1;
        if self.iter > 0 && self.cnstnd {
            for i in 1..=self.nfree {
                let k = self.indx[i];
                if self.iwhere[k] > 0 {
                    self.ileave -= 1;
                    self.indx2[self.ileave] = k;
                }
            }
            for i in self.nfree + 1..=n {
                let k = self.indx[i];
                if self.iwhere[k] <= 0 {
                    self.nenter += 1;
                    self.indx2[self.nenter] = k;
                }
            }
        }
        let wrk = self.ileave < n + 1 || self.nenter > 0 || self.updatd;
        self.nfree = 0;
        let mut iact = n + 1;
        for i in 1..=n {
            if self.iwhere[i] <= 0 {
                self.nfree += 1;
                self.indx[self.nfree] = i;
            } else {
                iact -= 1;
                self.indx[iact] = i;
            }
        }
        wrk
    }

    /// `formk`: the LEL^T factorization of the indefinite matrix K, into `wn` (`snd` is `wn1`).
    /// Returns `info`.
    fn formk(&mut self) -> i32 {
        let n = self.n;
        let mm = self.mm;
        let ld = 2 * mm;
        let col = self.col;
        let head = self.head;
        let theta = self.theta;
        let nsub = self.nfree;
        let (wy, ws, sy) = (&self.wy, &self.ws, &self.sy);
        let wn1 = &mut self.snd;
        let wn = &mut self.wn;
        let ind = &self.indx;
        let indx2 = &self.indx2;
        let upcl;
        if self.updatd {
            if self.iupdat > mm {
                for jy in 1..mm {
                    let js = mm + jy;
                    let n2 = mm - jy;
                    for k in 0..n2 {
                        wn1[m(jy + k, jy, ld)] = wn1[m(jy + 1 + k, jy + 1, ld)];
                    }
                    for k in 0..n2 {
                        wn1[m(js + k, js, ld)] = wn1[m(js + 1 + k, js + 1, ld)];
                    }
                    for k in 0..mm - 1 {
                        wn1[m(mm + 1 + k, jy, ld)] = wn1[m(mm + 2 + k, jy + 1, ld)];
                    }
                }
            }
            let (pbegin, pend) = (1, nsub);
            let (dbegin, dend) = (nsub + 1, n);
            let iy = col;
            let is = mm + col;
            let mut ipntr = head + col - 1;
            if ipntr > mm {
                ipntr -= mm;
            }
            let mut jpntr = head;
            for jy in 1..=col {
                let js = mm + jy;
                let (mut temp1, mut temp2, mut temp3) = (0.0, 0.0, 0.0);
                for k in pbegin..=pend {
                    let k1 = ind[k];
                    temp1 += wy[m(k1, ipntr, n)] * wy[m(k1, jpntr, n)];
                }
                for k in dbegin..=dend {
                    let k1 = ind[k];
                    temp2 += ws[m(k1, ipntr, n)] * ws[m(k1, jpntr, n)];
                    temp3 += ws[m(k1, ipntr, n)] * wy[m(k1, jpntr, n)];
                }
                wn1[m(iy, jy, ld)] = temp1;
                wn1[m(is, js, ld)] = temp2;
                wn1[m(is, jy, ld)] = temp3;
                jpntr = jpntr % mm + 1;
            }
            let jy = col;
            let mut jpntr = head + col - 1;
            if jpntr > mm {
                jpntr -= mm;
            }
            let mut ipntr = head;
            for i in 1..=col {
                let is = mm + i;
                let mut temp3 = 0.0;
                for k in pbegin..=pend {
                    let k1 = ind[k];
                    temp3 += ws[m(k1, ipntr, n)] * wy[m(k1, jpntr, n)];
                }
                ipntr = ipntr % mm + 1;
                wn1[m(is, jy, ld)] = temp3;
            }
            upcl = col - 1;
        } else {
            upcl = col;
        }
        let nenter = self.nenter;
        let ileave = self.ileave;
        let mut ipntr = head;
        for iy in 1..=upcl {
            let is = mm + iy;
            let mut jpntr = head;
            for jy in 1..=iy {
                let js = mm + jy;
                let (mut temp1, mut temp2, mut temp3, mut temp4) = (0.0, 0.0, 0.0, 0.0);
                for k in 1..=nenter {
                    let k1 = indx2[k];
                    temp1 += wy[m(k1, ipntr, n)] * wy[m(k1, jpntr, n)];
                    temp2 += ws[m(k1, ipntr, n)] * ws[m(k1, jpntr, n)];
                }
                for k in ileave..=n {
                    let k1 = indx2[k];
                    temp3 += wy[m(k1, ipntr, n)] * wy[m(k1, jpntr, n)];
                    temp4 += ws[m(k1, ipntr, n)] * ws[m(k1, jpntr, n)];
                }
                wn1[m(iy, jy, ld)] = wn1[m(iy, jy, ld)] + temp1 - temp3;
                wn1[m(is, js, ld)] = wn1[m(is, js, ld)] - temp2 + temp4;
                jpntr = jpntr % mm + 1;
            }
            ipntr = ipntr % mm + 1;
        }
        let mut ipntr = head;
        for is in mm + 1..=mm + upcl {
            let mut jpntr = head;
            for jy in 1..=upcl {
                let (mut temp1, mut temp3) = (0.0, 0.0);
                for k in 1..=nenter {
                    let k1 = indx2[k];
                    temp1 += ws[m(k1, ipntr, n)] * wy[m(k1, jpntr, n)];
                }
                for k in ileave..=n {
                    let k1 = indx2[k];
                    temp3 += ws[m(k1, ipntr, n)] * wy[m(k1, jpntr, n)];
                }
                if is <= jy + mm {
                    wn1[m(is, jy, ld)] += temp1 - temp3;
                } else {
                    wn1[m(is, jy, ld)] += -temp1 + temp3;
                }
                jpntr = jpntr % mm + 1;
            }
            ipntr = ipntr % mm + 1;
        }
        for iy in 1..=col {
            let is = col + iy;
            let is1 = mm + iy;
            for jy in 1..=iy {
                let js = col + jy;
                let js1 = mm + jy;
                wn[m(jy, iy, ld)] = wn1[m(iy, jy, ld)] / theta;
                wn[m(js, is, ld)] = wn1[m(is1, js1, ld)] * theta;
            }
            for jy in 1..iy {
                wn[m(jy, is, ld)] = -wn1[m(is1, jy, ld)];
            }
            for jy in iy..=col {
                wn[m(jy, is, ld)] = wn1[m(is1, jy, ld)];
            }
            wn[m(iy, iy, ld)] += sy[m(iy, iy, mm)];
        }
        if dpofa(wn, 0, ld, col) != 0 {
            return -1;
        }
        let col2 = 2 * col;
        for js in col + 1..=col2 {
            let mut b = vec![0.0; col + 1];
            for k in 1..=col {
                b[k] = wn[m(k, js, ld)];
            }
            // info is not checked here, as in the C
            let _ = dtrsl(wn, 0, ld, col, &mut b, 11);
            for k in 1..=col {
                wn[m(k, js, ld)] = b[k];
            }
        }
        for is in col + 1..=col2 {
            for js in is..=col2 {
                let s = ddot(col, wn, m(1, is, ld), wn, m(1, js, ld));
                wn[m(is, js, ld)] += s;
            }
        }
        if dpofa(wn, m(col + 1, col + 1, ld), ld, col) != 0 {
            return -2;
        }
        0
    }

    /// `formt`: the Cholesky factor of T = theta*S'S + L*D^(-1)*L', into `wt`. Returns `info`.
    fn formt(&mut self) -> i32 {
        let mm = self.mm;
        let col = self.col;
        let theta = self.theta;
        for j in 1..=col {
            self.wt[m(1, j, mm)] = theta * self.ss[m(1, j, mm)];
        }
        for i in 2..=col {
            for j in i..=col {
                let k1 = i.min(j) - 1;
                let mut ddum = 0.0;
                for k in 1..=k1 {
                    ddum += self.sy[m(i, k, mm)] * self.sy[m(j, k, mm)] / self.sy[m(k, k, mm)];
                }
                self.wt[m(i, j, mm)] = ddum + theta * self.ss[m(i, j, mm)];
            }
        }
        if dpofa(&mut self.wt, 0, mm, col) != 0 {
            return -3;
        }
        0
    }

    /// `cmprlb`: the reduced gradient `r = -Z'B(xcp - xk) - Z'g`. Returns `info`.
    fn cmprlb(&mut self) -> i32 {
        let n = self.n;
        let mm = self.mm;
        let col = self.col;
        let theta = self.theta;
        if !self.cnstnd && col > 0 {
            for i in 1..=n {
                self.r[i] = -self.g[i];
            }
        } else {
            let n_f = self.nfree;
            for i in 1..=n_f {
                let k = self.indx[i];
                self.r[i] = -theta * (self.z[k] - self.x[k]) - self.g[k];
            }
            // bmv(m, sy, wt, col, &wa[2m + 1], &wa[1], info)
            let v: Vec<f64> = std::iter::once(0.0)
                .chain(self.wa[2 * mm + 1..=2 * mm + 2 * col].iter().copied())
                .collect();
            let mut p = vec![0.0; 2 * col + 1];
            let info = Self::bmv(mm, &self.sy, &self.wt, col, &v, &mut p);
            self.wa[1..=2 * col].copy_from_slice(&p[1..=2 * col]);
            if info != 0 {
                return -8;
            }
            let mut pointr = self.head;
            for j in 1..=col {
                let a1 = self.wa[j];
                let a2 = theta * self.wa[col + j];
                for i in 1..=n_f {
                    let k = self.indx[i];
                    self.r[i] += self.wy[m(k, pointr, n)] * a1 + self.ws[m(k, pointr, n)] * a2;
                }
                pointr = pointr % mm + 1;
            }
        }
        0
    }

    /// `subsm`: the subspace minimization, from the Cauchy point `z` along the reduced
    /// gradient `r` (the C's `d`), into `z` (the C's `x`). `wa` is the work vector `wv`.
    /// Returns `info`.
    fn subsm(&mut self) -> i32 {
        let n = self.n;
        let mm = self.mm;
        let ld = 2 * mm;
        let col = self.col;
        let theta = self.theta;
        let ns = self.nsub();
        if ns == 0 {
            return 0;
        }
        let ind = &self.indx;
        let d = &mut self.r;
        let x = &mut self.z;
        let wv = &mut self.wa;
        let mut pointr = self.head;
        for i in 1..=col {
            let (mut temp1, mut temp2) = (0.0, 0.0);
            for j in 1..=ns {
                let k = ind[j];
                temp1 += self.wy[m(k, pointr, n)] * d[j];
                temp2 += self.ws[m(k, pointr, n)] * d[j];
            }
            wv[i] = temp1;
            wv[col + i] = theta * temp2;
            pointr = pointr % mm + 1;
        }
        let col2 = 2 * col;
        let mut b = vec![0.0; col2 + 1];
        b[1..=col2].copy_from_slice(&wv[1..=col2]);
        let info = dtrsl(&self.wn, 0, ld, col2, &mut b, 11);
        wv[1..=col2].copy_from_slice(&b[1..=col2]);
        if info != 0 {
            return info;
        }
        for i in 1..=col {
            wv[i] = -wv[i];
        }
        b[1..=col2].copy_from_slice(&wv[1..=col2]);
        let info = dtrsl(&self.wn, 0, ld, col2, &mut b, 1);
        wv[1..=col2].copy_from_slice(&b[1..=col2]);
        if info != 0 {
            return info;
        }
        let mut pointr = self.head;
        for jy in 1..=col {
            let js = col + jy;
            for i in 1..=ns {
                let k = ind[i];
                d[i] +=
                    self.wy[m(k, pointr, n)] * wv[jy] / theta + self.ws[m(k, pointr, n)] * wv[js];
            }
            pointr = pointr % mm + 1;
        }
        for i in 1..=ns {
            d[i] /= theta;
        }
        let mut alpha = 1.0;
        let mut temp1 = alpha;
        let mut ibd = 0usize;
        for i in 1..=ns {
            let k = ind[i];
            let dk = d[i];
            if self.nbd[k] != 0 {
                if dk < 0.0 && self.nbd[k] <= 2 {
                    let temp2 = self.l[k] - x[k];
                    if temp2 >= 0.0 {
                        temp1 = 0.0;
                    } else if dk * alpha < temp2 {
                        temp1 = temp2 / dk;
                    }
                } else if dk > 0.0 && self.nbd[k] >= 2 {
                    let temp2 = self.u[k] - x[k];
                    if temp2 <= 0.0 {
                        temp1 = 0.0;
                    } else if dk * alpha > temp2 {
                        temp1 = temp2 / dk;
                    }
                }
                if temp1 < alpha {
                    alpha = temp1;
                    ibd = i;
                }
            }
        }
        if alpha < 1.0 {
            let dk = d[ibd];
            let k = ind[ibd];
            if dk > 0.0 {
                x[k] = self.u[k];
                d[ibd] = 0.0;
            } else if dk < 0.0 {
                x[k] = self.l[k];
                d[ibd] = 0.0;
            }
        }
        for i in 1..=ns {
            x[ind[i]] += alpha * d[i];
        }
        self.iword = if alpha < 1.0 { 1 } else { 0 };
        0
    }

    /// `nsub` of `subsm`: the number of free variables (`nfree`).
    fn nsub(&self) -> usize {
        self.nfree
    }

    /// `lnsrlb`: one step of the line search along d.
    fn lnsrlb(&mut self, f: &mut f64) {
        const STPMIN: f64 = 0.0;
        const FTOL: f64 = 0.001;
        const GTOL: f64 = 0.9;
        const XTOL: f64 = 0.1;
        let n = self.n;
        if self.task != Task::FgLnsrch {
            self.dtd = ddot(n, &self.d, 1, &self.d, 1);
            self.dnorm = self.dtd.sqrt();
            self.stpmx = 1e10;
            if self.cnstnd {
                if self.iter == 0 {
                    self.stpmx = 1.0;
                } else {
                    for i in 1..=n {
                        let a1 = self.d[i];
                        if self.nbd[i] != 0 {
                            if a1 < 0.0 && self.nbd[i] <= 2 {
                                let a2 = self.l[i] - self.x[i];
                                if a2 >= 0.0 {
                                    self.stpmx = 0.0;
                                } else if a1 * self.stpmx < a2 {
                                    self.stpmx = a2 / a1;
                                }
                            } else if a1 > 0.0 && self.nbd[i] >= 2 {
                                let a2 = self.u[i] - self.x[i];
                                if a2 <= 0.0 {
                                    self.stpmx = 0.0;
                                } else if a1 * self.stpmx > a2 {
                                    self.stpmx = a2 / a1;
                                }
                            }
                        }
                    }
                }
            }
            if self.iter == 0 && !self.boxed {
                let d1 = 1.0 / self.dnorm;
                self.stp = if d1 <= self.stpmx { d1 } else { self.stpmx };
            } else {
                self.stp = 1.0;
            }
            self.t[1..=n].copy_from_slice(&self.x[1..=n]);
            self.r[1..=n].copy_from_slice(&self.g[1..=n]);
            self.fold = *f;
            self.ifun = 0;
            self.iback = 0;
            self.csave = LineTask::Start;
        }
        // L556
        self.gd = ddot(n, &self.g, 1, &self.d, 1);
        if self.ifun == 0 {
            self.gdold = self.gd;
            if self.gd >= 0.0 {
                // the directional derivative >= 0: the line search is impossible
                self.info = -4;
                return;
            }
        }
        let mut stp = self.stp;
        let gd = self.gd;
        self.dcsrch(*f, gd, &mut stp, FTOL, GTOL, XTOL, STPMIN, self.stpmx);
        self.stp = stp;
        if self.csave != LineTask::Convergence && self.csave != LineTask::Warning {
            self.task = Task::FgLnsrch;
            self.ifun += 1;
            self.nfgv += 1;
            self.iback = self.ifun - 1;
            if self.stp == 1.0 {
                self.x[1..=n].copy_from_slice(&self.z[1..=n]);
            } else {
                for i in 1..=n {
                    self.x[i] = self.stp * self.d[i] + self.t[i];
                }
            }
        } else {
            self.task = Task::NewX;
        }
    }

    /// `matupd`: updates the matrices WS, WY, SY and SS with the newest correction pair.
    fn matupd(&mut self, rr: f64, dr: f64) {
        let n = self.n;
        let mm = self.mm;
        if self.iupdat <= mm {
            self.col = self.iupdat;
            self.itail = (self.head + self.iupdat - 2) % mm + 1;
        } else {
            self.itail = self.itail % mm + 1;
            self.head = self.head % mm + 1;
        }
        let itail = self.itail;
        for k in 1..=n {
            self.ws[m(k, itail, n)] = self.d[k];
            self.wy[m(k, itail, n)] = self.r[k];
        }
        self.theta = rr / dr;
        let col = self.col;
        if self.iupdat > mm {
            for j in 1..col {
                for k in 0..j {
                    self.ss[m(1 + k, j, mm)] = self.ss[m(2 + k, j + 1, mm)];
                }
                for k in 0..col - j {
                    self.sy[m(j + k, j, mm)] = self.sy[m(j + 1 + k, j + 1, mm)];
                }
            }
        }
        let mut pointr = self.head;
        for j in 1..col {
            self.sy[m(col, j, mm)] = ddot(n, &self.d, 1, &self.wy, m(1, pointr, n));
            self.ss[m(j, col, mm)] = ddot(n, &self.ws, m(1, pointr, n), &self.d, 1);
            pointr = pointr % mm + 1;
        }
        if self.stp == 1.0 {
            self.ss[m(col, col, mm)] = self.dtd;
        } else {
            self.ss[m(col, col, mm)] = self.stp * self.stp * self.dtd;
        }
        self.sy[m(col, col, mm)] = dr;
    }

    /// `dcsrch` (Moré and Thuente's line search, MINPACK-2), with its task in `csave`.
    #[allow(clippy::too_many_arguments)]
    fn dcsrch(
        &mut self,
        f: f64,
        g: f64,
        stp: &mut f64,
        ftol: f64,
        gtol: f64,
        xtol: f64,
        stpmin: f64,
        stpmax: f64,
    ) {
        let s = &mut self.ls;
        if self.csave == LineTask::Start {
            let mut error = false;
            if *stp < stpmin || *stp > stpmax || g >= 0.0 {
                error = true;
            }
            if ftol < 0.0 || gtol < 0.0 || xtol < 0.0 || stpmin < 0.0 || stpmax < stpmin {
                error = true;
            }
            if error {
                // dcsrch returns at once, without saving its state
                self.csave = LineTask::Error;
                return;
            }
            s.brackt = false;
            s.stage = 1;
            s.finit = f;
            s.ginit = g;
            s.gtest = ftol * s.ginit;
            s.width = stpmax - stpmin;
            s.width1 = s.width / 0.5;
            s.stx = 0.0;
            s.fx = s.finit;
            s.gx = s.ginit;
            s.sty = 0.0;
            s.fy = s.finit;
            s.gy = s.ginit;
            s.stmin = 0.0;
            s.stmax = *stp + *stp * 4.0;
            self.csave = LineTask::Fg;
            return;
        }
        let mut task = self.csave;
        let ftest = s.finit + *stp * s.gtest;
        if s.stage == 1 && f <= ftest && g >= 0.0 {
            s.stage = 2;
        }
        if s.brackt && (*stp <= s.stmin || *stp >= s.stmax) {
            task = LineTask::Warning; // ROUNDING ERRORS PREVENT PROGRESS
        }
        if s.brackt && s.stmax - s.stmin <= xtol * s.stmax {
            task = LineTask::Warning; // XTOL TEST SATISFIED
        }
        if *stp == stpmax && f <= ftest && g <= s.gtest {
            task = LineTask::Warning; // STP = STPMAX
        }
        if *stp == stpmin && (f > ftest || g >= s.gtest) {
            task = LineTask::Warning; // STP = STPMIN
        }
        if f <= ftest && g.abs() <= gtol * (-s.ginit) {
            task = LineTask::Convergence;
        }
        if task == LineTask::Warning || task == LineTask::Convergence {
            self.csave = task;
            return;
        }
        if s.stage == 1 && f <= s.fx && f > ftest {
            let mut fm = f - *stp * s.gtest;
            let mut fxm = s.fx - s.stx * s.gtest;
            let mut fym = s.fy - s.sty * s.gtest;
            let mut gm = g - s.gtest;
            let mut gxm = s.gx - s.gtest;
            let mut gym = s.gy - s.gtest;
            dcstep(
                &mut s.stx,
                &mut fxm,
                &mut gxm,
                &mut s.sty,
                &mut fym,
                &mut gym,
                stp,
                &mut fm,
                &mut gm,
                &mut s.brackt,
                s.stmin,
                s.stmax,
            );
            s.fx = fxm + s.stx * s.gtest;
            s.fy = fym + s.sty * s.gtest;
            s.gx = gxm + s.gtest;
            s.gy = gym + s.gtest;
        } else {
            let (mut fp, mut dp) = (f, g);
            dcstep(
                &mut s.stx,
                &mut s.fx,
                &mut s.gx,
                &mut s.sty,
                &mut s.fy,
                &mut s.gy,
                stp,
                &mut fp,
                &mut dp,
                &mut s.brackt,
                s.stmin,
                s.stmax,
            );
        }
        if s.brackt {
            if (s.sty - s.stx).abs() >= s.width1 * 0.66 {
                *stp = s.stx + (s.sty - s.stx) * 0.5;
            }
            s.width1 = s.width;
            s.width = (s.sty - s.stx).abs();
        }
        if s.brackt {
            s.stmin = if s.stx <= s.sty { s.stx } else { s.sty };
            s.stmax = if s.stx >= s.sty { s.stx } else { s.sty };
        } else {
            s.stmin = *stp + (*stp - s.stx) * 1.1;
            s.stmax = *stp + (*stp - s.stx) * 4.0;
        }
        if *stp < stpmin {
            *stp = stpmin;
        }
        if *stp > stpmax {
            *stp = stpmax;
        }
        if (s.brackt && (*stp <= s.stmin || *stp >= s.stmax))
            || (s.brackt && (s.stmax - s.stmin <= xtol * s.stmax))
        {
            *stp = s.stx;
        }
        self.csave = LineTask::Fg;
    }
}

/// `hpsolb`: the heap of breakpoints. With `iheap == 0`, first arranges `t[1..=n]` into a
/// heap; then moves the least element to `t[n]` and restores the heap on `t[1..n-1]`.
fn hpsolb(n: usize, t: &mut [f64], iorder: &mut [usize], iheap: usize) {
    if iheap == 0 {
        for k in 2..=n {
            let ddum = t[k];
            let indxin = iorder[k];
            let mut i = k;
            while i > 1 {
                let j = i / 2;
                if ddum < t[j] {
                    t[i] = t[j];
                    iorder[i] = iorder[j];
                    i = j;
                } else {
                    break;
                }
            }
            t[i] = ddum;
            iorder[i] = indxin;
        }
    }
    if n > 1 {
        let mut i = 1;
        let out = t[1];
        let indxou = iorder[1];
        let ddum = t[n];
        let indxin = iorder[n];
        loop {
            let mut j = i + i;
            if j < n {
                if t[j + 1] < t[j] {
                    j += 1;
                }
                if t[j] < ddum {
                    t[i] = t[j];
                    iorder[i] = iorder[j];
                    i = j;
                    continue;
                }
            }
            break;
        }
        t[i] = ddum;
        iorder[i] = indxin;
        t[n] = out;
        iorder[n] = indxou;
    }
}

/// `dcstep`: a safeguarded step of the line search, and the new interval of uncertainty.
#[allow(clippy::too_many_arguments)]
fn dcstep(
    stx: &mut f64,
    fx: &mut f64,
    dx: &mut f64,
    sty: &mut f64,
    fy: &mut f64,
    dy: &mut f64,
    stp: &mut f64,
    fp: &mut f64,
    dp: &mut f64,
    brackt: &mut bool,
    stpmin: f64,
    stpmax: f64,
) {
    let max2 = |a: f64, b: f64| if a >= b { a } else { b };
    let min2 = |a: f64, b: f64| if a <= b { a } else { b };
    let sgnd = *dp * (*dx / dx.abs());
    let stpf;
    if *fp > *fx {
        let theta = (*fx - *fp) * 3.0 / (*stp - *stx) + *dx + *dp;
        let s = max2(max2(theta.abs(), dx.abs()), dp.abs());
        let d1 = theta / s;
        let mut gamm = s * (d1 * d1 - *dx / s * (*dp / s)).sqrt();
        if *stp < *stx {
            gamm = -gamm;
        }
        let p = gamm - *dx + theta;
        let q = gamm - *dx + gamm + *dp;
        let r = p / q;
        let stpc = *stx + r * (*stp - *stx);
        let stpq = *stx + *dx / ((*fx - *fp) / (*stp - *stx) + *dx) / 2.0 * (*stp - *stx);
        if (stpc - *stx).abs() < (stpq - *stx).abs() {
            stpf = stpc;
        } else {
            stpf = stpc + (stpq - stpc) / 2.0;
        }
        *brackt = true;
    } else if sgnd < 0.0 {
        let theta = (*fx - *fp) * 3.0 / (*stp - *stx) + *dx + *dp;
        let s = max2(max2(theta.abs(), dx.abs()), dp.abs());
        let d1 = theta / s;
        let mut gamm = s * (d1 * d1 - *dx / s * (*dp / s)).sqrt();
        if *stp > *stx {
            gamm = -gamm;
        }
        let p = gamm - *dp + theta;
        let q = gamm - *dp + gamm + *dx;
        let r = p / q;
        let stpc = *stp + r * (*stx - *stp);
        let stpq = *stp + *dp / (*dp - *dx) * (*stx - *stp);
        if (stpc - *stp).abs() > (stpq - *stp).abs() {
            stpf = stpc;
        } else {
            stpf = stpq;
        }
        *brackt = true;
    } else if dp.abs() < dx.abs() {
        let theta = (*fx - *fp) * 3.0 / (*stp - *stx) + *dx + *dp;
        let s = max2(max2(theta.abs(), dx.abs()), dp.abs());
        let mut d1 = theta / s;
        d1 = d1 * d1 - *dx / s * (*dp / s);
        let mut gamm = if d1 < 0.0 { 0.0 } else { s * d1.sqrt() };
        if *stp > *stx {
            gamm = -gamm;
        }
        let p = gamm - *dp + theta;
        let q = gamm + (*dx - *dp) + gamm;
        let r = p / q;
        let stpc = if r < 0.0 && gamm != 0.0 {
            *stp + r * (*stx - *stp)
        } else if *stp > *stx {
            stpmax
        } else {
            stpmin
        };
        let stpq = *stp + *dp / (*dp - *dx) * (*stx - *stp);
        if *brackt {
            let mut f = if (stpc - *stp).abs() < (stpq - *stp).abs() {
                stpc
            } else {
                stpq
            };
            let d1 = *stp + (*sty - *stp) * 0.66;
            f = if *stp > *stx {
                min2(d1, f)
            } else {
                max2(d1, f)
            };
            stpf = f;
        } else {
            let mut f = if (stpc - *stp).abs() > (stpq - *stp).abs() {
                stpc
            } else {
                stpq
            };
            f = min2(stpmax, f);
            f = max2(stpmin, f);
            stpf = f;
        }
    } else if *brackt {
        let theta = (*fp - *fy) * 3.0 / (*sty - *stp) + *dy + *dp;
        let s = max2(max2(theta.abs(), dy.abs()), dp.abs());
        let d1 = theta / s;
        let mut gamm = s * (d1 * d1 - *dy / s * (*dp / s)).sqrt();
        if *stp > *sty {
            gamm = -gamm;
        }
        let p = gamm - *dp + theta;
        let q = gamm - *dp + gamm + *dy;
        let r = p / q;
        stpf = *stp + r * (*sty - *stp);
    } else if *stp > *stx {
        stpf = stpmax;
    } else {
        stpf = stpmin;
    }
    if *fp > *fx {
        *sty = *stp;
        *fy = *fp;
        *dy = *dp;
    } else {
        if sgnd < 0.0 {
            *sty = *stx;
            *fy = *fx;
            *dy = *dx;
        }
        *stx = *stp;
        *fx = *fp;
        *dx = *dp;
    }
    *stp = stpf;
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Runs L-BFGS-B as GenSA's smoothSearch does (m = 5, factr 1000, pgtol 1e-6, at most
    /// `max_calls` calls of setulb) on f with an exact gradient.
    fn minimise(
        x0: &[f64],
        l: &[f64],
        u: &[f64],
        fg: impl Fn(&[f64]) -> (f64, Vec<f64>),
        max_calls: usize,
    ) -> (Vec<f64>, f64, Task) {
        let mut lb = Lbfgsb::new(l, u, 5, 1000.0, 1e-6);
        let mut x = x0.to_vec();
        let mut f = 0.0;
        let mut g = vec![0.0; x.len()];
        for _ in 0..max_calls {
            match lb.setulb(&mut x, &mut f, &mut g) {
                Task::FgStart | Task::FgLnsrch => {
                    let (fv, gv) = fg(&x);
                    f = fv;
                    g = gv;
                }
                Task::NewX => {}
                task => return (x, f, task),
            }
        }
        (x, f, Task::NewX)
    }

    #[test]
    fn quadratic_converges_inside_the_box() {
        let fg = |x: &[f64]| {
            let f = (x[0] - 0.3) * (x[0] - 0.3) + 2.0 * (x[1] + 1.2) * (x[1] + 1.2);
            (f, vec![2.0 * (x[0] - 0.3), 4.0 * (x[1] + 1.2)])
        };
        let (x, f, task) = minimise(&[1.0, 1.0], &[-5.0, -5.0], &[5.0, 5.0], fg, 100);
        assert!(matches!(
            task,
            Task::ConvergenceGradient | Task::ConvergenceReduction
        ));
        assert!(
            (x[0] - 0.3).abs() < 1e-6 && (x[1] + 1.2).abs() < 1e-6,
            "{x:?}"
        );
        assert!(f < 1e-10);
    }

    #[test]
    fn minimum_outside_the_box_ends_on_the_bounds() {
        let fg = |x: &[f64]| {
            let f = (x[0] - 6.0) * (x[0] - 6.0) + (x[1] + 7.0) * (x[1] + 7.0);
            (f, vec![2.0 * (x[0] - 6.0), 2.0 * (x[1] + 7.0)])
        };
        let (x, _, _) = minimise(&[0.0, 0.0], &[-5.0, -5.0], &[5.0, 5.0], fg, 100);
        assert_eq!(x, vec![5.0, -5.0]);
    }

    #[test]
    fn rosenbrock_needs_more_corrections_than_memory() {
        let fg = |x: &[f64]| {
            let f = 100.0 * (x[1] - x[0] * x[0]).powi(2) + (1.0 - x[0]).powi(2);
            let g = vec![
                -400.0 * x[0] * (x[1] - x[0] * x[0]) - 2.0 * (1.0 - x[0]),
                200.0 * (x[1] - x[0] * x[0]),
            ];
            (f, g)
        };
        let (x, f, _) = minimise(&[-1.2, 1.0], &[-2.0, -2.0], &[2.0, 2.0], fg, 1000);
        assert!(f < 1e-8, "f = {f}, x = {x:?}");
    }

    #[test]
    fn zero_gradient_stops_at_once() {
        let mut lb = Lbfgsb::new(&[0.0], &[1.0], 5, 1000.0, 1e-6);
        let (mut x, mut f, mut g) = (vec![0.5], 0.0, vec![0.0]);
        assert_eq!(lb.setulb(&mut x, &mut f, &mut g), Task::FgStart);
        f = 3.0;
        assert_eq!(lb.setulb(&mut x, &mut f, &mut g), Task::ConvergenceGradient);
        assert_eq!(x, vec![0.5]);
    }

    #[test]
    fn dpofa_and_dtrsl_solve_a_system() {
        // A = [4 2; 2 3] (upper triangle used), A x = b with b = (8, 7): x = (1.25, 1.5)
        let mut a = vec![4.0, 0.0, 2.0, 3.0];
        assert_eq!(dpofa(&mut a, 0, 2, 2), 0);
        let mut b = vec![0.0, 8.0, 7.0];
        assert_eq!(dtrsl(&a, 0, 2, 2, &mut b, 11), 0);
        assert_eq!(dtrsl(&a, 0, 2, 2, &mut b, 1), 0);
        assert!(
            (b[1] - 1.25).abs() < 1e-15 && (b[2] - 1.5).abs() < 1e-15,
            "{b:?}"
        );
        // R's tolerance: not positive definite
        let mut s = vec![1.0, 0.0, 1.0, 1.0];
        assert_eq!(dpofa(&mut s, 0, 2, 2), 2);
    }
}
