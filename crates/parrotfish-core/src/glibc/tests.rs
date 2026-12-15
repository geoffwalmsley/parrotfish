#![allow(clippy::disallowed_methods)] // the tests compare the port with the platform's C library

use super::{cos, exp, expm1, log, log1p, log2, log10, pow, sin, tan};

#[test]
fn special_values_are_glibcs() {
    assert_eq!(exp(0.0), 1.0);
    assert_eq!(exp(f64::NEG_INFINITY), 0.0);
    assert_eq!(exp(f64::INFINITY), f64::INFINITY);
    assert_eq!(exp(1000.0), f64::INFINITY);
    assert_eq!(exp(-1000.0), 0.0);
    assert!(exp(f64::NAN).is_nan());
    assert_eq!(log(1.0).to_bits(), 0.0f64.to_bits());
    assert_eq!(log(0.0), f64::NEG_INFINITY);
    assert_eq!(log(-0.0), f64::NEG_INFINITY);
    assert_eq!(log(f64::INFINITY), f64::INFINITY);
    assert!(log(-1.0).is_nan());
    assert!(log(f64::NAN).is_nan());
    assert_eq!(log10(1.0), 0.0);
    assert_eq!(log10(1000.0), 3.0);
    assert_eq!(log10(0.0), f64::NEG_INFINITY);
    assert!(log10(-2.0).is_nan());
    assert_eq!(sin(0.0).to_bits(), 0.0f64.to_bits());
    assert_eq!(sin(-0.0).to_bits(), (-0.0f64).to_bits());
    assert!(sin(f64::INFINITY).is_nan());
    assert!(sin(f64::NAN).is_nan());
    assert_eq!(pow(2.0, 10.0), 1024.0);
    assert_eq!(pow(-2.0, 3.0), -8.0);
    assert!(pow(-2.0, 0.5).is_nan());
    assert_eq!(pow(0.0, -1.0), f64::INFINITY);
    assert_eq!(pow(-0.0, -1.0), f64::NEG_INFINITY);
    assert_eq!(pow(f64::NAN, 0.0), 1.0);
    assert_eq!(pow(1.0, f64::NAN), 1.0);
    assert_eq!(pow(0.5, f64::INFINITY), 0.0);
    assert_eq!(pow(2.0, f64::NEG_INFINITY), 0.0);
    assert_eq!(pow(10.0, 400.0), f64::INFINITY);
    assert_eq!(pow(10.0, -400.0), 0.0);
    assert_eq!(cos(0.0), 1.0);
    assert!(cos(f64::INFINITY).is_nan());
    assert!(cos(f64::NAN).is_nan());
    assert_eq!(tan(0.0).to_bits(), 0.0f64.to_bits());
    assert_eq!(tan(-0.0).to_bits(), (-0.0f64).to_bits());
    assert!(tan(f64::NEG_INFINITY).is_nan());
    assert!(tan(f64::NAN).is_nan());
    assert_eq!(expm1(0.0).to_bits(), 0.0f64.to_bits());
    assert_eq!(expm1(-0.0).to_bits(), (-0.0f64).to_bits());
    assert_eq!(expm1(f64::INFINITY), f64::INFINITY);
    assert_eq!(expm1(f64::NEG_INFINITY), -1.0);
    assert_eq!(expm1(-100.0), -1.0);
    assert_eq!(expm1(710.0), f64::INFINITY);
    assert!(expm1(f64::NAN).is_nan());
    assert_eq!(log1p(0.0).to_bits(), 0.0f64.to_bits());
    assert_eq!(log1p(-0.0).to_bits(), (-0.0f64).to_bits());
    assert_eq!(log1p(-1.0), f64::NEG_INFINITY);
    assert!(log1p(-2.0).is_nan());
    assert_eq!(log1p(f64::INFINITY), f64::INFINITY);
    assert!(log1p(f64::NAN).is_nan());
    assert_eq!(log2(1.0).to_bits(), 0.0f64.to_bits());
    assert_eq!(log2(1024.0), 10.0);
    assert_eq!(log2(0.5), -1.0);
    assert_eq!(log2(5e-324), -1074.0);
    assert_eq!(log2(0.0), f64::NEG_INFINITY);
    assert_eq!(log2(f64::INFINITY), f64::INFINITY);
    assert!(log2(-1.0).is_nan());
    assert!(log2(f64::NAN).is_nan());
}

#[test]
fn values_are_close_to_the_true_ones() {
    let mut x = 1e-300_f64;
    while x < 1e300 {
        for v in [x, -x] {
            let e = exp(v / 1e298);
            assert!((e - (v / 1e298).exp()).abs() <= 2e-16 * e.abs(), "exp({v})");
            let s = sin(v);
            assert!((s - v.sin()).abs() <= 2e-16, "sin({v}): {s} {}", v.sin());
        }
        assert!((log(x) - x.ln()).abs() <= 2e-16 * x.ln().abs(), "log({x})");
        assert!(
            (log10(x) - x.log10()).abs() <= 5e-16 * x.log10().abs(),
            "log10({x}): {} {}",
            log10(x),
            x.log10()
        );
        let p = pow(x, 0.37);
        assert!((p - x.powf(0.37)).abs() <= 3e-16 * p, "pow({x}, 0.37)");
        assert!(
            (log2(x) - x.log2()).abs() <= 2e-16 * x.log2().abs(),
            "log2({x})"
        );
        for v in [x, -x] {
            let c = cos(v);
            assert!((c - v.cos()).abs() <= 2e-16, "cos({v}): {c} {}", v.cos());
            let t = tan(v);
            assert!(
                (t - v.tan()).abs() <= 5e-16 * t.abs(),
                "tan({v}): {t} {}",
                v.tan()
            );
            let e = expm1(v / 1e298);
            assert!(
                (e - (v / 1e298).exp_m1()).abs() <= 2e-16 * e.abs(),
                "expm1({v})"
            );
        }
        let l = log1p(x / 1e300);
        assert!(
            (l - (x / 1e300).ln_1p()).abs() <= 2e-16 * l.abs(),
            "log1p({x})"
        );
        x *= 1.37;
    }
}

/// A xorshift64* generator, for the test inputs. Its uniform and log-uniform values use the
/// port's own `exp` and `log`, so the inputs are the same on every platform.
struct Inputs(u64);

impl Inputs {
    fn bits(&mut self) -> u64 {
        self.0 ^= self.0 >> 12;
        self.0 ^= self.0 << 25;
        self.0 ^= self.0 >> 27;
        self.0.wrapping_mul(0x2545f4914f6cdd1d)
    }
    /// Uniform in [0, 1).
    #[allow(clippy::cast_precision_loss)] // 53 bits: exact
    fn unit(&mut self) -> f64 {
        (self.bits() >> 11) as f64 / (1u64 << 53) as f64
    }
    fn uniform(&mut self, lo: f64, hi: f64) -> f64 {
        lo + (hi - lo) * self.unit()
    }
    /// Log-uniform in [lo, hi], with a random sign if `signed`.
    fn log_uniform(&mut self, lo: f64, hi: f64, signed: bool) -> f64 {
        let v = exp(self.uniform(log(lo), log(hi)));
        if signed && self.bits() & 1 == 1 {
            -v
        } else {
            v
        }
    }
}

const SPECIAL: [f64; 12] = [
    0.0,
    -0.0,
    f64::INFINITY,
    f64::NEG_INFINITY,
    f64::NAN,
    5e-324,
    -5e-324,
    f64::MIN_POSITIVE,
    f64::MAX,
    f64::MIN,
    1.0,
    -1.0,
];

/// Arguments over every path of each function: `(exp's, log's and log10's, sin's, pow's)`.
#[allow(clippy::type_complexity)]
fn arguments(n: usize) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<(f64, f64)>) {
    let mut g = Inputs(0x68);
    let mut e: Vec<f64> = SPECIAL.to_vec();
    for _ in 0..n {
        e.push(f64::from_bits(g.bits()));
        e.push(g.uniform(-50.0, 50.0));
        e.push(g.uniform(-745.2, -700.0)); // the subnormal range of specialcase
        e.push(g.uniform(700.0, 709.8)); // its overflow side
        e.push(g.log_uniform(1e-20, 1.0, true));
    }
    let mut l: Vec<f64> = SPECIAL.to_vec();
    for _ in 0..n {
        l.push(f64::from_bits(g.bits()));
        l.push(g.log_uniform(1e-300, 1e300, false));
        l.push(g.uniform(1.0 - 0.0625, 1.0 + 0.0647)); // log's path near 1
        l.push(f64::from_bits(g.bits() >> 12)); // subnormal
        l.push(1.0 + g.log_uniform(1e-17, 1e-3, true));
    }
    let mut s: Vec<f64> = SPECIAL.to_vec();
    for _ in 0..n {
        s.push(f64::from_bits(g.bits()));
        s.push(g.log_uniform(1e-10, 0.126, true)); // Taylor series
        s.push(g.uniform(-0.86, 0.86)); // do_sin's table
        s.push(g.uniform(-2.5, 2.5)); // do_cos(hp0 - |x|)
        s.push(g.uniform(-1e4, 1e4)); // reduce_sincos
        s.push(g.log_uniform(2.4, 1.1e8, true));
        s.push(g.log_uniform(1e8, 1e308, true)); // __branred
        let k = g.uniform(-1e5, 1e5).round();
        s.push(k * std::f64::consts::FRAC_PI_2 + g.uniform(-1e-6, 1e-6));
    }
    let extra = [2.0, -2.0, 0.5, -0.5, 3.0, -3.0, 1e-70, -1e-70, 1e300];
    let mut p: Vec<(f64, f64)> = Vec::new();
    for &x in SPECIAL.iter().chain(&extra) {
        for &y in SPECIAL.iter().chain(&extra) {
            p.push((x, y));
        }
    }
    for _ in 0..n {
        p.push((f64::from_bits(g.bits()), f64::from_bits(g.bits())));
        p.push((g.log_uniform(1e-5, 1e5, false), g.uniform(-20.0, 20.0)));
        p.push((g.log_uniform(1e-300, 1e300, false), g.uniform(-2.0, 2.0)));
        p.push((
            -g.log_uniform(1e-3, 1e3, false),
            g.uniform(-60.0, 60.0).round(),
        ));
        p.push((10.0, g.uniform(-330.0, 310.0)));
        p.push((
            g.log_uniform(0.5, 2.0, false),
            g.log_uniform(1e5, 1e19, true),
        ));
        p.push((f64::from_bits(g.bits() >> 12), g.uniform(-1.5, 1.5)));
        p.push((1.0 + g.uniform(-1e-9, 1e-9), g.uniform(-1e9, 1e9)));
    }
    (e, l, s, p)
}

/// Arguments over every path of the functions of #103: `(tan's, expm1's, log1p's, log2's)`
/// (`cos` takes `sin`'s, from [`arguments`]).
#[allow(clippy::type_complexity)]
fn more_arguments(n: usize) -> (Vec<f64>, Vec<f64>, Vec<f64>, Vec<f64>) {
    use std::f64::consts::{FRAC_PI_2, PI};
    let mut g = Inputs(0x103);
    let mut t: Vec<f64> = SPECIAL.to_vec();
    for _ in 0..n {
        t.push(f64::from_bits(g.bits()));
        t.push(g.log_uniform(1e-10, 0.0608, true)); // (I) and (II)
        t.push(g.uniform(-0.787, 0.787)); // (III)
        t.push(g.uniform(-25.0, 25.0)); // algorithm i
        t.push(g.log_uniform(25.0, 1e8, true)); // algorithm ii
        t.push(g.log_uniform(1e8, 1e308, true)); // __branred
        let k = g.uniform(-1e5, 1e5).round();
        t.push(k * FRAC_PI_2 + g.uniform(-0.07, 0.07)); // tan and -cot of small reduced arguments
        t.push(PI * g.uniform(-0.5, 0.5)); // R's tanpi
    }
    let mut e: Vec<f64> = SPECIAL.to_vec();
    for _ in 0..n {
        e.push(f64::from_bits(g.bits()));
        e.push(g.uniform(-50.0, 50.0));
        e.push(g.uniform(-1.1, 1.1)); // k = 0, k = +-1
        e.push(g.log_uniform(1e-20, 0.35, true)); // k = 0, and |x| < 2^-54
        e.push(g.uniform(700.0, 709.8)); // near overflow
        e.push(g.uniform(-40.0, -37.0)); // near -56 ln2
    }
    let mut l: Vec<f64> = SPECIAL.to_vec();
    for _ in 0..n {
        l.push(f64::from_bits(g.bits()));
        l.push(g.uniform(-1.0, 0.5)); // k = 0, and x < -0.2929
        l.push(g.log_uniform(1e-20, 1e-3, true)); // |x| < 2^-29 and above
        l.push(g.log_uniform(0.4, 1e300, false)); // u = 1 + x, and u = x above 2^53
        // |f| < 2^-20 after normalising: 2^k (1 + d) - 1, d = 0 included
        let k = g.uniform(1.0, 60.0).round();
        let d = if g.bits() & 7 == 0 {
            0.0
        } else {
            g.log_uniform(1e-17, 1e-6, true)
        };
        l.push(pow(2.0, k) * (1.0 + d) - 1.0);
    }
    let mut l2: Vec<f64> = SPECIAL.to_vec();
    for _ in 0..n {
        l2.push(f64::from_bits(g.bits()));
        l2.push(g.log_uniform(1e-300, 1e300, false));
        l2.push(g.uniform(0.957, 1.045)); // log2's path near 1
        l2.push(f64::from_bits(g.bits() >> 12)); // subnormal
        l2.push(1.0 + g.log_uniform(1e-17, 1e-3, true));
    }
    (t, e, l, l2)
}

/// The number of arguments of each kind in the tests below.
const N: usize = 40_000;

/// FNV-1a of the bits of every result of the port on [`arguments`] (NaNs as one value).
fn digest() -> u64 {
    let (e, l, s, p) = arguments(N);
    let results = e
        .iter()
        .map(|&x| exp(x))
        .chain(l.iter().flat_map(|&x| [log(x), log10(x)]))
        .chain(s.iter().map(|&x| sin(x)))
        .chain(p.iter().map(|&(x, y)| pow(x, y)));
    fnv(results)
}

/// FNV-1a of the bits of every result of the functions of #103 on [`more_arguments`] and, for
/// `cos`, `sin`'s [`arguments`] (NaNs as one value).
fn more_digest() -> u64 {
    let (_, _, s, _) = arguments(N);
    let (t, e, l, l2) = more_arguments(N);
    let results = s
        .iter()
        .map(|&x| cos(x))
        .chain(t.iter().map(|&x| tan(x)))
        .chain(e.iter().map(|&x| expm1(x)))
        .chain(l.iter().map(|&x| log1p(x)))
        .chain(l2.iter().map(|&x| log2(x)));
    fnv(results)
}

/// FNV-1a of the bits of `results`, NaNs as one value.
fn fnv(results: impl Iterator<Item = f64>) -> u64 {
    let mut h = 0xcbf29ce484222325_u64;
    for r in results {
        let bits = if r.is_nan() {
            f64::NAN.to_bits()
        } else {
            r.to_bits()
        };
        for byte in bits.to_le_bytes() {
            h = (h ^ u64::from(byte)).wrapping_mul(0x100000001b3);
        }
    }
    h
}

/// The digest of glibc's own results: checked equal to glibc's on x86_64 Linux by
/// [`port_is_bit_identical_to_the_system_glibc`], so every platform that gives it computes
/// the 1.3 million values as glibc does.
const GLIBC_DIGEST: u64 = 0xcb19a6e35a753b51;

/// [`GLIBC_DIGEST`] of the functions of #103: glibc's results of [`more_digest`].
const MORE_GLIBC_DIGEST: u64 = 0xc98e4584b9b56f4b;

#[test]
fn port_gives_glibcs_results_on_this_platform() {
    assert_eq!(digest(), GLIBC_DIGEST, "digest {:#018x}", digest());
    assert_eq!(
        more_digest(),
        MORE_GLIBC_DIGEST,
        "digest {:#018x}",
        more_digest()
    );
}

/// On x86_64 Linux with FMA and AVX2 (CI's runner, and the R reference image under Docker),
/// [`f64::exp`] and the others call glibc itself, which picks the FMA builds the port follows:
/// every result must be identical.
#[test]
#[cfg(all(target_arch = "x86_64", target_os = "linux", target_env = "gnu"))]
fn port_is_bit_identical_to_the_system_glibc() {
    use std::hint::black_box;
    if !(std::arch::is_x86_feature_detected!("fma") && std::arch::is_x86_feature_detected!("avx2"))
    {
        eprintln!("no FMA and AVX2: glibc runs its other builds, which the port does not follow");
        return;
    }
    let same = |a: f64, b: f64| a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan());
    let (e, l, s, p) = arguments(N);
    for &x in &e {
        assert!(same(exp(x), black_box(x).exp()), "exp({x:e})");
    }
    for &x in &l {
        assert!(same(log(x), black_box(x).ln()), "log({x:e})");
        assert!(same(log10(x), black_box(x).log10()), "log10({x:e})");
    }
    for &x in &s {
        assert!(same(sin(x), black_box(x).sin()), "sin({x:e})");
    }
    for &(x, y) in &p {
        assert!(same(pow(x, y), black_box(x).powf(y)), "pow({x:e}, {y:e})");
    }
    for &x in &s {
        assert!(same(cos(x), black_box(x).cos()), "cos({x:e})");
    }
    let (t, e, l, l2) = more_arguments(N);
    for &x in &t {
        assert!(same(tan(x), black_box(x).tan()), "tan({x:e})");
    }
    for &x in &e {
        assert!(same(expm1(x), black_box(x).exp_m1()), "expm1({x:e})");
    }
    for &x in &l {
        assert!(same(log1p(x), black_box(x).ln_1p()), "log1p({x:e})");
    }
    for &x in &l2 {
        assert!(same(log2(x), black_box(x).log2()), "log2({x:e})");
    }
}

/// `rnum::c_pow` returns x for `pow(x, 1)` without calling [`pow`]: glibc's `pow` of an exact
/// result rounds to it (its error before the last rounding is under 0.01 ulp). Checked here on
/// every power of two and its neighbours and on random arguments (and on 2 10^8 arguments of
/// glibc itself, and 10^9 of the port, on 2026-12-15: none differs).
#[test]
fn pow_of_x_and_1_is_x() {
    let mut g = Inputs(0x6801);
    let powers = (0..2047u64)
        .flat_map(|e| [0, 1, 2, (1 << 51), (1 << 52) - 2, (1 << 52) - 1].map(|m| (e << 52) | m));
    for b in powers.chain((0..200_000).map(|_| g.bits() >> 1)) {
        for x in [f64::from_bits(b), -f64::from_bits(b)] {
            if x.is_finite() && x != 0.0 {
                assert_eq!(pow(x, 1.0).to_bits(), x.to_bits(), "pow({x:e}, 1)");
            }
        }
    }
}
