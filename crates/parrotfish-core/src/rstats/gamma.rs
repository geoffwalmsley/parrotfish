//! R's gamma and beta function helpers (R 4.6.1, `src/nmath/`) that Student's t needs, and
//! GenSA's `visita` (`lgammafn`):
//! `gammafn` (`gamma.c`), `lgammafn` (`lgamma.c`), `lgammacor` (`lgammacor.c`),
//! `chebyshev_eval` (`chebyshev.c`), `lbeta` (`lbeta.c`), `lgamma1p`, `log1pmx` and `logcf`
//! (`pgamma.c`), `stirlerr` (`stirlerr.c`), `bd0` (`bd0.c`) and `sinpi` (`cospi.c`, R's own:
//! glibc 2.39 has none); and the C library's `lgamma`, which `stirlerr` and `lbeta` call (not
//! R's `lgammafn`): glibc's (`sysdeps/ieee754/dbl-64/e_lgamma_r.c`, glibc 2.39, from fdlibm),
//! as R in the reference image takes it.

#![allow(
    clippy::excessive_precision, // R's coefficients, digit for digit
    clippy::float_cmp,           // as in R's C
    clippy::unreadable_literal,
)]

use crate::rnum::CMath;
use std::f64::consts::PI;

/// `M_LN_SQRT_2PI`: log(sqrt(2 pi)).
pub(crate) const M_LN_SQRT_2PI: f64 = 0.918_938_533_204_672_741_780_329_736_406;
/// `M_LN_SQRT_PId2`: log(sqrt(pi/2)).
const M_LN_SQRT_PID2: f64 = 0.225_791_352_644_727_432_363_097_614_947;
/// `M_LN_2PI`: log(2 pi).
const M_LN_2PI: f64 = 1.837_877_066_409_345_483_560_659_472_811;

/// R's `chebyshev_eval(x, a, n)` (`chebyshev.c`): the Chebyshev series of the first `n`
/// coefficients of `a` at `x`; NaN outside `[-1.1, 1.1]`.
fn chebyshev_eval(x: f64, a: &[f64], n: usize) -> f64 {
    if !(1..=1000).contains(&n) {
        return f64::NAN;
    }
    if !(-1.1..=1.1).contains(&x) {
        return f64::NAN;
    }
    let twox = x * 2.0;
    let (mut b0, mut b1, mut b2) = (0.0, 0.0, 0.0);
    for i in 1..=n {
        b2 = b1;
        b1 = b0;
        b0 = twox * b1 - b2 + a[n - i];
    }
    (b0 - b2) * 0.5
}

/// R's `lgammacor(x)` (`lgammacor.c`): `log(gamma(x)) - (x - 1/2) log(x) + x - log(sqrt(2 pi))`
/// for `x >= 10`; NaN below (R warns).
pub(crate) fn lgammacor(x: f64) -> f64 {
    const ALGMCS: [f64; 15] = [
        0.1666389480451863247205729650822e+0,
        -0.1384948176067563840732986059135e-4,
        0.9810825646924729426157171547487e-8,
        -0.1809129475572494194263306266719e-10,
        0.6221098041892605227126015543416e-13,
        -0.3399615005417721944303330599666e-15,
        0.2683181998482698748957538846666e-17,
        -0.2868042435334643284144622399999e-19,
        0.3962837061046434803679306666666e-21,
        -0.6831888753985766870111999999999e-23,
        0.1429227355942498147573333333333e-24,
        -0.3547598158101070547199999999999e-26,
        0.1025680058010470912000000000000e-27,
        -0.3401102254316748799999999999999e-29,
        0.1276642195630062933333333333333e-30,
    ];
    const NALGM: usize = 5;
    const XBIG: f64 = 94906265.62425156;
    if x < 10.0 {
        f64::NAN
    } else if x < XBIG {
        let tmp = 10.0 / x;
        chebyshev_eval(tmp * tmp * 2.0 - 1.0, &ALGMCS, NALGM) / x
    } else {
        // x >= xbig
        1.0 / (x * 12.0)
    }
}

/// R's `sinpi(x)` (`cospi.c`): `sin(pi x)`, exact at multiples of 1/2.
fn sinpi(x: f64) -> f64 {
    if x.is_nan() {
        return x;
    }
    if !x.is_finite() {
        return f64::NAN;
    }
    let mut x = x % 2.0; // fmod(x, 2.)
    // map (-2,2) --> (-1,1] :
    if x <= -1.0 {
        x += 2.0;
    } else if x > 1.0 {
        x -= 2.0;
    }
    if x == 0.0 || x == 1.0 {
        return 0.0;
    }
    if x == 0.5 {
        return 1.0;
    }
    if x == -0.5 {
        return -1.0;
    }
    (PI * x).c_sin()
}

/// R's `gammafn(x)` (`gamma.c`): the gamma function; NaN at 0 and the negative integers.
#[allow(clippy::cast_possible_truncation, clippy::too_many_lines)] // C's (int), of |x| <= 10
pub(crate) fn gammafn(x: f64) -> f64 {
    const GAMCS: [f64; 42] = [
        0.8571195590989331421920062399942e-2,
        0.4415381324841006757191315771652e-2,
        0.5685043681599363378632664588789e-1,
        -0.4219835396418560501012500186624e-2,
        0.1326808181212460220584006796352e-2,
        -0.1893024529798880432523947023886e-3,
        0.3606925327441245256578082217225e-4,
        -0.6056761904460864218485548290365e-5,
        0.1055829546302283344731823509093e-5,
        -0.1811967365542384048291855891166e-6,
        0.3117724964715322277790254593169e-7,
        -0.5354219639019687140874081024347e-8,
        0.9193275519859588946887786825940e-9,
        -0.1577941280288339761767423273953e-9,
        0.2707980622934954543266540433089e-10,
        -0.4646818653825730144081661058933e-11,
        0.7973350192007419656460767175359e-12,
        -0.1368078209830916025799499172309e-12,
        0.2347319486563800657233471771688e-13,
        -0.4027432614949066932766570534699e-14,
        0.6910051747372100912138336975257e-15,
        -0.1185584500221992907052387126192e-15,
        0.2034148542496373955201026051932e-16,
        -0.3490054341717405849274012949108e-17,
        0.5987993856485305567135051066026e-18,
        -0.1027378057872228074490069778431e-18,
        0.1762702816060529824942759660748e-19,
        -0.3024320653735306260958772112042e-20,
        0.5188914660218397839717833550506e-21,
        -0.8902770842456576692449251601066e-22,
        0.1527474068493342602274596891306e-22,
        -0.2620731256187362900257328332799e-23,
        0.4496464047830538670331046570666e-24,
        -0.7714712731336877911703901525333e-25,
        0.1323635453126044036486572714666e-25,
        -0.2270999412942928816702313813333e-26,
        0.3896418998003991449320816639999e-27,
        -0.6685198115125953327792127999999e-28,
        0.1146998663140024384347613866666e-28,
        -0.1967938586345134677295103999999e-29,
        0.3376448816585338090334890666666e-30,
        -0.5793070335782135784625493333333e-31,
    ];
    const NGAM: usize = 22;
    const XMIN: f64 = -170.5674972726612;
    const XMAX: f64 = 171.61447887182298;
    const XSML: f64 = 2.2474362225598545e-308;

    if x.is_nan() {
        return x;
    }
    // If the argument is exactly zero or a negative integer then return NaN (R warns).
    if x == 0.0 || (x < 0.0 && x == x.round()) {
        return f64::NAN;
    }

    let mut y = x.abs();
    let mut value;
    if y <= 10.0 {
        // Compute gamma(x) for -10 <= x <= 10. Reduce the interval and find gamma(1 + y) for
        // 0 <= y < 1 first of all.
        let mut n = x as i32;
        if x < 0.0 {
            n -= 1;
        }
        y = x - f64::from(n); // n = floor(x)  ==>	y in [ 0, 1 )
        n -= 1;
        value = chebyshev_eval(y * 2.0 - 1.0, &GAMCS, NGAM) + 0.9375;
        if n == 0 {
            return value; // x = 1.dddd = 1+y
        }
        if n < 0 {
            // compute gamma(x) for -10 <= x < 1 (R warns when x is near a negative integer)
            // The argument is so close to 0 that the result would overflow.
            if y < XSML {
                return if x > 0.0 {
                    f64::INFINITY
                } else {
                    f64::NEG_INFINITY
                };
            }
            let n = -n;
            for i in 0..n {
                value /= x + f64::from(i);
            }
            value
        } else {
            // gamma(x) for 2 <= x <= 10
            for i in 1..=n {
                value *= y + f64::from(i);
            }
            value
        }
    } else {
        // gamma(x) for	 y = |x| > 10.
        if x > XMAX {
            return f64::INFINITY; // Overflow
        }
        if x < XMIN {
            return 0.0; // Underflow
        }
        if y <= 50.0 && y == f64::from(y as i32) {
            // compute (n - 1)!
            value = 1.0;
            let mut i = 2;
            while f64::from(i) < y {
                value *= f64::from(i);
                i += 1;
            }
        } else {
            // normal case: R's `(2*y == (int)2*y) ? stirlerr(y) : lgammacor(y)` casts the 2,
            // not 2*y, so it compares 2*y with itself and always takes stirlerr(y).
            value = ((y - 0.5) * y.c_log() - y + M_LN_SQRT_2PI + stirlerr(y)).c_exp();
        }
        if x > 0.0 {
            return value;
        }
        // else:  x < 0, not an integer (R warns when x is near a negative integer)
        let sinpiy = sinpi(y);
        if sinpiy == 0.0 {
            // Negative integer arg - overflow
            return f64::INFINITY;
        }
        -PI / (y * sinpiy * value)
    }
}

/// R's `lgammafn(x)` (`lgamma.c`, `lgammafn_sign` without the sign): `log|gamma(x)|`.
pub(crate) fn lgammafn(x: f64) -> f64 {
    // xmax = DBL_MAX / log(DBL_MAX); dxrel = sqrt(DBL_EPSILON)
    const XMAX: f64 = 2.5327372760800758e+305;
    if x.is_nan() {
        return x;
    }
    if x <= 0.0 && x == x.trunc() {
        // Negative integer argument
        return f64::INFINITY; // +Inf, since lgamma(x) = log|gamma(x)|
    }
    let y = x.abs();
    if y < 1e-306 {
        return -y.c_log(); // denormalized range, R change
    }
    if y <= 10.0 {
        return crate::rnum::c_log(gammafn(x).abs());
    }
    // ELSE  y = |x| > 10
    if y > XMAX {
        return f64::INFINITY;
    }
    if x > 0.0 {
        // i.e. y = x > 10
        if x > 1e17 {
            return x * (x.c_log() - 1.0);
        } else if x > 4934720.0 {
            return M_LN_SQRT_2PI + (x - 0.5) * x.c_log() - x;
        }
        return M_LN_SQRT_2PI + (x - 0.5) * x.c_log() - x + lgammacor(x);
    }
    // else: x < -10; y = -x > 10
    let sinpiy = sinpi(y).abs();
    if sinpiy == 0.0 {
        // Negative integer argument === Now UNNECESSARY: caught above
        return f64::NAN;
    }
    // (R warns when x is near a negative integer)
    M_LN_SQRT_PID2 + (x - 0.5) * y.c_log() - x - sinpiy.c_log() - lgammacor(y)
}

/// R's `lbeta(a, b)` (`lbeta.c`): `log(beta(a, b))`.
pub(crate) fn lbeta(a: f64, b: f64) -> f64 {
    if a.is_nan() || b.is_nan() {
        return a + b;
    }
    let (mut p, mut q) = (a, a);
    if b < p {
        p = b; // := min(a,b)
    }
    if b > q {
        q = b; // := max(a,b)
    }
    // both arguments must be >= 0
    if p < 0.0 {
        return f64::NAN;
    } else if p == 0.0 {
        return f64::INFINITY;
    } else if !q.is_finite() {
        // q == +Inf
        return f64::NEG_INFINITY;
    }

    if p >= 10.0 {
        // p and q are big.
        let corr = lgammacor(p) + lgammacor(q) - lgammacor(p + q);
        q.c_log() * -0.5
            + M_LN_SQRT_2PI
            + corr
            + (p - 0.5) * (p / (p + q)).c_log()
            + q * (-p / (p + q)).c_log1p()
    } else if q >= 10.0 {
        // p is small, but q is big.
        let corr = lgammacor(q) - lgammacor(p + q);
        lgammafn(p) + corr + p - p * (p + q).c_log() + (q - 0.5) * (-p / (p + q)).c_log1p()
    } else {
        // p and q are small: p <= q < 10.
        // R change for very small args
        if p < 1e-306 {
            return libm_lgamma(p) + (libm_lgamma(q) - libm_lgamma(p + q));
        }
        (gammafn(p) * (gammafn(q) / gammafn(p + q))).c_log()
    }
}

/// R's `logcf(x, i, d, eps)` (`pgamma.c`): the continued fraction of
/// `sum_{k=0}^Inf x^k/(i+k*d)`.
fn logcf(x: f64, i: f64, d: f64, eps: f64) -> f64 {
    // Scalefactor:= (2^32)^8 = 2^256 = 1.157921e+77
    const SCALEFACTOR: f64 = f64::from_bits(0x4FF0_0000_0000_0000);
    let mut c1 = 2.0 * d;
    let mut c2 = i + d;
    let mut c4 = c2 + d;
    let mut a1 = c2;
    let mut b1 = i * (c2 - i * x);
    let mut b2 = d * d * x;
    let mut a2 = c4 * c2 - b2;

    b2 = c4 * b1 - i * b2;

    while (a2 * b1 - a1 * b2).abs() > (eps * b1 * b2).abs() {
        let mut c3 = c2 * c2 * x;
        c2 += d;
        c4 += d;
        a1 = c4 * a2 - c3 * a1;
        b1 = c4 * b2 - c3 * b1;

        c3 = c1 * c1 * x;
        c1 += d;
        c4 += d;
        a2 = c4 * a1 - c3 * a2;
        b2 = c4 * b1 - c3 * b2;

        if b2.abs() > SCALEFACTOR {
            a1 /= SCALEFACTOR;
            b1 /= SCALEFACTOR;
            a2 /= SCALEFACTOR;
            b2 /= SCALEFACTOR;
        } else if b2.abs() < 1.0 / SCALEFACTOR {
            a1 *= SCALEFACTOR;
            b1 *= SCALEFACTOR;
            a2 *= SCALEFACTOR;
            b2 *= SCALEFACTOR;
        }
    }
    a2 / b2
}

/// R's `log1pmx(x)` (`pgamma.c`): `log(1 + x) - x`, accurately for small `x`.
fn log1pmx(x: f64) -> f64 {
    const MIN_LOG1_VALUE: f64 = -0.79149064;
    #[allow(clippy::manual_range_contains)] // as in R's C, NaN takes the series
    if x > 1.0 || x < MIN_LOG1_VALUE {
        return x.c_log1p() - x;
    }
    // -.791 <=  x <= 1  -- expand in  [x/(2+x)]^2 =: y
    let r = x / (2.0 + x);
    let y = r * r;
    if x.abs() < 1e-2 {
        const TWO: f64 = 2.0;
        r * ((((TWO / 9.0 * y + TWO / 7.0) * y + TWO / 5.0) * y + TWO / 3.0) * y - x)
    } else {
        const TOL_LOGCF: f64 = 1e-14;
        r * (2.0 * y * logcf(y, 3.0, 2.0, TOL_LOGCF) - x)
    }
}

/// R's `lgamma1p(a)` (`pgamma.c`): `log(gamma(a + 1))`, accurately also for small `a`.
pub(crate) fn lgamma1p(a: f64) -> f64 {
    const EULERS_CONST: f64 = 0.5772156649015328606065120900824024;
    // coeffs[i] holds (zeta(i+2)-1)/(i+2) , i = 0:(N-1), N = 40 :
    const N: usize = 40;
    const COEFFS: [f64; 40] = [
        0.3224670334241132182362075833230126e-0, // = (zeta(2)-1)/2
        0.6735230105319809513324605383715000e-1, // = (zeta(3)-1)/3
        0.2058080842778454787900092413529198e-1,
        0.7385551028673985266273097291406834e-2,
        0.2890510330741523285752988298486755e-2,
        0.1192753911703260977113935692828109e-2,
        0.5096695247430424223356548135815582e-3,
        0.2231547584535793797614188036013401e-3,
        0.9945751278180853371459589003190170e-4,
        0.4492623673813314170020750240635786e-4,
        0.2050721277567069155316650397830591e-4,
        0.9439488275268395903987425104415055e-5,
        0.4374866789907487804181793223952411e-5,
        0.2039215753801366236781900709670839e-5,
        0.9551412130407419832857179772951265e-6,
        0.4492469198764566043294290331193655e-6,
        0.2120718480555466586923135901077628e-6,
        0.1004322482396809960872083050053344e-6,
        0.4769810169363980565760193417246730e-7,
        0.2271109460894316491031998116062124e-7,
        0.1083865921489695409107491757968159e-7,
        0.5183475041970046655121248647057669e-8,
        0.2483674543802478317185008663991718e-8,
        0.1192140140586091207442548202774640e-8,
        0.5731367241678862013330194857961011e-9,
        0.2759522885124233145178149692816341e-9,
        0.1330476437424448948149715720858008e-9,
        0.6422964563838100022082448087644648e-10,
        0.3104424774732227276239215783404066e-10,
        0.1502138408075414217093301048780668e-10,
        0.7275974480239079662504549924814047e-11,
        0.3527742476575915083615072228655483e-11,
        0.1711991790559617908601084114443031e-11,
        0.8315385841420284819798357793954418e-12,
        0.4042200525289440065536008957032895e-12,
        0.1966475631096616490411045679010286e-12,
        0.9573630387838555763782200936508615e-13,
        0.4664076026428374224576492565974577e-13,
        0.2273736960065972320633279596737272e-13,
        0.1109139947083452201658320007192334e-13, // = (zeta(40+1)-1)/(40+1)
    ];
    const C: f64 = 0.2273736845824652515226821577978691e-12; // zeta(N+2)-1
    const TOL_LOGCF: f64 = 1e-14;

    if a.abs() >= 0.5 {
        return lgammafn(a + 1.0);
    }
    // Abramowitz & Stegun 6.1.33
    #[allow(clippy::cast_precision_loss)] // N = 40
    let mut lgam = C * logcf(-a / 2.0, (N + 2) as f64, 1.0, TOL_LOGCF);
    for i in (0..N).rev() {
        lgam = COEFFS[i] - a * lgam;
    }
    (a * lgam - EULERS_CONST) * a - log1pmx(a)
}

/// The C library's `lgamma(x)` for `x > 0`, as glibc 2.39 computes it
/// (`__ieee754_lgamma_r`, `sysdeps/ieee754/dbl-64/e_lgamma_r.c`, from fdlibm), with Rust's
/// `ln` (glibc's `__ieee754_log` on Linux). R's `stirlerr` and `lbeta` call it with positive
/// arguments only; for `x <= 0` this returns NaN (glibc's reflection is not ported).
#[allow(clippy::many_single_char_names, clippy::cast_possible_truncation)] // fdlibm's names
pub(crate) fn libm_lgamma(x: f64) -> f64 {
    const A0: f64 = 7.72156649015328655494e-02;
    const A1: f64 = 3.22467033424113591611e-01;
    const A2: f64 = 6.73523010531292681824e-02;
    const A3: f64 = 2.05808084325167332806e-02;
    const A4: f64 = 7.38555086081402883957e-03;
    const A5: f64 = 2.89051383673415629091e-03;
    const A6: f64 = 1.19270763183362067845e-03;
    const A7: f64 = 5.10069792153511336608e-04;
    const A8: f64 = 2.20862790713908385557e-04;
    const A9: f64 = 1.08011567247583939954e-04;
    const A10: f64 = 2.52144565451257326939e-05;
    const A11: f64 = 4.48640949618915160150e-05;
    const TC: f64 = 1.46163214496836224576e+00;
    const TF: f64 = -1.21486290535849611461e-01;
    // tt = -(tail of tf)
    const TT: f64 = -3.63867699703950536541e-18;
    const T0: f64 = 4.83836122723810047042e-01;
    const T1: f64 = -1.47587722994593911752e-01;
    const T2: f64 = 6.46249402391333854778e-02;
    const T3: f64 = -3.27885410759859649565e-02;
    const T4: f64 = 1.79706750811820387126e-02;
    const T5: f64 = -1.03142241298341437450e-02;
    const T6: f64 = 6.10053870246291332635e-03;
    const T7: f64 = -3.68452016781138256760e-03;
    const T8: f64 = 2.25964780900612472250e-03;
    const T9: f64 = -1.40346469989232843813e-03;
    const T10: f64 = 8.81081882437654011382e-04;
    const T11: f64 = -5.38595305356740546715e-04;
    const T12: f64 = 3.15632070903625950361e-04;
    const T13: f64 = -3.12754168375120860518e-04;
    const T14: f64 = 3.35529192635519073543e-04;
    const U0: f64 = -7.72156649015328655494e-02;
    const U1: f64 = 6.32827064025093366517e-01;
    const U2: f64 = 1.45492250137234768737e+00;
    const U3: f64 = 9.77717527963372745603e-01;
    const U4: f64 = 2.28963728064692451092e-01;
    const U5: f64 = 1.33810918536787660377e-02;
    const V1: f64 = 2.45597793713041134822e+00;
    const V2: f64 = 2.12848976379893395361e+00;
    const V3: f64 = 7.69285150456672783825e-01;
    const V4: f64 = 1.04222645593369134254e-01;
    const V5: f64 = 3.21709242282423911810e-03;
    const S0: f64 = -7.72156649015328655494e-02;
    const S1: f64 = 2.14982415960608852501e-01;
    const S2: f64 = 3.25778796408930981787e-01;
    const S3: f64 = 1.46350472652464452805e-01;
    const S4: f64 = 2.66422703033638609560e-02;
    const S5: f64 = 1.84028451407337715652e-03;
    const S6: f64 = 3.19475326584100867617e-05;
    const R1: f64 = 1.39200533467621045958e+00;
    const R2: f64 = 7.21935547567138069525e-01;
    const R3: f64 = 1.71933865632803078993e-01;
    const R4: f64 = 1.86459191715652901344e-02;
    const R5: f64 = 7.77942496381893596434e-04;
    const R6: f64 = 7.32668430744625636189e-06;
    const W0: f64 = 4.18938533204672725052e-01;
    const W1: f64 = 8.33333333333329678849e-02;
    const W2: f64 = -2.77777777728775536470e-03;
    const W3: f64 = 7.93650558643019558500e-04;
    const W4: f64 = -5.95187557450339963135e-04;
    const W5: f64 = 8.36339918996282139126e-04;
    const W6: f64 = -1.63092934096575273989e-03;

    let bits = x.to_bits();
    let hx = (bits >> 32) as u32 as i32;
    let lx = bits as u32;
    let ix = hx & 0x7fff_ffff;
    // purge off +-inf, NaN, +-0, and negative arguments
    if ix >= 0x7ff0_0000 {
        return x * x;
    }
    if ix == 0 && lx == 0 {
        return 1.0 / x.abs();
    }
    if hx < 0 {
        return f64::NAN; // not reached from R's stirlerr and lbeta
    }
    if ix < 0x3b90_0000 {
        // |x|<2**-70, return -log(|x|)
        return -x.c_log();
    }

    let r;
    // purge off 1 and 2
    if (ix == 0x3ff0_0000 || ix == 0x4000_0000) && lx == 0 {
        r = 0.0;
    } else if ix < 0x4000_0000 {
        // for x < 2.0
        let (y, i);
        let mut rr;
        if ix <= 0x3fec_cccc {
            // lgamma(x) = lgamma(x+1)-log(x)
            rr = -x.c_log();
            if ix >= 0x3FE7_6944 {
                y = 1.0 - x;
                i = 0;
            } else if ix >= 0x3FCD_A661 {
                y = x - (TC - 1.0);
                i = 1;
            } else {
                y = x;
                i = 2;
            }
        } else {
            rr = 0.0;
            if ix >= 0x3FFB_B4C3 {
                // [1.7316,2]
                y = 2.0 - x;
                i = 0;
            } else if ix >= 0x3FF3_B4C4 {
                // [1.23,1.73]
                y = x - TC;
                i = 1;
            } else {
                y = x - 1.0;
                i = 2;
            }
        }
        match i {
            0 => {
                let z = y * y;
                let p1 = A0 + z * (A2 + z * (A4 + z * (A6 + z * (A8 + z * A10))));
                let p2 = z * (A1 + z * (A3 + z * (A5 + z * (A7 + z * (A9 + z * A11)))));
                let p = y * p1 + p2;
                rr += p - 0.5 * y;
            }
            1 => {
                let z = y * y;
                let w = z * y;
                let p1 = T0 + w * (T3 + w * (T6 + w * (T9 + w * T12))); // parallel comp
                let p2 = T1 + w * (T4 + w * (T7 + w * (T10 + w * T13)));
                let p3 = T2 + w * (T5 + w * (T8 + w * (T11 + w * T14)));
                let p = z * p1 - (TT - w * (p2 + y * p3));
                rr += TF + p;
            }
            _ => {
                let p1 = y * (U0 + y * (U1 + y * (U2 + y * (U3 + y * (U4 + y * U5)))));
                let p2 = 1.0 + y * (V1 + y * (V2 + y * (V3 + y * (V4 + y * V5))));
                rr += -0.5 * y + p1 / p2;
            }
        }
        r = rr;
    } else if ix < 0x4020_0000 {
        // x < 8.0
        let i = x as i32;
        let y = x - f64::from(i);
        let p = y * (S0 + y * (S1 + y * (S2 + y * (S3 + y * (S4 + y * (S5 + y * S6))))));
        let q = 1.0 + y * (R1 + y * (R2 + y * (R3 + y * (R4 + y * (R5 + y * R6)))));
        let mut rr = 0.5 * y + p / q;
        let mut z = 1.0; // lgamma(1+s) = log(s) + lgamma(s)
        // switch(i) with fall-through from case 7 down to case 3
        if i >= 7 {
            z *= y + 6.0;
        }
        if i >= 6 {
            z *= y + 5.0;
        }
        if i >= 5 {
            z *= y + 4.0;
        }
        if i >= 4 {
            z *= y + 3.0;
        }
        if i >= 3 {
            z *= y + 2.0;
            rr += z.c_log();
        }
        r = rr;
    } else if ix < 0x4390_0000 {
        // 8.0 <= x < 2**58
        let t = x.c_log();
        let z = 1.0 / x;
        let y = z * z;
        let w = W0 + z * (W1 + y * (W2 + y * (W3 + y * (W4 + y * (W5 + y * W6)))));
        r = (x - 0.5) * (t - 1.0) + w;
    } else {
        // 2**58 <= x <= inf
        r = x * (x.c_log() - 1.0);
    }
    r
}

/// R's `stirlerr(n)` (`stirlerr.c`): `log(n!) - log(sqrt(2 pi n) (n/e)^n)`: exact values at
/// multiples of 1/2 up to 15, the C library's `lgamma` or `lgamma1p` up to 5.25, series above.
#[allow(
    clippy::float_cmp,
    clippy::excessive_precision,
    clippy::unreadable_literal,
    clippy::too_many_lines,
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss
)] // as in R's C
pub(crate) fn stirlerr(n: f64) -> f64 {
    const S0: f64 = 0.083333333333333333333; // 1/12
    const S1: f64 = 0.00277777777777777777778; // 1/360
    const S2: f64 = 0.00079365079365079365079365; // 1/1260
    const S3: f64 = 0.000595238095238095238095238; // 1/1680
    const S4: f64 = 0.0008417508417508417508417508; // 1/1188
    const S5: f64 = 0.0019175269175269175269175262; // 691/360360
    const S6: f64 = 0.0064102564102564102564102561; // 1/156
    const S7: f64 = 0.029550653594771241830065352; // 3617/122400
    const S8: f64 = 0.17964437236883057316493850; // 43867/244188
    const S9: f64 = 1.3924322169059011164274315; // 174611/125400
    const S10: f64 = 13.402864044168391994478957; // 77683/5796
    const S11: f64 = 156.84828462600201730636509; // 236364091/1506960
    const S12: f64 = 2193.1033333333333333333333; // 657931/300
    const S13: f64 = 36108.771253724989357173269; // 3392780147/93960
    const S14: f64 = 691472.26885131306710839498; // 1723168255201/2492028
    const S15: f64 = 15238221.539407416192283370; // 7709321041217/505920
    const S16: f64 = 382900751.39141414141414141; // 151628697551/396
    // exact values for 0, 0.5, 1.0, 1.5, ..., 14.5, 15.0.
    const SFERR_HALVES: [f64; 31] = [
        0.0, // n=0 - wrong, place holder only
        0.1534264097200273452913848,
        0.0810614667953272582196702,
        0.0548141210519176538961390,
        0.0413406959554092940938221,
        0.03316287351993628748511048,
        0.02767792568499833914878929,
        0.02374616365629749597132920,
        0.02079067210376509311152277,
        0.01848845053267318523077934,
        0.01664469118982119216319487,
        0.01513497322191737887351255,
        0.01387612882307074799874573,
        0.01281046524292022692424986,
        0.01189670994589177009505572,
        0.01110455975820691732662991,
        0.010411265261972096497478567,
        0.009799416126158803298389475,
        0.009255462182712732917728637,
        0.008768700134139385462952823,
        0.008330563433362871256469318,
        0.007934114564314020547248100,
        0.007573675487951840794972024,
        0.007244554301320383179543912,
        0.006942840107209529865664152,
        0.006665247032707682442354394,
        0.006408994188004207068439631,
        0.006171712263039457647532867,
        0.005951370112758847735624416,
        0.005746216513010115682023589,
        0.005554733551962801371038690,
    ];
    if n <= 23.5 {
        let nn = n + n;
        // nn == (int)nn: C truncates to int (nn <= 47 here, or negative)
        if n <= 15.0 && nn == f64::from(nn as i32) {
            return SFERR_HALVES[nn as usize];
        }
        if n <= 5.25 {
            if n >= 1.0 {
                // "MM2"; slightly more accurate than direct form
                let l_n = n.c_log();
                // ldexp(u, -1) == u/2
                return libm_lgamma(n) + n * (1.0 - l_n) + (l_n - M_LN_2PI) / 2.0;
            }
            // n < 1
            return lgamma1p(n) - (n + 0.5) * n.c_log() + n - M_LN_SQRT_2PI;
        }
        // else  5.25 < n <= 23.5
        let nn = n * n;
        if n > 12.8 {
            return (S0 - (S1 - (S2 - (S3 - (S4 - (S5 - S6 / nn) / nn) / nn) / nn) / nn) / nn) / n;
        }
        if n > 12.3 {
            return (S0
                - (S1 - (S2 - (S3 - (S4 - (S5 - (S6 - S7 / nn) / nn) / nn) / nn) / nn) / nn) / nn)
                / n;
        }
        if n > 8.9 {
            return (S0
                - (S1
                    - (S2 - (S3 - (S4 - (S5 - (S6 - (S7 - S8 / nn) / nn) / nn) / nn) / nn) / nn)
                        / nn)
                    / nn)
                / n;
        }
        if n > 7.3 {
            return (S0
                - (S1
                    - (S2
                        - (S3
                            - (S4
                                - (S5
                                    - (S6 - (S7 - (S8 - (S9 - S10 / nn) / nn) / nn) / nn)
                                        / nn)
                                    / nn)
                                / nn)
                            / nn)
                        / nn)
                    / nn)
                / n;
        }
        if n > 6.6 {
            return (S0
                - (S1
                    - (S2
                        - (S3
                            - (S4
                                - (S5
                                    - (S6
                                        - (S7
                                            - (S8
                                                - (S9
                                                    - (S10 - (S11 - S12 / nn) / nn) / nn)
                                                    / nn)
                                                / nn)
                                            / nn)
                                        / nn)
                                    / nn)
                                / nn)
                            / nn)
                        / nn)
                    / nn)
                / n;
        }
        if n > 6.1 {
            return (S0
                - (S1
                    - (S2
                        - (S3
                            - (S4
                                - (S5
                                    - (S6
                                        - (S7
                                            - (S8
                                                - (S9
                                                    - (S10
                                                        - (S11
                                                            - (S12
                                                                - (S13 - S14 / nn)
                                                                    / nn)
                                                                / nn)
                                                            / nn)
                                                        / nn)
                                                    / nn)
                                                / nn)
                                            / nn)
                                        / nn)
                                    / nn)
                                / nn)
                            / nn)
                        / nn)
                    / nn)
                / n;
        }
        // 6.1 >= n > 5.25
        return (S0
            - (S1
                - (S2
                    - (S3
                        - (S4
                            - (S5
                                - (S6
                                    - (S7
                                        - (S8
                                            - (S9
                                                - (S10
                                                    - (S11
                                                        - (S12
                                                            - (S13
                                                                - (S14
                                                                    - (S15
                                                                        - S16 / nn)
                                                                        / nn)
                                                                    / nn)
                                                                / nn)
                                                            / nn)
                                                        / nn)
                                                    / nn)
                                                / nn)
                                            / nn)
                                        / nn)
                                    / nn)
                                / nn)
                            / nn)
                        / nn)
                    / nn)
                / nn)
            / n;
    }
    // n > 23.5
    let nn = n * n;
    if n > 15.7e6 {
        return S0 / n;
    }
    if n > 6180.0 {
        return (S0 - S1 / nn) / n;
    }
    if n > 205.0 {
        return (S0 - (S1 - S2 / nn) / nn) / n;
    }
    if n > 86.0 {
        return (S0 - (S1 - (S2 - S3 / nn) / nn) / nn) / n;
    }
    if n > 27.0 {
        return (S0 - (S1 - (S2 - (S3 - S4 / nn) / nn) / nn) / nn) / n;
    }
    // 23.5 < n <= 27
    (S0 - (S1 - (S2 - (S3 - (S4 - S5 / nn) / nn) / nn) / nn) / nn) / n
}

/// R's `bd0(x, np)` (`bd0.c`, Loader's): `x log(x/np) + np - x`, by a series when `x` is near
/// `np`; NaN for non-finite arguments or `np = 0` (R warns).
pub(crate) fn bd0(x: f64, np: f64) -> f64 {
    if !x.is_finite() || !np.is_finite() || np == 0.0 {
        return f64::NAN;
    }
    if (x - np).abs() < 0.1 * (x + np) {
        let d = x - np;
        let mut v = d / (x + np);
        if d != 0.0 && v == 0.0 {
            // v has underflown to 0 (as  x+np = inf)
            let x_ = x / 4.0; // ldexp(x, -2)
            let n_ = np / 4.0;
            v = (x_ - n_) / (x_ + n_);
        }
        let mut s = d / 2.0 * v; // ldexp(d, -1) * v
        if (2.0 * s).abs() < f64::MIN_POSITIVE {
            return 2.0 * s;
        }
        let mut ej = x * v; // as 2*x*v could overflow:  v > 1/2  <==> ej = 2xv > x
        v *= v; // "v = v^2"
        for j in 1..1000 {
            // Taylor series; 1000: no infinite loop as |v| < .1,  v^2000 is "zero"
            ej *= v; // = x v^(2j+1)
            let s_ = s;
            s += ej / f64::from((j << 1) + 1);
            if s == s_ {
                // last term was effectively 0
                return 2.0 * s; // 2*s ; as we dropped '2 *' above
            }
        }
        // the following should _never_ happen (R warns)
    }
    // else:  | x - np |  is not too small
    let lg_x_n = if (x / np).is_finite() {
        (x / np).c_log()
    } else {
        x.c_log() - np.c_log()
    };
    if x > np {
        x * (lg_x_n - 1.0) + np
    } else {
        x * lg_x_n + np - x
    }
}

#[cfg(test)]
#[allow(clippy::excessive_precision)] // R's values, digit for digit
mod tests {
    use super::*;

    #[test]
    fn stirlerr_and_bd0() {
        // stirlerr(n) = lgamma(n + 1) - (n + 1/2) log(n) + n - log(2 pi)/2; n = 1: 1 - log(2 pi)/2
        assert_eq!(stirlerr(1.0), 0.0810614667953272582196702);
        let s = stirlerr(40.0);
        let exact =
            1.0 / (12.0 * 40.0) - 1.0 / (360.0 * 40f64.powi(3)) + 1.0 / (1260.0 * 40f64.powi(5));
        assert!((s - exact).abs() < 1e-14);
        // not a multiple of 1/2: lgamma (n >= 1) and lgamma1p (n < 1); stirlerr(1.25) and
        // stirlerr(0.3) from their definition
        let def = |n: f64| libm_lgamma(n + 1.0) - (n + 0.5) * n.c_log() + n - M_LN_SQRT_2PI;
        assert!((stirlerr(1.25) - def(1.25)).abs() < 1e-15);
        assert!((stirlerr(0.3) - def(0.3)).abs() < 1e-15);
        // bd0(x, x) = 0; bd0(1, 2) = log(1/2) + 2 - 1
        assert_eq!(bd0(3.0, 3.0), 0.0);
        assert!((bd0(1.0, 2.0) - (0.5f64.c_log() + 1.0)).abs() < 1e-15);
        assert!(bd0(f64::INFINITY, 2.0).is_nan());
    }

    #[test]
    fn gamma_functions() {
        // gamma(5) = 24; gamma(1/2) = sqrt(pi); (n - 1)! above 10; lgamma
        assert_eq!(gammafn(5.0), 24.0);
        assert!((gammafn(0.5) - PI.sqrt()).abs() < 1e-15);
        assert_eq!(gammafn(12.0), 39_916_800.0);
        assert!(gammafn(0.0).is_nan() && gammafn(-2.0).is_nan());
        assert!((lgammafn(0.5) - PI.sqrt().c_log()).abs() < 1e-15);
        // lgamma(1.5) = log(sqrt(pi) / 2); lgamma(3.5) = log(15 sqrt(pi) / 8)
        assert!((lgammafn(1.5) - (PI.sqrt() / 2.0).c_log()).abs() < 1e-15);
        assert!((lgammafn(3.5) - (15.0 * PI.sqrt() / 8.0).c_log()).abs() < 1e-14);
        assert!(
            (lgammafn(30.0) - (1..30).map(f64::from).map(f64::c_log).sum::<f64>()).abs() < 1e-12
        );
        // lgamma1p(a) = lgamma(a + 1)
        assert!((lgamma1p(0.25) - lgammafn(1.25)).abs() < 1e-15);
        // glibc's lgamma: lgamma(1) = lgamma(2) = 0, lgamma(1/2) = log(sqrt(pi)), lgamma(4) = log 6
        assert_eq!(libm_lgamma(1.0), 0.0);
        assert_eq!(libm_lgamma(2.0), 0.0);
        assert!((libm_lgamma(0.5) - PI.sqrt().c_log()).abs() < 1e-15);
        assert!((libm_lgamma(4.0) - 6f64.c_log()).abs() < 1e-15);
        assert!((libm_lgamma(20.0) - lgammafn(20.0)).abs() < 1e-13);
        assert_eq!(libm_lgamma(1e-300), -(1e-300f64).c_log());
        // lbeta(a, b) = log(gamma(a) gamma(b) / gamma(a + b)): B(1/2, 1/2) = pi, B(2, 3) = 1/12
        assert!((lbeta(0.5, 0.5) - PI.c_log()).abs() < 1e-15);
        assert!((lbeta(2.0, 3.0) + 12f64.c_log()).abs() < 1e-15);
        assert_eq!(lbeta(0.0, 3.0), f64::INFINITY);
    }

    #[test]
    fn gammafn_takes_stirlerr_above_10_as_r_does() {
        // R's (2*y == (int)2*y) casts the 2 only, so it is always true: gammafn(10.3) takes
        // stirlerr(10.3), not lgammacor(10.3)
        let y: f64 = 10.3;
        let with_stirlerr = ((y - 0.5) * y.c_log() - y + M_LN_SQRT_2PI + stirlerr(y)).c_exp();
        assert_eq!(gammafn(y), with_stirlerr);
    }
}
