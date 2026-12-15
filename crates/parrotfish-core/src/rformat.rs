//! R's conversions between doubles and strings: `as.character(x)` for a double, and
//! `as.numeric(s)` for a string.
//!
//! ELEFAN goes through both: it names the rows and columns of its score matrix with `K` and
//! `Linf` (`dimnames<-` calls `as.character`), and reads its estimates back from those names and
//! from `t_anchor` with `as.numeric(as.character(...))`. The round trip keeps 15 significant
//! digits, so the estimates are not the grid values themselves (`11.1111111111111`, not
//! `100/9`).
//!
//! Ports R 4.6.1 (not TropFishR code): `StringFromReal` and `EncodeRealDrop0`
//! (`src/main/printutils.c`), `formatReal` and `scientific` (`src/main/format.c`), with
//! `R_print.digits = 15` as `coerceToString` (`src/main/coerce.c`) sets it; and `R_strtod5`
//! (`src/main/util.c`), which `String2Real` calls.
//!
//! Both scale by powers of ten in `long double`, which on x86_64 (R's reference platform, and the
//! most common one) is the x87 80-bit format, and then round again to double. That double
//! rounding is not always the correctly rounded result: `formatReal` sometimes counts 14
//! significant digits where 15 round differently (`as.character(0.7511218236759305)` is
//! `"0.75112182367593"`), and `R_strtod` sometimes reads a string one unit in the last place off
//! the nearest double (`as.numeric("0.11044779419899")` is `0.11044779419899001`). About 1 in
//! 3000 values of a uniform sample is affected (`reference/cases/ascharacter.csv`). This module
//! reproduces the x87 arithmetic exactly with integers (`Ld`), so it gives R's x86_64 results
//! on every platform, wasm32 included. (R on aarch64 macOS, whose `long double` is `double`, does
//! not round twice; R on aarch64 Linux uses 128-bit `long double`.)

use crate::rnum::CMath;
use std::cmp::Ordering;

/// R's `as.character(x)` for a double: up to 15 significant digits, trailing zeros dropped,
/// in fixed notation unless scientific is shorter (`"0.1"`, `"11.1111111111111"`, `"1e+05"`,
/// `"4.2252212203283e-09"`).
///
/// NaN gives `"NaN"` (R gives `NA` for its `NA`, which is also a NaN in Rust), infinities
/// `"Inf"` and `"-Inf"`, and -0 gives `"0"`.
///
/// Exact for magnitudes from about 1e-36 to 1e70 (R scales by `10^kp`, which this module computes
/// exactly for `|kp| <= 50`, assuming glibc's `powl` rounds correctly). Outside that range the
/// scaling is done in double, which can differ from R in the last digit.
pub fn as_character(x: f64) -> String {
    if x.is_nan() {
        return "NaN".to_owned();
    }
    if x.is_infinite() {
        return if x > 0.0 { "Inf" } else { "-Inf" }.to_owned();
    }
    // EncodeRealDrop0: if (x == 0.0) x = 0.0 (drops the sign of -0)
    let x = if x == 0.0 { 0.0 } else { x };
    let (w, d, e) = format_real(x);
    let s = if e != 0 {
        encode_scientific(x, w, d)
    } else {
        format!("{x:>w$.d$}")
    };
    drop_trailing_zeros(&s)
}

/// R's `as.numeric(s)` for a string: `String2Real`, which calls `R_strtod` and accepts the
/// string only if nothing but blanks follows the number. `None` where R gives `NA` (with a
/// warning), and for `"NA"`.
///
/// Reads decimal numbers (`"12.5"`, `"-3e-05"`), `"NaN"`, `"Inf"` and `"infinity"` (any case),
/// with optional leading blanks and sign, exactly as R on x86_64 does for up to 19 significant
/// digits and decimal exponents from -300 to 300; beyond those (never produced by
/// [`as_character`]) it rounds correctly, as R does on other platforms. Hexadecimal is not read.
pub fn as_numeric(s: &str) -> Option<f64> {
    let s = s.trim_start_matches(is_c_space);
    // String2Real: NA_STRING and blank strings are NA
    if s.is_empty() || s == "NA" {
        return None;
    }
    let (value, rest) = r_strtod(s)?;
    rest.chars().all(is_c_space).then_some(value)
}

/// C's `isspace` in the C locale.
fn is_c_space(c: char) -> bool {
    matches!(c, ' ' | '\t' | '\n' | '\u{b}' | '\u{c}' | '\r')
}

/// `R_strtod5(str, &endp, '.', NA = FALSE, exact = FALSE)` (`util.c`, lines 2110-2296): the
/// number at the start of `s` and the text after it, or `None` if there is none.
fn r_strtod(s: &str) -> Option<(f64, &str)> {
    let b = s.as_bytes();
    let mut p = 0;
    // optional sign
    let mut sign = 1.0;
    if let Some(&c) = b.first()
        && (c == b'-' || c == b'+')
    {
        if c == b'-' {
            sign = -1.0;
        }
        p += 1;
    }
    let tail = &s[p..];
    let starts =
        |word: &str| tail.len() >= word.len() && tail[..word.len()].eq_ignore_ascii_case(word);
    if starts("NaN") {
        return Some((f64::NAN, &tail[3..]));
    }
    if starts("infinity") {
        return Some((sign * f64::INFINITY, &tail[8..]));
    }
    if starts("Inf") {
        return Some((sign * f64::INFINITY, &tail[3..]));
    }
    if starts("0x") {
        return None; // hexadecimal: not needed, not ported
    }

    // for ( ; *p >= '0' && *p <= '9'; p++, ndigits++) ans = 10*ans + (*p - '0');
    // if (*p == dec) for (p++; ...; p++, ndigits++, expn--) ans = 10*ans + (*p - '0');
    // ans is exact while below 2^64; R rounds each step to 64 bits beyond that.
    let mut ans: u128 = 0;
    let mut exact = true;
    let mut ndigits = 0_i32;
    let mut expn = 0_i32;
    let mut digit = |c: u8, ans: &mut u128| {
        *ans = *ans * 10 + u128::from(c - b'0');
        if *ans > u128::from(u64::MAX) {
            exact = false;
            *ans /= 10; // stop growing: the number is read by the fallback below
        }
    };
    while p < b.len() && b[p].is_ascii_digit() {
        digit(b[p], &mut ans);
        p += 1;
        ndigits += 1;
    }
    if p < b.len() && b[p] == b'.' {
        p += 1;
        while p < b.len() && b[p].is_ascii_digit() {
            digit(b[p], &mut ans);
            p += 1;
            ndigits += 1;
            expn -= 1;
        }
    }
    if ndigits == 0 {
        return None;
    }
    if p < b.len() && (b[p] == b'e' || b[p] == b'E') {
        let mut q = p + 1;
        let mut expsign = 1;
        if q < b.len() && (b[q] == b'-' || b[q] == b'+') {
            if b[q] == b'-' {
                expsign = -1;
            }
            q += 1;
        }
        let start = q;
        let mut n = 0_i32;
        while q < b.len() && b[q].is_ascii_digit() {
            // MAX_EXPONENT_PREFIX 9999
            n = if n < 9999 {
                n * 10 + i32::from(b[q] - b'0')
            } else {
                n
            };
            q += 1;
        }
        if q == start {
            return None; // C17 requires a digit sequence; R backs out to NA
        }
        expn += expsign * n;
        p = q;
    }
    let rest = &s[p..];

    if !exact || !(-300..=300).contains(&expn) {
        // Beyond what as_character produces: read the number correctly rounded.
        let text = &s[..p];
        return text.parse::<f64>().ok().map(|v| (v, rest));
    }
    #[allow(clippy::cast_possible_truncation)] // ans <= u64::MAX, checked above
    let ans = Ld::from_u64(ans as u64);
    // LDOUBLE p10 = 10., fac = 1.0;
    // for (n = |expn|, fac = 1.0; n; n >>= 1, p10 *= p10) if (n & 1) fac *= p10;
    let mut p10 = Ld::from_u64(10);
    let mut fac = Ld::from_u64(1);
    let mut n = expn.unsigned_abs();
    while n != 0 {
        if n & 1 == 1 {
            fac = fac.mul(p10);
        }
        n >>= 1;
        p10 = p10.mul(p10);
    }
    let value = if expn < 0 {
        // positive powers are exact
        ans.div(fac)
    } else if ans.m != 0 {
        ans.mul(fac)
    } else {
        ans
    };
    // explicit overflow to infinity
    if value.cmp(Ld::from_f64(f64::MAX)) == Ordering::Greater {
        return Some((sign * f64::INFINITY, rest));
    }
    // return sign * (double) ans;
    Some((sign * value.to_f64(), rest))
}

/// `formatReal(&x, 1, &w, &d, &e, 0)` (`format.c`, lines 434-514) for one finite double, with
/// `R_print.digits = 15` and `R_print.scipen = 0`: the width `w`, the digits `d` (after the
/// point in fixed notation, of the mantissa in scientific) and `e` (0 for fixed notation, else
/// the number of exponent digits less 1).
fn format_real(x: f64) -> (usize, usize, i32) {
    let (neg, kpower, nsig, roundingwidens) = scientific(x);
    let neg = i32::from(neg);
    // int left = kpower + 1; if (roundingwidens) left--;
    let mut left = kpower + 1;
    if roundingwidens {
        left -= 1;
    }
    let mut sleft = neg + if left <= 0 { 1 } else { left };
    let right = nsig - left;
    // rgt, mxl, mnl, mxsl, mxns of a single value
    let mut rgt = right;
    let (mxl, mnl, mxns) = (left, left, nsig);
    if mxl < 0 {
        sleft = 1 + neg;
    }
    if rgt < 0 {
        rgt = 0;
    }
    let w_f = sleft + rgt + i32::from(rgt != 0);
    let mut e = if mxl > 100 || mnl <= -99 { 2 } else { 1 };
    let mut d = mxns - 1;
    let mut w = neg + i32::from(d > 0) + d + 4 + e;
    if w_f <= w {
        // fixed notation if it needs no more space (R_print.scipen = 0)
        e = 0;
        d = rgt;
        w = w_f;
    }
    #[allow(clippy::cast_sign_loss)] // w and d are not negative
    (w as usize, d as usize, e)
}

/// `scientific(x, &neg, &kpower, &nsig, &roundingwidens)` (`format.c`, lines 312-422), with
/// `R_print.digits = 15`, in R's `long double` branch: `|x| = alpha * 10^kpower`, `nsig` the
/// significant digits of `alpha` rounded to 15 digits (at least 1), and whether rounding makes
/// the number wider (`9999.99999999999999` to `1e+04`).
fn scientific(x: f64) -> (bool, i32, i32, bool) {
    const DIGITS: i32 = 15;
    const KP_MAX: i32 = 27;
    if x == 0.0 {
        return (false, 0, 1, false);
    }
    let neg = x < 0.0;
    let r = x.abs();
    // kp = (int) floor(log10(r)) - R_print.digits + 1
    #[allow(clippy::cast_possible_truncation)] // |log10| <= 324
    let mut kp = r.c_log10().floor() as i32 - DIGITS + 1;
    let mut r_prec = Ld::from_f64(r);
    // use exact scaling factor in long double precision, if possible
    if kp.abs() <= KP_MAX {
        if kp > 0 {
            r_prec = r_prec.div(tbl(kp));
        } else if kp < 0 {
            r_prec = r_prec.mul(tbl(-kp));
        }
    } else {
        // r_prec /= powl(10.0, (long double) kp)
        r_prec = r_prec.div(Ld::pow10(kp));
    }
    if r_prec.cmp(tbl(DIGITS - 1)) == Ordering::Less {
        r_prec = r_prec.mul(Ld::from_u64(10));
        kp -= 1;
    }
    // round alpha to integer, 10^(digits-1) <= alpha <= 10^digits (R: "accuracy limited by
    // double rounding problem, alpha already rounded to 64 bits")
    #[allow(clippy::cast_precision_loss)] // alpha <= 10^15 < 2^53
    let mut alpha = r_prec.nearbyint() as f64;
    let mut nsig = DIGITS;
    for _ in 1..=DIGITS {
        alpha /= 10.0;
        #[allow(clippy::float_cmp)] // R compares exactly
        if alpha == alpha.floor() {
            nsig -= 1;
        } else {
            break;
        }
    }
    if nsig == 0 {
        nsig = 1;
        kp += 1;
    }
    let kpower = kp + DIGITS - 1;

    // int rgt = R_print.digits - *kpower; bounded by 0 and KP_MAX
    let rgt = (DIGITS - kpower).clamp(0, KP_MAX);
    // double fuzz = 0.5/(double)tbl[rgt];
    let fuzz = 0.5 / tbl(rgt).to_f64();
    // *roundingwidens = *kpower > 0 && *kpower <= KP_MAX && r < tbl[*kpower] - fuzz;
    let roundingwidens = kpower > 0
        && kpower <= KP_MAX
        && Ld::from_f64(r).cmp(tbl(kpower).sub(Ld::from_f64(fuzz))) == Ordering::Less;
    (neg, kpower, nsig, roundingwidens)
}

/// `tbl[k]` (`format.c`, line 293): R's table of powers of ten, `long double` but written as
/// double literals (`1e23`, not `1e23L`), so `10^23` to `10^27`, which double cannot hold, are
/// the doubles nearest them, not the exact powers its comment promises.
fn tbl(k: i32) -> Ld {
    const TBL: [f64; 28] = [
        1e00, 1e01, 1e02, 1e03, 1e04, 1e05, 1e06, 1e07, 1e08, 1e09, 1e10, 1e11, 1e12, 1e13, 1e14,
        1e15, 1e16, 1e17, 1e18, 1e19, 1e20, 1e21, 1e22, 1e23, 1e24, 1e25, 1e26, 1e27,
    ];
    Ld::from_f64(TBL[usize::try_from(k).expect("0 <= k <= 27")])
}

/// C's `snprintf(buff, NB, "%#w.de", x)` (or `"%w.de"` for `d = 0`): the mantissa with `d`
/// decimals, and an exponent of at least two digits with its sign.
fn encode_scientific(x: f64, w: usize, d: usize) -> String {
    let s = format!("{x:.d$e}");
    let (mantissa, exponent) = s.split_once('e').expect("{:e} has an exponent");
    let exponent: i32 = exponent.parse().expect("{:e} exponent is an integer");
    let sign = if exponent < 0 { '-' } else { '+' };
    let s = format!("{mantissa}e{sign}{:02}", exponent.unsigned_abs());
    format!("{s:>w$}")
}

/// `EncodeRealDrop0`'s last step: drop the trailing zeros of the decimals, and the point if no
/// decimal is left, keeping any exponent (`"1.50000e-05"` to `"1.5e-05"`, `"2.000"` to `"2"`).
fn drop_trailing_zeros(s: &str) -> String {
    let Some(dot) = s.find('.') else {
        return s.to_owned();
    };
    let digits_end = s[dot + 1..]
        .find(|c: char| !c.is_ascii_digit())
        .map_or(s.len(), |i| dot + 1 + i);
    let decimals = s[dot + 1..digits_end].trim_end_matches('0');
    let mut out = s[..dot].to_owned();
    if !decimals.is_empty() {
        out.push('.');
        out.push_str(decimals);
    }
    out.push_str(&s[digits_end..]);
    out
}

/// A positive x87 extended-precision (`long double`) number, `m * 2^e`, with a 64-bit mantissa
/// (bit 63 set, or `m = 0` for zero). Each operation rounds its exact result once to 64 bits,
/// to nearest with ties to even, as the x87 unit does in R's default precision control. The
/// numbers here are far from the format's overflow and underflow, so its exponent range is not
/// modelled.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
struct Ld {
    m: u64,
    e: i32,
}

impl Ld {
    const ZERO: Self = Self { m: 0, e: 0 };

    fn from_u64(n: u64) -> Self {
        if n == 0 {
            return Self::ZERO;
        }
        let z = n.leading_zeros();
        #[allow(clippy::cast_possible_wrap)] // z < 64
        Self {
            m: n << z,
            e: -(z as i32),
        }
    }

    /// A finite, non-negative double, exactly.
    fn from_f64(x: f64) -> Self {
        debug_assert!(x.is_finite() && x >= 0.0);
        let bits = x.to_bits();
        let exp = i32::try_from((bits >> 52) & 0x7ff).expect("11 bits");
        let frac = bits & ((1 << 52) - 1);
        let (m, e) = if exp == 0 {
            (frac, -1074) // subnormal (or zero)
        } else {
            (frac | (1 << 52), exp - 1075)
        };
        let n = Self::from_u64(m);
        Self { m: n.m, e: n.e + e }
    }

    /// `n * 2^e` rounded to 64 bits, half to even, where `sticky` says whether non-zero bits
    /// lie below `n`'s last bit. `n` must have at least 66 bits when `sticky` is set, so the
    /// rounding bit is in `n`.
    fn round(n: u128, e: i32, sticky: bool) -> Self {
        Self::from_parts(round_bits(n, e, sticky, 64))
    }

    fn from_parts((n, e): (u128, i32)) -> Self {
        if n == 0 {
            return Self::ZERO;
        }
        Self {
            m: u64::try_from(n).expect("rounded to 64 bits"),
            e,
        }
    }

    fn mul(self, other: Self) -> Self {
        if self.m == 0 || other.m == 0 {
            return Self::ZERO;
        }
        Self::round(
            u128::from(self.m) * u128::from(other.m),
            self.e + other.e,
            false,
        )
    }

    fn div(self, other: Self) -> Self {
        assert!(other.m != 0, "division by zero");
        if self.m == 0 {
            return Self::ZERO;
        }
        // (m1 * 2^64) / m2 has 64 or 65 bits; three more from the remainder, then the sticky bit
        let d = u128::from(other.m);
        let n = u128::from(self.m) << 64;
        let (q, r) = (n / d, n % d);
        let n = r << 3;
        let q = (q << 3) | (n / d);
        let r = n % d;
        Self::round(q, self.e - 64 - 3 - other.e, r != 0)
    }

    /// `self - other`, for `self > other >= 0`.
    fn sub(self, other: Self) -> Self {
        assert!(
            self.cmp(other) == Ordering::Greater,
            "sub needs self > other"
        );
        if other.m == 0 {
            return self;
        }
        let shift = u32::try_from(self.e - other.e).expect("self > other, both normalised");
        let a = u128::from(self.m) << 64;
        let b_full = u128::from(other.m) << 64;
        let (b, sticky) = if shift >= 128 {
            (0, true)
        } else {
            (b_full >> shift, b_full & ((1_u128 << shift) - 1) != 0)
        };
        // a - (b + frac), 0 < frac < 1: a - b - 1 with the rest (1 - frac) in the sticky bit
        let diff = a - b - u128::from(sticky);
        Self::round(diff, self.e - 64, sticky)
    }

    /// `10^k` rounded to 64 bits: glibc's `powl(10, k)`, assumed correctly rounded. Only `|k| <=
    /// 50` is computed exactly; further out, in double.
    fn pow10(k: i32) -> Self {
        let n = k.unsigned_abs();
        if n > 50 {
            return Self::from_f64(10_f64.powi(k));
        }
        let five = 5_u128.pow(n); // < 2^117
        #[allow(clippy::cast_possible_wrap)] // n <= 50
        let n_i = n as i32;
        if k >= 0 {
            // 10^k = 5^k * 2^k
            return Self::round(five, n_i, false);
        }
        // 10^-k = 2^-k / 5^k: long division of 1 by 5^k, to 67 bits after the leading one
        let mut q: u128 = 0;
        let mut r: u128 = 1;
        let mut e = 0;
        while q < (1 << 66) {
            r <<= 1;
            q <<= 1;
            e -= 1;
            if r >= five {
                r -= five;
                q |= 1;
            }
        }
        Self::round(q, e - n_i, r != 0)
    }

    fn cmp(self, other: Self) -> Ordering {
        match (self.m == 0, other.m == 0) {
            (true, true) => Ordering::Equal,
            (true, false) => Ordering::Less,
            (false, true) => Ordering::Greater,
            // normalised: the exponent decides, then the mantissa
            (false, false) => self.e.cmp(&other.e).then(self.m.cmp(&other.m)),
        }
    }

    /// `nearbyintl`: the nearest integer, ties to even, for values below 2^63.
    fn nearbyint(self) -> u64 {
        if self.m == 0 {
            return 0;
        }
        if self.e >= 0 {
            return self.m << self.e;
        }
        let shift = self.e.unsigned_abs();
        if shift > 64 {
            return 0; // below 1/2
        }
        let n = u128::from(self.m);
        let q = n >> shift;
        let rem = n & ((1 << shift) - 1);
        let half = 1_u128 << (shift - 1);
        let up = rem > half || (rem == half && q & 1 == 1);
        u64::try_from(q + u128::from(up)).expect("below 2^63")
    }

    /// `(double) x`: rounded to 53 bits, half to even (to fewer below double's normal range;
    /// infinite above it).
    fn to_f64(self) -> f64 {
        if self.m == 0 {
            return 0.0;
        }
        let (q, e) = round_bits(u128::from(self.m), self.e, false, 53);
        let q = u64::try_from(q).expect("53 bits");
        // q in [2^52, 2^53): biased exponent e + 52 + 1023
        let biased = e + 52 + 1023;
        if (1..=2046).contains(&biased) {
            let biased = u64::try_from(biased).expect("positive");
            f64::from_bits((biased << 52) | (q & ((1 << 52) - 1)))
        } else if biased < 1 {
            // subnormal: R's (double) rounds the 64-bit mantissa once, to the bits left
            let shift = u32::try_from(-1074 - self.e).expect("below the normal range");
            if shift >= 66 {
                return 0.0;
            }
            let n = u128::from(self.m);
            let q = n >> shift;
            let rem = n & ((1 << shift) - 1);
            let half = 1_u128 << (shift - 1);
            let up = rem > half || (rem == half && q & 1 == 1);
            f64::from_bits(u64::try_from(q + u128::from(up)).expect("at most 2^52"))
        } else {
            f64::INFINITY
        }
    }
}

/// `n * 2^e` (plus a fraction of its last bit if `sticky`) rounded to `bits` significant bits,
/// half to even: the mantissa (with its top bit set) and exponent.
fn round_bits(n: u128, e: i32, sticky: bool, bits: u32) -> (u128, i32) {
    if n == 0 {
        return (0, 0);
    }
    let len = 128 - n.leading_zeros();
    if len <= bits {
        debug_assert!(!sticky || len < bits, "too few bits to round");
        let s = bits - len;
        #[allow(clippy::cast_possible_wrap)] // s < 128
        return (n << s, e - s as i32);
    }
    let shift = len - bits;
    let q = n >> shift;
    let rem = n & ((1 << shift) - 1);
    let half = 1_u128 << (shift - 1);
    let up = rem > half || (rem == half && (sticky || q & 1 == 1));
    let (mut q, mut e) = (q + u128::from(up), e + i32::try_from(shift).expect("< 128"));
    if q == 1 << bits {
        q >>= 1;
        e += 1;
    }
    (q, e)
}

#[cfg(test)]
#[allow(clippy::float_cmp, clippy::excessive_precision)] // R's values, written with %.17g
mod tests {
    use super::*;

    #[test]
    fn as_character_matches_r() {
        // R 4.6.1 on x86_64 (reference/output/ascharacter/)
        let cases = [
            (0.0, "0"),
            (-0.0, "0"),
            (1.0, "1"),
            (-1.0, "-1"),
            (0.1, "0.1"),
            (0.1 + 0.2, "0.3"),
            (1.0 / 3.0, "0.333333333333333"),
            (2.0 / 3.0, "0.666666666666667"),
            (100.0, "100"),
            (1e5, "1e+05"),
            (1e15, "1e+15"),
            (123_456_789_012_345_678.0, "123456789012345680"),
            (99_999.999_999_999_99, "1e+05"),
            (0.999_999_999_999_999_9, "1"),
            (0.000_123_456_789, "0.000123456789"),
            (1_234_567.1, "1234567.1"),
            (10.0 + 10.0 / 9.0, "11.1111111111111"),
            (3.141_592_653_589_793_1e-36, "3.14159265358979e-36"),
            (f64::INFINITY, "Inf"),
            (f64::NEG_INFINITY, "-Inf"),
            (f64::NAN, "NaN"),
        ];
        for (x, r) in cases {
            assert_eq!(as_character(x), r, "as.character({x:e})");
        }
    }

    /// formatReal scales by 10^14 in long double, which rounds 0.7511218236759305000 (just
    /// above the half at the 16th digit) to the half, and nearbyintl takes it to the even
    /// 751121823675930: R prints 14 digits.
    #[test]
    fn format_real_rounds_twice_as_r() {
        assert_eq!(as_character(0.751_121_823_675_930_5), "0.75112182367593");
        assert_eq!(
            format!("{:.14e}", 0.751_121_823_675_930_5_f64),
            "7.51121823675931e-1"
        );
        assert_eq!(
            as_character(4.225_221_220_328_305_2e-9),
            "4.2252212203283e-09"
        );
    }

    #[test]
    fn as_numeric_matches_r() {
        let cases = [
            ("0", 0.0),
            ("0.1", 0.1),
            ("11.1111111111111", 11.111_111_111_111_1),
            ("1e+05", 1e5),
            ("-1", -1.0),
            ("  2.5", 2.5),
            ("1.06", 1.060_000_000_000_000_1),
            // R_strtod divides in long double, then rounds again: one ulp off the nearest
            ("0.11044779419899", 0.110_447_794_198_990_01),
            ("0.333333333333333", 0.333_333_333_333_332_98),
            ("Inf", f64::INFINITY),
            ("-inf", f64::NEG_INFINITY),
        ];
        for (s, r) in cases {
            assert_eq!(as_numeric(s), Some(r), "as.numeric(\"{s}\")");
        }
        assert_ne!(
            "0.11044779419899".parse::<f64>(),
            Ok(0.110_447_794_198_990_01)
        );
        assert!(as_numeric("NaN").unwrap().is_nan());
        for na in ["", "NA", "abc", "1.5x", "1e", "."] {
            assert_eq!(as_numeric(na), None, "as.numeric(\"{na}\")");
        }
        assert_eq!(as_numeric("1.5 "), Some(1.5));
        assert_eq!(
            as_numeric("-0").map(f64::to_bits),
            Some((-0.0_f64).to_bits())
        );
    }

    #[test]
    fn drop_trailing_zeros_keeps_the_exponent() {
        assert_eq!(drop_trailing_zeros("1.50000e-05"), "1.5e-05");
        assert_eq!(drop_trailing_zeros("2.000"), "2");
        assert_eq!(drop_trailing_zeros("2.000e+10"), "2e+10");
        assert_eq!(drop_trailing_zeros("10"), "10");
        assert_eq!(drop_trailing_zeros("0.10"), "0.1");
    }

    #[test]
    fn long_double_arithmetic() {
        let ten = Ld::from_u64(10);
        assert_eq!(Ld::pow10(1), ten);
        assert_eq!(Ld::pow10(27).to_f64(), 1e27);
        assert_eq!(tbl(22), Ld::pow10(22));
        assert_ne!(tbl(23), Ld::pow10(23)); // a double literal, not 10^23
        assert_eq!(Ld::from_u64(1).div(Ld::pow10(1)).to_f64(), 0.1);
        assert_eq!(Ld::pow10(-1).to_f64(), 0.1);
        assert_eq!(Ld::from_f64(0.1).mul(ten).to_f64(), 1.0);
        assert_eq!(Ld::from_f64(2.5).nearbyint(), 2);
        assert_eq!(Ld::from_f64(3.5).nearbyint(), 4);
        assert_eq!(Ld::from_f64(10.0).sub(Ld::from_f64(0.5)).to_f64(), 9.5);
        assert_eq!(Ld::from_f64(5e-324).to_f64(), 5e-324);
        // 2^64 - 1025 is exact in long double, and rounds down to 53 bits
        let y = Ld::from_u64(u64::MAX - 1024);
        assert_eq!(y.to_f64(), 18_446_744_073_709_549_568.0);
    }
}
