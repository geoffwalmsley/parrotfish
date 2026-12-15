//! Age at length, the inverse of the VBGF: TropFishR's `VBGF(param, L = L)` (`R/VBGF.R`,
//! lines 109-150 at the pinned commit).
//!
//! The special VBGF (`C = 0`, `D = 1`) inverts in closed form (line 111):
//!
//! ```text
//! t(L) = t0 - log(1 - L/Linf) / K
//! ```
//!
//! Otherwise (lines 113-149) R tabulates the lengths of [`length_at_age`] every 0.001 years
//! from `t0 - 1` to ten years past the age of the largest length below `Linf`, and looks the
//! lengths up in that table: by linear interpolation while length increases with age
//! (`C <= 1`), else at the closest length. The R behaviours reproduced on purpose are listed in
//! TECHNICAL.md, "Age at length".

use super::vbgf::{VbgfParams, length_at_age};
use crate::error::{Error, LookupTableError, Result};
use crate::rnum;

/// The most ages Rust puts in the lookup table: 10^7, 80 MB of ages and as much of lengths,
/// about 10^4 years (R allows 2^31 - 1; TECHNICAL.md, "Input validation").
pub const MAX_LOOKUP_AGES: usize = 10_000_000;

/// Age at length: TropFishR's `VBGF(param, L = L)` (`R/VBGF.R`, lines 68-150).
///
/// One age per length, in the order of `l`. For the special VBGF (`C = 0` and `D = 1`) the
/// closed form: `Inf` at `Linf`, NaN above it, negative ages for negative lengths. Otherwise
/// from R's lookup table of ages, which gives `Inf` at `Linf`, NaN above it and for a missing
/// length, and the table's first age, `t0 - 1`, for lengths below its first length.
///
/// Fails, as R stops, when `l` is empty or its first length is NaN (R checks only `L[1]`),
/// when `Linf` is NaN, when `C` or `D` is NaN, when the lookup table cannot be laid out
/// (`t0` not finite, or `t0 - 1` above `tmax + 10`), and when its lengths decrease or have NaN
/// with `C <= 1` (as for `D != 1`, since the table starts a year before `t0`). Rust also
/// rejects a missing length or `D` when `C > 1`, more than [`MAX_LOOKUP_AGES`] ages, and a
/// table of a single age when `C <= 1`.
#[allow(clippy::float_cmp)] // R compares exactly
pub fn age_at_length(param: &VbgfParams, l: &[f64]) -> Result<Vec<f64>> {
    // if(is.na(t[1]) & is.na(L[1])) stop("Either length L or age t has to be provided ...")
    if l.first().is_none_or(|l1| l1.is_nan()) {
        return Err(Error::MissingFirstLength);
    }
    // if(is.na(Linf) & is.na(Winf)) stop("You have to provide either Linf or Winf.")
    if param.linf.is_nan() {
        return Err(Error::MissingLinf);
    }
    let VbgfParams { linf, k, c, d, .. } = *param;
    // if("t_anchor" %in% names(res)) t0 <- res$t_anchor
    let t0 = param.t_anchor.unwrap_or(param.t0);

    // if(D == 1 & C == 0): NA & TRUE and NA & NA are NA, which stops R ("missing value where
    // TRUE/FALSE needed"), and so does if(C <= 1) further down for any NA C.
    if c.is_nan() {
        return Err(Error::MissingVbgfParameter("C"));
    }
    // With C != 0, NA & FALSE is FALSE and R carries on with a NaN D: its lookup table is all
    // NaN, which findInterval rejects for C <= 1 (below). For C > 1 which.min drops every
    // length, so Rust rejects that NaN D here.
    if d.is_nan() && (c == 0.0 || c > 1.0) {
        return Err(Error::MissingVbgfParameter("D"));
    }
    if d == 1.0 && c == 0.0 {
        // res <- t0 - (log(1-L/Linf)/K)
        return Ok(l
            .iter()
            .map(|&l| t0 - rnum::c_log(1.0 - l / linf) / k)
            .collect());
    }

    // Lsub <- L[is.finite(L) & L < Linf]
    let lsub_max = l
        .iter()
        .copied()
        .filter(|&l| l.is_finite() && l < linf)
        .fold(None, |m: Option<f64>, l| Some(m.map_or(l, |m| m.max(l))));
    // tmax <- (t0 * K * D - log(1 - exp(D*log(max(Lsub)/Linf)))) / (K*D); 40 if not finite.
    // Scalars: C's exp and log.
    let tmax = lsub_max.map_or(f64::NAN, |m| {
        (t0 * k * d - rnum::c_log(1.0 - rnum::c_exp(d * rnum::c_log(m / linf)))) / (k * d)
    });
    let tmax = if tmax.is_finite() { tmax } else { 40.0 };
    // lookup_age <- seq((t0 - 1),(tmax+10),0.001)
    let (from, to) = (t0 - 1.0, tmax + 10.0);
    let lookup_age = seq_by_thousandth(from, to).map_err(|reason| Error::InvalidLookupTable {
        from,
        to,
        reason,
    })?;
    // lookup_length <- Linf * (1 - exp(-(K * D * (lookup_age - t0) + ...))) ^ (1/D): the VBGF
    // itself, with R's exp() and sin() of a vector
    let lookup_length = length_at_age(param, &lookup_age)?;

    let mut res = if c <= 1.0 {
        if lookup_age.len() < 2 {
            return Err(Error::InvalidLookupTable {
                from,
                to,
                reason: LookupTableError::TooFew,
            });
        }
        interpolate(&lookup_age, &lookup_length, l)?
    } else {
        closest(&lookup_age, &lookup_length, l)?
    };
    // res[L == Linf] <- Inf; res[L > Linf] <- NaN
    for (r, &l) in res.iter_mut().zip(l) {
        if l == linf {
            *r = f64::INFINITY;
        } else if l > linf {
            *r = f64::NAN;
        }
    }
    Ok(res)
}

/// `C <= 1` (lines 131-140): linear interpolation in the lookup table, after
/// `findInterval(L, lookup_length)`, which stops unless the lengths are sorted and have no NaN.
fn interpolate(age: &[f64], length: &[f64], l: &[f64]) -> Result<Vec<f64>> {
    // findInterval: if(!identical(FALSE, is.unsorted(vec))) stop(...)
    if length.iter().any(|v| v.is_nan()) || length.windows(2).any(|w| w[0] > w[1]) {
        return Err(Error::LookupTableUnsorted);
    }
    let nl = length.len();
    Ok(l.iter()
        .map(|&x| {
            if x.is_nan() {
                return f64::NAN; // findInterval gives NA, and so does everything after
            }
            // i <- findInterval(L, lookup_length); i <- pmin(pmax(i, 1), nl - 1) (1-based)
            let i = length.partition_point(|&v| v <= x).clamp(1, nl - 1);
            let (l0, l1) = (length[i - 1], length[i]);
            let (a0, a1) = (age[i - 1], age[i]);
            // d <- lookup_length[i + 1] - lookup_length[i]
            let d = l1 - l0;
            // w <- ifelse(d > 0, (L - lookup_length[i]) / d, 0); w <- pmin(pmax(w, 0), 1)
            let w = if d > 0.0 { (x - l0) / d } else { 0.0 };
            let w = w.clamp(0.0, 1.0);
            // lookup_age[i] + w * (lookup_age[i + 1] - lookup_age[i])
            a0 + w * (a1 - a0)
        })
        .collect())
}

/// `C > 1` (lines 142-144): the age of the closest length in the lookup table,
/// `which.min((lookup_length - x)^2)`: the first smallest square, ignoring NaN.
fn closest(age: &[f64], length: &[f64], l: &[f64]) -> Result<Vec<f64>> {
    l.iter()
        .enumerate()
        .map(|(index, &x)| {
            let mut best: Option<(usize, f64)> = None;
            for (i, &v) in length.iter().enumerate() {
                let sq = (v - x) * (v - x);
                if !sq.is_nan() && best.is_none_or(|(_, b)| sq < b) {
                    best = Some((i, sq));
                }
            }
            // which.min of all NaN is integer(0), which unlist() drops
            best.map(|(i, _)| age[i])
                .ok_or(Error::MissingLengthNonMonotonic { index })
        })
        .collect()
}

/// R's `seq(from, to, 0.001)` (`seq.default`, R 4.6.1) for the lookup table: `from + (0:n) *
/// 0.001` with `n = as.integer((to - from)/0.001 + 1e-10)`, cut back to `to` by `pmin`.
#[allow(clippy::float_cmp)] // seq.default compares exactly
fn seq_by_thousandth(from: f64, to: f64) -> std::result::Result<Vec<f64>, LookupTableError> {
    let by = 0.001;
    // if (!is.finite(from)) stop("'from' must be a finite number"); `to` is finite here
    if !from.is_finite() || !to.is_finite() {
        return Err(LookupTableError::NotFinite);
    }
    // if(del == 0 && to == 0) return(to)
    let del = to - from;
    if del == 0.0 && to == 0.0 {
        return Ok(vec![to]);
    }
    // n <- del/by (finite: from and to are finite and del does not overflow at these scales)
    let n = del / by;
    if !n.is_finite() {
        return Err(LookupTableError::TooMany);
    }
    // if(n < 0L) stop("wrong sign in 'by' argument")
    if n < 0.0 {
        return Err(LookupTableError::WrongSign);
    }
    // if(n > .Machine$integer.max) stop("'by' argument is much too small"); Rust's own limit
    #[allow(clippy::cast_precision_loss)] // a small constant
    if n + 1.0 > MAX_LOOKUP_AGES as f64 {
        return Err(LookupTableError::TooMany);
    }
    // if (abs(del)/max(abs(to), abs(from)) < 100*.Machine$double.eps) return(from)
    if del.abs() / to.abs().max(from.abs()) < 100.0 * f64::EPSILON {
        return Ok(vec![from]);
    }
    // n <- as.integer(n + 1e-10); x <- from + (0L:n) * by; pmin(x, to)
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // 0 <= n < 10^7
    let n = (n + 1e-10) as u32;
    Ok((0..=n)
        .map(|i| (from + f64::from(i) * by).min(to))
        .collect())
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant
mod tests {
    use super::*;
    use crate::rnum::CMath;

    fn seasonal(c: f64) -> VbgfParams {
        VbgfParams {
            c,
            ..VbgfParams::new(80.0, 0.5)
        }
    }

    #[test]
    fn closed_form_inverts_the_special_vbgf() {
        let par = VbgfParams {
            t0: -0.2,
            ..VbgfParams::new(80.0, 0.5)
        };
        let t = age_at_length(&par, &[0.0, 40.0, 80.0, 85.0, -8.0]).unwrap();
        assert_eq!(t[0], -0.2 - (1.0f64).c_log() / 0.5);
        // 40 = Linf/2: t0 + log(2)/K
        assert_eq!(t[1], -0.2 - (0.5f64).c_log() / 0.5);
        assert_eq!(t[2], f64::INFINITY);
        assert!(t[3].is_nan());
        assert!(t[4] < -0.2);
        // and back: length_at_age(age_at_length(L)) is L
        let l = [5.0, 20.0, 60.0];
        let back = length_at_age(&par, &age_at_length(&par, &l).unwrap()).unwrap();
        for (a, b) in back.iter().zip(l) {
            assert!((a - b).abs() < 1e-12);
        }
    }

    #[test]
    fn lookup_table_inverts_the_seasonal_vbgf_to_its_step() {
        let par = VbgfParams {
            ts: 0.3,
            ..seasonal(0.5)
        };
        let l = [5.0, 20.0, 40.0, 60.0, 79.0];
        let t = age_at_length(&par, &l).unwrap();
        let back = length_at_age(&par, &t).unwrap();
        for (a, b) in back.iter().zip(l) {
            // linear interpolation between ages 0.001 apart
            assert!((a - b).abs() < 1e-5 * 80.0, "{a} vs {b}");
        }
    }

    #[test]
    fn lookup_table_ends() {
        let par = seasonal(0.3);
        let t = age_at_length(
            &par,
            &[80.0, 81.0, f64::NAN, -60.0, f64::NEG_INFINITY, 10.0],
        )
        .unwrap();
        assert_eq!(t[0], f64::INFINITY);
        assert!(t[1].is_nan() && t[2].is_nan());
        // below the table's first length (about -52 at t0 - 1): its first age, t0 - 1
        assert_eq!(t[3], -1.0);
        assert_eq!(t[4], -1.0);
        assert!(t[5] > 0.0);
    }

    #[test]
    fn closest_length_when_c_above_1() {
        let par = seasonal(1.5);
        let t = age_at_length(&par, &[20.0, 90.0]).unwrap();
        assert!(t[0] > 0.0);
        assert!(t[1].is_nan());
        assert_eq!(
            age_at_length(&par, &[20.0, f64::NAN]),
            Err(Error::MissingLengthNonMonotonic { index: 1 })
        );
    }

    #[test]
    fn stops_where_r_stops() {
        let par = seasonal(0.3);
        assert_eq!(age_at_length(&par, &[]), Err(Error::MissingFirstLength));
        assert_eq!(
            age_at_length(&par, &[f64::NAN, 1.0]),
            Err(Error::MissingFirstLength)
        );
        let na_linf = VbgfParams::new(f64::NAN, 0.5);
        assert_eq!(age_at_length(&na_linf, &[1.0]), Err(Error::MissingLinf));
        assert_eq!(
            age_at_length(&seasonal(f64::NAN), &[1.0]),
            Err(Error::MissingVbgfParameter("C"))
        );
        // D = 0.5: lengths before t0 are squared, so the table first decreases
        let d_half = VbgfParams {
            d: 0.5,
            ..VbgfParams::new(80.0, 0.5)
        };
        assert_eq!(
            age_at_length(&d_half, &[10.0]),
            Err(Error::LookupTableUnsorted)
        );
        // t0 - 1 above tmax + 10 (no length below Linf: tmax = 40)
        let late = VbgfParams { t0: 100.0, ..par };
        assert!(matches!(
            age_at_length(&late, &[90.0]),
            Err(Error::InvalidLookupTable {
                reason: LookupTableError::WrongSign,
                ..
            })
        ));
    }

    #[test]
    fn seq_by_thousandth_follows_r() {
        let s = seq_by_thousandth(-1.0, 1.0).unwrap();
        assert_eq!(s.len(), 2001);
        assert_eq!(s[1], -1.0 + 0.001);
        assert_eq!(s[2000], 1.0);
        assert_eq!(seq_by_thousandth(0.0, 0.0).unwrap(), [0.0]);
        assert_eq!(
            seq_by_thousandth(f64::NAN, 1.0),
            Err(LookupTableError::NotFinite)
        );
        assert_eq!(seq_by_thousandth(0.0, 1e5), Err(LookupTableError::TooMany));
    }
}
