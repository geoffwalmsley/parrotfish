//! R's linear interpolation `approx(x, y, xout)` (stats, R 4.6.1: `approx()` in `approx.R`,
//! `regularize.values()`, and `approx1()` in `approx.c`) with its defaults: `method =
//! "linear"`, `rule = 1` (NA outside the range of `x`), `ties = mean`, `na.rm = TRUE`.

use crate::error::{Error, Result};
use crate::rnum;

/// `approx(x, y, xout = xout)$y` for one `xout`, and whether `regularize.values()` collapsed
/// ties of `x` (R then warns "collapsing to unique 'x' values").
///
/// In R's order: the pairs where `x` or `y` is NA (or NaN) are dropped; unless `x` is sorted
/// (`is.unsorted()`), the pairs are put in the order of `x` (`order()`, stable); the `y` of
/// equal `x` are averaged (`tapply(y, match(x, x), mean)`, R's long-double `mean()`). Fewer than
/// two pairs left stops R. Then `approx1()`: NA outside `[x[1], x[n]]`, `y` itself at an `x`,
/// else `y[i] + (y[j] - y[i]) * ((v - x[i]) / (x[j] - x[i]))` on the interval bisection finds. A
/// NaN `xout` is returned as it is.
///
/// # Errors
/// [`Error::ApproxTooFewValues`]: fewer than two pairs without NA.
#[allow(clippy::float_cmp)] // R compares with ==
pub fn approx(x: &[f64], y: &[f64], xout: f64) -> Result<(f64, bool)> {
    // regularize.values: ok <- !(is.na(x) | is.na(y)); x <- x[ok]; y <- y[ok]
    let mut xy: Vec<(f64, f64)> = x
        .iter()
        .zip(y)
        .filter(|(x, y)| !x.is_nan() && !y.is_nan())
        .map(|(&x, &y)| (x, y))
        .collect();
    // if(is.unsorted(x)) { o <- order(x); x <- x[o]; y <- y[o] } (order() is stable)
    if xy.windows(2).any(|w| w[0].0 > w[1].0) {
        // a stable sort, -0 equal to 0 (no NaN is left)
        xy.sort_by(|a, b| a.0.partial_cmp(&b.0).unwrap_or(std::cmp::Ordering::Equal));
    }
    // if(length(ux <- unique(x)) < length(x)): y <- tapply(y, match(x, x), mean)
    let mut collapsed = false;
    let (mut xs, mut ys) = (Vec::with_capacity(xy.len()), Vec::with_capacity(xy.len()));
    let mut i = 0;
    while i < xy.len() {
        let mut j = i + 1;
        while j < xy.len() && xy[j].0 == xy[i].0 {
            j += 1;
        }
        xs.push(xy[i].0);
        if j - i > 1 {
            collapsed = true;
            let group: Vec<f64> = xy[i..j].iter().map(|p| p.1).collect();
            ys.push(rnum::mean(&group));
        } else {
            ys.push(xy[i].1);
        }
        i = j;
    }
    // if(nx <= 1) stop("need at least two non-NA values to interpolate")
    let n = xs.len();
    if n <= 1 {
        return Err(Error::ApproxTooFewValues);
    }
    Ok((approx1(xout, &xs, &ys), collapsed))
}

/// `approx1()` of R's `approx.c` with `rule = 1` (`ylow` and `yhigh` NA), linear.
#[allow(clippy::float_cmp)] // R compares with ==
fn approx1(v: f64, x: &[f64], y: &[f64]) -> f64 {
    // ISNAN(xout[i]) ? xout[i] : approx1(...)
    if v.is_nan() {
        return v;
    }
    let (mut i, mut j) = (0, x.len() - 1);
    // handle out-of-domain points
    if v < x[i] || v > x[j] {
        return f64::NAN;
    }
    // find the correct interval by bisection
    while i + 1 < j {
        let ij = usize::midpoint(i, j);
        if v < x[ij] {
            j = ij;
        } else {
            i = ij;
        }
    }
    if v == x[j] {
        return y[j];
    }
    if v == x[i] {
        return y[i];
    }
    y[i] + (y[j] - y[i]) * ((v - x[i]) / (x[j] - x[i]))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn interpolates_linearly_and_is_na_outside() {
        let (x, y) = ([0.0, 1.0, 2.0, 4.0], [0.0, 10.0, 20.0, 0.0]);
        assert_eq!(approx(&x, &y, 0.5).unwrap(), (5.0, false));
        assert_eq!(approx(&x, &y, 3.0).unwrap(), (10.0, false));
        assert_eq!(approx(&x, &y, 4.0).unwrap(), (0.0, false));
        assert_eq!(approx(&x, &y, 1.0).unwrap(), (10.0, false));
        assert!(approx(&x, &y, -0.1).unwrap().0.is_nan());
        assert!(approx(&x, &y, 4.1).unwrap().0.is_nan());
        assert!(approx(&x, &y, f64::NAN).unwrap().0.is_nan());
    }

    #[test]
    fn drops_na_orders_and_averages_ties() {
        // R: approx(c(2, NA, 0, 1, 1, 3), c(20, 5, 0, 4, 8, NaN), xout = 1.5)
        //   collapsing to unique 'x' values; $y 13
        let x = [2.0, f64::NAN, 0.0, 1.0, 1.0, 3.0];
        let y = [20.0, 5.0, 0.0, 4.0, 8.0, f64::NAN];
        assert_eq!(approx(&x, &y, 1.5).unwrap(), (13.0, true));
        assert_eq!(approx(&x, &y, 1.0).unwrap(), (6.0, true));
        // 3 had a NaN y: outside now
        assert!(approx(&x, &y, 2.5).unwrap().0.is_nan());
    }

    #[test]
    fn needs_two_values() {
        assert_eq!(
            approx(&[1.0, 2.0], &[f64::NAN, 3.0], 1.5),
            Err(Error::ApproxTooFewValues)
        );
        assert_eq!(
            approx(&[1.0, 1.0], &[2.0, 3.0], 1.0),
            Err(Error::ApproxTooFewValues)
        );
    }
}
