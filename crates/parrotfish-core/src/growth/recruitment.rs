//! The seasonal recruitment pattern: TropFishR's `recruitment(param, tsample, catch_column,
//! plot = FALSE)` (`R/recruitment.R` at the pinned commit).
//!
//! Each length class is projected back along the (generalised, seasonalised) VBGF to the time
//! it had length zero, `ti`; the fraction of the year of that time gives its month, and the
//! catch is summed by month, for each catch set, then averaged over the sets. The R behaviours
//! reproduced on purpose are listed in TECHNICAL.md, "recruitment".

use std::f64::consts::PI;

use ndarray::{Array2, ArrayView1, Axis};

use crate::error::{Error, Result};
use crate::mortality::catch_curve::age_classes;
use crate::mortality::{AgeClasses, Catch};
use crate::rnum;
use crate::rnum::CMath;

/// R's `month.abb`.
const MONTH_ABB: [&str; 12] = [
    "Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec",
];

/// `recruitment`'s `param`: R's list of `midLengths`, `catch` and the growth parameters.
///
/// R reads `t0`, `D`, `C` and `ts` with `ifelse(name %in% names(res), res$name, default)`,
/// which keeps only the first element of a vector: give that one.
#[derive(Debug, Clone, Copy)]
pub struct RecruitmentParams<'a> {
    /// `param$midLengths`: numbers, or labels read up to a `+` (`"98+"` is 98), as
    /// `catchCurve` reads them.
    pub mid_lengths: AgeClasses<'a>,
    /// `param$catch`: a vector (one catch set), or a matrix or data frame of a column per
    /// sample (a catch set each), a row per length class.
    pub catch: Catch<'a>,
    /// `param$Linf`; `None` for a list without it ([`Error::RecruitmentEmpty`], as R stops).
    pub linf: Option<f64>,
    /// `param$K`; `None` for a list without it ([`Error::RecruitmentEmpty`]).
    pub k: Option<f64>,
    /// `param$t0`; `None` for a list without it: R takes 0, and returns no `months_abb`.
    pub t0: Option<f64>,
    /// `param$D`: R's default 1.
    pub d: f64,
    /// `param$C`: R's default 0.
    pub c: f64,
    /// `param$ts`: R's default 0.
    pub ts: f64,
}

impl<'a> RecruitmentParams<'a> {
    /// `param` with R's defaults: no `t0`, `D = 1`, `C = 0`, `ts = 0`.
    #[must_use]
    pub fn new(
        mid_lengths: AgeClasses<'a>,
        catch: Catch<'a>,
        linf: Option<f64>,
        k: Option<f64>,
    ) -> Self {
        Self {
            mid_lengths,
            catch,
            linf,
            k,
            t0: None,
            d: 1.0,
            c: 0.0,
            ts: 0.0,
        }
    }
}

/// What `recruitment` adds to `param` (R's list of class `recruitment`, without the plot).
#[derive(Debug, Clone, PartialEq)]
pub struct Recruitment {
    /// `ti`: the time at length zero relative to the sampling time, a row per catch, a column
    /// per catch set. NaN (R's `NaN`) for a length above `Linf`, `Inf` at it.
    pub ti: Array2<f64>,
    /// `tS_frac`: `ti - floor(ti)`, its fraction of the year.
    pub ts_frac: Array2<f64>,
    /// `cor_months`: `floor(tS_frac * 12 + 1)`, the month (13 when `tS_frac` is 1).
    pub cor_months: Array2<f64>,
    /// `months`: `1:12`.
    pub months: [u32; 12],
    /// `months_abb`: `month.abb`, only when `param` has `t0`.
    pub months_abb: Option<[&'static str; 12]>,
    /// `all_recruits`: the catch of each month (a row) in each catch set (a column).
    pub all_recruits: Array2<f64>,
    /// `mean_recruits`: the mean over the catch sets of each month.
    pub mean_recruits: Vec<f64>,
    /// `per_recruits`: `mean_recruits` as a percentage of its total (NaN for a total of 0).
    pub per_recruits: Vec<f64>,
    /// Whether R returns `ti`, `tS_frac`, `cor_months` and `all_recruits` as vectors (one
    /// catch set: R's `ti[,1]`) rather than matrices.
    pub vectors: bool,
}

/// The catch sets: each column of `catch` (R's `if(is.na(catch_column))`; a vector is one),
/// or its column `catch_column` (`res$catch[,catch_column]`, a vector).
fn catch_sets<'c>(
    catch: Catch<'c>,
    catch_column: Option<&[usize]>,
) -> Result<Vec<ArrayView1<'c, f64>>> {
    let columns = |m: ndarray::ArrayView2<'c, f64>| -> Vec<ArrayView1<'c, f64>> {
        (0..m.ncols())
            .map(|j| m.index_axis_move(Axis(1), j))
            .collect()
    };
    match catch_column {
        // if(is.na(catch_column)) catch <- res$catch
        None => Ok(match catch {
            Catch::Vector(v) => vec![ArrayView1::from(v)],
            Catch::Matrix(m) | Catch::Frame(m) => columns(m),
        }),
        // if(is.na(catch_column)) of a vector stops ("the condition has length > 1")
        Some(cols) if cols.len() != 1 => Err(Error::RecruitmentCatchColumns { given: cols.len() }),
        // if(!is.na(catch_column)) catch <- res$catch[,catch_column]
        Some(&[column]) => match catch {
            Catch::Vector(_) => Err(Error::CatchColumnsWithVector),
            Catch::Matrix(m) | Catch::Frame(m) => {
                if column < m.ncols() {
                    Ok(vec![m.index_axis_move(Axis(1), column)])
                } else {
                    Err(Error::InvalidCatchColumn {
                        column,
                        ncol: m.ncols(),
                    })
                }
            }
        },
        Some(_) => unreachable!("one column, matched above"),
    }
}

/// TropFishR's `recruitment(param, tsample, catch_column, plot = FALSE)`
/// (`R/recruitment.R`): the seasonal recruitment pattern.
///
/// `tsample` is the sampling time of each catch set, as a fraction of the year; with one set,
/// R uses the whole vector, recycled over the length classes. `catch_column` (0-based) is R's:
/// `None` (R's `NA`) uses every column of a catch matrix, a column a vector.
///
/// For each set, R's line 156:
/// `ti <- (log(1 - (L/Linf)^D) + C * ((K*D)/2*pi)*sin(2*pi)*((t0-tsampli)-ts))/(-K*D) + t0 -
/// tsampli`, read as R reads it: `((K*D)/2)*pi`, and `sin(2*pi)` C's `sin` of the double
/// nearest 2 pi, about -2.45e-16, not 0. Then `tS_frac <- ti - floor(ti)`, the month
/// `floor(tS_frac*12 + 1)`, and `aggregate(catch, by = month, sum, na.rm = TRUE)` merged into
/// `1:12`: a month 13 and the NaN months are dropped, a month without catch is 0.
///
/// # Errors
///
/// As R stops, in R's order: [`Error::EmptyAgeLabel`] for an empty label (R's `rbind()` drops
/// it, and the classes no longer line up with the catch); [`Error::RecruitmentCatchColumns`]
/// for several columns, [`Error::CatchColumnsWithVector`] for a column of a catch vector and
/// [`Error::InvalidCatchColumn`] for one beyond the matrix; [`Error::RecruitmentEmpty`]
/// without `Linf`, `K`, length classes or sampling times; [`Error::RecruitmentLengthsDiffer`]
/// when the catches are not a multiple of the classes (and sampling times);
/// [`Error::RecruitmentNoMonths`] for a set with no month at all.
pub fn recruitment(
    param: &RecruitmentParams<'_>,
    tsample: &[f64],
    catch_column: Option<&[usize]>,
) -> Result<Recruitment> {
    // t0 <- ifelse("t0" %in% names(res), res$t0, 0); D, C, ts the same
    let t0 = param.t0.unwrap_or(0.0);
    let (d, c, ts) = (param.d, param.c, param.ts);
    // classes.num <- as.numeric(do.call(rbind, strsplit(classes, split="\\+"))[,1])
    let classes = age_classes(param.mid_lengths)?;
    let sets = catch_sets(param.catch, catch_column)?;
    if sets.is_empty() {
        // a matrix of no column: for(i in 1:0) runs i = 1, and catch[,1] stops
        return Err(Error::InvalidCatchColumn { column: 0, ncol: 0 });
    }
    let catch_sets = sets.len();
    let len_catch = sets.first().map_or(0, ArrayView1::len);

    // the seasonal term's factors that do not depend on tsampli: C * ((K*D)/2*pi) * sin(2*pi)
    let sin_2pi = (2.0 * PI).c_sin();
    let mut ti = Array2::from_elem((len_catch, catch_sets), f64::NAN);
    let mut ts_frac = ti.clone();
    let mut correspond_month = ti.clone();
    let mut n_months_loop = Array2::from_elem((12, catch_sets), f64::NAN);
    for (i, catchi) in sets.iter().enumerate() {
        // tsampli <- tsample[i] (NA beyond tsample), or the whole tsample for one set
        let tsampli: Vec<f64> = if catch_sets > 1 {
            vec![tsample.get(i).copied().unwrap_or(f64::NAN)]
        } else {
            tsample.to_vec()
        };
        // the length of the right-hand side: R's arithmetic recycles to the longer operand,
        // and Linf or K missing (NULL) makes it numeric(0)
        let empty = match (param.linf, param.k) {
            (None, _) => Some("Linf"),
            (_, None) => Some("K"),
            _ if classes.is_empty() => Some("the mid-lengths"),
            _ if tsampli.is_empty() => Some("tsample"),
            _ => None,
        };
        let n = if empty.is_some() {
            0
        } else {
            classes.len().max(tsampli.len())
        };
        // ti[,i] <- ...: a value of length 0 stops ("replacement has length zero"), one whose
        // length does not divide the rows too ("not a multiple of replacement length")
        if n == 0 {
            if len_catch > 0 {
                return Err(Error::RecruitmentEmpty {
                    what: empty.unwrap_or("tsample"),
                });
            }
        } else if len_catch % n != 0 {
            return Err(Error::RecruitmentLengthsDiffer {
                catches: len_catch,
                classes: classes.len(),
                tsample: tsampli.len(),
            });
        }
        let (linf, k) = (param.linf.unwrap_or(f64::NAN), param.k.unwrap_or(f64::NAN));
        let rhs: Vec<f64> = (0..n)
            .map(|j| {
                let l = classes[j % classes.len()];
                let tsampl = tsampli[j % tsampli.len()];
                // log(1 - (classes.num/Linf)^D)
                let a = (1.0 - rnum::pow(l / linf, d)).c_log();
                // C * ((K*D)/2*pi)*sin(2*pi)*((t0-tsampli)-ts)
                let b = c * ((k * d) / 2.0 * PI) * sin_2pi * ((t0 - tsampl) - ts);
                // (...)/(-K*D) + t0 - tsampli
                (a + b) / (-k * d) + t0 - tsampl
            })
            .collect();
        for r in 0..len_catch {
            let t = rhs[r % n];
            ti[[r, i]] = t;
            // tS_frac[,i] <- ti[,i] - floor(ti[,i])
            let frac = t - t.floor();
            ts_frac[[r, i]] = frac;
            // correspond_month[,i] <- floor(tS_frac[,i] * 12 + 1)
            correspond_month[[r, i]] = (frac * 12.0 + 1.0).floor();
        }
        // aggregate(list(numbers=catchi), by = list(month = ...), sum, na.rm = TRUE): the rows
        // whose month is NA dropped, a sum per month in the order of the rows
        let months = correspond_month.column(i);
        if months.iter().all(|m| m.is_nan()) {
            // no row: numbers is a list, and R stops at the next use of N_months_loop
            return Err(Error::RecruitmentNoMonths { set: i });
        }
        for m in 1..=12_u32 {
            // the months are whole numbers (floor), as aggregate's grouping compares them
            #[allow(clippy::float_cmp)]
            let numbers = rnum::sum(
                months
                    .iter()
                    .zip(catchi.iter())
                    .filter(|&(&month, &x)| month == f64::from(m) && !x.is_nan())
                    .map(|(_, &x)| x),
            );
            // merge(res_months, ..., all.x = TRUE) keeps months 1 to 12 (a month 13 is
            // dropped); N_months_all$numbers[is.na(N_months_all$numbers)] <- 0, a NaN sum too
            n_months_loop[[m as usize - 1, i]] = if numbers.is_nan() { 0.0 } else { numbers };
        }
    }

    // N_months_final <- apply(N_months_loop, 1, FUN = mean, na.rm = TRUE)
    let n_months_final: Vec<f64> = n_months_loop
        .rows()
        .into_iter()
        .map(|row| {
            let kept: Vec<f64> = row.iter().copied().filter(|x| !x.is_nan()).collect();
            rnum::mean(&kept)
        })
        .collect();
    // N_months_per <- (N_months_final/sum(N_months_final, na.rm = TRUE)) * 100
    let total = rnum::sum(n_months_final.iter().copied().filter(|x| !x.is_nan()));
    let n_months_per = n_months_final
        .iter()
        .map(|&x| (x / total) * 100.0)
        .collect();

    let mut months = [0_u32; 12];
    for (m, month) in months.iter_mut().enumerate() {
        *month = u32::try_from(m).expect("12 months") + 1;
    }
    Ok(Recruitment {
        ti,
        ts_frac,
        cor_months: correspond_month,
        months,
        // if("t0" %in% names(res)) months_abb <- month.abb[res_months$month]
        months_abb: param.t0.map(|_| MONTH_ABB),
        all_recruits: n_months_loop,
        mean_recruits: n_months_final,
        per_recruits: n_months_per,
        // if(catch_sets == 1) ti <- ti[,1], ...
        vectors: catch_sets == 1,
    })
}

#[cfg(test)]
#[allow(clippy::float_cmp)]
mod tests {
    use std::f64::consts::LN_2;

    use ndarray::array;

    use super::*;

    fn param<'a>(lengths: &'a [f64], catch: Catch<'a>) -> RecruitmentParams<'a> {
        let mut p =
            RecruitmentParams::new(AgeClasses::Numeric(lengths), catch, Some(100.0), Some(0.5));
        p.t0 = Some(0.0);
        p
    }

    #[test]
    fn hand_worked_without_seasonality() {
        // Linf 100, K 0.5, t0 0, tsample 0.25: ti = log(1 - L/100) / -0.5 - 0.25, so
        // 2 ln 2 - 0.25 (month 2) for L = 50 and 4 ln 2 - 0.25 (month 7) for L = 75
        let lengths = [50.0, 75.0];
        let catch = [3.0, 5.0];
        let r = recruitment(&param(&lengths, Catch::Vector(&catch)), &[0.25], None).unwrap();
        assert!((r.ti[[0, 0]] - (2.0 * LN_2 - 0.25)).abs() < 1e-15);
        assert!((r.ti[[1, 0]] - (4.0 * LN_2 - 0.25)).abs() < 1e-15);
        assert_eq!(r.cor_months.column(0).to_vec(), [2.0, 7.0]);
        let mut all = [0.0; 12];
        all[1] = 3.0;
        all[6] = 5.0;
        assert_eq!(r.all_recruits.column(0).to_vec(), all);
        assert_eq!(r.mean_recruits, all);
        assert_eq!(r.per_recruits[1], 37.5);
        assert_eq!(r.per_recruits[6], 62.5);
        assert_eq!(r.months, [1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12]);
        assert_eq!(r.months_abb.unwrap()[11], "Dec");
        assert!(r.vectors);
    }

    #[test]
    fn several_lengths_of_a_month_add_up_and_no_t0_gives_no_months_abb() {
        let lengths = [50.0, 50.0, 50.0];
        let catch = [1e16, 1.0, 1.0];
        let mut p = param(&lengths, Catch::Vector(&catch));
        p.t0 = None;
        let r = recruitment(&p, &[0.25], None).unwrap();
        // R's sum() in long double: 1e16 + 2, where doubles would give 1e16
        assert_eq!(r.all_recruits[[1, 0]], 1e16 + 2.0);
        assert!(r.months_abb.is_none());
    }

    #[test]
    fn sin_of_two_pi_is_not_zero_and_month_13_is_dropped() {
        assert_eq!((2.0 * PI).c_sin(), -2.449_293_598_294_706_4e-16);
        // length 0 with t0 = tsample: ti is the seasonal term alone, a little below 0, so
        // tS_frac rounds to 1 and the month is 13, which merge() leaves out
        let lengths = [0.0, 20.0];
        let catch = [5.0, 2.0];
        let mut p = param(&lengths, Catch::Vector(&catch));
        p.t0 = Some(0.25);
        p.c = 1.0;
        p.ts = 0.1;
        let r = recruitment(&p, &[0.25], None).unwrap();
        assert!(r.ti[[0, 0]] < 0.0 && r.ti[[0, 0]] > -1e-16);
        assert_eq!(r.ts_frac[[0, 0]], 1.0);
        assert_eq!(r.cor_months[[0, 0]], 13.0);
        assert_eq!(rnum::sum(r.all_recruits.iter().copied()), 2.0);
        // without C the term is gone: ti is 0, month 1
        p.c = 0.0;
        let r = recruitment(&p, &[0.25], None).unwrap();
        assert_eq!(r.cor_months[[0, 0]], 1.0);
    }

    #[test]
    fn lengths_at_and_above_linf_have_no_month() {
        let lengths = [50.0, 100.0, 120.0];
        let catch = [1.0, 2.0, 3.0];
        let r = recruitment(&param(&lengths, Catch::Vector(&catch)), &[0.25], None).unwrap();
        assert_eq!(r.ti[[1, 0]], f64::INFINITY);
        assert!(r.ti[[2, 0]].is_nan());
        assert!(r.ts_frac[[1, 0]].is_nan() && r.cor_months[[1, 0]].is_nan());
        assert_eq!(rnum::sum(r.all_recruits.iter().copied()), 1.0);
    }

    #[test]
    fn a_nan_sum_becomes_0_and_a_zero_total_gives_nan_percentages() {
        let lengths = [50.0, 50.0];
        let catch = [f64::INFINITY, f64::NEG_INFINITY];
        let r = recruitment(&param(&lengths, Catch::Vector(&catch)), &[0.25], None).unwrap();
        // N_months_all$numbers[is.na(N_months_all$numbers)] <- 0 takes the NaN sum too
        assert!(r.all_recruits.iter().all(|&x| x == 0.0));
        assert!(r.per_recruits.iter().all(|x| x.is_nan()));
    }

    #[test]
    fn one_set_recycles_tsample_and_the_classes() {
        let lengths = [50.0, 75.0];
        let catch = [1.0, 2.0];
        let both = recruitment(&param(&lengths, Catch::Vector(&catch)), &[0.1, 0.3], None).unwrap();
        let first = recruitment(&param(&lengths, Catch::Vector(&catch)), &[0.1], None).unwrap();
        let second = recruitment(&param(&lengths, Catch::Vector(&catch)), &[0.3], None).unwrap();
        assert_eq!(both.ti[[0, 0]], first.ti[[0, 0]]);
        assert_eq!(both.ti[[1, 0]], second.ti[[1, 0]]);
        // four catches over two classes: rows 3 and 4 repeat rows 1 and 2
        let catch = [1.0, 2.0, 3.0, 4.0];
        let r = recruitment(&param(&lengths, Catch::Vector(&catch)), &[0.1], None).unwrap();
        assert_eq!(r.ti[[2, 0]], r.ti[[0, 0]]);
        assert_eq!(r.ti[[3, 0]], r.ti[[1, 0]]);
    }

    #[test]
    fn a_matrix_gives_a_set_per_column_and_the_mean() {
        let lengths = [50.0, 75.0];
        let catch = array![[2.0, 4.0], [6.0, 8.0]];
        let p = param(&lengths, Catch::Matrix(catch.view()));
        let r = recruitment(&p, &[0.25, 0.25], None).unwrap();
        assert!(!r.vectors);
        assert_eq!(r.all_recruits.dim(), (12, 2));
        assert_eq!(r.mean_recruits[1], 3.0);
        assert_eq!(r.mean_recruits[6], 7.0);
        // one column: a vector, with the whole tsample
        let one = recruitment(&p, &[0.25], Some(&[1])).unwrap();
        assert!(one.vectors);
        assert_eq!(one.all_recruits[[1, 0]], 4.0);
    }

    #[test]
    fn r_stops() {
        let lengths = [50.0, 75.0];
        let vector = [1.0, 2.0];
        let matrix = array![[2.0, 4.0], [6.0, 8.0]];
        let v = param(&lengths, Catch::Vector(&vector));
        let m = param(&lengths, Catch::Matrix(matrix.view()));
        let err = |p: &RecruitmentParams<'_>, t: &[f64], c: Option<&[usize]>| {
            recruitment(p, t, c).unwrap_err()
        };
        assert_eq!(
            err(&m, &[0.1], Some(&[0, 1])),
            Error::RecruitmentCatchColumns { given: 2 }
        );
        assert_eq!(err(&v, &[0.1], Some(&[0])), Error::CatchColumnsWithVector);
        assert_eq!(
            err(&m, &[0.1], Some(&[2])),
            Error::InvalidCatchColumn { column: 2, ncol: 2 }
        );
        assert_eq!(
            err(&v, &[], None),
            Error::RecruitmentEmpty { what: "tsample" }
        );
        let mut no_linf = v;
        no_linf.linf = None;
        assert_eq!(
            err(&no_linf, &[0.1], None),
            Error::RecruitmentEmpty { what: "Linf" }
        );
        let three = [1.0, 2.0, 3.0];
        assert_eq!(
            err(&param(&lengths, Catch::Vector(&three)), &[0.1], None),
            Error::RecruitmentLengthsDiffer {
                catches: 3,
                classes: 2,
                tsample: 1
            }
        );
        // tsample[2] is NA: no month in the second set
        assert_eq!(err(&m, &[0.1], None), Error::RecruitmentNoMonths { set: 1 });
        let labels = ["50", ""];
        let mut empty_label = v;
        empty_label.mid_lengths = AgeClasses::Labels(&labels);
        assert_eq!(
            err(&empty_label, &[0.1], None),
            Error::EmptyAgeLabel { index: 1 }
        );
    }
}
