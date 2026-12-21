//! Selectivity from experimental catches: TropFishR's `select(param, plot = FALSE)`
//! (`R/select.R` at the pinned commit), for two gillnets of different mesh sizes or a covered
//! trawl codend.
//!
//! Gillnets (Holt's method, Sparre and Venema 1998): the log ratio of the catches of the two
//! nets regressed on length gives the selection factor, the optimum length of each net and
//! the common spread of their normal selection curves. Trawl nets: `ln(1/SL - 1)` of the
//! fraction retained in the codend regressed on length gives the logistic curve's `S1` and
//! `S2`, `L25`, `L50`, `L75` and the selection factor. Both regressions are R's `lm()`
//! ([`crate::rstats::lm_line`]). The R behaviours reproduced on purpose are listed in
//! TECHNICAL.md, "select".

use ndarray::ArrayView2;

use crate::error::{Error, Result};
use crate::mortality::AgeClasses;
use crate::mortality::catch_curve::age_classes;
use crate::rnum;
use crate::rnum::CMath;
use crate::rstats::{LineFit, lm_line};

/// `select`'s `param`: R's list of `midLengths`, `type`, `CatchPerNet_mat` and `meshSizes`.
#[derive(Debug, Clone, Copy)]
pub struct SelectParams<'a> {
    /// `param$midLengths`: numbers, or labels read up to a `+` (`"25.5+"` is 25.5), as
    /// `catchCurve` reads them. `None` for a list without `midLengths`
    /// ([`Error::SelectMissingMidLengths`], as R stops).
    pub mid_lengths: Option<AgeClasses<'a>>,
    /// `param$type`: `"gillnet"` or `"trawl_net"`. `None` for a list without `type`
    /// ([`Error::SelectMissingType`]); another name is [`Error::UnknownSelectType`].
    pub select_type: Option<&'a str>,
    /// `param$CatchPerNet_mat`: a row per length class. For gillnets the catches of net 1 and
    /// net 2; for trawl nets the cover (column 1) and the codend (column 2). Further columns
    /// are not used.
    pub catch_per_net: ArrayView2<'a, f64>,
    /// `param$meshSizes`, in the order of the columns. Gillnets read the first two, trawl
    /// nets the second (the codend); one beyond the vector is NaN (R's NA).
    pub mesh_sizes: &'a [f64],
}

/// `coef(linear_mod)`: the regression's intercept and slope, as `lm()` gives them (the slope
/// NaN, R's NA, when it cannot be estimated).
fn lm_coefficients(fit: &LineFit) -> [f64; 2] {
    fit.coefficients
}

/// What `select` adds to `param` for gillnets (`type = "gillnet"`).
#[derive(Debug, Clone, PartialEq)]
pub struct GillnetSelect {
    /// `classes.num`: the mid-lengths as numbers.
    pub classes_num: Vec<f64>,
    /// `SNet1`: the selection curve of net 1 at each length.
    pub s_net1: Vec<f64>,
    /// `SNet2`: the selection curve of net 2.
    pub s_net2: Vec<f64>,
    /// `lnNet2_Net1`: `log(numNet2 / numNet1)`, NaN (R's NA) where either catch is 0.
    pub ln_net2_net1: Vec<f64>,
    /// `coef(linear_mod)`: the intercept and slope of `lm(lnNet2_Net1 ~ classes.num)`.
    pub linear_mod: [f64; 2],
    /// `LmNet1`: the optimum length of net 1, `SF * meshSizes[1]`.
    pub lm_net1: f64,
    /// `LmNet2`: the optimum length of net 2, `SF * meshSizes[2]`.
    pub lm_net2: f64,
    /// `SF`: the selection factor, `(-2 a) / (b (meshSizes[1] + meshSizes[2]))`.
    pub sf: f64,
    /// `stand.dev`: the common spread, `sqrt(SF (meshSizes[2] - meshSizes[1]) / b)`; NaN when
    /// that is negative.
    pub stand_dev: f64,
}

/// What `select` adds to `param` for trawl nets (`type = "trawl_net"`).
#[derive(Debug, Clone, PartialEq)]
pub struct TrawlSelect {
    /// `classes.num`: the mid-lengths as numbers.
    pub classes_num: Vec<f64>,
    /// `SLobs`: the fraction retained in the codend, `codend / (codend + cover)`.
    pub sl_obs: Vec<f64>,
    /// `SLest`: the fitted logistic curve, `1 / (1 + exp(S1 - S2 * classes.num))`.
    pub sl_est: Vec<f64>,
    /// `lnSL`: `log(1/SLobs - 1)`, NaN (R's NA) from the first length retained in full on, and
    /// where infinite.
    pub ln_sl: Vec<f64>,
    /// `coef(linear_mod)`: the intercept and slope of `lm(lnSL ~ classes.num)`.
    pub linear_mod: [f64; 2],
    /// `S1`: the intercept, as R reads it from `summary()`.
    pub s1: f64,
    /// `S2`: `abs()` of the slope, as R reads it from `summary()`.
    pub s2: f64,
    /// `L25`: `(S1 - log(3)) / S2`.
    pub l25: f64,
    /// `L50`: `S1 / S2`.
    pub l50: f64,
    /// `L75`: `(S1 + log(3)) / S2`.
    pub l75: f64,
    /// `SF`: `L50 / meshSizes[2]`.
    pub sf: f64,
}

/// What `select` returns, but `param` (R's `c(res, res2)`): `res2`.
#[derive(Debug, Clone, PartialEq)]
pub enum Select {
    /// `type = "gillnet"`.
    Gillnet(GillnetSelect),
    /// `type = "trawl_net"`.
    TrawlNet(TrawlSelect),
}

/// R's `exp()` of a vector: C's for a single element (byte code's `FastMath1`), R's
/// (`rnum::exp`) for several.
fn exp_of(xs: &[f64]) -> Vec<f64> {
    if xs.len() == 1 {
        vec![xs[0].c_exp()]
    } else {
        xs.iter().map(|&x| rnum::exp(x)).collect()
    }
}

/// `x[i]` of an R vector: NA (NaN) beyond its end.
fn at(x: &[f64], i: usize) -> f64 {
    x.get(i).copied().unwrap_or(f64::NAN)
}

/// `res$meshSizes[1]` of a list without `meshSizes` is `NULL`, and R's results have length 0:
/// Rust rejects it, after the regression, where R would have stopped first.
fn no_mesh_sizes(param: &SelectParams<'_>) -> Result<()> {
    if param.mesh_sizes.is_empty() {
        Err(Error::SelectNoMeshSizes)
    } else {
        Ok(())
    }
}

/// TropFishR's `select(param, plot = FALSE)` (`R/select.R`): selectivity from a gillnet or a
/// covered codend experiment.
///
/// `a` and `b` (gillnets), `S1` and the slope (trawl nets) are read by position from
/// `summary(lm)$coefficients`, as R reads them: when the slope cannot be estimated (one point
/// left), the slope R reads is the intercept's standard error (TECHNICAL.md, "select").
///
/// # Errors
///
/// As R stops, in R's order: [`Error::SelectMissingMidLengths`]; [`Error::EmptyAgeLabel`] for
/// an empty label (R's `rbind()` drops it, and `lm()` stops, "variable lengths differ");
/// [`Error::SelectMissingType`]; [`Error::SelectTooFewNets`] for a catch matrix of fewer than
/// two columns; [`Error::SelectLengthsDiffer`] when the classes and the catch rows differ in
/// number; [`Error::RegressionNoCases`] and [`Error::RegressionNotFinite`] from `lm()`;
/// [`Error::UnknownSelectType`] for a `type` neither branch takes. [`Error::SelectNoMeshSizes`]
/// without mesh sizes (after the regression), where R returns results of length 0.
pub fn select(param: &SelectParams<'_>) -> Result<Select> {
    // if(is.null(res$midLengths)) stop(...)
    let mid_lengths = param.mid_lengths.ok_or(Error::SelectMissingMidLengths)?;
    // classes.num <- as.numeric(do.call(rbind, strsplit(as.character(midLengths), "\\+"))[,1])
    let classes_num = age_classes(mid_lengths)?;
    // if(is.null(res$type)) stop(...)
    let select_type = param.select_type.ok_or(Error::SelectMissingType)?;
    let gillnet = match select_type {
        "gillnet" => true,
        "trawl_net" => false,
        // neither if() runs: ret <- c(res, res2) stops, "object 'res2' not found"
        other => return Err(Error::UnknownSelectType(other.to_owned())),
    };
    let catch = param.catch_per_net;
    // CatchPerNet_mat[,2]: "subscript out of bounds"
    if catch.ncols() < 2 {
        return Err(Error::SelectTooFewNets {
            columns: catch.ncols(),
        });
    }
    // lm(y ~ classes.num): "variable lengths differ (found for 'classes.num')"
    if classes_num.len() != catch.nrows() {
        return Err(Error::SelectLengthsDiffer {
            classes: classes_num.len(),
            rows: catch.nrows(),
        });
    }
    if gillnet {
        gillnet_select(classes_num, param).map(Select::Gillnet)
    } else {
        trawl_select(classes_num, param).map(Select::TrawlNet)
    }
}

/// `select`'s gillnet branch (`R/select.R`, lines 84-127).
fn gillnet_select(classes_num: Vec<f64>, param: &SelectParams<'_>) -> Result<GillnetSelect> {
    let catch = param.catch_per_net;
    let num_net1 = catch.column(0);
    let num_net2 = catch.column(1);
    let ms_net1 = at(param.mesh_sizes, 0);
    let ms_net2 = at(param.mesh_sizes, 1);

    // lnNet2_Net1 <- log(numNet2 / numNet1); NA where numNet1 == 0 | numNet2 == 0 |
    // lnNet2_Net1 == Inf | lnNet2_Net1 == -Inf (which() drops the NA comparisons, whose
    // ratio is NA already)
    let ln_net2_net1: Vec<f64> = num_net1
        .iter()
        .zip(num_net2.iter())
        .map(|(&n1, &n2)| {
            let ln = (n2 / n1).c_log();
            if n1 == 0.0 || n2 == 0.0 || ln.is_infinite() {
                f64::NAN
            } else {
                ln
            }
        })
        .collect();

    // mod <- lm(lnNet2_Net1 ~ classes.num); a, b <- summary(mod)$coefficients[1], [2]
    let fit = lm_line(&classes_num, &ln_net2_net1)?;
    let a = fit.summary_coefficient(1);
    let b = fit.summary_coefficient(2);
    no_mesh_sizes(param)?;

    // SF <- (- 2 * a) / (b * (msNet1 + msNet2))
    let sf = (-2.0 * a) / (b * (ms_net1 + ms_net2));
    let lm_net1 = sf * ms_net1;
    let lm_net2 = sf * ms_net2;
    // s2 <- SF * ((msNet2 - msNet1) / b); s <- sqrt(s2) (NaN, with a warning, when negative)
    let s2 = sf * ((ms_net2 - ms_net1) / b);
    let s = s2.sqrt();

    // SNet <- exp(-((classes.num - LmNet)^2 / (2 * s2)))
    let curve = |lm: f64| {
        let z: Vec<f64> = classes_num
            .iter()
            .map(|&l| -(rnum::pow(l - lm, 2.0) / (2.0 * s2)))
            .collect();
        exp_of(&z)
    };
    let s_net1 = curve(lm_net1);
    let s_net2 = curve(lm_net2);
    // NNet1, NNet2 (numbers in the population) are not returned

    Ok(GillnetSelect {
        linear_mod: lm_coefficients(&fit),
        classes_num,
        s_net1,
        s_net2,
        ln_net2_net1,
        lm_net1,
        lm_net2,
        sf,
        stand_dev: s,
    })
}

/// `select`'s trawl branch (`R/select.R`, lines 130-173).
#[allow(clippy::float_cmp)] // R's SLobs == 1 is exact
fn trawl_select(classes_num: Vec<f64>, param: &SelectParams<'_>) -> Result<TrawlSelect> {
    let catch = param.catch_per_net;
    let num_codend = catch.column(1);
    let num_cover = catch.column(0);
    let meshsize_codend = at(param.mesh_sizes, 1);

    // SLobs <- numCodend/(numCodend + numCover)
    let sl_obs: Vec<f64> = num_codend
        .iter()
        .zip(num_cover.iter())
        .map(|(&codend, &cover)| codend / (codend + cover))
        .collect();
    // lnSL <- log(1/SLobs - 1)
    let mut ln_sl: Vec<f64> = sl_obs.iter().map(|&sl| (1.0 / sl - 1.0).c_log()).collect();

    // lnSL[which(classes.num >= classes.num[which(SLobs == 1)[1]])] <- NA: by length, not by
    // position; with no SLobs of 1 (or an NA class there) the threshold is NA, and which()
    // of the NA comparisons is empty
    if let Some(first) = sl_obs.iter().position(|&sl| sl == 1.0) {
        let threshold = classes_num[first];
        for (ln, &l) in ln_sl.iter_mut().zip(&classes_num) {
            if l >= threshold {
                *ln = f64::NAN;
            }
        }
    }
    // lnSL[which(lnSL == Inf | lnSL == -Inf)] <- NA
    for ln in &mut ln_sl {
        if ln.is_infinite() {
            *ln = f64::NAN;
        }
    }

    // mod <- lm(lnSL ~ classes.num); S1 <- coefficients[1]; S2 <- abs(coefficients[2])
    let fit = lm_line(&classes_num, &ln_sl)?;
    let s1 = fit.summary_coefficient(1);
    let s2 = fit.summary_coefficient(2).abs();
    no_mesh_sizes(param)?;

    // L25 <- (S1 - log(3)) / S2; L50 <- S1 / S2; L75 <- (S1 + log(3)) / S2
    let log3 = 3.0_f64.c_log();
    let l25 = (s1 - log3) / s2;
    let l50 = s1 / s2;
    let l75 = (s1 + log3) / s2;

    // SLest <- 1 / (1 + exp(S1 - S2 * classes.num))
    let z: Vec<f64> = classes_num.iter().map(|&l| s1 - s2 * l).collect();
    let sl_est = exp_of(&z).into_iter().map(|e| 1.0 / (1.0 + e)).collect();

    // SF <- L50/meshsizeCodend
    let sf = l50 / meshsize_codend;

    Ok(TrawlSelect {
        linear_mod: lm_coefficients(&fit),
        classes_num,
        sl_obs,
        sl_est,
        ln_sl,
        s1,
        s2,
        l25,
        l50,
        l75,
        sf,
    })
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant
mod tests {
    use super::*;
    use ndarray::{Array2, array};

    fn near(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * b.abs().max(1.0)
    }

    fn params<'a>(
        lengths: &'a [f64],
        select_type: &'a str,
        catch: &'a Array2<f64>,
        mesh: &'a [f64],
    ) -> SelectParams<'a> {
        SelectParams {
            mid_lengths: Some(AgeClasses::Numeric(lengths)),
            select_type: Some(select_type),
            catch_per_net: catch.view(),
            mesh_sizes: mesh,
        }
    }

    fn gillnet(r: Select) -> GillnetSelect {
        match r {
            Select::Gillnet(g) => g,
            Select::TrawlNet(_) => panic!("trawl"),
        }
    }

    fn trawl(r: Select) -> TrawlSelect {
        match r {
            Select::TrawlNet(t) => t,
            Select::Gillnet(_) => panic!("gillnet"),
        }
    }

    #[test]
    fn gillnet_by_hand() {
        // ln(n2/n1) = -6 + 0.5 L exactly at L = 10, 12, 14: n1 = 1, n2 = exp(-6 + 0.5 L)
        let lengths = [10.0, 12.0, 14.0];
        let catch = Array2::from_shape_fn((3, 2), |(i, j)| {
            if j == 0 {
                1.0
            } else {
                (-6.0 + 0.5 * lengths[i]).c_exp()
            }
        });
        let g = gillnet(select(&params(&lengths, "gillnet", &catch, &[4.0, 5.0])).unwrap());
        assert!(near(g.linear_mod[0], -6.0) && near(g.linear_mod[1], 0.5));
        // SF = 12 / (0.5 * 9) = 8/3; Lm = 32/3, 40/3; s2 = SF * 1 / 0.5 = 16/3
        assert!(near(g.sf, 8.0 / 3.0));
        assert!(near(g.lm_net1, 32.0 / 3.0) && near(g.lm_net2, 40.0 / 3.0));
        assert!(near(g.stand_dev, (16.0_f64 / 3.0).sqrt()));
        let s2 = 16.0 / 3.0;
        for (k, &l) in lengths.iter().enumerate() {
            let want: f64 = -((l - 32.0 / 3.0) * (l - 32.0 / 3.0)) / (2.0 * s2);
            assert!(near(g.s_net1[k], want.c_exp()));
        }
    }

    #[test]
    fn gillnet_zero_catches_are_left_out() {
        // a zero in either net, and both zero, give NA
        let catch = array![[5.0, 0.0], [0.0, 6.0], [0.0, 0.0], [2.0, 4.0], [1.0, 8.0]];
        let g = gillnet(
            select(&params(
                &[10.0, 12.0, 14.0, 16.0, 18.0],
                "gillnet",
                &catch,
                &[4.0, 5.0],
            ))
            .unwrap(),
        );
        assert!(g.ln_net2_net1[..3].iter().all(|v| v.is_nan()));
        assert_eq!(g.ln_net2_net1[3], 2.0_f64.c_log());
        assert_eq!(g.ln_net2_net1[4], 8.0_f64.c_log());
        // through (16, ln 2) and (18, ln 8): slope ln 2
        assert!(near(g.linear_mod[1], 2.0_f64.c_log()));
    }

    #[test]
    fn gillnet_negative_s2_gives_nan_spread() {
        // the nets swapped: the ratio falls with length, b < 0 and s2 < 0
        let catch = array![[20.0, 2.0], [10.0, 10.0], [2.0, 20.0]];
        let swapped = array![[2.0, 20.0], [10.0, 10.0], [20.0, 2.0]];
        let lengths = [10.0, 12.0, 14.0];
        let g = gillnet(select(&params(&lengths, "gillnet", &catch, &[4.0, 5.0])).unwrap());
        let w = gillnet(select(&params(&lengths, "gillnet", &swapped, &[4.0, 5.0])).unwrap());
        assert!(g.stand_dev > 0.0 && w.stand_dev.is_nan());
        assert!(w.s_net1.iter().all(|&s| s >= 1.0));
    }

    #[test]
    fn one_point_reads_the_standard_error_as_the_slope() {
        // one log ratio: summary()$coefficients[2] is the intercept's NaN standard error
        let catch = array![[5.0, 0.0], [0.0, 6.0], [3.0, 9.0]];
        let g =
            gillnet(select(&params(&[10.0, 12.0, 14.0], "gillnet", &catch, &[4.0, 5.0])).unwrap());
        assert!(g.linear_mod[1].is_nan() && g.sf.is_nan());
        assert_eq!(g.linear_mod[0], 3.0_f64.c_log());
    }

    #[test]
    fn trawl_by_hand() {
        // SL = 1 / (1 + exp(10 - L)): ln(1/SL - 1) = 10 - L, S1 = 10, S2 = 1
        let lengths = [8.0, 9.0, 10.0, 11.0];
        let catch = Array2::from_shape_fn((4, 2), |(i, j)| {
            let sl = 1.0 / (1.0 + (10.0 - lengths[i]).c_exp());
            if j == 1 { sl } else { 1.0 - sl }
        });
        let t = trawl(select(&params(&lengths, "trawl_net", &catch, &[0.0, 4.0])).unwrap());
        assert!(near(t.s1, 10.0) && near(t.s2, 1.0) && near(t.linear_mod[1], -1.0));
        let log3 = 3.0_f64.c_log();
        assert!(near(t.l25, 10.0 - log3) && near(t.l50, 10.0) && near(t.l75, 10.0 + log3));
        assert!(near(t.sf, 2.5));
        for (k, &l) in lengths.iter().enumerate() {
            assert!(near(t.sl_est[k], 1.0 / (1.0 + (10.0 - l).c_exp())));
        }
    }

    #[test]
    fn trawl_clears_from_the_first_full_retention_by_length() {
        // SLobs 1 first at 9.5: every class of 9.5 or more is NA, wherever it is
        let lengths = [9.5, 6.5, 12.5, 7.5, 11.5, 8.5];
        let catch = array![
            [0.0, 25.0],
            [50.0, 1.0],
            [5.0, 35.0],
            [45.0, 3.0],
            [3.0, 33.0],
            [40.0, 8.0]
        ];
        let t = trawl(select(&params(&lengths, "trawl_net", &catch, &[1.0, 3.0])).unwrap());
        assert!(t.ln_sl[0].is_nan() && t.ln_sl[2].is_nan() && t.ln_sl[4].is_nan());
        assert!(t.ln_sl[1].is_finite() && t.ln_sl[3].is_finite() && t.ln_sl[5].is_finite());
        // no SLobs of 1: nothing cleared but the infinite (SLobs 0)
        let catch = array![[10.0, 0.0], [5.0, 5.0], [1.0, 9.0]];
        let t = trawl(select(&params(&[1.0, 2.0, 3.0], "trawl_net", &catch, &[1.0, 3.0])).unwrap());
        assert!(t.ln_sl[0].is_nan() && t.ln_sl[1] == 0.0 && t.ln_sl[2].is_finite());
    }

    #[test]
    fn trawl_s2_is_the_absolute_slope() {
        // retention falling with length: the slope is positive, S2 the same
        let lengths = [8.0, 9.0, 10.0];
        let catch = array![[1.0, 3.0], [1.0, 1.0], [3.0, 1.0]];
        let t = trawl(select(&params(&lengths, "trawl_net", &catch, &[1.0, 2.0])).unwrap());
        assert!(t.linear_mod[1] > 0.0 && t.s2 == t.linear_mod[1]);
        // one mesh size: the codend's is NA
        let t = trawl(select(&params(&lengths, "trawl_net", &catch, &[1.0])).unwrap());
        assert!(t.sf.is_nan() && t.l50.is_finite());
    }

    #[test]
    fn labels_are_read_up_to_the_plus() {
        let catch = array![[20.0, 2.0], [10.0, 10.0], [2.0, 20.0]];
        let labels = ["10", "12", "14+"];
        let p = SelectParams {
            mid_lengths: Some(AgeClasses::Labels(&labels)),
            ..params(&[], "gillnet", &catch, &[4.0, 5.0])
        };
        assert_eq!(gillnet(select(&p).unwrap()).classes_num, [10.0, 12.0, 14.0]);
    }

    #[test]
    fn errors_are_r_stops() {
        let catch = array![[20.0, 2.0], [10.0, 10.0], [2.0, 20.0]];
        let lengths = [10.0, 12.0, 14.0];
        let ok = params(&lengths, "gillnet", &catch, &[4.0, 5.0]);
        let err = |p: SelectParams<'_>| select(&p).unwrap_err();
        assert!(matches!(
            err(SelectParams {
                mid_lengths: None,
                ..ok
            }),
            Error::SelectMissingMidLengths
        ));
        assert!(matches!(
            err(SelectParams {
                select_type: None,
                ..ok
            }),
            Error::SelectMissingType
        ));
        assert!(matches!(
            err(SelectParams {
                select_type: Some("Gillnet"),
                ..ok
            }),
            Error::UnknownSelectType(t) if t == "Gillnet"
        ));
        let one = array![[1.0], [2.0], [3.0]];
        assert!(matches!(
            err(SelectParams {
                catch_per_net: one.view(),
                ..ok
            }),
            Error::SelectTooFewNets { columns: 1 }
        ));
        assert!(matches!(
            err(SelectParams {
                mid_lengths: Some(AgeClasses::Numeric(&lengths[..2])),
                ..ok
            }),
            Error::SelectLengthsDiffer {
                classes: 2,
                rows: 3
            }
        ));
        assert!(matches!(
            err(SelectParams {
                mesh_sizes: &[],
                ..ok
            }),
            Error::SelectNoMeshSizes
        ));
        let labels = ["", "12", "14"];
        assert!(matches!(
            err(SelectParams {
                mid_lengths: Some(AgeClasses::Labels(&labels)),
                ..ok
            }),
            Error::EmptyAgeLabel { index: 0 }
        ));
        // an infinite length stops lm on x; no log ratio left, no case
        let inf = [10.0, f64::INFINITY, 14.0];
        assert!(matches!(
            err(SelectParams {
                mid_lengths: Some(AgeClasses::Numeric(&inf)),
                ..ok
            }),
            Error::RegressionNotFinite { variable: "x" }
        ));
        let zero = array![[0.0, 2.0], [0.0, 10.0], [0.0, 20.0]];
        assert!(matches!(
            err(SelectParams {
                catch_per_net: zero.view(),
                ..ok
            }),
            Error::RegressionNoCases
        ));
    }
}
