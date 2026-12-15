//! Selection ogives: TropFishR's `select_ogive(s_list, Lt, Lc = NA)` (`R/select_ogive.R` at
//! the pinned commit), the fraction of each length retained by the gear.
//!
//! Four curves, as R's `switch(s_list$selecType, ...)` has them ([`SelectionCurve`]): the
//! knife edge at `L50`, the trawl ogive (a logistic curve through `L50` and `L75`), and two
//! gillnet curves of Millar and Holst (1997), the lognormal curve and the normal curve with
//! fixed spread. The R behaviours reproduced on purpose are listed in TECHNICAL.md,
//! "select_ogive".

use std::fmt;
use std::str::FromStr;

use crate::error::{Error, Result};
use crate::rnum;

/// The selection curve: R's `s_list$selecType`.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SelectionCurve {
    /// `"knife_edge"`: 0 below `L50`, 1 from it.
    KnifeEdge,
    /// `"trawl_ogive"`: the logistic curve through 50 % at `L50` and 75 % at `L75`.
    TrawlOgive,
    /// `"lognormal"`: the lognormal gillnet curve of the second mesh size, with `select_p1`
    /// (mu) and `select_p2` (sigma).
    Lognormal,
    /// `"normal_fixed"`: the normal gillnet curve with fixed spread, its mode at the first
    /// mesh size times `select_p1` (the selection factor), its spread `select_p2` (sigma).
    NormalFixed,
}

impl SelectionCurve {
    /// The curve's R name (`"knife_edge"`, ...).
    pub fn r_name(self) -> &'static str {
        match self {
            Self::KnifeEdge => "knife_edge",
            Self::TrawlOgive => "trawl_ogive",
            Self::Lognormal => "lognormal",
            Self::NormalFixed => "normal_fixed",
        }
    }
}

impl fmt::Display for SelectionCurve {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(self.r_name())
    }
}

impl FromStr for SelectionCurve {
    type Err = Error;

    /// The curve of an R name. Any other name fails as R's `switch()` stops in its default
    /// branch (lines 128-130, [`Error::UnknownSelectionCurve`]).
    fn from_str(name: &str) -> Result<Self> {
        match name {
            "knife_edge" => Ok(Self::KnifeEdge),
            "trawl_ogive" => Ok(Self::TrawlOgive),
            "lognormal" => Ok(Self::Lognormal),
            "normal_fixed" => Ok(Self::NormalFixed),
            _ => Err(Error::UnknownSelectionCurve(name.to_owned())),
        }
    }
}

/// The selectivity parameters: R's `s_list`.
///
/// `None` is an element missing from the list (`NULL` in R); NaN is an element that is
/// there but `NA`. Each curve reads only its own parameters, and the elements of `s_list` no
/// curve reads (`tc`, ...) have no field.
#[derive(Debug, Clone, PartialEq)]
pub struct SelectivityParams {
    /// `selecType`: the curve.
    pub selec_type: SelectionCurve,
    /// `Lc`: the length at first capture, `L50` when the list has no `L50`.
    pub lc: Option<f64>,
    /// `L50`: the length at 50 % retention. It wins over `lc` when the list has both, even
    /// when NaN (R tests `"L50" %in% names(s_list)`).
    pub l50: Option<f64>,
    /// `L75`: the length at 75 % retention, for the trawl ogive.
    pub l75: Option<f64>,
    /// `meshSizes`: the mesh sizes, for the gillnet curves; the lognormal curve reads the
    /// first two, the normal curve the first. A mesh size beyond the vector is NaN (R's `NA`).
    pub mesh_sizes: Option<Vec<f64>>,
    /// `select_p1`: mu of the lognormal curve, the selection factor of the normal curve.
    pub select_p1: Option<f64>,
    /// `select_p2`: sigma of either gillnet curve.
    pub select_p2: Option<f64>,
}

impl SelectivityParams {
    /// A parameter list with only the curve: every parameter missing.
    pub fn new(selec_type: SelectionCurve) -> Self {
        Self {
            selec_type,
            lc: None,
            l50: None,
            l75: None,
            mesh_sizes: None,
            select_p1: None,
            select_p2: None,
        }
    }

    /// `if("L50" %in% names(s_list)) s_list$L50 else s_list$Lc` (lines 81-82, 91-92, 98-99).
    fn l50_or_lc(&self) -> Option<f64> {
        self.l50.or(self.lc)
    }
}

/// The fraction of each length retained by the gear: TropFishR's `select_ogive(s_list, Lt,
/// Lc)` (`R/select_ogive.R`).
///
/// `lc` is R's `Lc` argument: `None` or NaN for R's default `NA` (`is.na(Lc)`). Given, it
/// replaces `L50` in the knife edge and the trawl ogive, and moves the trawl ogive's `L75` to
/// `L75 * (Lc / L50)`; the gillnet curves do not read it.
///
/// - `KnifeEdge` (lines 79-86): 1 for each length whose `as.numeric(as.character(Lt))` is at
///   least `L50`, else 0 (a missing length, or a missing `L50`, gives 0).
/// - `TrawlOgive` (lines 88-110): `1 / (1 + exp(-(Lt - L50) / (2 (L75 - L50) / (log(3) -
///   log(1/3)))))`.
/// - `Lognormal` (lines 112-119): `(1/Lt) exp(mu + log(m2/m1) - sigma^2/2 - (log(Lt) - mu -
///   log(m2/m1))^2 / (2 sigma^2))`, `m1` and `m2` the first two mesh sizes.
/// - `NormalFixed` (lines 121-126): `exp(-(Lt - m1 SF)^2 / (2 sigma^2))`.
///
/// Missing (NaN) lengths and parameters propagate as in R. Fails, where R returns an empty
/// selection (or, for the knife edge, all zeros), when the curve's parameters are missing from
/// `s_list` ([`Error::MissingSelectivityParameter`]): `L50` or `Lc` for the knife edge without
/// `lc`; `L50` or `Lc`, and `L75`, for the trawl ogive; `select_p1`, `select_p2` and
/// `meshSizes` for the gillnet curves.
pub fn select_ogive(s_list: &SelectivityParams, lt: &[f64], lc: Option<f64>) -> Result<Vec<f64>> {
    // if(is.na(Lc)): R's default NA, or NaN
    let lc = lc.filter(|l| !l.is_nan());
    let curve = s_list.selec_type;
    let missing = |parameter| Error::MissingSelectivityParameter {
        curve: curve.r_name(),
        parameter,
    };
    // exp() of a vector is R's (rnum::exp); of a length-1 vector C's, as byte-compiled R calls
    // it directly
    let exp: fn(f64) -> f64 = if lt.len() == 1 {
        rnum::c_exp
    } else {
        rnum::exp
    };

    let sel = match curve {
        SelectionCurve::KnifeEdge => {
            // if(is.na(Lc)) L50 <- s_list$L50 (or s_list$Lc) else L50 <- Lc
            let l50 = match lc {
                Some(lc) => lc,
                None => s_list.l50_or_lc().ok_or_else(|| missing("L50 or Lc"))?,
            };
            // sel <- rep(0, length(Lt)); sel[as.numeric(as.character(Lt)) >= L50] <- 1: the
            // lengths rounded to 15 significant digits; an NA comparison assigns nothing
            lt.iter()
                .map(|&l| {
                    if rnum::as_numeric_as_character(l) >= l50 {
                        1.0
                    } else {
                        0.0
                    }
                })
                .collect()
        }
        SelectionCurve::TrawlOgive => {
            let (l50, l75) = match lc {
                // L50 <- s_list$L50 (or s_list$Lc); L75 <- s_list$L75
                None => (
                    s_list.l50_or_lc().ok_or_else(|| missing("L50 or Lc"))?,
                    s_list.l75.ok_or_else(|| missing("L75"))?,
                ),
                // L50old <- s_list$L50 (or s_list$Lc); L75old <- s_list$L75; L50 <- Lc;
                // L75 <- L75old * (L50/L50old)
                Some(lc) => {
                    let l50_old = s_list.l50_or_lc().ok_or_else(|| missing("L50 or Lc"))?;
                    let l75_old = s_list.l75.ok_or_else(|| missing("L75"))?;
                    (lc, l75_old * (lc / l50_old))
                }
            };
            // (2*(L75 - L50))/(log(0.75/(1-0.75)) - log(0.25/(1-0.25)))
            let divisor = (2.0 * (l75 - l50))
                / (rnum::c_log(0.75 / (1.0 - 0.75)) - rnum::c_log(0.25 / (1.0 - 0.25)));
            // sel <- 1 / (1 + exp(- (Lt - L50)/divisor))
            lt.iter()
                .map(|&l| 1.0 / (1.0 + exp(-(l - l50) / divisor)))
                .collect()
        }
        SelectionCurve::Lognormal => {
            let mu = s_list.select_p1.ok_or_else(|| missing("select_p1"))?;
            let sigma = s_list.select_p2.ok_or_else(|| missing("select_p2"))?;
            let mesh_sizes = s_list
                .mesh_sizes
                .as_deref()
                .ok_or_else(|| missing("meshSizes"))?;
            // log(meshSizes[2]/meshSizes[1]), NA beyond the vector
            let log_ratio = rnum::c_log(mesh(mesh_sizes, 1) / mesh(mesh_sizes, 0));
            // mu + log(...) - (sigma^2/2), from the left; sigma^2 is sigma * sigma
            let a = mu + log_ratio - rnum::pow(sigma, 2.0) / 2.0;
            let b = 2.0 * rnum::pow(sigma, 2.0);
            // sel <- (1/Lt) * exp(a - (((log(Lt) - mu - log(...))^2)/(2 * sigma^2)))
            lt.iter()
                .map(|&l| (1.0 / l) * exp(a - rnum::pow(rnum::c_log(l) - mu - log_ratio, 2.0) / b))
                .collect()
        }
        SelectionCurve::NormalFixed => {
            let sf = s_list.select_p1.ok_or_else(|| missing("select_p1"))?;
            let sigma = s_list.select_p2.ok_or_else(|| missing("select_p2"))?;
            let mesh_sizes = s_list
                .mesh_sizes
                .as_deref()
                .ok_or_else(|| missing("meshSizes"))?;
            // meshSizes[1] * SF
            let mode = mesh(mesh_sizes, 0) * sf;
            let b = 2.0 * rnum::pow(sigma, 2.0);
            // sel <- exp(-((Lt - meshSizes[1] * SF)^2/(2 * sigma^2)))
            lt.iter()
                .map(|&l| exp(-(rnum::pow(l - mode, 2.0) / b)))
                .collect()
        }
    };
    Ok(sel)
}

/// `meshSizes[i + 1]`: NaN (R's `NA`) beyond the vector.
fn mesh(mesh_sizes: &[f64], i: usize) -> f64 {
    mesh_sizes.get(i).copied().unwrap_or(f64::NAN)
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant
mod tests {
    use super::*;
    use crate::rnum::CMath;

    fn trawl(l50: f64, l75: f64) -> SelectivityParams {
        SelectivityParams {
            l50: Some(l50),
            l75: Some(l75),
            ..SelectivityParams::new(SelectionCurve::TrawlOgive)
        }
    }

    fn knife_edge(l50: f64) -> SelectivityParams {
        SelectivityParams {
            l50: Some(l50),
            ..SelectivityParams::new(SelectionCurve::KnifeEdge)
        }
    }

    fn gillnet(curve: SelectionCurve, p1: f64, p2: f64, mesh_sizes: &[f64]) -> SelectivityParams {
        SelectivityParams {
            select_p1: Some(p1),
            select_p2: Some(p2),
            mesh_sizes: Some(mesh_sizes.to_vec()),
            ..SelectivityParams::new(curve)
        }
    }

    fn assert_near(a: &[f64], b: &[f64], tol: f64) {
        assert_eq!(a.len(), b.len());
        for (x, y) in a.iter().zip(b) {
            assert!((x - y).abs() <= tol, "{a:?} != {b:?}");
        }
    }

    #[test]
    fn curve_names_are_rs() {
        for curve in [
            SelectionCurve::KnifeEdge,
            SelectionCurve::TrawlOgive,
            SelectionCurve::Lognormal,
            SelectionCurve::NormalFixed,
        ] {
            assert_eq!(curve.r_name().parse::<SelectionCurve>().unwrap(), curve);
            assert_eq!(curve.to_string(), curve.r_name());
        }
    }

    #[test]
    fn an_unknown_curve_stops_as_in_r() {
        let e = "foo".parse::<SelectionCurve>().unwrap_err();
        assert_eq!(e, Error::UnknownSelectionCurve("foo".into()));
        assert!(
            e.to_string()
                .contains("foo not recognised, possible curve types are")
        );
    }

    #[test]
    fn trawl_ogive_passes_through_its_quartiles() {
        // test-selectivity.R: 25, 50 and 75 % at L25 = 2 L50 - L75, L50 and L75
        let sel = select_ogive(&trawl(30.0, 35.0), &[25.0, 30.0, 35.0], None).unwrap();
        assert_near(&sel, &[0.25, 0.5, 0.75], 1e-15);
        assert_eq!(sel[1], 0.5); // exp(-0 / d) is 1 exactly
        let sel = select_ogive(&trawl(30.0, 35.0), &[10.0, 20.0, 30.0, 40.0], None).unwrap();
        assert!(sel.windows(2).all(|w| w[0] < w[1]));
    }

    #[test]
    fn a_new_lc_moves_l75_by_the_ratio_of_the_l50s() {
        // L75 = 35 * (40 / 30): 50 % at 40, 75 % at 46.67
        let l75 = 35.0 * (40.0 / 30.0);
        let sel = select_ogive(&trawl(30.0, 35.0), &[40.0, l75], Some(40.0)).unwrap();
        assert_near(&sel, &[0.5, 0.75], 1e-15);
        // NaN is R's NA: no new Lc
        let sel = select_ogive(&trawl(30.0, 35.0), &[30.0], Some(f64::NAN)).unwrap();
        assert_eq!(sel, [0.5]);
    }

    #[test]
    fn l50_wins_over_lc_in_the_list() {
        let both = SelectivityParams {
            lc: Some(20.0),
            ..knife_edge(30.0)
        };
        assert_eq!(
            select_ogive(&both, &[25.0, 30.0], None).unwrap(),
            [0.0, 1.0]
        );
        // even an NA L50: every comparison is NA, and nothing is selected
        let na = SelectivityParams {
            lc: Some(20.0),
            ..knife_edge(f64::NAN)
        };
        assert_eq!(select_ogive(&na, &[25.0, 30.0], None).unwrap(), [0.0, 0.0]);
        // the Lc argument wins over both
        assert_eq!(
            select_ogive(&na, &[25.0, 30.0], Some(30.0)).unwrap(),
            [0.0, 1.0]
        );
        let lc_only = SelectivityParams {
            lc: Some(20.0),
            ..SelectivityParams::new(SelectionCurve::KnifeEdge)
        };
        assert_eq!(
            select_ogive(&lc_only, &[19.0, 20.0], None).unwrap(),
            [0.0, 1.0]
        );
    }

    #[test]
    fn knife_edge_compares_lengths_written_to_15_digits() {
        // 30 - 4e-15 is written "30", so it is selected; 30 - 1e-13 is not
        let s = knife_edge(30.0);
        let sel = select_ogive(&s, &[29.0, 30.0 - 4e-15, 30.0 - 1e-13, 31.0], None).unwrap();
        assert_eq!(sel, [0.0, 1.0, 0.0, 1.0]);
        // and a length equal to an L50 of 0.30000000000000004 is written 0.3, below it
        let s = knife_edge(0.1 + 0.2);
        assert_eq!(select_ogive(&s, &[0.1 + 0.2], None).unwrap(), [0.0]);
    }

    #[test]
    fn knife_edge_leaves_missing_lengths_at_zero() {
        let sel = select_ogive(
            &knife_edge(30.0),
            &[f64::NAN, f64::INFINITY, f64::NEG_INFINITY],
            None,
        )
        .unwrap();
        assert_eq!(sel, [0.0, 1.0, 0.0]);
    }

    #[test]
    fn trawl_ogive_with_l75_at_l50_is_a_step() {
        let sel = select_ogive(&trawl(30.0, 30.0), &[29.0, 30.0, 31.0], None).unwrap();
        assert_eq!(sel[0], 0.0);
        assert!(sel[1].is_nan()); // -0 / 0
        assert_eq!(sel[2], 1.0);
    }

    #[test]
    fn lognormal_curve_by_hand() {
        // mu = log(20), sigma = 0.5, meshSizes = c(1, 1): at Lt = exp(mu) the square is 0,
        // so the selection is (1/20) exp(log(20) - 0.125) = exp(-0.125)
        let mu = 20.0_f64.c_log();
        let s = gillnet(SelectionCurve::Lognormal, mu, 0.5, &[1.0, 1.0]);
        let sel = select_ogive(&s, &[20.0], None).unwrap();
        assert_near(&sel, &[(-0.125_f64).c_exp()], 1e-15);
        // the mode of the second mesh size: log(m2/m1) shifts mu
        let s = gillnet(SelectionCurve::Lognormal, mu, 0.5, &[1.0, 2.0]);
        let sel = select_ogive(&s, &[40.0], None).unwrap();
        assert_near(&sel, &[(-0.125_f64).c_exp()], 1e-15);
        // one mesh size: meshSizes[2] is NA
        let s = gillnet(SelectionCurve::Lognormal, mu, 0.5, &[1.0]);
        assert!(select_ogive(&s, &[20.0], None).unwrap()[0].is_nan());
        // a zero length: Inf * exp(-Inf) is NaN; a negative one, log() gives NaN
        let s = gillnet(SelectionCurve::Lognormal, mu, 0.5, &[1.0, 1.0]);
        let sel = select_ogive(&s, &[0.0, -1.0, f64::INFINITY], None).unwrap();
        assert!(sel[0].is_nan() && sel[1].is_nan());
        assert_eq!(sel[2], 0.0);
    }

    #[test]
    fn normal_fixed_curve_by_hand() {
        // mode at 60 * 0.2 = 12, sigma 1.5: 1 at the mode, exp(-1/2) one sigma away
        let s = gillnet(SelectionCurve::NormalFixed, 0.2, 1.5, &[60.0, 80.0]);
        let sel = select_ogive(&s, &[12.0, 13.5, 10.5], None).unwrap();
        assert_near(&sel, &[1.0, (-0.5_f64).c_exp(), (-0.5_f64).c_exp()], 1e-15);
        // the gillnet curves ignore Lc
        assert_eq!(
            select_ogive(&s, &[12.0, 13.5], Some(40.0)).unwrap(),
            sel[..2]
        );
        // sigma 0: 0 away from the mode, 0/0 at it
        let s = gillnet(SelectionCurve::NormalFixed, 0.2, 0.0, &[60.0]);
        let sel = select_ogive(&s, &[11.0, 12.0], None).unwrap();
        assert_eq!(sel[0], 0.0);
        assert!(sel[1].is_nan());
    }

    #[test]
    fn an_empty_lt_gives_an_empty_selection() {
        assert!(
            select_ogive(&trawl(30.0, 35.0), &[], None)
                .unwrap()
                .is_empty()
        );
        assert!(
            select_ogive(&knife_edge(30.0), &[], None)
                .unwrap()
                .is_empty()
        );
    }

    #[test]
    fn missing_parameters_are_rejected() {
        let missing = |curve: SelectionCurve, parameter| Error::MissingSelectivityParameter {
            curve: curve.r_name(),
            parameter,
        };
        let ke = SelectivityParams::new(SelectionCurve::KnifeEdge);
        assert_eq!(
            select_ogive(&ke, &[1.0], None),
            Err(missing(SelectionCurve::KnifeEdge, "L50 or Lc"))
        );
        // with the Lc argument, the knife edge needs nothing from the list
        assert_eq!(select_ogive(&ke, &[1.0], Some(1.0)).unwrap(), [1.0]);
        let to = SelectivityParams {
            l50: Some(30.0),
            ..SelectivityParams::new(SelectionCurve::TrawlOgive)
        };
        assert_eq!(
            select_ogive(&to, &[1.0], None),
            Err(missing(SelectionCurve::TrawlOgive, "L75"))
        );
        let to = SelectivityParams {
            l75: Some(35.0),
            ..SelectivityParams::new(SelectionCurve::TrawlOgive)
        };
        assert_eq!(
            select_ogive(&to, &[1.0], Some(30.0)),
            Err(missing(SelectionCurve::TrawlOgive, "L50 or Lc"))
        );
        for curve in [SelectionCurve::Lognormal, SelectionCurve::NormalFixed] {
            let mut s = gillnet(curve, 1.0, 1.0, &[1.0, 2.0]);
            s.mesh_sizes = None;
            assert_eq!(
                select_ogive(&s, &[1.0], None),
                Err(missing(curve, "meshSizes"))
            );
            s.select_p2 = None;
            assert_eq!(
                select_ogive(&s, &[1.0], None),
                Err(missing(curve, "select_p2"))
            );
            s.select_p1 = None;
            assert_eq!(
                select_ogive(&s, &[1.0], None),
                Err(missing(curve, "select_p1"))
            );
        }
    }
}
