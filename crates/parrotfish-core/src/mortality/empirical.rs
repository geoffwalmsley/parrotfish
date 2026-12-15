//! Empirical estimators of natural mortality: TropFishR's `M_empirical` (`R/M_empirical.R` at
//! the pinned commit), without its `boot` argument.
//!
//! Each estimate is rounded to 3 decimals with R's `round()` (`rnum::round`). TropFishR is
//! byte-compiled, so the scalar `exp()` and `log()` are C's (`rnum::c_exp`, `c_log`); `log10()`
//! is C's too (R's `logbase`), and `^` is R's (`rnum::pow`). The R behaviours reproduced on
//! purpose are listed in TECHNICAL.md, "M_empirical".

use crate::error::{Error, Result};
use crate::rnum;
use crate::rnum::CMath;

/// A method of [`m_empirical`]: R's `method` argument.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub enum EmpiricalMethod {
    /// `"AlversonCarney"`: Alverson and Carney (1975), from `K_l` and `tmax`.
    AlversonCarney,
    /// `"Gislason"`: Gislason et al. (2010), size dependent, from `Linf`, `K_l` and `Bl`.
    Gislason,
    /// `"GundersonDygert"`: Gunderson and Dygert (1988), from `GSI`. TropFishR never stores
    /// its estimate: the row is always NA.
    GundersonDygert,
    /// `"Hoenig"`: Hoenig (1983), the joint and the fish equation (two rows), from `tmax`.
    Hoenig,
    /// `"Lorenzen"`: Lorenzen (1996), from `Wwet`.
    Lorenzen,
    /// `"Pauly_Linf"`: Pauly (1980), the length equation, from `Linf`, `K_l` and `temp`.
    PaulyLinf,
    /// `"Pauly_Winf"`: Pauly (1980), the weight equation, from `Winf`, `K_w` and `temp`.
    PaulyWinf,
    /// `"PetersonWroblewski"`: Peterson and Wroblewski (1984), from `Wdry`.
    PetersonWroblewski,
    /// `"RikhterEfanov"`: Rikhter and Efanov (1976), from `tm50`.
    RikhterEfanov,
    /// `"Roff"`: Roff (1984), from `K_l` and `tm50`.
    Roff,
    /// `"Then_growth"`: Then et al. (2015), the growth equation, from `Linf` and `K_l`.
    ThenGrowth,
    /// `"Then_tmax"`: Then et al. (2015), the longevity equation, from `tmax`.
    ThenTmax,
}

impl EmpiricalMethod {
    /// Every method, in the order of R's documentation.
    pub const ALL: [Self; 12] = [
        Self::AlversonCarney,
        Self::Gislason,
        Self::GundersonDygert,
        Self::Hoenig,
        Self::Lorenzen,
        Self::PaulyLinf,
        Self::PaulyWinf,
        Self::PetersonWroblewski,
        Self::RikhterEfanov,
        Self::Roff,
        Self::ThenGrowth,
        Self::ThenTmax,
    ];

    /// The method's name in R (`"Pauly_Linf"`).
    pub fn r_name(self) -> &'static str {
        match self {
            Self::AlversonCarney => "AlversonCarney",
            Self::Gislason => "Gislason",
            Self::GundersonDygert => "GundersonDygert",
            Self::Hoenig => "Hoenig",
            Self::Lorenzen => "Lorenzen",
            Self::PaulyLinf => "Pauly_Linf",
            Self::PaulyWinf => "Pauly_Winf",
            Self::PetersonWroblewski => "PetersonWroblewski",
            Self::RikhterEfanov => "RikhterEfanov",
            Self::Roff => "Roff",
            Self::ThenGrowth => "Then_growth",
            Self::ThenTmax => "Then_tmax",
        }
    }

    /// The method with this R name, if any.
    pub fn from_r_name(name: &str) -> Option<Self> {
        Self::ALL.into_iter().find(|m| m.r_name() == name)
    }
}

/// The inputs of [`m_empirical`]: R's arguments, `None` where R's is `NULL` (its default).
///
/// A method fails when an input it needs is `None`. A NaN input (R's `NA`) is not missing: it
/// gives a NaN estimate, as in R.
#[derive(Debug, Clone, Default, PartialEq)]
pub struct EmpiricalInputs {
    /// `Linf`: the asymptotic total length, cm.
    pub linf: Option<f64>,
    /// `Winf`: the asymptotic wet weight, g.
    pub winf: Option<f64>,
    /// `K_l`: the growth coefficient of the VBGF for length, per year.
    pub k_l: Option<f64>,
    /// `K_w`: the growth coefficient of the VBGF for weight, per year.
    pub k_w: Option<f64>,
    /// `temp`: the mean annual surface temperature, degrees Celsius.
    pub temp: Option<f64>,
    /// `tmax`: the oldest age observed, years.
    pub tmax: Option<f64>,
    /// `tm50`: the age at which 50% of the population is mature, years.
    pub tm50: Option<f64>,
    /// `GSI`: the gonadosomatic index.
    pub gsi: Option<f64>,
    /// `Wdry`: the total dry weight, g.
    pub wdry: Option<f64>,
    /// `Wwet`: the total wet weight at mean length, g.
    pub wwet: Option<f64>,
    /// `Bl`: body lengths, cm, for Gislason's size dependent estimates.
    pub bl: Option<Vec<f64>>,
    /// `schooling`: multiply Pauly's estimates by 0.8 (Pauly 1983). Default `false`.
    pub schooling: bool,
}

/// One row of R's matrix of estimates.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MEstimate {
    /// The row name, such as `"Pauly (1980) - Length Equation"`; `None` for the NA rows R adds
    /// for duplicated methods.
    pub name: Option<&'static str>,
    /// The estimate of M, per year; `None` where R leaves NA (Gunderson and Dygert, and the
    /// rows for duplicated methods). It can be NaN or infinite, as in R.
    pub m: Option<f64>,
}

/// The result of [`m_empirical`]: R returns a matrix, or Gislason's data frame instead.
#[derive(Debug, Clone, PartialEq)]
pub enum EmpiricalM {
    /// R's one-column matrix `M`: one row per estimate, in R's fixed order of the methods (not
    /// the order of `method`), then an NA row for each duplicated method.
    Estimates(Vec<MEstimate>),
    /// Gislason's data frame, which replaces the matrix (and every other method's estimates)
    /// when `method` includes `Gislason`: M at each body length.
    SizeDependent {
        /// `Bl`: the body lengths, as given.
        bl: Vec<f64>,
        /// `Ml`: M at each body length.
        ml: Vec<f64>,
    },
}

/// An input the checks of [`m_empirical`] have made sure is given.
fn given(x: Option<f64>) -> f64 {
    x.expect("checked at the start of m_empirical")
}

/// R's `round(x, 3)`.
fn round3(x: f64) -> f64 {
    rnum::round(x, 3.0)
}

/// Natural mortality from empirical formulas: TropFishR's `M_empirical(Linf, Winf, K_l, K_w,
/// temp, tmax, tm50, GSI, Wdry, Wwet, Bl, schooling, method)` (`R/M_empirical.R`, lines
/// 121-264), without `boot`.
///
/// R's quirks are kept (TECHNICAL.md, "M_empirical"): the rows come in R's fixed order;
/// Hoenig gives two rows; Gunderson and Dygert's row is always NA; each duplicated method adds
/// an NA row at the end; with `schooling`, Pauly's rounded estimates are multiplied by 0.8, so
/// they are not rounded; and `Gislason` replaces everything with its own data frame.
///
/// Fails, as R stops, when a requested method lacks an input it needs
/// ([`Error::MissingMortalityInput`]), checking the methods in R's order.
///
/// ```
/// use parrotfish_core::mortality::{EmpiricalInputs, EmpiricalM, EmpiricalMethod, m_empirical};
///
/// // The example of M_empirical.R
/// let inputs = EmpiricalInputs {
///     linf: Some(80.0), k_l: Some(0.5), temp: Some(25.0), tmax: Some(30.0),
///     ..EmpiricalInputs::default()
/// };
/// let EmpiricalM::Estimates(rows) =
///     m_empirical(&inputs, &[EmpiricalMethod::PaulyLinf, EmpiricalMethod::Hoenig])?
/// else { unreachable!() };
/// assert_eq!(rows[0].name, Some("Hoenig (1983) - Joint Equation"));
/// assert_eq!(rows[2].m, Some(0.819));
/// # Ok::<(), parrotfish_core::Error>(())
/// ```
#[allow(clippy::too_many_lines)] // one block per method, as in R
pub fn m_empirical(inputs: &EmpiricalInputs, method: &[EmpiricalMethod]) -> Result<EmpiricalM> {
    use EmpiricalMethod as Me;
    let has = |m: Me| method.contains(&m);
    let i = inputs;

    // Lines 145-168: the inputs each method needs, checked in this order. R's messages for
    // RikhterEfanov ("requires K_l and tm50", though only tm50 is checked) and Then_tmax
    // ("Then_max requires tmax") are corrected in Rust's.
    let checks: [(Me, bool, &str); 12] = [
        (
            Me::AlversonCarney,
            i.tmax.is_none() || i.k_l.is_none(),
            "K_l and tmax",
        ),
        (
            Me::Gislason,
            i.linf.is_none() || i.k_l.is_none() || i.bl.is_none(),
            "Linf, K_l, and Bl",
        ),
        (Me::GundersonDygert, i.gsi.is_none(), "GSI"),
        (Me::Hoenig, i.tmax.is_none(), "tmax"),
        (Me::Lorenzen, i.wwet.is_none(), "Wwet"),
        (
            Me::PaulyLinf,
            i.linf.is_none() || i.k_l.is_none() || i.temp.is_none(),
            "Linf, K_l, and temp",
        ),
        (
            Me::PaulyWinf,
            i.winf.is_none() || i.k_w.is_none() || i.temp.is_none(),
            "Winf, K_w, and temp",
        ),
        (Me::PetersonWroblewski, i.wdry.is_none(), "Wdry"),
        (Me::RikhterEfanov, i.tm50.is_none(), "tm50"),
        (
            Me::Roff,
            i.tm50.is_none() || i.k_l.is_none(),
            "K_l and tm50",
        ),
        (Me::ThenTmax, i.tmax.is_none(), "tmax"),
        (
            Me::ThenGrowth,
            i.linf.is_none() || i.k_l.is_none(),
            "Linf and K_l",
        ),
    ];
    for (m, missing, requires) in checks {
        if has(m) && missing {
            return Err(Error::MissingMortalityInput {
                method: m.r_name(),
                requires,
            });
        }
    }

    // Lines 170-175: n <- length(method), plus 1 for Hoenig's second row; M_mat is all NA,
    // with NA row names. Each method fills one row (Hoenig two) however often it is named, so
    // a duplicated method leaves an NA row at the end.
    let mut n = method.len();
    if has(Me::Hoenig) {
        n += 1;
    }
    let mut m_mat = vec![
        MEstimate {
            name: None,
            m: None
        };
        n
    ];
    let mut ind = 0;
    let mut set = |name: &'static str, m: Option<f64>| {
        m_mat[ind] = MEstimate {
            name: Some(name),
            m,
        };
        ind += 1;
    };

    if has(Me::AlversonCarney) {
        // Lines 177-182: round((3 * K_l)/(exp(K_l * (0.38 * tmax)) - 1), 3)
        let (k_l, tmax) = (given(i.k_l), given(i.tmax));
        let m = round3((3.0 * k_l) / ((k_l * (0.38 * tmax)).c_exp() - 1.0));
        set("Alverson and Carney (1975)", Some(m));
    }
    if has(Me::GundersonDygert) {
        // Lines 189-194: R computes M <- round(0.03 + 1.68 * GSI, 3) but never stores it in
        // M_mat, so only the row name is set and the estimate stays NA.
        set("Gunderson and Dygert (1988)", None);
    }
    if has(Me::Hoenig) {
        // Lines 195-205: the joint equation, round(4.22/(tmax^0.982), 3), then the fish
        // equation, round(exp(1.46 - 1.01 * log(tmax)), 3)
        let tmax = given(i.tmax);
        set(
            "Hoenig (1983) - Joint Equation",
            Some(round3(4.22 / rnum::pow(tmax, 0.982))),
        );
        set(
            "Hoenig (1983) - Fish Equation",
            Some(round3((1.46 - 1.01 * tmax.c_log()).c_exp())),
        );
    }
    if has(Me::Lorenzen) {
        // Lines 206-211: round(3 * (Wwet^-0.288), 3)
        let m = round3(3.0 * rnum::pow(given(i.wwet), -0.288));
        set("Lorenzen (1996)", Some(m));
    }
    if has(Me::PaulyLinf) {
        // Lines 212-219: round(10^(-0.0066 - 0.279 * log10(Linf) + 0.6543 * log10(K_l) +
        // 0.4634 * log10(temp)), 3), then times 0.8 with schooling, after the rounding
        let (linf, k_l, temp) = (given(i.linf), given(i.k_l), given(i.temp));
        let mut m = round3(rnum::pow(
            10.0,
            -0.0066 - 0.279 * linf.c_log10() + 0.6543 * k_l.c_log10() + 0.4634 * temp.c_log10(),
        ));
        if i.schooling {
            m *= 0.8;
        }
        set("Pauly (1980) - Length Equation", Some(m));
    }
    if has(Me::PaulyWinf) {
        // Lines 220-227: round(10^(-0.2107 - 0.0824 * log10(Winf) + 0.6757 * log10(K_w) +
        // 0.4627 * log10(temp)), 3), then times 0.8 with schooling, after the rounding
        let (winf, k_w, temp) = (given(i.winf), given(i.k_w), given(i.temp));
        let mut m = round3(rnum::pow(
            10.0,
            -0.2107 - 0.0824 * winf.c_log10() + 0.6757 * k_w.c_log10() + 0.4627 * temp.c_log10(),
        ));
        if i.schooling {
            m *= 0.8;
        }
        set("Pauly (1980) - Weight Equation", Some(m));
    }
    if has(Me::PetersonWroblewski) {
        // Lines 228-233: round(1.92 * (Wdry^-0.25), 3)
        let m = round3(1.92 * rnum::pow(given(i.wdry), -0.25));
        set("Peterson and Wroblewski (1984)", Some(m));
    }
    if has(Me::RikhterEfanov) {
        // Lines 234-238: round(1.521 / ( tm50 ^ 0.720) - 0.155, 3)
        let m = round3(1.521 / rnum::pow(given(i.tm50), 0.720) - 0.155);
        set("Rikhter and Efanov (1976)", Some(m));
    }
    if has(Me::Roff) {
        // Lines 239-244: round((3 * K_l)/(exp(K_l * tm50) - 1), 3)
        let (k_l, tm50) = (given(i.k_l), given(i.tm50));
        let m = round3((3.0 * k_l) / ((k_l * tm50).c_exp() - 1.0));
        set("Roff (1984)", Some(m));
    }
    if has(Me::ThenTmax) {
        // Lines 245-249: round(4.899 * tmax^-0.916, 3)
        let m = round3(4.899 * rnum::pow(given(i.tmax), -0.916));
        set("Then (2015) - tmax", Some(m));
    }
    if has(Me::ThenGrowth) {
        // Lines 250-254: round(4.118 * (K_l^0.73) * (Linf^-0.33), 3)
        let (k_l, linf) = (given(i.k_l), given(i.linf));
        let m = round3(4.118 * rnum::pow(k_l, 0.73) * rnum::pow(linf, -0.33));
        set("Then (2015) - growth", Some(m));
    }
    if has(Me::Gislason) {
        // Lines 255-260: Ml <- round(exp(0.55 - 1.61 * log(Bl) + 1.44 * log(Linf) +
        // log(K_l)), 3), and a data frame of Bl and Ml replaces M_mat. exp() of a vector is
        // R's own (rnum::exp); of a single body length, C's.
        let (linf, k_l) = (given(i.linf), given(i.k_l));
        let bl = i.bl.clone().expect("checked at the start of m_empirical");
        let exp: fn(f64) -> f64 = if bl.len() == 1 {
            rnum::c_exp
        } else {
            rnum::exp
        };
        let ml = bl
            .iter()
            .map(|&b| {
                round3(exp(0.55 - 1.61 * b.c_log()
                    + 1.44 * linf.c_log()
                    + k_l.c_log()))
            })
            .collect();
        return Ok(EmpiricalM::SizeDependent { bl, ml });
    }

    Ok(EmpiricalM::Estimates(m_mat))
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // the estimates are rounded: exact values are meant
mod tests {
    use super::*;
    use EmpiricalMethod as Me;

    fn estimates(inputs: &EmpiricalInputs, method: &[Me]) -> Vec<MEstimate> {
        match m_empirical(inputs, method).unwrap() {
            EmpiricalM::Estimates(rows) => rows,
            EmpiricalM::SizeDependent { .. } => panic!("expected the matrix of estimates"),
        }
    }

    /// Every input given: the values of the `mempirical_all_methods` reference case.
    fn all_inputs() -> EmpiricalInputs {
        EmpiricalInputs {
            linf: Some(80.0),
            winf: Some(5000.0),
            k_l: Some(0.5),
            k_w: Some(0.4),
            temp: Some(25.0),
            tmax: Some(30.0),
            tm50: Some(3.0),
            gsi: Some(0.1),
            wdry: Some(200.0),
            wwet: Some(1000.0),
            bl: Some(vec![10.0, 20.0, 40.0]),
            schooling: false,
        }
    }

    #[test]
    fn r_names_round_trip() {
        for m in Me::ALL {
            assert_eq!(Me::from_r_name(m.r_name()), Some(m));
        }
        assert_eq!(Me::from_r_name("Then_max"), None);
    }

    #[test]
    fn every_method_by_hand() {
        // Each formula worked with f64 and rounded to 3 decimals; R's results agree
        // (reference case mempirical_all_methods).
        let mut method: Vec<Me> = Me::ALL.into_iter().filter(|&m| m != Me::Gislason).collect();
        method.reverse();
        let rows = estimates(&all_inputs(), &method);
        let got: Vec<(Option<&str>, Option<f64>)> = rows.iter().map(|r| (r.name, r.m)).collect();
        assert_eq!(
            got,
            [
                (Some("Alverson and Carney (1975)"), Some(0.005)),
                (Some("Gunderson and Dygert (1988)"), None),
                (Some("Hoenig (1983) - Joint Equation"), Some(0.15)),
                (Some("Hoenig (1983) - Fish Equation"), Some(0.139)),
                (Some("Lorenzen (1996)"), Some(0.41)),
                (Some("Pauly (1980) - Length Equation"), Some(0.819)),
                (Some("Pauly (1980) - Weight Equation"), Some(0.729)),
                (Some("Peterson and Wroblewski (1984)"), Some(0.511)),
                (Some("Rikhter and Efanov (1976)"), Some(0.535)),
                (Some("Roff (1984)"), Some(0.431)),
                (Some("Then (2015) - tmax"), Some(0.217)),
                (Some("Then (2015) - growth"), Some(0.585)),
            ]
        );
    }

    #[test]
    fn rows_come_in_r_order_whatever_the_order_of_method() {
        let a = estimates(
            &all_inputs(),
            &[Me::ThenTmax, Me::AlversonCarney, Me::Hoenig],
        );
        let b = estimates(
            &all_inputs(),
            &[Me::Hoenig, Me::ThenTmax, Me::AlversonCarney],
        );
        assert_eq!(a, b);
        assert_eq!(a[0].name, Some("Alverson and Carney (1975)"));
        assert_eq!(a[3].name, Some("Then (2015) - tmax"));
    }

    #[test]
    fn gunderson_dygert_is_always_na() {
        let rows = estimates(&all_inputs(), &[Me::GundersonDygert]);
        assert_eq!(
            rows,
            [MEstimate {
                name: Some("Gunderson and Dygert (1988)"),
                m: None
            }]
        );
    }

    #[test]
    fn duplicated_methods_add_na_rows() {
        let rows = estimates(&all_inputs(), &[Me::Roff, Me::Hoenig, Me::Roff, Me::Hoenig]);
        // n = 4 + 1 for Hoenig: Hoenig's two rows, Roff, and two NA rows.
        assert_eq!(rows.len(), 5);
        assert_eq!(rows[2].name, Some("Roff (1984)"));
        for row in &rows[3..] {
            assert_eq!(
                *row,
                MEstimate {
                    name: None,
                    m: None
                }
            );
        }
        assert_eq!(estimates(&all_inputs(), &[]), []);
    }

    #[test]
    fn schooling_scales_pauly_after_rounding() {
        let inputs = EmpiricalInputs {
            schooling: true,
            ..all_inputs()
        };
        let rows = estimates(&inputs, &[Me::PaulyLinf, Me::PaulyWinf, Me::ThenGrowth]);
        assert_eq!(rows[0].m, Some(0.8 * 0.819));
        assert_eq!(rows[1].m, Some(0.8 * 0.729));
        assert_eq!(rows[2].m, Some(0.585)); // Then's estimate is not scaled
    }

    #[test]
    fn gislason_replaces_the_other_estimates() {
        let result = m_empirical(&all_inputs(), &[Me::Hoenig, Me::Gislason, Me::ThenGrowth]);
        // R: 11.703, 3.834, 1.256 (reference case mempirical_gislason_with_others)
        assert_eq!(
            result.unwrap(),
            EmpiricalM::SizeDependent {
                bl: vec![10.0, 20.0, 40.0],
                ml: vec![11.703, 3.834, 1.256],
            }
        );
        let empty = EmpiricalInputs {
            bl: Some(vec![]),
            ..all_inputs()
        };
        assert_eq!(
            m_empirical(&empty, &[Me::Gislason]).unwrap(),
            EmpiricalM::SizeDependent {
                bl: vec![],
                ml: vec![]
            }
        );
    }

    #[test]
    fn missing_values_and_zeros_follow_r() {
        let inputs = EmpiricalInputs {
            tmax: Some(f64::NAN),
            wwet: Some(0.0),
            tm50: Some(40.0),
            ..EmpiricalInputs::default()
        };
        let rows = estimates(&inputs, &[Me::Hoenig, Me::Lorenzen, Me::RikhterEfanov]);
        assert!(rows[0].m.unwrap().is_nan() && rows[1].m.unwrap().is_nan());
        assert_eq!(rows[2].m, Some(f64::INFINITY)); // 0^-0.288 is Inf in R
        assert_eq!(rows[3].m, Some(-0.048)); // RikhterEfanov needs no K_l
    }

    /// Each method without one of its inputs, and R's message.
    #[test]
    fn each_method_fails_without_its_inputs() {
        let cases = [
            (Me::AlversonCarney, "AlversonCarney requires K_l and tmax"),
            (Me::Gislason, "Gislason requires Linf, K_l, and Bl"),
            (Me::GundersonDygert, "GundersonDygert requires GSI"),
            (Me::Hoenig, "Hoenig requires tmax"),
            (Me::Lorenzen, "Lorenzen requires Wwet"),
            (Me::PaulyLinf, "Pauly_Linf requires Linf, K_l, and temp"),
            (Me::PaulyWinf, "Pauly_Winf requires Winf, K_w, and temp"),
            (Me::PetersonWroblewski, "PetersonWroblewski requires Wdry"),
            (Me::RikhterEfanov, "RikhterEfanov requires tm50"),
            (Me::Roff, "Roff requires K_l and tm50"),
            (Me::ThenTmax, "Then_tmax requires tmax"),
            (Me::ThenGrowth, "Then_growth requires Linf and K_l"),
        ];
        for (method, message) in cases {
            let err = m_empirical(&EmpiricalInputs::default(), &[method]).unwrap_err();
            assert_eq!(err.to_string(), message);
            assert!(
                matches!(err, Error::MissingMortalityInput { method: name, .. } if name == method.r_name())
            );
        }
        // One missing input is enough.
        let no_k_l = EmpiricalInputs {
            k_l: None,
            ..all_inputs()
        };
        for method in [
            Me::AlversonCarney,
            Me::Gislason,
            Me::PaulyLinf,
            Me::Roff,
            Me::ThenGrowth,
        ] {
            assert!(m_empirical(&no_k_l, &[method]).is_err(), "{method:?}");
        }
        // A method that is not requested needs nothing.
        assert!(m_empirical(&no_k_l, &[Me::Hoenig]).is_ok());
    }

    #[test]
    fn checks_go_in_r_order_not_the_order_of_method() {
        let err = m_empirical(
            &EmpiricalInputs::default(),
            &[Me::ThenGrowth, Me::Gislason, Me::AlversonCarney],
        )
        .unwrap_err();
        assert_eq!(err.to_string(), "AlversonCarney requires K_l and tmax");
        let err =
            m_empirical(&EmpiricalInputs::default(), &[Me::ThenGrowth, Me::Gislason]).unwrap_err();
        assert_eq!(err.to_string(), "Gislason requires Linf, K_l, and Bl");
    }
}
