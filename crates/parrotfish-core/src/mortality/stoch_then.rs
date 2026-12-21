//! Natural mortality M for each resample of a bootstrapped growth analysis, with the uncertainty
//! of the estimator itself: TropFishR's `MstochThen` (`R/MstochThen.R` at the pinned commit,
//! [`m_stoch_then`]).
//!
//! Then et al.'s (2015) growth-based model `M = a K^b Linf^c` (`M_empirical`'s
//! `"Then_growth"`, [`super::empirical`]) was refitted to 2000 bootstrap samples of their data;
//! TropFishR keeps the 2000 coefficient sets and the residuals of the fit to all data as its
//! internal data `thenBoot` (`R/sysdata.rda`), embedded here ([`then_boot`]). For each resample,
//! after `set.seed` of the resample's seed, one coefficient set is drawn, and, with `resid`, one
//! residual (on the log scale), so every M is TropFishR's. The summary `bootAddPars` adds is
//! `bootUniSummary` ([`crate::boot::boot_uni_summary`]).

use std::sync::LazyLock;

use crate::boot::{BootUniSummary, boot_uni_summary, check_boot};
use crate::elefan::boot::resample_seed;
use crate::error::{Error, Result};
use crate::rnum;
use crate::rnum::CMath;
use crate::rrandom::RRng;

/// TropFishR's internal data `thenBoot` (`R/sysdata.rda`), as `MstochThen` reads it.
#[derive(Debug, Clone, PartialEq)]
pub struct ThenBoot {
    /// `thenBoot$coef`: the 2000 coefficient sets `a`, `b` and `c` of `M = a K^b Linf^c`,
    /// refitted (`nls`) to bootstrap samples of the data of Then et al. (2015), in R's row order.
    pub coef: Vec<[f64; 3]>,
    /// `thenBoot$logres`: the residuals of the fit to all data on the log scale, `log(M_obs /
    /// M_fit)`, one per stock (`thenBoot$nobs`, 218), in R's order.
    pub logres: Vec<f64>,
}

/// `thenBoot$coef` and `thenBoot$logres` as R writes them at `%.17g` (`reference/output/
/// mstochthen/mstochthen_then_boot/`); the parity tests check that they are R's, bit for bit.
const COEF_CSV: &str = include_str!("../../data/then_boot/coef.csv");
const LOGRES_CSV: &str = include_str!("../../data/then_boot/logres.csv");

static THEN_BOOT: LazyLock<ThenBoot> = LazyLock::new(|| {
    // %.17g round-trips every double, and Rust's parse rounds correctly: R's bits
    let number = |s: &str| -> f64 {
        s.parse()
            .unwrap_or_else(|e| panic!("embedded thenBoot: '{s}': {e}"))
    };
    let mut lines = COEF_CSV.lines();
    assert_eq!(lines.next(), Some("a,b,c"), "embedded thenBoot$coef");
    let coef = lines
        .map(|line| {
            let mut v = line.split(',').map(number);
            let row = [v.next(), v.next(), v.next()];
            match (row, v.next()) {
                ([Some(a), Some(b), Some(c)], None) => [a, b, c],
                _ => panic!("embedded thenBoot$coef: '{line}'"),
            }
        })
        .collect();
    let mut lines = LOGRES_CSV.lines();
    assert_eq!(lines.next(), Some("logres"), "embedded thenBoot$logres");
    let logres = lines.map(number).collect();
    ThenBoot { coef, logres }
});

/// TropFishR's internal data `thenBoot`, at the pinned commit: the coefficient sets and
/// residuals [`m_stoch_then`] draws from.
#[must_use]
pub fn then_boot() -> &'static ThenBoot {
    &THEN_BOOT
}

/// `MstochThen`'s arguments besides `boot`, with R's defaults ([`Default`]).
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct MStochThenOptions {
    /// `resid`: multiply each M by `exp()` of a residual drawn from `thenBoot$logres`, for the
    /// scatter of species around the model (default `FALSE`).
    pub resid: bool,
    /// `seed`: resample `x` (1-based) uses `set.seed(seed + x)`. `None` is R's default `NULL`:
    /// the resamples' own seeds, `boot$seed`.
    pub seed: Option<i32>,
    /// `CI`: the percentage of the confidence interval (default 95).
    pub ci: f64,
}

impl Default for MStochThenOptions {
    fn default() -> Self {
        Self {
            resid: false,
            seed: None,
            ci: 95.0,
        }
    }
}

/// What `MstochThen(boot)` adds to the `lfqBoot` object: the column `M_Then`.
#[derive(Debug, Clone, PartialEq)]
pub struct MStochThen {
    /// `bootRaw$M_Then`: M of each resample, in order; NaN (R's NA) where its `Linf` or `K` is.
    pub m_then: Vec<f64>,
    /// `maxDen`, `median` and `CI` of `M_Then` (`bootUniSummary` of its finite values).
    pub summary: BootUniSummary,
}

/// TropFishR's `MstochThen(boot, resid, seed, CI)` (`R/MstochThen.R`, lines 54-77).
///
/// `boot_raw` is `boot$bootRaw`, its columns by name (the columns other than `Linf` and `K`
/// are only checked for their length), and `boot_seed` is `boot$seed` (empty for `NULL`).
///
/// 1. `checkBoot(boot, c("Linf", "K"))` ([`check_boot`]).
/// 2. `seeds <- if(is.null(seed)) boot$seed else seed + seq_len(n)`, `n` the rows of `bootRaw`.
/// 3. For each resample `x`: `set.seed(seeds[x])`; `co <- coefs[sample(nrow(coefs), 1), ]`;
///    `Mx <- co[["a"]] * bootRaw$K[x]^co[["b"]] * bootRaw$Linf[x]^co[["c"]]`; with `resid`,
///    `Mx * exp(sample(logres, 1))`.
/// 4. `bootAddPars(boot, list(M_Then = Ms), CI = CI)`: `bootUniSummary` of `M_Then`.
///
/// # Errors
/// As R stops: [`Error::BootMissingColumns`] without a `Linf` or `K` column;
/// [`Error::BootSeedCount`] when `options.seed` is `None` and `boot_seed` has another length
/// than the columns; at the resample whose seed it is, [`Error::SeedOutOfRange`] when `seed + x`
/// is above 2^31 - 1 and [`Error::InvalidSeed`] for a seed of -2^31 (R's `NA_integer_`;
/// R: "supplied seed is not a valid integer"). Rust also rejects columns of different lengths
/// ([`Error::BootRawColumnLength`]), which R's data frame cannot have.
///
/// # Examples
/// ```
/// use parrotfish_core::mortality::{MStochThenOptions, m_stoch_then};
///
/// let linf = [10.0, 10.5, 9.8];
/// let k = [2.2, 2.5, 2.0];
/// let res = m_stoch_then(&[("Linf", &linf), ("K", &k)], &[21, 22, 23],
///                        &MStochThenOptions::default())?;
/// assert_eq!(res.m_then.len(), 3);
/// assert!(res.m_then.iter().all(|m| *m > 0.0));
/// # Ok::<(), parrotfish_core::Error>(())
/// ```
pub fn m_stoch_then(
    boot_raw: &[(&str, &[f64])],
    boot_seed: &[i32],
    options: &MStochThenOptions,
) -> Result<MStochThen> {
    // checkBoot(boot, c("Linf", "K"))
    let names: Vec<&str> = boot_raw.iter().map(|(name, _)| *name).collect();
    check_boot(&names, &["Linf", "K"])?;
    // n <- nrow(bootRaw): a data frame's columns have one length
    let n = boot_raw[0].1.len();
    if let Some((name, values)) = boot_raw.iter().find(|(_, v)| v.len() != n) {
        return Err(Error::BootRawColumnLength {
            column: (*name).to_owned(),
            rows: n,
            got: values.len(),
        });
    }
    // bootRaw$Linf, bootRaw$K: the first column of the name, as `$` finds it
    let column = |name: &str| {
        boot_raw
            .iter()
            .find(|(n, _)| *n == name)
            .map(|(_, v)| *v)
            .unwrap_or_default()
    };
    let (linf, k) = (column("Linf"), column("K"));

    // seeds <- if(is.null(seed)) boot$seed else seed + seq_len(n)
    // if(length(seeds) != n) stop(...): only boot$seed can have another length
    if options.seed.is_none() && boot_seed.len() != n {
        return Err(Error::BootSeedCount {
            resamples: n,
            seeds: boot_seed.len(),
        });
    }

    let ThenBoot { coef, logres } = then_boot();
    let n_coef = u64::try_from(coef.len()).unwrap_or(u64::MAX);
    let n_logres = u64::try_from(logres.len()).unwrap_or(u64::MAX);
    let mut ms = Vec::with_capacity(n);
    for x in 0..n {
        let seed = match options.seed {
            // seed + seq_len(n)[x], a double R's set.seed converts to an integer
            Some(seed) => resample_seed(seed, x + 1)?,
            None => boot_seed[x],
        };
        // set.seed(seeds[x])
        let mut rng = RRng::set_seed(seed)?;
        // co <- coefs[sample(nrow(coefs), 1), ]: sample.int(2000, 1), 1-based
        let row = rng.sample_int(n_coef, 1, false)?[0];
        let [a, b, c] = coef[index(row)];
        // Mx <- co[["a"]] * bootRaw$K[x]^co[["b"]] * bootRaw$Linf[x]^co[["c"]], left to right;
        // R's ^ (R_pow) gives NA for an NA K or Linf
        let mut mx = a * rnum::pow(k[x], b) * rnum::pow(linf[x], c);
        if options.resid {
            // sample(logres, 1): logres[sample.int(length(logres), 1)], as logres has more
            // than one value. exp() of one value in byte-compiled code is C's exp.
            let j = rng.sample_int(n_logres, 1, false)?[0];
            mx *= logres[index(j)].c_exp();
        }
        ms.push(mx);
    }

    // bootAddPars(boot, list(M_Then = Ms), CI = CI)
    let summary = boot_uni_summary(&ms, options.ci);
    Ok(MStochThen {
        m_then: ms,
        summary,
    })
}

/// The 0-based index of R's 1-based draw from `sample.int`, which is at most the length of the
/// table drawn from.
fn index(draw: u64) -> usize {
    usize::try_from(draw - 1).unwrap_or(usize::MAX)
}

#[cfg(test)]
#[allow(clippy::float_cmp)]
mod tests {
    use super::*;

    #[test]
    fn then_boot_has_r_s_dimensions_and_first_values() {
        let tb = then_boot();
        assert_eq!(tb.coef.len(), 2000);
        assert_eq!(tb.logres.len(), 218);
        // coef.csv's first row: the doubles R writes at %.17g, written shortest
        assert_eq!(
            tb.coef[0],
            [
                3.346_569_389_455_928_5,
                0.721_828_311_469_730_4,
                -0.266_783_235_734_490_8
            ]
        );
        assert!(tb.coef.iter().flatten().all(|v| v.is_finite()));
    }

    #[test]
    fn one_resample_by_hand() {
        // set.seed(4); sample(2000, 1) is R's draw (rrandom); M = a K^b Linf^c of that row
        let (linf, k) = ([12.5], [1.75]);
        let res = m_stoch_then(&[("K", &k), ("Linf", &linf)], &[4], &Default::default()).unwrap();
        let mut rng = RRng::set_seed(4).unwrap();
        let row = rng.sample_int(2000, 1, false).unwrap()[0];
        let [a, b, c] = then_boot().coef[index(row)];
        let m = a * rnum::pow(1.75, b) * rnum::pow(12.5, c);
        assert_eq!(res.m_then, [m]);
        // one value: maxDen, median and both limits of the CI are that value
        assert_eq!(res.summary.max_den, m);
        assert_eq!(res.summary.median, m);
        assert_eq!(res.summary.ci, [m, m]);
    }

    #[test]
    fn resid_multiplies_by_a_drawn_residual() {
        let (linf, k) = ([10.0, 11.0], [2.0, 2.5]);
        let cols: [(&str, &[f64]); 2] = [("Linf", &linf), ("K", &k)];
        let plain = m_stoch_then(&cols, &[7, 8], &Default::default()).unwrap();
        let options = MStochThenOptions {
            resid: true,
            ..Default::default()
        };
        let with = m_stoch_then(&cols, &[7, 8], &options).unwrap();
        for (x, seed) in [7, 8].into_iter().enumerate() {
            // the same coefficients (the first draw), then the residual (the second)
            let mut rng = RRng::set_seed(seed).unwrap();
            rng.sample_int(2000, 1, false).unwrap();
            let j = rng.sample_int(218, 1, false).unwrap()[0];
            let factor = then_boot().logres[index(j)].c_exp();
            assert_eq!(with.m_then[x], plain.m_then[x] * factor);
        }
    }

    #[test]
    fn the_seed_rule() {
        let (linf, k) = ([10.0, 11.0, 12.0], [2.0, 2.5, 1.5]);
        let cols: [(&str, &[f64]); 2] = [("Linf", &linf), ("K", &k)];
        // seed = 10: set.seed(11), set.seed(12), set.seed(13); boot$seed is not used, nor its
        // length checked
        let options = MStochThenOptions {
            seed: Some(10),
            ..Default::default()
        };
        let given = m_stoch_then(&cols, &[], &options).unwrap();
        let own = m_stoch_then(&cols, &[11, 12, 13], &Default::default()).unwrap();
        assert_eq!(given.m_then, own.m_then);
        // each resample's M depends on its own seed only
        let last = m_stoch_then(
            &[("Linf", &linf[2..]), ("K", &k[2..])],
            &[13],
            &Default::default(),
        )
        .unwrap();
        assert_eq!(last.m_then[0], own.m_then[2]);
    }

    #[test]
    fn missing_values_propagate_and_are_dropped_from_the_summary() {
        let (linf, k) = ([10.0, f64::NAN, 12.0], [2.0, 1.5, 0.0]);
        let res = m_stoch_then(
            &[("Linf", &linf), ("K", &k)],
            &[5, 6, 7],
            &Default::default(),
        )
        .unwrap();
        assert!(res.m_then[1].is_nan());
        // 0^b is 0
        assert_eq!(res.m_then[2], 0.0);
        assert_eq!(res.summary.median, res.m_then[0] / 2.0);
    }

    #[test]
    fn r_stops() {
        let (linf, k) = ([10.0, 11.0], [2.0, 2.5]);
        // checkBoot
        let error = m_stoch_then(&[("Linf", &linf)], &[1, 2], &Default::default()).unwrap_err();
        assert_eq!(
            error.to_string(),
            "The boot object requires the column(s) K (in boot$bootRaw). Please run the \
             corresponding step of the assessment first."
        );
        let error = m_stoch_then(&[], &[], &Default::default()).unwrap_err();
        assert_eq!(
            error,
            Error::BootMissingColumns(vec!["Linf".into(), "K".into()])
        );
        // if(length(seeds) != n) stop(...)
        let cols: [(&str, &[f64]); 2] = [("Linf", &linf), ("K", &k)];
        let error = m_stoch_then(&cols, &[1], &Default::default()).unwrap_err();
        assert_eq!(
            error.to_string(),
            "The boot object has to contain one seed per resample (boot$seed)."
        );
        // set.seed(2^31): "supplied seed is not a valid integer"
        let options = MStochThenOptions {
            seed: Some(i32::MAX - 1),
            ..Default::default()
        };
        assert_eq!(
            m_stoch_then(&cols, &[], &options),
            Err(Error::SeedOutOfRange(2_147_483_648))
        );
        assert_eq!(
            m_stoch_then(&cols, &[1, i32::MIN], &Default::default()),
            Err(Error::InvalidSeed(i32::MIN))
        );
        // Rust only: columns of different lengths
        let error = m_stoch_then(
            &[("Linf", &linf), ("K", &k[..1])],
            &[1, 2],
            &Default::default(),
        )
        .unwrap_err();
        assert!(matches!(
            error,
            Error::BootRawColumnLength {
                got: 1,
                rows: 2,
                ..
            }
        ));
    }

    #[test]
    fn no_resamples() {
        let res = m_stoch_then(&[("Linf", &[]), ("K", &[])], &[], &Default::default()).unwrap();
        assert!(res.m_then.is_empty());
        assert!(res.summary.median.is_nan() && res.summary.max_den.is_nan());
    }
}
