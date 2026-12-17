//! TropFishR's stock simulation, `stock_sim(param, age_unit, stock_size_1, plus_group)`
//! (`R/stock_sim.R` at the pinned commit): the numbers, catch, yield, biomass and value of a
//! cohort from the fishing mortality of each age or length class. The Thompson and Bell
//! model (`predict_mod(type = "ThompBell")`) runs it for every fishing mortality.

use std::str::FromStr;

use crate::error::{Error, Result};
use crate::mortality::AgeClasses;
use crate::rnum;
use crate::vpa::{LwUnit, age_classes_num};

/// The classes of `param`: `param$age` or `param$midLengths`. R takes the age steps for a
/// list with `age` and the length steps for one with `midLengths`.
#[derive(Debug, Clone, PartialEq)]
pub enum StockClasses {
    /// `param$age` as numbers.
    Ages(Vec<f64>),
    /// `param$age` as text, such as `"0"`, ..., `"7+"`: the number before the `+` counts.
    AgeLabels(Vec<String>),
    /// `param$midLengths`: the mid-lengths of the length classes.
    MidLengths(Vec<f64>),
}

/// The elements `stock_sim` and `predict_mod(type = "ThompBell")` read from `param$par`.
/// `None` is an element missing from the list (R's `NULL`), NaN one that is there but `NA`.
#[derive(Debug, Clone, PartialEq, Default)]
pub struct StockPar {
    /// `par$FM`: the fishing mortality. Read by `predict_mod` only, before `param$FM`.
    pub fm: Option<Vec<f64>>,
    /// `par$Z`: the total mortality. Read by `predict_mod` only.
    pub z: Option<Vec<f64>>,
    /// `par$M`: the natural mortality. Read by `predict_mod` only: `stock_sim` reads
    /// `param$M`.
    pub m: Option<Vec<f64>>,
    /// `par$Linf`.
    pub linf: Option<f64>,
    /// `par$K`.
    pub k: Option<f64>,
    /// `par$t0`. `predict_mod` reads it only when `param` itself has a `t0` (it tests `"t0"
    /// %in% names(res)`), and takes 0 otherwise.
    pub t0: Option<f64>,
    /// `par$tc`: an age at first capture, before those of `tc_change`.
    pub tc: Option<f64>,
    /// `par$Lc`: a length at first capture, before those of `Lc_change`.
    pub lc: Option<f64>,
    /// `par$Lmat`: the length at 50 % maturity.
    pub lmat: Option<f64>,
    /// `par$wmat`: the width of the maturity ogive (`L75 - L25`).
    pub wmat: Option<f64>,
    /// `par$a` of the length-weight relationship.
    pub a: Option<f64>,
    /// `par$b` of the length-weight relationship.
    pub b: Option<f64>,
}

/// The elements of `param` that `stock_sim` and `predict_mod(type = "ThompBell")` read.
/// `None` is an element missing from the list (R's `NULL`), NaN one that is there but `NA`.
///
/// `stock_sim` reads `FM`, `M`, `Z`, `meanWeight` and `meanValue` from `param` itself, and for
/// length data `Linf`, `K`, `Lmat`, `wmat`, `a` and `b` from `param$par` when `param` has a
/// `par` (`"par" %in% names(res)`), else from `param`. `predict_mod` reads the mortalities,
/// `Linf`, `K`, `t0`, `tc` and `Lc` from `par` likewise.
///
/// ```
/// use parrotfish_core::prediction::{StockClasses, StockParams};
///
/// // TropFishR's shrimps: age data
/// let shrimps = StockParams {
///     mean_weight: Some(vec![5.7, 9.3, 13.0]),
///     mean_value: Some(vec![0.73, 0.93, 1.2]),
///     fm: Some(vec![1.2, 1.32, 1.32]),
///     m: Some(vec![3.0]),
///     ..StockParams::new(StockClasses::Ages(vec![1.0, 2.0, 3.0]))
/// };
/// assert_eq!(shrimps.par, None);
/// ```
#[derive(Debug, Clone, PartialEq)]
pub struct StockParams {
    /// `age` or `midLengths`.
    pub classes: StockClasses,
    /// `meanWeight`: the mean weight of each age class. Not read for length data, whose
    /// weights are `a L^b`. Without it the yield and the biomass are empty, their totals 0.
    pub mean_weight: Option<Vec<f64>>,
    /// `meanValue`: the value per weight of each class. Without it the value is empty (or NA
    /// for every class, see [`StockSim::v`]) and its total 0.
    pub mean_value: Option<Vec<f64>>,
    /// `FM`: the fishing mortality of each class. `stock_sim` needs it; `predict_mod` reads
    /// it for `FM_relative` and the currents, and takes a single value there.
    pub fm: Option<Vec<f64>>,
    /// `Z`: the total mortality of each class, read when `M` is missing.
    pub z: Option<Vec<f64>>,
    /// `M`: the natural mortality, one value or one per class.
    pub m: Option<Vec<f64>>,
    /// `Linf`: for length data, the plus group is the class with `Linf`.
    pub linf: Option<f64>,
    /// `K`: for length data.
    pub k: Option<f64>,
    /// `t0`: read by `predict_mod` only. Default 0.
    pub t0: Option<f64>,
    /// `tc`: an age at first capture, before those of `tc_change` (`predict_mod`).
    pub tc: Option<f64>,
    /// `Lc`: a length at first capture, before those of `Lc_change` (`predict_mod`).
    pub lc: Option<f64>,
    /// `Lmat`: the length at 50 % maturity, for the spawning stock biomass.
    pub lmat: Option<f64>,
    /// `wmat`: the width of the maturity ogive (`L75 - L25`).
    pub wmat: Option<f64>,
    /// `a` of the length-weight relationship, for length data.
    pub a: Option<f64>,
    /// `b` of the length-weight relationship, for length data.
    pub b: Option<f64>,
    /// `param$par`: `None` for a list without `par`.
    pub par: Option<StockPar>,
}

impl StockParams {
    /// The classes, every other element missing.
    pub fn new(classes: StockClasses) -> Self {
        Self {
            classes,
            mean_weight: None,
            mean_value: None,
            fm: None,
            z: None,
            m: None,
            linf: None,
            k: None,
            t0: None,
            tc: None,
            lc: None,
            lmat: None,
            wmat: None,
            a: None,
            b: None,
            par: None,
        }
    }
}

/// `age_unit`: the unit of the ages. R divides the age steps by 12 for `"month"`, and takes
/// anything else as years.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Default)]
pub enum AgeUnit {
    /// `"year"`, R's default.
    #[default]
    Year,
    /// `"month"`.
    Month,
}

impl AgeUnit {
    /// R's name.
    pub fn r_name(self) -> &'static str {
        match self {
            Self::Year => "year",
            Self::Month => "month",
        }
    }
}

impl FromStr for AgeUnit {
    type Err = Error;

    /// `"year"` or `"month"`; [`Error::UnknownAgeUnit`] for anything else (which R takes as
    /// years).
    fn from_str(name: &str) -> Result<Self> {
        match name {
            "year" => Ok(Self::Year),
            "month" => Ok(Self::Month),
            _ => Err(Error::UnknownAgeUnit(name.to_owned())),
        }
    }
}

/// The other arguments of `stock_sim`, with R's defaults ([`StockSimOptions::default`]).
#[derive(Debug, Clone, Copy, PartialEq, Default)]
pub struct StockSimOptions {
    /// `age_unit`. Only for age data.
    pub age_unit: AgeUnit,
    /// `stock_size_1`: the number in the first class. `None` (or NaN) is R's `NA`: 1000.
    pub stock_size_1: Option<f64>,
    /// `plus_group`: the age class to turn into a plus group, counted from 0 (R's row index
    /// less 1). Only for age data: for length data the class with `Linf` is the plus group.
    pub plus_group: Option<usize>,
}

/// `totals`: the sums over the classes, missing values skipped.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct StockTotals {
    /// `totC`: the catch in numbers.
    pub tot_c: f64,
    /// `totY`: the yield.
    pub tot_y: f64,
    /// `totV`: the value.
    pub tot_v: f64,
    /// `meanB`: for age data the biomass weighted by the age steps, `sum(B dt) / sum(dt)`; for
    /// length data its sum.
    pub mean_b: f64,
    /// `meanSSB`: the spawning stock biomass. `None` for age data.
    pub mean_ssb: Option<f64>,
}

/// The result of `stock_sim`, besides its input: a value per class, NaN for R's `NA`. With a
/// plus group (age data), the classes up to it.
#[derive(Debug, Clone, PartialEq)]
pub struct StockSim {
    /// `dt`: the age steps, the last NA. `None` for length data.
    pub dt: Option<Vec<f64>>,
    /// `N`: the numbers at the start of each class.
    pub n: Vec<f64>,
    /// `dead`: the deaths in each class.
    pub dead: Vec<f64>,
    /// `C`: the catch in numbers.
    pub c: Vec<f64>,
    /// `Y`: the yield. Empty for age data without `meanWeight` (R's `numeric(0)`).
    pub y: Vec<f64>,
    /// `B`: the mean biomass. Empty for age data without `meanWeight`.
    pub b: Vec<f64>,
    /// `SSB`: the spawning stock biomass. `None` for age data.
    pub ssb: Option<Vec<f64>>,
    /// `V`: the value. Without `meanValue` (or, for age data, `meanWeight`) empty; except for
    /// length classes above `Linf`, where R's `V[above] <- NA` gives NA for every class.
    pub v: Vec<f64>,
    /// `totals`.
    pub totals: StockTotals,
}

/// The stock of a `param` list, ready to simulate: `predict_mod` runs `stock_sim` on the
/// same list for every fishing mortality.
pub(super) struct Stock<'a> {
    /// `classes.num`: the ages or mid-lengths as numbers.
    pub(super) classes_num: Vec<f64>,
    param: &'a StockParams,
    /// `a`, after `lwUnitA` (`predict_mod`'s `LW_unit`).
    a: Option<f64>,
}

/// R's `sum(x, na.rm = TRUE)`.
fn sum_na_rm(xs: impl IntoIterator<Item = f64>) -> f64 {
    rnum::sum(xs.into_iter().filter(|x| !x.is_nan()))
}

impl<'a> Stock<'a> {
    /// `classes.num` (lines 98-102), and `a` in kg (`lwUnitA`, `R/VPA.R`: `predict_mod`
    /// divides `param$a` and `param$par$a` by 1000 for `LW_unit = "g"`).
    pub(super) fn new(param: &'a StockParams, lw_unit: LwUnit) -> Result<Self> {
        // classes <- as.character(res$age) (or res$midLengths);
        // classes.num <- as.numeric(do.call(rbind, strsplit(classes, split="\\+"))[,1])
        let classes_num = match &param.classes {
            StockClasses::Ages(ages) => age_classes_num(AgeClasses::Numeric(ages))?,
            StockClasses::AgeLabels(labels) => {
                let labels: Vec<&str> = labels.iter().map(String::as_str).collect();
                age_classes_num(AgeClasses::Labels(&labels))?
            }
            StockClasses::MidLengths(mid_lengths) => {
                age_classes_num(AgeClasses::Numeric(mid_lengths))?
            }
        };
        if classes_num.is_empty() {
            return Err(Error::EmptyData {
                n_lengths: 0,
                n_samples: 1,
            });
        }
        // the length steps read a from par when param has one (lines 203-227)
        let a = match &param.par {
            Some(par) => par.a,
            None => param.a,
        };
        let a = match lw_unit {
            LwUnit::Kg => a,
            LwUnit::G => a.map(|a| a / 1000.0),
        };
        Ok(Self {
            classes_num,
            param,
            a,
        })
    }

    /// Whether `param` has `age` (R's `'age' %in% names(res)`).
    pub(super) fn is_age(&self) -> bool {
        !matches!(self.param.classes, StockClasses::MidLengths(_))
    }

    /// `stock_sim(param, ...)` with `param$FM <- fm` and `param$Z <- z`, as `predict_mod`
    /// sets them before each call.
    pub(super) fn sim(
        &self,
        fm: Option<&[f64]>,
        z: Option<&[f64]>,
        options: &StockSimOptions,
    ) -> Result<StockSim> {
        let n = self.classes_num.len();
        let mismatch = |name, len| Error::StockSimLengthMismatch {
            name,
            len,
            classes: n,
        };
        // FM <- res$FM
        let fm = fm.ok_or(Error::StockSimMissingFm)?;
        // if(!is.null(res$M)){ nM <- res$M; Z <- FM + nM }
        // else{ Z <- res$Z; nM <- mean(Z - FM,na.rm=T) }
        let (z, n_m): (Vec<f64>, Vec<f64>) = match (&self.param.m, z) {
            (Some(m), _) => {
                if fm.len() != n {
                    return Err(mismatch("FM", fm.len()));
                }
                if m.len() != 1 && m.len() != n {
                    return Err(mismatch("M", m.len()));
                }
                let z = fm
                    .iter()
                    .enumerate()
                    .map(|(i, &f)| f + m[i % m.len()])
                    .collect();
                (z, m.clone())
            }
            (None, Some(z)) => {
                if fm.len() != n {
                    return Err(mismatch("FM", fm.len()));
                }
                if z.len() != n {
                    return Err(mismatch("Z", z.len()));
                }
                let difference: Vec<f64> = z
                    .iter()
                    .zip(fm)
                    .map(|(&z, &f)| z - f)
                    .filter(|d| !d.is_nan())
                    .collect();
                (z.to_vec(), vec![rnum::mean(&difference)])
            }
            (None, None) => return Err(Error::StockSimMissingMortality),
        };
        let is_age = self.is_age();
        for (name, v) in [
            (
                "meanWeight",
                self.param.mean_weight.as_ref().filter(|_| is_age),
            ),
            ("meanValue", self.param.mean_value.as_ref()),
        ] {
            if let Some(v) = v
                && v.len() != n
            {
                return Err(mismatch(name, v.len()));
            }
        }
        // for(x1 in 2:length(N)) of one class is 2:1, and N[0] has no value
        if n < 2 {
            return Err(Error::StockSimTooFewClasses(n));
        }
        // N[1] <- ifelse(is.na(stock_size_1),1000,stock_size_1)
        let n1 = options
            .stock_size_1
            .filter(|s| !s.is_nan())
            .unwrap_or(1000.0);
        if is_age {
            self.sim_age(fm, &z, n1, options)
        } else {
            Ok(self.sim_length(fm, &z, &n_m, n1))
        }
    }

    /// The age steps (lines 105-197).
    fn sim_age(
        &self,
        fm: &[f64],
        z: &[f64],
        n1: f64,
        options: &StockSimOptions,
    ) -> Result<StockSim> {
        let classes_num = &self.classes_num;
        let n = classes_num.len();
        let (mean_weight, mean_value) = (&self.param.mean_weight, &self.param.mean_value);

        // dt <- c(diff(classes.num),NA); if(age_unit == 'month') dt <- dt * 1/12
        let mut dt: Vec<f64> = classes_num
            .windows(2)
            .map(|w| w[1] - w[0])
            .chain([f64::NAN])
            .collect();
        if options.age_unit == AgeUnit::Month {
            for d in &mut dt {
                *d = *d * 1.0 / 12.0;
            }
        }

        // for(x1 in 2:length(N)) N[x1] <- N[x1-1] * exp(-Z[x1-1] * dt[x1-1]): exp() of one
        // value is C's
        let mut numbers = vec![f64::NAN; n];
        numbers[0] = n1;
        for x1 in 1..n {
            numbers[x1] = numbers[x1 - 1] * rnum::c_exp(-z[x1 - 1] * dt[x1 - 1]);
        }
        // dead <- c(abs(diff(N)),NA)
        let mut dead: Vec<f64> = numbers
            .windows(2)
            .map(|w| (w[1] - w[0]).abs())
            .chain([f64::NAN])
            .collect();
        // C <- dead * (FM / Z)
        let mut c: Vec<f64> = (0..n).map(|i| dead[i] * (fm[i] / z[i])).collect();
        // Y <- C * meanWeight; B <- dead / (Z * dt) * meanWeight; V <- Y * meanValue:
        // numeric(0) from a NULL
        let mut y: Vec<f64> = mean_weight
            .as_ref()
            .map(|w| (0..n).map(|i| c[i] * w[i]).collect())
            .unwrap_or_default();
        let mut b: Vec<f64> = mean_weight
            .as_ref()
            .map(|w| (0..n).map(|i| dead[i] / (z[i] * dt[i]) * w[i]).collect())
            .unwrap_or_default();
        let mut v: Vec<f64> = match (mean_value, y.is_empty()) {
            (Some(value), false) => (0..n).map(|i| y[i] * value[i]).collect(),
            _ => Vec::new(),
        };

        // with plus group
        if let Some(plus_group) = options.plus_group {
            // df <- df[1:plus_group,]: beyond the ages "subscript out of bounds"; the first
            // age leaves a vector, and df[plus_group, "dead"] stops
            if plus_group >= n || plus_group == 0 {
                return Err(Error::StockSimPlusGroup {
                    plus_group,
                    classes: n,
                });
            }
            // cbind() drops the vectors of length 0, and their columns cannot be assigned
            let (Some(weight), false) = (mean_weight, y.is_empty()) else {
                return Err(Error::StockSimPlusGroupMissing { name: "meanWeight" });
            };
            let (Some(value), false) = (mean_value, v.is_empty()) else {
                return Err(Error::StockSimPlusGroupMissing { name: "meanValue" });
            };
            let p = plus_group;
            for column in [
                &mut dt,
                &mut numbers,
                &mut dead,
                &mut c,
                &mut y,
                &mut b,
                &mut v,
            ] {
                column.truncate(p + 1);
            }
            // df[plus_group, "dead"] <- df[plus_group, "N"]
            dead[p] = numbers[p];
            // df[plus_group, "C"] <- (FM[plus_group] / Z[plus_group]) * df[plus_group, "N"]
            c[p] = (fm[p] / z[p]) * numbers[p];
            // df[plus_group, "Y"] <- meanWeight[plus_group] * df[plus_group, "C"]
            y[p] = weight[p] * c[p];
            // df[plus_group, "V"] <- df[plus_group, "Y"] * meanValue[plus_group]
            v[p] = y[p] * value[p];
            // df[plus_group, "B"] <- meanWeight[plus_group] * df[plus_group, "N"] /
            //     (Z[plus_group] * df[plus_group, "dt"])
            b[p] = weight[p] * numbers[p] / (z[p] * dt[p]);
        }

        // totals: meanB = sum((B * dt), na.rm=TRUE) / sum(dt, na.rm=TRUE)
        let totals = StockTotals {
            tot_c: sum_na_rm(c.iter().copied()),
            tot_y: sum_na_rm(y.iter().copied()),
            tot_v: sum_na_rm(v.iter().copied()),
            mean_b: sum_na_rm(b.iter().zip(&dt).map(|(&b, &dt)| b * dt))
                / sum_na_rm(dt.iter().copied()),
            mean_ssb: None,
        };
        Ok(StockSim {
            dt: Some(dt),
            n: numbers,
            dead,
            c,
            y,
            b,
            ssb: None,
            v,
            totals,
        })
    }

    /// The length steps (lines 200-308). A missing `Linf`, `K`, `Lmat`, `wmat`, `a` or `b`
    /// computes as NA: R's `ifelse(..., NA)` for the first four, and vectors of length 0 for
    /// the others, which leave NA where the plus group is assigned.
    fn sim_length(&self, fm: &[f64], z: &[f64], n_m: &[f64], n1: f64) -> StockSim {
        let classes_num = &self.classes_num;
        let n = classes_num.len();
        let param = self.param;
        let or_na = |x: Option<f64>| x.unwrap_or(f64::NAN);
        let (linf, k, lmat, wmat, b) = match &param.par {
            Some(par) => (par.linf, par.k, par.lmat, par.wmat, par.b),
            None => (param.linf, param.k, param.lmat, param.wmat, param.b),
        };
        let (linf, k, lmat, wmat, a, b) = (
            or_na(linf),
            or_na(k),
            or_na(lmat),
            or_na(wmat),
            or_na(self.a),
            or_na(b),
        );

        // matP <- 1 / (1 + exp(-(mids - Lmat) /
        //                      (wmat / ( log(0.75/(1-0.75)) - log(0.25/(1-0.25))))))
        let width = wmat / (rnum::c_log(0.75 / (1.0 - 0.75)) - rnum::c_log(0.25 / (1.0 - 0.25)));
        let mat_p: Vec<f64> = classes_num
            .iter()
            .map(|&mid| 1.0 / (1.0 + rnum::exp(-(mid - lmat) / width)))
            .collect();

        // int <- classes.num[2] - classes.num[1]; lowL <- classes.num - (int / 2);
        // upL <- classes.num + (int/2)
        let int = classes_num[1] - classes_num[0];
        let low_l: Vec<f64> = classes_num.iter().map(|&l| l - (int / 2.0)).collect();
        let up_l: Vec<f64> = classes_num.iter().map(|&l| l + (int / 2.0)).collect();

        // H <- ((Linf - lowL)/(Linf - upL)) ^ (nM/(2*K))
        let h: Vec<f64> = (0..n)
            .map(|i| {
                rnum::pow(
                    (linf - low_l[i]) / (linf - up_l[i]),
                    n_m[i % n_m.len()] / (2.0 * k),
                )
            })
            .collect();

        // N[x1] <- N[x1-1] * ((1/H[x1-1]) - (FM[x1-1]/Z[x1-1])) /
        //     (H[x1-1] - (FM[x1-1]/Z[x1-1]))
        let mut numbers = vec![f64::NAN; n];
        numbers[0] = n1;
        for x1 in 1..n {
            let i = x1 - 1;
            numbers[x1] = numbers[i] * ((1.0 / h[i]) - (fm[i] / z[i])) / (h[i] - (fm[i] / z[i]));
        }
        // dead <- c(abs(diff(N)),NA); C <- dead * (FM/Z)
        let mut dead: Vec<f64> = numbers
            .windows(2)
            .map(|w| (w[1] - w[0]).abs())
            .chain([f64::NAN])
            .collect();
        let mut c: Vec<f64> = (0..n).map(|i| dead[i] * (fm[i] / z[i])).collect();
        // W <- a * ((lowL + upL)/2 ) ^ b; Y <- C * W; V <- Y * meanValue;
        // B <- (dead / Z ) * W; SSB <- B * matP
        let mut w: Vec<f64> = (0..n)
            .map(|i| a * rnum::pow((low_l[i] + up_l[i]) / 2.0, b))
            .collect();
        let mut y: Vec<f64> = (0..n).map(|i| c[i] * w[i]).collect();
        let mut v: Vec<f64> = param
            .mean_value
            .as_ref()
            .map(|value| (0..n).map(|i| y[i] * value[i]).collect())
            .unwrap_or_default();
        let mut b_mass: Vec<f64> = (0..n).map(|i| (dead[i] / z[i]) * w[i]).collect();
        let mut ssb: Vec<f64> = (0..n).map(|i| b_mass[i] * mat_p[i]).collect();

        // last length group (plus group): the length class including Linf or the last
        // x2 <- length(classes.num)
        // if(is.finite(Linf) && any(lowL < Linf)) x2 <- max(which(lowL < Linf))
        let x2 = if linf.is_finite() {
            low_l.iter().rposition(|&l| l < linf).unwrap_or(n - 1)
        } else {
            n - 1
        };
        // C[x2] <- N[x2] * FM[x2]/Z[x2]; W[x2] <- a * ((lowL[x2] + Linf)/2 ) ^ b
        c[x2] = numbers[x2] * fm[x2] / z[x2];
        w[x2] = a * rnum::pow((low_l[x2] + linf) / 2.0, b);
        // Y[x2] <- C[x2] * W[x2]; B[x2] <- N[x2] / Z[x2] * W[x2];
        // V[x2] <- Y[x2] * meanValue[x2]; SSB[x2] <- B[x2] * matP[x2]; dead[x2] <- NA
        y[x2] = c[x2] * w[x2];
        b_mass[x2] = numbers[x2] / z[x2] * w[x2];
        if let Some(value) = &param.mean_value {
            v[x2] = y[x2] * value[x2];
        }
        ssb[x2] = b_mass[x2] * mat_p[x2];
        dead[x2] = f64::NAN;
        if x2 < n - 1 {
            // N[above] <- dead[above] <- C[above] <- Y[above] <- NA;
            // B[above] <- SSB[above] <- V[above] <- NA
            for column in [
                &mut numbers,
                &mut dead,
                &mut c,
                &mut y,
                &mut b_mass,
                &mut ssb,
            ] {
                column[x2 + 1..].fill(f64::NAN);
            }
            // a V of length 0 (no meanValue) grows to every class, NA
            v.resize(n, f64::NAN);
            v[x2 + 1..].fill(f64::NAN);
        }

        // totals: meanB = sum((B), na.rm=TRUE), meanSSB = sum(SSB, na.rm=TRUE)
        let totals = StockTotals {
            tot_c: sum_na_rm(c.iter().copied()),
            tot_y: sum_na_rm(y.iter().copied()),
            tot_v: sum_na_rm(v.iter().copied()),
            mean_b: sum_na_rm(b_mass.iter().copied()),
            mean_ssb: Some(sum_na_rm(ssb.iter().copied())),
        };
        StockSim {
            dt: None,
            n: numbers,
            dead,
            c,
            y,
            b: b_mass,
            ssb: Some(ssb),
            v,
            totals,
        }
    }
}

/// The stock simulation: TropFishR's `stock_sim(param, age_unit, stock_size_1, plus_group)`
/// (`R/stock_sim.R`).
///
/// From the number in the first class (`stock_size_1`, 1000 by default) and the fishing
/// mortality of each class, the numbers at the start of each class, the deaths, the catch,
/// the yield, the mean biomass and the value, and their totals.
///
/// - Age data (lines 105-197): `N[x] = N[x-1] exp(-Z[x-1] dt[x-1])`, the age steps `dt`
///   divided by 12 for ages in months; the catch `dead FM / Z`, the yield `C meanWeight`, the
///   biomass `dead / (Z dt) meanWeight`. With `plus_group`, the classes above it are dropped
///   and every fish of the plus group dies in it.
/// - Length data (lines 200-308): Jones' length-based steps with `H = ((Linf - L1) / (Linf -
///   L2))^(M / 2K)`, the weights `a L^b` at the mid-length, the spawning stock biomass with
///   the maturity ogive of `Lmat` and `wmat`. The class with `Linf` (or the last) is the
///   plus group, and the classes above `Linf` are NA.
///
/// ```
/// use parrotfish_core::prediction::{StockClasses, StockParams, StockSimOptions, stock_sim};
///
/// let param = StockParams {
///     mean_weight: Some(vec![2.0, 5.0, 9.0]),
///     mean_value: Some(vec![1.0, 1.0, 2.0]),
///     fm: Some(vec![0.5, 0.5, 0.5]),
///     m: Some(vec![0.5]),
///     ..StockParams::new(StockClasses::Ages(vec![1.0, 2.0, 3.0]))
/// };
/// let sim = stock_sim(&param, &StockSimOptions::default())?;
/// assert_eq!(sim.n[0], 1000.0);
/// // half of the deaths are caught: F / Z = 0.5
/// assert_eq!(sim.c[0], sim.dead[0] * 0.5);
/// # Ok::<(), parrotfish_core::Error>(())
/// ```
///
/// The R behaviours reproduced on purpose are listed in TECHNICAL.md, "stock_sim": `Z` is
/// `FM + M` whenever `param` has `M`; without it `nM` is `mean(Z - FM)`; the mortalities come
/// from `param` and never from `param$par`; a missing `meanWeight` or `meanValue` leaves the
/// yield, biomass or value empty and its total 0; the last age's biomass is NA.
///
/// Fails where R stops: [`Error::StockSimMissingMortality`], [`Error::StockSimTooFewClasses`],
/// [`Error::StockSimPlusGroup`], [`Error::StockSimPlusGroupMissing`]; and for what R computes
/// nonsense from: [`Error::StockSimMissingFm`], [`Error::StockSimLengthMismatch`],
/// [`Error::EmptyData`] (no classes), [`Error::EmptyAgeLabel`].
pub fn stock_sim(param: &StockParams, options: &StockSimOptions) -> Result<StockSim> {
    let stock = Stock::new(param, LwUnit::Kg)?;
    stock.sim(param.fm.as_deref(), param.z.as_deref(), options)
}

#[cfg(test)]
#[allow(clippy::float_cmp)] // exact values are meant
mod tests {
    use super::*;

    /// Three ages a year apart, F = M = ln(2) / 2: Z = ln 2, so the numbers halve.
    fn halving() -> StockParams {
        let half_ln2 = std::f64::consts::LN_2 / 2.0;
        StockParams {
            mean_weight: Some(vec![2.0, 4.0, 8.0]),
            mean_value: Some(vec![1.0, 3.0, 5.0]),
            fm: Some(vec![half_ln2; 3]),
            m: Some(vec![half_ln2]),
            ..StockParams::new(StockClasses::Ages(vec![1.0, 2.0, 3.0]))
        }
    }

    /// The same simulation, NA for NA (which `==` does not hold for).
    fn assert_same(a: &StockSim, b: &StockSim) {
        assert_eq!(format!("{a:?}"), format!("{b:?}"));
    }

    fn close(a: f64, b: f64) -> bool {
        (a - b).abs() <= 1e-12 * b.abs()
    }

    #[test]
    fn age_steps_by_hand() {
        let sim = stock_sim(&halving(), &StockSimOptions::default()).unwrap();
        // N halves each year; the last class has no dt, so no deaths
        assert_eq!(sim.dt.as_deref().unwrap()[..2], [1.0, 1.0]);
        assert!(sim.dt.as_deref().unwrap()[2].is_nan());
        assert!(close(sim.n[1], 500.0) && close(sim.n[2], 250.0));
        assert!(close(sim.dead[0], 500.0) && close(sim.dead[1], 250.0));
        assert!(sim.dead[2].is_nan());
        // C = dead F / Z = dead / 2; Y = C meanWeight; V = Y meanValue
        assert!(close(sim.c[0], 250.0) && close(sim.c[1], 125.0));
        assert!(close(sim.y[0], 500.0) && close(sim.y[1], 500.0));
        assert!(close(sim.v[0], 500.0) && close(sim.v[1], 1500.0));
        // B = dead / (Z dt) meanWeight = 500 / ln 2 * 2
        assert!(close(sim.b[0], 1000.0 / std::f64::consts::LN_2));
        // totals skip the last class's NA; meanB = sum(B dt) / sum(dt) over two years
        assert!(close(sim.totals.tot_c, 375.0));
        assert!(close(sim.totals.tot_y, 1000.0));
        assert!(close(sim.totals.tot_v, 2000.0));
        assert!(close(
            sim.totals.mean_b,
            (1000.0 + 1000.0) / std::f64::consts::LN_2 / 2.0
        ));
        assert_eq!(sim.totals.mean_ssb, None);
        assert_eq!(sim.ssb, None);
    }

    #[test]
    fn months_divide_the_age_steps_by_12() {
        let options = StockSimOptions {
            age_unit: AgeUnit::Month,
            ..StockSimOptions::default()
        };
        let sim = stock_sim(&halving(), &options).unwrap();
        assert_eq!(sim.dt.unwrap()[0], 1.0 / 12.0);
        assert_eq!("month".parse::<AgeUnit>(), Ok(AgeUnit::Month));
        assert_eq!("year".parse::<AgeUnit>(), Ok(AgeUnit::Year));
        // R takes anything but "month" as years; Rust rejects it
        assert_eq!(
            "week".parse::<AgeUnit>(),
            Err(Error::UnknownAgeUnit("week".to_owned()))
        );
        assert_eq!(AgeUnit::Month.r_name(), "month");
    }

    #[test]
    fn stock_size_scales_and_na_is_1000() {
        let options = StockSimOptions {
            stock_size_1: Some(10.0),
            ..StockSimOptions::default()
        };
        assert_eq!(stock_sim(&halving(), &options).unwrap().n[0], 10.0);
        let na = StockSimOptions {
            stock_size_1: Some(f64::NAN),
            ..StockSimOptions::default()
        };
        assert_eq!(stock_sim(&halving(), &na).unwrap().n[0], 1000.0);
    }

    #[test]
    fn plus_group_takes_every_fish_left() {
        let options = StockSimOptions {
            plus_group: Some(1),
            ..StockSimOptions::default()
        };
        let sim = stock_sim(&halving(), &options).unwrap();
        // the classes up to the plus group
        assert_eq!(sim.n.len(), 2);
        // dead = N; C = F / Z N; Y = meanWeight C; V = Y meanValue;
        // B = meanWeight N / (Z dt)
        assert!(close(sim.dead[1], 500.0));
        assert!(close(sim.c[1], 250.0));
        assert!(close(sim.y[1], 1000.0));
        assert!(close(sim.v[1], 3000.0));
        assert!(close(sim.b[1], 4.0 * 500.0 / std::f64::consts::LN_2));
        assert!(close(sim.totals.tot_c, 500.0));
    }

    #[test]
    fn the_last_age_as_plus_group_has_no_biomass() {
        let options = StockSimOptions {
            plus_group: Some(2),
            ..StockSimOptions::default()
        };
        let sim = stock_sim(&halving(), &options).unwrap();
        // its dt is NA
        assert!(sim.b[2].is_nan());
        assert!(close(sim.c[2], 125.0));
    }

    #[test]
    fn plus_group_stops() {
        let at = |plus_group| StockSimOptions {
            plus_group: Some(plus_group),
            ..StockSimOptions::default()
        };
        // R's plus_group = 1: df[1:1, ] is a vector
        assert_eq!(
            stock_sim(&halving(), &at(0)),
            Err(Error::StockSimPlusGroup {
                plus_group: 0,
                classes: 3
            })
        );
        assert_eq!(
            stock_sim(&halving(), &at(3)),
            Err(Error::StockSimPlusGroup {
                plus_group: 3,
                classes: 3
            })
        );
        let no_value = StockParams {
            mean_value: None,
            ..halving()
        };
        assert_eq!(
            stock_sim(&no_value, &at(1)),
            Err(Error::StockSimPlusGroupMissing { name: "meanValue" })
        );
        let no_weight = StockParams {
            mean_weight: None,
            ..halving()
        };
        assert_eq!(
            stock_sim(&no_weight, &at(1)),
            Err(Error::StockSimPlusGroupMissing { name: "meanWeight" })
        );
    }

    #[test]
    fn missing_weight_or_value_is_empty_with_a_total_of_0() {
        let no_value = StockParams {
            mean_value: None,
            ..halving()
        };
        let sim = stock_sim(&no_value, &StockSimOptions::default()).unwrap();
        assert!(sim.v.is_empty() && sim.totals.tot_v == 0.0);
        assert!(close(sim.totals.tot_y, 1000.0));
        let no_weight = StockParams {
            mean_weight: None,
            ..halving()
        };
        let sim = stock_sim(&no_weight, &StockSimOptions::default()).unwrap();
        assert!(sim.y.is_empty() && sim.b.is_empty() && sim.v.is_empty());
        assert_eq!(
            (sim.totals.tot_y, sim.totals.tot_v, sim.totals.mean_b),
            (0.0, 0.0, 0.0)
        );
        assert!(close(sim.totals.tot_c, 375.0));
    }

    #[test]
    fn m_wins_over_z_and_z_alone_is_used() {
        let with_both = StockParams {
            z: Some(vec![9.0; 3]),
            ..halving()
        };
        let base = stock_sim(&halving(), &StockSimOptions::default()).unwrap();
        assert_same(
            &stock_sim(&with_both, &StockSimOptions::default()).unwrap(),
            &base,
        );
        let z_only = StockParams {
            m: None,
            z: Some(vec![std::f64::consts::LN_2; 3]),
            ..halving()
        };
        let sim = stock_sim(&z_only, &StockSimOptions::default()).unwrap();
        assert!(close(sim.n[1], 500.0));
    }

    #[test]
    fn age_labels_read_the_number_before_the_plus() {
        let labels = StockParams {
            classes: StockClasses::AgeLabels(vec!["1".into(), "2".into(), "3+".into()]),
            ..halving()
        };
        assert_same(
            &stock_sim(&labels, &StockSimOptions::default()).unwrap(),
            &stock_sim(&halving(), &StockSimOptions::default()).unwrap(),
        );
    }

    #[test]
    fn r_stops_and_rejected_input() {
        let options = StockSimOptions::default();
        let no_mortality = StockParams {
            m: None,
            ..halving()
        };
        assert_eq!(
            stock_sim(&no_mortality, &options),
            Err(Error::StockSimMissingMortality)
        );
        let one = StockParams {
            mean_weight: Some(vec![1.0]),
            mean_value: Some(vec![1.0]),
            fm: Some(vec![1.0]),
            m: Some(vec![1.0]),
            ..StockParams::new(StockClasses::Ages(vec![1.0]))
        };
        assert_eq!(
            stock_sim(&one, &options),
            Err(Error::StockSimTooFewClasses(1))
        );
        let none = StockParams::new(StockClasses::Ages(Vec::new()));
        assert!(matches!(
            stock_sim(&none, &options),
            Err(Error::EmptyData { .. })
        ));
        // rejected, where R computes NA from the second or third class on
        let no_fm = StockParams {
            fm: None,
            ..halving()
        };
        assert_eq!(stock_sim(&no_fm, &options), Err(Error::StockSimMissingFm));
        let scalar_fm = StockParams {
            fm: Some(vec![0.3]),
            ..halving()
        };
        assert_eq!(
            stock_sim(&scalar_fm, &options),
            Err(Error::StockSimLengthMismatch {
                name: "FM",
                len: 1,
                classes: 3
            })
        );
        for (name, param) in [
            (
                "M",
                StockParams {
                    m: Some(vec![0.1, 0.2]),
                    ..halving()
                },
            ),
            (
                "Z",
                StockParams {
                    m: None,
                    z: Some(vec![1.0]),
                    ..halving()
                },
            ),
            (
                "meanWeight",
                StockParams {
                    mean_weight: Some(vec![1.0]),
                    ..halving()
                },
            ),
            (
                "meanValue",
                StockParams {
                    mean_value: Some(vec![1.0; 4]),
                    ..halving()
                },
            ),
        ] {
            assert!(
                matches!(
                    stock_sim(&param, &options),
                    Err(Error::StockSimLengthMismatch { name: n, .. }) if n == name
                ),
                "{name}"
            );
        }
    }

    /// Three length classes of 10 cm from 5 cm, F = M = K = 0.2, Linf = 55 (above them).
    fn lengths() -> StockParams {
        StockParams {
            mean_value: Some(vec![1.0, 2.0, 3.0]),
            fm: Some(vec![0.2; 3]),
            m: Some(vec![0.2]),
            linf: Some(55.0),
            k: Some(0.2),
            a: Some(0.001),
            b: Some(3.0),
            ..StockParams::new(StockClasses::MidLengths(vec![10.0, 20.0, 30.0]))
        }
    }

    #[test]
    fn length_steps_by_hand() {
        let sim = stock_sim(&lengths(), &StockSimOptions::default()).unwrap();
        // H = ((Linf - L1) / (Linf - L2))^(M / 2K) = sqrt(50/40), sqrt(40/30)
        // N[2] = N[1] (1/H - F/Z) / (H - F/Z), F / Z = 0.5
        let h1 = (50.0_f64 / 40.0).sqrt();
        let n2 = 1000.0 * (1.0 / h1 - 0.5) / (h1 - 0.5);
        assert!(close(sim.n[1], n2));
        let h2 = (40.0_f64 / 30.0).sqrt();
        let n3 = n2 * (1.0 / h2 - 0.5) / (h2 - 0.5);
        assert!(close(sim.n[2], n3));
        // C = dead F / Z; W = a L^3 at the mid-length; Y = C W; B = dead / Z W
        assert!(close(sim.c[0], (1000.0 - n2) * 0.5));
        assert!(close(sim.y[0], sim.c[0] * 1.0));
        assert!(close(sim.b[0], (1000.0 - n2) / 0.4 * 1.0));
        assert!(close(sim.v[1], sim.y[1] * 2.0));
        // the last class is the plus group (Linf is above every class): every fish dies in
        // it, at the weight of the middle of its lower limit and Linf, (25 + 55) / 2 = 40 cm
        assert!(sim.dead[2].is_nan());
        assert!(close(sim.c[2], n3 * 0.5));
        assert!(close(sim.y[2], sim.c[2] * 0.001 * 64000.0));
        assert!(close(sim.b[2], n3 / 0.4 * 64.0));
        // every fish dies, half of them caught
        assert!(close(sim.totals.tot_c, 500.0));
        // no Lmat and wmat: SSB is NA and its total 0
        assert!(sim.ssb.as_ref().unwrap().iter().all(|s| s.is_nan()));
        assert_eq!(sim.totals.mean_ssb, Some(0.0));
        assert_eq!(sim.dt, None);
    }

    #[test]
    fn classes_above_linf_are_na_and_the_class_with_linf_the_plus_group() {
        // Linf = 22: lowL = 5, 15, 25, so the second class holds Linf
        let param = StockParams {
            linf: Some(22.0),
            lmat: Some(15.0),
            wmat: Some(5.0),
            ..lengths()
        };
        let sim = stock_sim(&param, &StockSimOptions::default()).unwrap();
        assert!(sim.n[2].is_nan() && sim.c[2].is_nan() && sim.v[2].is_nan());
        assert!(sim.dead[1].is_nan());
        assert!(close(sim.c[1], sim.n[1] * 0.5));
        // W of the plus group at (15 + 22) / 2
        assert!(close(sim.y[1], sim.c[1] * 0.001 * 18.5_f64.powi(3)));
        assert!(close(sim.totals.tot_c, 500.0));
        // matP = 1 / (1 + exp(-(L - Lmat) / (wmat / (log(3) - log(1/3)))))
        let mat_p = 1.0 / (1.0 + rnum::c_exp(-(10.0 - 15.0) / (5.0 / (2.0 * rnum::c_log(3.0)))));
        assert!(close(sim.ssb.as_ref().unwrap()[0], sim.b[0] * mat_p));
        // Linf at a class limit is not in the class below it: lowL < Linf is strict
        let at_limit = StockParams {
            linf: Some(15.0),
            ..lengths()
        };
        let sim = stock_sim(&at_limit, &StockSimOptions::default()).unwrap();
        assert!(sim.n[1].is_nan());
        assert!(close(sim.c[0], 500.0));
    }

    #[test]
    fn value_without_mean_value_is_empty_or_na() {
        let no_value = StockParams {
            mean_value: None,
            ..lengths()
        };
        let sim = stock_sim(&no_value, &StockSimOptions::default()).unwrap();
        assert!(sim.v.is_empty());
        // V[above] <- NA grows it to every class
        let above = StockParams {
            linf: Some(22.0),
            ..no_value
        };
        let sim = stock_sim(&above, &StockSimOptions::default()).unwrap();
        assert_eq!(sim.v.len(), 3);
        assert!(sim.v.iter().all(|v| v.is_nan()));
        assert_eq!(sim.totals.tot_v, 0.0);
    }

    #[test]
    fn missing_parameters_compute_as_na() {
        for param in [
            StockParams {
                a: None,
                ..lengths()
            },
            StockParams {
                b: None,
                ..lengths()
            },
        ] {
            let sim = stock_sim(&param, &StockSimOptions::default()).unwrap();
            assert!(sim.y.iter().all(|y| y.is_nan()));
            assert!(close(sim.totals.tot_c, 500.0));
            assert_eq!(sim.totals.tot_y, 0.0);
        }
        for param in [
            StockParams {
                k: None,
                ..lengths()
            },
            StockParams {
                linf: None,
                ..lengths()
            },
        ] {
            let sim = stock_sim(&param, &StockSimOptions::default()).unwrap();
            assert_eq!(sim.n[0], 1000.0);
            assert!(sim.n[1].is_nan());
            assert_eq!(sim.totals.tot_c, 0.0);
        }
    }

    #[test]
    fn par_replaces_the_growth_but_not_the_mortality() {
        let in_par = StockParams {
            linf: Some(1.0),
            k: Some(9.0),
            a: Some(7.0),
            b: Some(1.0),
            par: Some(StockPar {
                linf: Some(55.0),
                k: Some(0.2),
                a: Some(0.001),
                b: Some(3.0),
                m: Some(vec![99.0]),
                ..StockPar::default()
            }),
            ..lengths()
        };
        assert_same(
            &stock_sim(&in_par, &StockSimOptions::default()).unwrap(),
            &stock_sim(&lengths(), &StockSimOptions::default()).unwrap(),
        );
        // M only in par: stock_sim finds no mortality
        let m_in_par = StockParams { m: None, ..in_par };
        assert_eq!(
            stock_sim(&m_in_par, &StockSimOptions::default()),
            Err(Error::StockSimMissingMortality)
        );
    }

    #[test]
    fn z_alone_gives_the_mean_natural_mortality() {
        // nM <- mean(Z - FM, na.rm = T): the exponent of H
        let z_only = StockParams {
            m: None,
            z: Some(vec![0.4; 3]),
            ..lengths()
        };
        assert_same(
            &stock_sim(&z_only, &StockSimOptions::default()).unwrap(),
            &stock_sim(&lengths(), &StockSimOptions::default()).unwrap(),
        );
    }

    #[test]
    fn age_arguments_are_not_read_for_lengths() {
        let options = StockSimOptions {
            age_unit: AgeUnit::Month,
            plus_group: Some(0),
            ..StockSimOptions::default()
        };
        assert_same(
            &stock_sim(&lengths(), &options).unwrap(),
            &stock_sim(&lengths(), &StockSimOptions::default()).unwrap(),
        );
    }
}
