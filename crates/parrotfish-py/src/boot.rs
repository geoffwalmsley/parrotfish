//! `parrotfish.boot`: what the bootstrap functions share (`parrotfish_core::boot`): the
//! univariate summary `bootUniSummary`, and reading a boot object (TropFishR's `lfqBoot`: its
//! `boot_raw` columns and `seed`), as `fit_ga_boot` returns one.

use parrotfish_core::boot::BootUniSummary;
use pyo3::exceptions::PyTypeError;
use pyo3::prelude::*;
use pyo3::types::{PyDict, PyMapping};

use crate::convert::{float_values, repr};
use crate::invalid;

/// `value` as a mapping, or a `TypeError` naming it.
pub(crate) fn mapping<'a, 'py>(
    name: &str,
    value: &'a Bound<'py, PyAny>,
) -> PyResult<&'a Bound<'py, PyMapping>> {
    value.cast::<PyMapping>().map_err(|_| {
        PyTypeError::new_err(format!(
            "{name} must be a dict (a mapping), got {}",
            value
                .get_type()
                .name()
                .map_or_else(|_| "?".into(), |n| n.to_string())
        ))
    })
}

/// `mapping[key]`, or `None` if it has no such key.
pub(crate) fn item<'py>(
    mapping: &Bound<'py, PyMapping>,
    key: &str,
) -> PyResult<Option<Bound<'py, PyAny>>> {
    if mapping.contains(key)? {
        Ok(Some(mapping.get_item(key)?))
    } else {
        Ok(None)
    }
}

/// A boot object's `boot_raw` (R: `boot$bootRaw`): a mapping of columns, each a sequence of
/// numbers, one per resample.
pub(crate) struct BootRaw<'py> {
    columns: Bound<'py, PyMapping>,
}

impl<'py> BootRaw<'py> {
    /// `boot["boot_raw"]`.
    pub(crate) fn of(boot: &Bound<'py, PyMapping>) -> PyResult<Self> {
        let raw = item(boot, "boot_raw")?.ok_or_else(|| {
            invalid("boot must have boot_raw (R: bootRaw), the estimates of each resample")
        })?;
        Ok(Self {
            columns: mapping("boot_raw", &raw)?.clone(),
        })
    }

    /// The names of the columns, as strings.
    pub(crate) fn names(&self) -> PyResult<Vec<String>> {
        self.columns
            .keys()?
            .iter()
            .map(|k| {
                k.extract::<String>().map_err(|_| {
                    invalid(format!("boot_raw: keys must be strings, got {}", repr(&k)))
                })
            })
            .collect()
    }

    /// The column `name` as floats (NaN is R's `NA`), or `None` if there is none.
    pub(crate) fn column(&self, name: &str) -> PyResult<Option<Vec<f64>>> {
        item(&self.columns, name)?
            .map(|c| float_values(&format!("boot_raw[{name:?}]"), &c))
            .transpose()
    }

    /// The columns `required` names, R's `checkBoot` (`R/lfqBoot_internal.R`): R's message for
    /// those missing.
    pub(crate) fn require(&self, required: &[&str]) -> PyResult<Vec<Vec<f64>>> {
        let mut missing = Vec::new();
        let mut columns = Vec::new();
        for name in required {
            match self.column(name)? {
                Some(c) => columns.push(c),
                None => missing.push(*name),
            }
        }
        if missing.is_empty() {
            Ok(columns)
        } else {
            Err(invalid(format!(
                "The boot object requires the column(s) {} (in boot$bootRaw). Please run the \
                 corresponding step of the assessment first.",
                missing.join(", ")
            )))
        }
    }
}

/// A boot object's `seed` (R: `boot$seed`): the seed of each resample, whole numbers in R's
/// integer range.
pub(crate) fn seeds(boot: &Bound<'_, PyMapping>) -> PyResult<Vec<i32>> {
    let seed = item(boot, "seed")?
        .ok_or_else(|| invalid("boot must have seed (R: seed), the seed of each resample"))?;
    seed_values(&seed)
}

/// A boot object's `seed` as [`seeds`] reads it, but empty without one or for `None` (R's
/// `NULL`), for a function that tells R's error from the count of seeds itself.
pub(crate) fn seeds_or_empty(boot: &Bound<'_, PyMapping>) -> PyResult<Vec<i32>> {
    match item(boot, "seed")?.filter(|s| !s.is_none()) {
        Some(seed) => seed_values(&seed),
        None => Ok(Vec::new()),
    }
}

/// The seeds of `boot['seed']`: whole numbers in R's integer range.
fn seed_values(seed: &Bound<'_, PyAny>) -> PyResult<Vec<i32>> {
    float_values("boot['seed']", seed)?
        .into_iter()
        .map(|s| {
            if s.fract() == 0.0 && (f64::from(i32::MIN)..=f64::from(i32::MAX)).contains(&s) {
                // whole and in range, so exact
                #[allow(clippy::cast_possible_truncation)]
                Ok(s as i32)
            } else {
                Err(invalid(format!(
                    "boot['seed'] must be integers from -2147483647 to 2147483647, got {s}"
                )))
            }
        })
        .collect()
}

/// Columns of one length each, `n`: a [`crate::ParrotfishError`] naming the first that is not.
pub(crate) fn same_length(n: usize, columns: &[(&str, usize)]) -> PyResult<()> {
    match columns.iter().find(|(_, len)| *len != n) {
        Some((name, len)) => Err(invalid(format!(
            "{name} has {len} values, for {n} resamples"
        ))),
        None => Ok(()),
    }
}

/// `yearSel`: a year or a sequence of years; `None` (R's `NA`) is every sample, an empty
/// vector.
pub(crate) fn year_sel_arg(year_sel: Option<&Bound<'_, PyAny>>) -> PyResult<Vec<i32>> {
    match year_sel.filter(|y| !y.is_none()) {
        None => Ok(Vec::new()),
        Some(y) => match y.extract::<i32>() {
            Ok(year) => Ok(vec![year]),
            Err(_) => y.extract::<Vec<i32>>().map_err(|_| {
                invalid(format!(
                    "year_sel must be a year or a sequence of years (integers), got {}",
                    repr(y)
                ))
            }),
        },
    }
}

/// `bootAddPars`' summaries of several estimates, as R keeps them (`maxDen`, `median`, `CI`):
/// a dict of each, keyed by the estimates' names, `ci` holding `(lo, up)` pairs.
pub(crate) fn summaries_into<'py>(
    dict: &Bound<'py, PyDict>,
    summaries: &[(&str, &BootUniSummary)],
) -> PyResult<()> {
    let py = dict.py();
    let (max_den, median, ci) = (PyDict::new(py), PyDict::new(py), PyDict::new(py));
    for (name, s) in summaries {
        max_den.set_item(name, s.max_den)?;
        median.set_item(name, s.median)?;
        ci.set_item(name, (s.ci[0], s.ci[1]))?;
    }
    dict.set_item("max_den", max_den)?;
    dict.set_item("median", median)?;
    dict.set_item("ci", ci)?;
    Ok(())
}

/// The univariate summary of bootstrapped estimates: TropFishR's internal
/// ``bootUniSummary(x, CI)`` (``R/lfqBoot_internal.R``).
///
/// Of the finite values of ``x``: the median, the confidence interval (``quantile()``, type 7)
/// and ``maxDen``, the mode of the kernel density ``ks::kde(x)`` (a point of its grid of 401).
/// It is how ``catch_curve_boot`` summarises Z, FM, ``L50`` and ``L75``. It draws no random
/// numbers.
///
/// Parameters
/// ----------
/// x : array_like
///     The estimates, one per resample; NaN and infinities are left out.
/// ci : float, default 95
///     The confidence level of the interval, in percent (R: ``CI``).
///
/// Returns
/// -------
/// dict
///     ``max_den`` (R's ``maxDen``: the mode of the density; the value itself when all are the
///     same; NaN when there is no finite value or ``ks::kde`` stops), ``median`` and ``ci``
///     (``(lo, up)``, the quantiles at ``(100 - ci)/200`` and ``1 - (100 - ci)/200``); NaN
///     without a finite value.
///
/// Raises
/// ------
/// ParrotfishError
///     If ``x`` is not a number or a sequence of numbers.
#[pyfunction]
#[pyo3(signature = (x, ci = 95.0))]
pub(crate) fn boot_uni_summary<'py>(
    py: Python<'py>,
    x: &Bound<'py, PyAny>,
    ci: f64,
) -> PyResult<Bound<'py, PyDict>> {
    let x = float_values("x", x)?;
    let s = py.detach(|| parrotfish_core::boot::boot_uni_summary(&x, ci));
    uni_dict(py, &s)
}

/// A [`BootUniSummary`] as a dict.
pub(crate) fn uni_dict<'py>(py: Python<'py>, s: &BootUniSummary) -> PyResult<Bound<'py, PyDict>> {
    let dict = PyDict::new(py);
    dict.set_item("max_den", s.max_den)?;
    dict.set_item("median", s.median)?;
    dict.set_item("ci", (s.ci[0], s.ci[1]))?;
    Ok(dict)
}
