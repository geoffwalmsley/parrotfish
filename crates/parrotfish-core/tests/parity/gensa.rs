//! The `gensa` family: `GenSA::GenSA()` (GenSA 1.1.15, the optimiser of `ELEFAN_SA`) on small
//! test functions (`reference/cases/gensa.csv`), compared at `EXACT`: with GenSA's fixed seed
//! ([`GENSA_SEED`]), every point the search evaluates, every value, the result and the number
//! of calls, bit for bit.

use std::cell::RefCell;
use std::collections::HashMap;
use std::fs;
use std::path::Path;

use parrotfish_core::gensa::{GENSA_SEED, GenSaControl, GenSaHooks, gensa};

use crate::{Case, Checked, compare_error, parse_r_number, r_conditions};

/// The test functions of `GENSA_FN` in `reference/r/run_reference.R`, operation for operation.
pub(crate) fn test_function(name: &str) -> Option<fn(&[f64]) -> f64> {
    fn quad2(x: &[f64]) -> f64 {
        (x[0] - 0.3) * (x[0] - 0.3) + 2.0 * (x[1] + 1.2) * (x[1] + 1.2)
    }
    fn quad5(x: &[f64]) -> f64 {
        let mut s = 0.0;
        for (i, xi) in (1u8..=5).map(f64::from).zip(x) {
            s += i * (xi - i / 10.0) * (xi - i / 10.0);
        }
        s
    }
    fn rosen3(x: &[f64]) -> f64 {
        100.0 * (x[1] - x[0] * x[0]) * (x[1] - x[0] * x[0])
            + (1.0 - x[0]) * (1.0 - x[0])
            + 100.0 * (x[2] - x[1] * x[1]) * (x[2] - x[1] * x[1])
            + (1.0 - x[1]) * (1.0 - x[1])
    }
    fn quad_out(x: &[f64]) -> f64 {
        (x[0] - 6.0) * (x[0] - 6.0) + (x[1] + 7.0) * (x[1] + 7.0) + x[0] * x[1]
    }
    fn step2(x: &[f64]) -> f64 {
        (3.0 * x[0]).floor() * (3.0 * x[0]).floor() / 9.0
            + (2.0 * x[1] + 0.5).floor() * (2.0 * x[1] + 0.5).floor() / 4.0
    }
    match name {
        "quad2" => Some(quad2),
        "quad5" => Some(quad5),
        "rosen3" => Some(rosen3),
        "quad_out" => Some(quad_out),
        "step2" => Some(step2),
        _ => None,
    }
}

/// `input.csv` as R writes it (`name,value`, a vector repeating its name).
pub(crate) struct Input(HashMap<String, Vec<String>>);

impl Input {
    pub(crate) fn read(path: &Path) -> Result<Self, String> {
        let text = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
        let mut map: HashMap<String, Vec<String>> = HashMap::new();
        for line in text.lines().skip(1) {
            let (name, value) = line
                .split_once(',')
                .ok_or_else(|| format!("{}: '{line}'", path.display()))?;
            map.entry(name.to_owned())
                .or_default()
                .push(value.to_owned());
        }
        Ok(Self(map))
    }

    /// The single value of `name`; `None` when absent or empty.
    pub(crate) fn text(&self, name: &str) -> Option<&str> {
        match self.0.get(name).map(Vec::as_slice) {
            Some([v]) if !v.is_empty() => Some(v),
            _ => None,
        }
    }

    pub(crate) fn numbers(&self, name: &str) -> Result<Vec<f64>, String> {
        self.0
            .get(name)
            .ok_or_else(|| format!("input.csv: no {name}"))?
            .iter()
            .map(|v| parse_r_number(v))
            .collect()
    }

    pub(crate) fn number(&self, name: &str) -> Result<Option<f64>, String> {
        self.text(name).map(parse_r_number).transpose()
    }
}

/// A CSV file R wrote: its rows after the header, as numbers (an empty cell is NaN).
pub(crate) fn read_rows(path: &Path) -> Result<Vec<Vec<f64>>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    text.lines()
        .skip(1)
        .map(|line| {
            line.split(',')
                .map(|v| {
                    if v.is_empty() {
                        Ok(f64::NAN)
                    } else {
                        parse_r_number(v)
                    }
                })
                .collect()
        })
        .collect()
}

#[allow(clippy::cast_possible_truncation)] // checked to be whole and in range
fn whole<T: TryFrom<i64>>(x: f64, name: &str) -> Result<T, String> {
    if x.fract() == 0.0 && x.abs() < 9e15 {
        T::try_from(x as i64).map_err(|_| format!("{name} = {x} is out of range"))
    } else {
        Err(format!("{name} = {x} is not a whole number"))
    }
}

pub(crate) fn check_gensa(_case: &Case, dir: &Path) -> Result<Checked, String> {
    let input = Input::read(&dir.join("input.csv"))?;
    let name = input.text("fn").ok_or("input.csv: no fn")?;
    let f = test_function(name).ok_or_else(|| format!("no test function {name}"))?;
    let mut control = GenSaControl {
        seed: GENSA_SEED,
        ..GenSaControl::default()
    };
    if let Some(v) = input.number("maxit")? {
        control.maxit = whole(v, "maxit")?;
    }
    if let Some(v) = input.number("temperature")? {
        control.temperature = v;
    }
    if let Some(v) = input.number("nb.stop.improvement")? {
        control.nb_stop_improvement = whole(v, "nb.stop.improvement")?;
    }
    if let Some(v) = input.number("max.call")? {
        control.max_call = whole(v, "max.call")?;
    }
    let calls = RefCell::new(Vec::new());
    let result = gensa(
        &input.numbers("par")?,
        &input.numbers("lower")?,
        &input.numbers("upper")?,
        |x| {
            let v = f(x);
            let mut row = x.to_vec();
            row.push(v);
            calls.borrow_mut().push(row);
            Ok(v)
        },
        &control,
        GenSaHooks::default(),
    );
    let (r_error, _) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return compare_error(result, &r_error);
    }
    let result = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;
    let calls = calls.into_inner();

    let trace = read_rows(&dir.join("trace.csv"))?;
    let [r_value, r_counts] = read_rows(&dir.join("result.csv"))?
        .first()
        .and_then(|r| <[f64; 2]>::try_from(r.as_slice()).ok())
        .ok_or("result.csv: not one row of value,counts")?;
    let r_par: Vec<f64> = read_rows(&dir.join("par.csv"))?
        .into_iter()
        .map(|r| r[0])
        .collect();

    let mut cmp = PathCompare::default();
    cmp.trace(&calls, &trace);
    #[allow(clippy::cast_precision_loss)]
    cmp.exact("counts", result.counts as f64, r_counts);
    cmp.close("value", result.value, r_value);
    if result.par.len() == r_par.len() {
        for (a, b) in result.par.iter().zip(&r_par) {
            cmp.close("par", *a, *b);
        }
    } else {
        cmp.problems
            .push(format!("par {:?}, R {r_par:?}", result.par));
    }
    cmp.finish(format!(
        "{} evaluations, value {:e}, stop {:?}",
        calls.len(),
        result.value,
        result.stop
    ))
}

/// Bit-identical, with NaN equal to NaN.
pub(crate) fn same(a: f64, b: f64) -> bool {
    a == b || (a.is_nan() && b.is_nan())
}

/// Whether a search must replay R's bit for bit here: on the platforms where every run was
/// measured to (#104), which are R's own (x86_64 Linux, glibc's maths library), aarch64 macOS
/// and wasm32. C's `exp`, `log`, `sin`, `pow` and `log10` are glibc's everywhere since #68 (the
/// port in `parrotfish_core`'s `glibc` module). A platform not measured is held to `PATH`.
pub(crate) const REPLAYS_R: bool = cfg!(any(
    all(
        target_arch = "x86_64",
        target_os = "linux",
        target_env = "gnu"
    ),
    all(target_arch = "aarch64", target_os = "macos"),
    target_arch = "wasm32"
));

/// `PATH`'s tolerance for results on the other platforms: `|rust - r| <= 1e-6 |r| + 1e-12`.
pub(crate) const PATH_REL: f64 = 1e-6;
pub(crate) const PATH_ABS: f64 = 1e-12;

/// The comparison of a search with R's (TECHNICAL.md, "Tolerance tiers"): `EXACT` where
/// [`REPLAYS_R`]. Elsewhere `PATH`: should a function (a compiler's contraction, a maths
/// function not ported) differ from glibc's in the last bit, a visiting step that depends on it
/// leaves R's path; the evaluations must be identical up to there, the counts equal, and the
/// results within [`PATH_REL`].
#[derive(Default)]
pub(crate) struct PathCompare {
    pub problems: Vec<String>,
    pub identical: usize,
    pub values: usize,
    /// The first evaluation (from 1) that differs from R's, where that is allowed (`PATH`).
    parted: Option<usize>,
}

impl PathCompare {
    /// Every evaluation: its point and value (one row each), against R's.
    pub(crate) fn trace(&mut self, rust: &[Vec<f64>], r: &[Vec<f64>]) {
        let mut first_difference = None;
        for (i, (a, b)) in rust.iter().zip(r).enumerate() {
            self.values += b.len();
            let same = a.len() == b.len() && a.iter().zip(b).all(|(x, y)| same(*x, *y));
            if same {
                self.identical += b.len();
            } else if first_difference.is_none() {
                first_difference = Some(i);
            }
        }
        if rust.len() != r.len() {
            self.problems
                .push(format!("{} evaluations, R {}", rust.len(), r.len()));
        }
        if let Some(i) = first_difference {
            if REPLAYS_R {
                self.problems.push(format!(
                    "evaluation {} differs: Rust {:?}, R {:?}",
                    i + 1,
                    rust[i],
                    r[i]
                ));
            } else {
                self.parted = Some(i + 1);
            }
        }
    }

    /// A value compared bit for bit everywhere: counts, cohorts, `agemax`.
    pub(crate) fn exact(&mut self, what: &str, rust: f64, r: f64) {
        self.values += 1;
        if same(rust, r) {
            self.identical += 1;
        } else {
            self.problems.push(format!("{what} {rust:?}, R {r:?}"));
        }
    }

    /// A result: `EXACT` where [`REPLAYS_R`], within [`PATH_REL`] elsewhere.
    pub(crate) fn close(&mut self, what: &str, rust: f64, r: f64) {
        self.values += 1;
        if same(rust, r) {
            self.identical += 1;
        } else if REPLAYS_R || (rust - r).abs() > PATH_REL * r.abs() + PATH_ABS {
            self.problems.push(format!("{what} {rust:?}, R {r:?}"));
        }
    }

    pub(crate) fn finish(self, line: String) -> Result<Checked, String> {
        if !self.problems.is_empty() {
            return Err(self.problems.join("; "));
        }
        let parted = self
            .parted
            .map(|i| format!("; parts from R's path at evaluation {i} (maths library)"))
            .unwrap_or_default();
        Ok(Checked {
            line: format!("{line}{parted}"),
            identical: self.identical,
            values: self.values,
        })
    }
}
