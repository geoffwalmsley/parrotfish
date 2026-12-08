//! The `rrandom` family: R's random number generator, R's and Rcpp's `sample()`, GA's
//! operators and whole `ga()` runs (`reference/cases/rrandom.csv`), compared at `EXACT`: every
//! draw, every value written and the generator's state after the call, bit for bit. The `ga()`
//! runs go through `parrotfish_core::ga::ga` on fitness functions of `+ - * /` and `floor`
//! only, so they test the draws alone.

use std::collections::HashMap;
use std::fs;
use std::path::Path;

use parrotfish_core::Error;
use parrotfish_core::ga::{self, GaOptions, NoMonitor};
use parrotfish_core::rrandom::RRng;

use crate::{Case, Checked, parse_r_number, r_conditions};

/// The arguments R used (`input.csv`): a vector repeats its name.
struct Input(HashMap<String, Vec<String>>);

impl Input {
    fn read(dir: &Path) -> Result<Self, String> {
        let path = dir.join("input.csv");
        let text = fs::read_to_string(&path).map_err(|e| format!("{}: {e}", path.display()))?;
        let mut map: HashMap<String, Vec<String>> = HashMap::new();
        for line in text.lines().skip(1) {
            let (name, value) = line
                .split_once(',')
                .ok_or_else(|| format!("input.csv: '{line}'"))?;
            map.entry(name.to_owned())
                .or_default()
                .push(value.to_owned());
        }
        Ok(Self(map))
    }

    fn text(&self, name: &str) -> Option<&[String]> {
        self.0.get(name).map(Vec::as_slice)
    }

    fn numbers(&self, name: &str) -> Result<Vec<f64>, String> {
        self.text(name)
            .ok_or_else(|| format!("input.csv: no {name}"))?
            .iter()
            .map(|v| parse_r_number(v))
            .collect()
    }

    fn number(&self, name: &str) -> Result<f64, String> {
        match self.numbers(name)?.as_slice() {
            [x] => Ok(*x),
            other => Err(format!("input.csv: {name} has {} values", other.len())),
        }
    }

    /// A whole number, as R's integer arguments are.
    #[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // checked to be whole
    fn count(&self, name: &str) -> Result<u64, String> {
        let x = self.number(name)?;
        if x >= 0.0 && x.fract() == 0.0 && x < 1.8e19 {
            Ok(x as u64)
        } else {
            Err(format!("input.csv: {name} = {x} is not a count"))
        }
    }

    fn size(&self, name: &str) -> Result<usize, String> {
        usize::try_from(self.count(name)?).map_err(|e| format!("{name}: {e}"))
    }

    fn flag(&self, name: &str) -> Result<bool, String> {
        match self.text(name) {
            Some([v]) if v == "TRUE" => Ok(true),
            Some([v]) if v == "FALSE" => Ok(false),
            other => Err(format!("input.csv: {name} = {other:?}")),
        }
    }
}

/// A CSV file R wrote: its rows after the header, as numbers.
fn read_rows(path: &Path) -> Result<Vec<Vec<f64>>, String> {
    let text = fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?;
    text.lines()
        .skip(1)
        .map(|line| line.split(',').map(parse_r_number).collect())
        .collect()
}

/// Bit-identical, with every NaN equal to every NaN (R writes them all as `NaN`), and -0 not
/// equal to 0.
fn same_bits(a: f64, b: f64) -> bool {
    a.to_bits() == b.to_bits() || (a.is_nan() && b.is_nan())
}

#[allow(clippy::cast_precision_loss)] // R's values are below 2^53
fn column<T: TryInto<u64>>(v: impl IntoIterator<Item = T>) -> Vec<Vec<f64>> {
    v.into_iter()
        .map(|x| vec![x.try_into().ok().unwrap_or(u64::MAX) as f64])
        .collect()
}

fn column_f64(v: impl IntoIterator<Item = f64>) -> Vec<Vec<f64>> {
    v.into_iter().map(|x| vec![x]).collect()
}

/// What Rust computed, file by file as R writes it; always `state.csv`.
type Outputs = Vec<(&'static str, Vec<Vec<f64>>)>;

fn with_state(rng: &RRng, mut outputs: Outputs) -> Outputs {
    outputs.push((
        "state.csv",
        rng.state().iter().map(|&w| vec![f64::from(w)]).collect(),
    ));
    outputs
}

/// Runs the call of a case, as the R runner does.
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)] // seeds are checked to be in i32's range; mates are 3 and 7
fn run(call: &str, input: &Input, dir: &Path) -> Result<Result<Outputs, Error>, String> {
    let seed = input.number("seed")?;
    if seed.fract() != 0.0 || seed < f64::from(i32::MIN) || seed > f64::from(i32::MAX) {
        return Err(format!("seed {seed} is not an integer"));
    }
    let seed = seed as i32;
    if call == "ga" {
        let name = &input.text("fitness").ok_or("input.csv: no fitness")?[0];
        let fitness =
            fitness_function(name).ok_or_else(|| format!("no fitness function {name}"))?;
        // ga() as the runner calls it: pcrossover 0.8, elitism max(1, round(popSize * 0.05))
        let options = GaOptions {
            pop_size: input.size("popSize")?,
            maxiter: input.size("maxiter")?,
            run: input.size("run")?,
            pmutation: input.number("pmutation")?,
            pcrossover: 0.8,
            elitism: None,
            max_fitness: f64::INFINITY,
        };
        let (lower, upper) = (input.numbers("lower")?, input.numbers("upper")?);
        let mut rng = match RRng::set_seed(seed) {
            Ok(rng) => rng,
            Err(e) => return Ok(Err(e)),
        };
        let out = match ga::ga(
            |x: &[f64]| Ok(fitness(x)),
            &lower,
            &upper,
            &options,
            &mut rng,
            &mut NoMonitor,
        ) {
            Ok(out) => out,
            Err(e) => return Ok(Err(e)),
        };
        let rows = |m: &ndarray::Array2<f64>| m.rows().into_iter().map(|r| r.to_vec()).collect();
        return Ok(Ok(with_state(
            &rng,
            vec![
                (
                    "result.csv",
                    column(Some(out.iter))
                        .into_iter()
                        .map(|mut r| {
                            r.push(out.fitness_value);
                            r
                        })
                        .collect(),
                ),
                (
                    "summary_max.csv",
                    column_f64(out.summary.iter().map(|s| s.max)),
                ),
                ("population.csv", rows(&out.population)),
                ("fitness.csv", column_f64(out.fitness)),
                ("solution.csv", rows(&out.solution)),
            ],
        )));
    }

    let mut rng = match RRng::set_seed(seed) {
        Ok(rng) => rng,
        Err(e) => return Ok(Err(e)),
    };
    let outputs: Outputs = match call {
        "set.seed" => vec![],
        "runif" => {
            let a = input.numbers("min").map_or(0.0, |v| v[0]);
            let b = input.numbers("max").map_or(1.0, |v| v[0]);
            let n = input.size("n")?;
            vec![("values.csv", column_f64((0..n).map(|_| rng.runif(a, b))))]
        }
        "rnorm" => {
            rng.skip_norm_rand(input.size("n")?);
            vec![]
        }
        "sample" => {
            match rng.sample_int(
                input.count("n")?,
                input.size("size")?,
                input.flag("replace")?,
            ) {
                Ok(s) => vec![("values.csv", column(s))],
                Err(e) => return Ok(Err(e)),
            }
        }
        "sample_prob" => {
            if !input.flag("replace")? {
                return Err("sample with prob is ported with replacement only".into());
            }
            match rng.sample_int_prob(&input.numbers("prob")?, input.size("size")?) {
                Ok(s) => vec![("values.csv", column(s))],
                Err(e) => return Ok(Err(e)),
            }
        }
        "ga_population" => {
            let pop = ga::population(
                &mut rng,
                input.size("popSize")?,
                &input.numbers("lower")?,
                &input.numbers("upper")?,
            );
            vec![("population.csv", pop)]
        }
        "ga_crossover" => {
            let parents = read_rows(&dir.join("parents.csv"))?;
            let mates = input.numbers("mates")?;
            let parent = |m: f64| {
                parents
                    .get(m as usize - 1)
                    .ok_or_else(|| format!("no parent {m}"))
            };
            let (c1, c2) = ga::la_crossover(&mut rng, parent(mates[0])?, parent(mates[1])?);
            vec![("children.csv", vec![c1, c2])]
        }
        "ga_mutation" => {
            let (lower, upper) = (input.numbers("lower")?, input.numbers("upper")?);
            let mutants = read_rows(&dir.join("parents.csv"))?
                .iter()
                .map(|p| ga::ra_mutation(&mut rng, p, &lower, &upper))
                .collect::<Result<_, _>>()
                .map_err(|e| format!("ra_mutation: {e}"))?;
            vec![("mutants.csv", mutants)]
        }
        "ga_selection" => {
            let sel = ga::ls_selection(&mut rng, &input.numbers("fitness")?)
                .map_err(|e| format!("ls_selection: {e}"))?;
            vec![("values.csv", column(sel.iter().map(|&i| i + 1)))]
        }
        other => return Err(format!("unknown call {other}")),
    };
    Ok(Ok(with_state(&rng, outputs)))
}

/// R's `stop()` message for the error Rust returned.
fn same_error(rust: &Error, r_message: &str) -> bool {
    let expected = match rust {
        Error::InvalidSeed(_) => "supplied seed is not a valid integer",
        Error::InvalidPopulationSize { .. } => "invalid first argument",
        Error::InvalidSampleSize { .. } => "invalid 'size' argument",
        Error::SampleLargerThanPopulation { .. } => {
            "cannot take a sample larger than the population"
        }
        Error::NonFiniteProbability { .. } => "NA in probability vector",
        Error::NegativeProbability { .. } => "negative probability",
        Error::TooFewPositiveProbabilities => "too few positive probabilities",
        _ => return false,
    };
    r_message.contains(expected)
}

/// The R output files the case's comparison reads, besides `input.csv` and `parents.csv`.
fn r_output_files(dir: &Path) -> Result<Vec<String>, String> {
    let mut names = Vec::new();
    for entry in fs::read_dir(dir).map_err(|e| format!("{}: {e}", dir.display()))? {
        let name = entry.map_err(|e| e.to_string())?.file_name();
        let name = name.to_string_lossy().into_owned();
        if name.ends_with(".csv") && name != "input.csv" && name != "parents.csv" {
            names.push(name);
        }
    }
    names.sort();
    Ok(names)
}

pub(crate) fn check_rrandom(case: &Case, dir: &Path) -> Result<Checked, String> {
    let input = Input::read(dir)?;
    let call = case.get("call");
    let result = run(call, &input, dir)?;

    let (r_error, warnings) = r_conditions(dir);
    if let Some(r_error) = r_error {
        return match result {
            Err(e) if same_error(&e, &r_error) => {
                Ok(Checked::error(format!("both stop: {e}{warnings}")))
            }
            Err(e) => Err(format!("R stops with '{r_error}', Rust with '{e}'")),
            Ok(_) => Err(format!("R stops with '{r_error}', Rust does not")),
        };
    }
    let outputs = result.map_err(|e| format!("Rust fails ({e}), R does not"))?;

    let mut rust_files: Vec<String> = outputs.iter().map(|(f, _)| (*f).to_owned()).collect();
    rust_files.sort();
    let r_files = r_output_files(dir)?;
    if rust_files != r_files {
        return Err(format!("R wrote {r_files:?}, Rust compares {rust_files:?}"));
    }

    let mut problems = Vec::new();
    let (mut identical, mut values, mut draws) = (0, 0, 0);
    for (file, rust) in &outputs {
        let r = read_rows(&dir.join(file))?;
        let shape = |m: &[Vec<f64>]| m.iter().map(Vec::len).collect::<Vec<_>>();
        if shape(rust) != shape(&r) {
            problems.push(format!("{file}: {} rows, R {}", rust.len(), r.len()));
            continue;
        }
        for (i, (a_row, b_row)) in rust.iter().zip(&r).enumerate() {
            for (j, (&a, &b)) in a_row.iter().zip(b_row).enumerate() {
                values += 1;
                if *file != "state.csv" {
                    draws += 1;
                }
                if same_bits(a, b) {
                    identical += 1;
                } else {
                    problems.push(format!("{file}[{i}, {j}]: {a:e} vs R {b:e}"));
                }
            }
        }
    }
    if problems.is_empty() {
        Ok(Checked {
            line: format!("{call}: {draws} values and the state identical{warnings}"),
            identical,
            values,
        })
    } else {
        problems.truncate(10);
        Err(problems.join("; "))
    }
}

fn sq(x: f64) -> f64 {
    x * x // R's x^2 is x * x (R_POW); the R functions write x * x
}

/// `fit_tie3` of `reference/r/run_reference.R`: plateaus of equal fitness.
fn fit_tie3(x: &[f64]) -> f64 {
    -(20.0 * (sq((x[0] - 80.0) / 20.0) + sq((x[1] - 0.5) / 0.4) + sq(x[2] - 0.25))).floor() / 20.0
}

/// `fit_tie5` of `reference/r/run_reference.R`: plateaus, five parameters.
fn fit_tie5(x: &[f64]) -> f64 {
    -(10.0
        * (sq((x[0] - 80.0) / 10.0)
            + sq((x[1] - 0.5) / 0.2)
            + sq(x[2] - 0.25)
            + sq(x[3] - 0.75)
            + sq(x[4] - 0.5)))
    .floor()
        / 10.0
}

/// `fit_smooth3` of `reference/r/run_reference.R`: no plateaus.
fn fit_smooth3(x: &[f64]) -> f64 {
    -(sq((x[0] - 80.0) / 20.0) + sq((x[1] - 0.5) / 0.4) + sq(x[2] - 0.25))
}

/// The fitness function of the R script with this name.
fn fitness_function(name: &str) -> Option<fn(&[f64]) -> f64> {
    match name {
        "fit_tie3" => Some(fit_tie3),
        "fit_tie5" => Some(fit_tie5),
        "fit_smooth3" => Some(fit_smooth3),
        _ => None,
    }
}
