//! Spike for #10: replays `GA::ga(type = "real-valued")` (GA 3.2.5, `R/ga.R`) with its default
//! operators, draw for draw, on fitness functions of `+ - * /` and `floor` only, and compares
//! the whole final population, fitness, solution and generator state with R's.
//!
//! The four operators run in C++ in R (`gaControl("useRcpp")` is `TRUE`; `src/genope.cpp`):
//! `gareal_Population_Rcpp`, `gareal_lsSelection_Rcpp`, `gareal_laCrossover_Rcpp` and
//! `gareal_raMutation_Rcpp`. This is test code, to size option A of #10; the port itself is
//! #11.

#![allow(clippy::float_cmp)] // exact values are meant: these check bit-for-bit results

use super::RRng;
use super::tests::{r, r_state, r_values};
use crate::rnum;

/// `gaControl("eps")`: `sqrt(.Machine$double.eps)`, which is 2^-26 exactly.
const GA_EPS: f64 = 1.0 / 67_108_864.0;

fn bits(v: &[f64]) -> Vec<u64> {
    v.iter().map(|x| x.to_bits()).collect()
}

/// R's `max(x, na.rm = TRUE)` (`rmax` in `summary.c`): the first value, replaced only by a
/// strictly larger one (so `max(c(-0, 0))` is -0).
fn r_max(x: &[f64]) -> f64 {
    let mut it = x.iter().copied().filter(|v| !v.is_nan());
    let first = it.next().unwrap_or(f64::NEG_INFINITY);
    it.fold(first, |s, v| if v > s { v } else { s })
}

/// Rcpp's `min()`: the first value, replaced only by a strictly smaller one.
fn rcpp_min(x: &[f64]) -> f64 {
    x[1..].iter().fold(x[0], |m, &v| if v < m { v } else { m })
}

/// `gareal_Population_Rcpp`: column by column, `Rcpp::runif(popSize, lower[j], upper[j])`.
fn population(rng: &mut RRng, pop_size: usize, lower: &[f64], upper: &[f64]) -> Vec<Vec<f64>> {
    let mut pop = vec![vec![f64::NAN; lower.len()]; pop_size];
    for j in 0..lower.len() {
        for row in &mut pop {
            row[j] = rng.runif(lower[j], upper[j]);
        }
    }
    pop
}

/// `gareal_lsSelection_Rcpp`: fitness-proportional selection with linear scaling. 0-based
/// indices of the selected individuals.
fn ls_selection(rng: &mut RRng, fitness: &[f64]) -> Vec<usize> {
    let eps = f64::EPSILON; // std::numeric_limits<double>::epsilon()
    let na_omit = |f: &[f64]| {
        f.iter()
            .copied()
            .filter(|x| !x.is_nan())
            .collect::<Vec<_>>()
    };
    let mut f = fitness.to_vec();
    let mut fo = na_omit(&f);
    let mut fmin = rcpp_min(&fo);
    if fmin < 0.0 {
        for x in &mut f {
            *x -= fmin;
        }
        fo = na_omit(&f);
        fmin = rcpp_min(&fo);
    }
    // Rcpp's mean(): long double, two passes, as R's mean()
    let fave = rnum::mean(&fo);
    let fmax = fo[1..]
        .iter()
        .fold(fo[0], |m, &v| if v > m { v } else { m });
    let sfactor = 2.0;
    let (a, b) = if fmin > (sfactor * fave - fmax) / (sfactor - 1.0) {
        let delta = fmax - fave;
        (
            (sfactor - 1.0) * fave / delta,
            fave * (fmax - sfactor * fave) / delta,
        )
    } else {
        let delta = fave - fmin;
        (fave / delta, -fmin * fave / delta) // C++: -1.0*fmin*fave/delta (the same double)
    };
    let mut prob: Vec<f64> = f.iter().map(|&x| (a * x + b).abs()).collect();
    for p in &mut prob {
        if p.is_nan() || p.is_infinite() {
            *p = eps;
        }
    }
    // Rcpp's sum(): left to right in double
    let s = prob.iter().fold(0.0, |acc, &x| acc + x);
    let prob: Vec<f64> = prob
        .iter()
        .map(|&x| {
            let x = x / s;
            let x = if 0.0 > x { 0.0 } else { x }; // pmax(0.0, .)
            if x > 1.0 { 1.0 } else { x } // pmin(., 1.0)
        })
        .collect();
    rng.rcpp_sample_prob(&prob, fitness.len())
        .expect("positive probabilities")
}

/// `gareal_laCrossover_Rcpp`: `a = Rcpp::runif(n)`; the children are `a*x + (1-a)*y` and
/// `a*y + (1-a)*x`.
fn la_crossover(rng: &mut RRng, x: &[f64], y: &[f64]) -> (Vec<f64>, Vec<f64>) {
    let a: Vec<f64> = (0..x.len()).map(|_| rng.runif(0.0, 1.0)).collect();
    let c1 = (0..x.len())
        .map(|k| a[k] * x[k] + (1.0 - a[k]) * y[k])
        .collect();
    let c2 = (0..x.len())
        .map(|k| a[k] * y[k] + (1.0 - a[k]) * x[k])
        .collect();
    (c1, c2)
}

/// `gareal_raMutation_Rcpp`: one variable, chosen by Rcpp's `sample(0:(n-1), 1, TRUE)`, is
/// drawn anew from `runif(1, lower[j], upper[j])`.
fn ra_mutation(rng: &mut RRng, parent: &[f64], lower: &[f64], upper: &[f64]) -> Vec<f64> {
    let mut m = parent.to_vec();
    let j = rng.rcpp_sample_index(parent.len(), 1)[0];
    m[j] = rng.runif(lower[j], upper[j]);
    m
}

/// A fitness function.
type Fitness = fn(&[f64]) -> f64;

struct GaArgs {
    lower: Vec<f64>,
    upper: Vec<f64>,
    pop_size: usize,
    maxiter: usize,
    run: usize,
    pmutation: f64,
    seed: i32,
}

struct GaOut {
    iter: usize,
    fitness_value: f64,
    solution: Vec<Vec<f64>>,
    summary_max: Vec<f64>,
    population: Vec<Vec<f64>>,
    fitness: Vec<f64>,
    state: Vec<u32>,
}

/// `ga(type = "real-valued", ...)` with the default operators, `pcrossover = 0.8`, `elitism =
/// max(1, round(popSize * 0.05))`, `maxFitness = Inf`, no `suggestions`, `optim = FALSE`,
/// `parallel = FALSE`, in R's order of operations and draws.
#[allow(
    clippy::cast_possible_truncation,
    clippy::cast_sign_loss,
    clippy::cast_precision_loss
)]
fn ga(fitness: Fitness, args: &GaArgs) -> GaOut {
    let (lower, upper, pop_size) = (&args.lower, &args.upper, args.pop_size);
    let pcrossover = 0.8;
    let elitism = 1.max((pop_size as f64 * 0.05).round_ties_even() as usize);

    // if(!is.null(seed)) set.seed(seed)
    let mut rng = RRng::new(args.seed);
    // colnames(fitnessSummary) <- names(gaSummary(rnorm(10))): 10 normals, 20 draws
    rng.skip_norm_rand(10);
    let mut pop = population(&mut rng, pop_size, lower, upper);
    let mut fit: Vec<Option<f64>> = vec![None; pop_size];
    let mut summary_max = Vec::new();
    let mut run = 1;
    let mut iter = 0;

    for it in 1..=args.maxiter {
        iter = it;
        for (f, ind) in fit.iter_mut().zip(&pop) {
            if f.is_none() {
                *f = Some(fitness(ind));
            }
        }
        let fv: Vec<f64> = fit.iter().map(|f| f.expect("evaluated")).collect();
        // gaSummary(): fivenum(x)[5], the maximum
        summary_max.push(r_max(&fv));
        // garun(): sum(rev(x) >= (max(x, na.rm = TRUE) - eps))
        if it > 1 {
            let m = r_max(&summary_max);
            run = summary_max.iter().filter(|&&x| x >= m - GA_EPS).count();
        }
        if run >= args.run || it == args.maxiter {
            break;
        }

        // ord <- order(Fitness, decreasing = TRUE): radix, stable for ties
        let mut ord: Vec<usize> = (0..pop_size).collect();
        ord.sort_by(|&x, &y| fv[y].partial_cmp(&fv[x]).expect("no NaN fitness"));
        let pop_sorted: Vec<Vec<f64>> = ord.iter().map(|&i| pop[i].clone()).collect();
        let fit_sorted: Vec<f64> = ord.iter().map(|&i| fv[i]).collect();

        // selection
        let sel = ls_selection(&mut rng, &fv);
        pop = sel.iter().map(|&i| pop[i].clone()).collect();
        fit = sel.iter().map(|&i| fit[i]).collect();

        // crossover: mating <- matrix(sample(1:(2*nmating), size = (2*nmating)), ncol = 2)
        let nmating = pop_size / 2;
        let s = rng.sample_int(2 * nmating as u64, 2 * nmating, false);
        let parents = pop.clone(); // object@population, updated only after the loop
        for i in 0..nmating {
            if pcrossover > rng.runif(0.0, 1.0) {
                let (p1, p2) = ((s[i] - 1) as usize, (s[i + nmating] - 1) as usize);
                let (c1, c2) = la_crossover(&mut rng, &parents[p1], &parents[p2]);
                pop[p1] = c1;
                pop[p2] = c2;
                fit[p1] = None;
                fit[p2] = None;
            }
        }

        // mutation
        let parents = pop.clone();
        for i in 0..pop_size {
            if args.pmutation > rng.runif(0.0, 1.0) {
                pop[i] = ra_mutation(&mut rng, &parents[i], lower, upper);
                fit[i] = None;
            }
        }

        // elitism: ord <- order(object@fitness, na.last = TRUE);
        // u <- which(!duplicated(PopSorted, margin = 1))
        let mut ord: Vec<usize> = (0..pop_size).collect();
        ord.sort_by(|&x, &y| match (fit[x], fit[y]) {
            (Some(a), Some(b)) => a.partial_cmp(&b).expect("no NaN fitness"),
            (Some(_), None) => std::cmp::Ordering::Less,
            (None, Some(_)) => std::cmp::Ordering::Greater,
            (None, None) => std::cmp::Ordering::Equal,
        });
        let u: Vec<usize> = (0..pop_size)
            .filter(|&i| !pop_sorted[..i].contains(&pop_sorted[i]))
            .collect();
        for e in 0..elitism {
            pop[ord[e]] = pop_sorted[u[e]].clone();
            fit[ord[e]] = Some(fit_sorted[u[e]]);
        }
    }

    let fv: Vec<f64> = fit.iter().map(|f| f.expect("evaluated")).collect();
    let fitness_value = r_max(&fv);
    let mut solution: Vec<Vec<f64>> = (0..pop_size)
        .filter(|&i| fv[i] == fitness_value)
        .map(|i| pop[i].clone())
        .collect();
    if solution.len() > 1 {
        // unique(round(solution/eps)*eps, margin = 1)
        let rounded: Vec<Vec<f64>> = solution
            .iter()
            .map(|row| {
                row.iter()
                    .map(|x| (x / GA_EPS).round_ties_even() * GA_EPS)
                    .collect()
            })
            .collect();
        solution = (0..rounded.len())
            .filter(|&i| !rounded[..i].contains(&rounded[i]))
            .map(|i| rounded[i].clone())
            .collect();
    }
    GaOut {
        iter,
        fitness_value,
        solution,
        summary_max,
        population: pop,
        fitness: fv,
        state: rng.state(),
    }
}

fn sq(x: f64) -> f64 {
    x * x // R's x^2 is x * x (R_POW)
}

fn fit_tie3(x: &[f64]) -> f64 {
    -(20.0 * (sq((x[0] - 80.0) / 20.0) + sq((x[1] - 0.5) / 0.4) + sq(x[2] - 0.25))).floor() / 20.0
}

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

fn fit_smooth3(x: &[f64]) -> f64 {
    -(sq((x[0] - 80.0) / 20.0) + sq((x[1] - 0.5) / 0.4) + sq(x[2] - 0.25))
}

/// A column-major R matrix, as rows.
fn rows(col_major: &[f64], nrow: usize) -> Vec<Vec<f64>> {
    let ncol = col_major.len() / nrow;
    (0..nrow)
        .map(|i| (0..ncol).map(|j| col_major[i + j * nrow]).collect())
        .collect()
}

#[test]
#[allow(clippy::cast_possible_truncation, clippy::cast_sign_loss)]
fn ls_selection_matches_gareal_ls_selection_rcpp() {
    let v = r_values();
    for name in ["f40", "f100", "f40equal", "f250"] {
        let f = r(&v, &format!("lssel_{name}_fitness"));
        let mut rng = RRng::new(2024);
        let sel: Vec<f64> = ls_selection(&mut rng, &f)
            .iter()
            .map(|&i| (i + 1) as f64)
            .collect();
        assert_eq!(sel, r(&v, &format!("lssel_{name}_rows")), "{name}");
        assert_eq!(
            vec![rng.unif_rand()],
            r(&v, &format!("lssel_{name}_after")),
            "{name}"
        );
    }
}

#[test]
fn population_crossover_mutation_match_ga_rcpp_operators() {
    let v = r_values();
    let lower = [35.0, 0.01, 0.0, 0.0, 0.0];
    let upper = [105.0, 1.0, 1.0, 1.0, 1.0];
    // ga(seed = 1, popSize = 10, maxiter = 1)@population
    let mut rng = RRng::new(1);
    rng.skip_norm_rand(10);
    let pop = population(&mut rng, 10, &lower, &upper);
    assert_eq!(pop, rows(&r(&v, "op_population"), 10));

    let mut rng = RRng::new(99);
    assert_eq!(
        population(&mut rng, 10, &lower, &upper),
        rows(&r(&v, "op_population_rcpp"), 10)
    );
    let (c1, c2) = la_crossover(&mut rng, &pop[2], &pop[6]);
    assert_eq!(vec![c1, c2], rows(&r(&v, "op_crossover_3_7"), 2));
    let mutated: Vec<f64> = pop
        .iter()
        .flat_map(|p| ra_mutation(&mut rng, p, &lower, &upper))
        .collect();
    assert_eq!(bits(&mutated), bits(&r(&v, "op_mutation")));
    assert_eq!(vec![rng.unif_rand()], r(&v, "op_after"));
}

#[test]
#[allow(clippy::cast_precision_loss)]
fn ga_runs_match_r_draw_for_draw() {
    let v = r_values();
    let runs: [(&str, Fitness, GaArgs); 4] = [
        (
            "ex5",
            fit_tie5,
            GaArgs {
                lower: vec![70.0, 0.25, 0.0, 0.0, 0.0],
                upper: vec![90.0, 0.7, 1.0, 1.0, 1.0],
                pop_size: 40,
                maxiter: 50,
                run: 20,
                pmutation: 0.1,
                seed: 1111,
            },
        ),
        (
            "def3",
            fit_tie3,
            GaArgs {
                lower: vec![35.0, 0.01, 0.0],
                upper: vec![105.0, 1.0, 1.0],
                pop_size: 100,
                maxiter: 200,
                run: 50,
                pmutation: 0.1,
                seed: 1,
            },
        ),
        (
            "smooth3",
            fit_smooth3,
            GaArgs {
                lower: vec![35.0, 0.01, 0.0],
                upper: vec![105.0, 1.0, 1.0],
                pop_size: 100,
                maxiter: 200,
                run: 50,
                pmutation: 0.1,
                seed: 7,
            },
        ),
        (
            "boot3",
            fit_tie3,
            GaArgs {
                lower: vec![35.0, 0.01, 0.0],
                upper: vec![105.0, 1.0, 1.0],
                pop_size: 60,
                maxiter: 50,
                run: 10,
                pmutation: 0.2,
                seed: 31,
            },
        ),
    ];
    for (name, fitness, args) in &runs {
        let out = ga(*fitness, args);
        let key = |k: &str| format!("ga_{name}_{k}");
        assert_eq!(vec![out.iter as f64], r(&v, &key("iter")), "{name} iter");
        assert_eq!(
            out.summary_max,
            r(&v, &key("summary_max")),
            "{name} summary"
        );
        assert_eq!(
            bits(&out.fitness),
            bits(&r(&v, &key("fitness"))),
            "{name} fitness"
        );
        let pop: Vec<f64> = (0..args.lower.len())
            .flat_map(|j| out.population.iter().map(move |row| row[j]))
            .collect();
        assert_eq!(
            bits(&pop),
            bits(&r(&v, &key("population"))),
            "{name} population"
        );
        assert_eq!(
            bits(&[out.fitness_value]),
            bits(&r(&v, &key("fitnessValue"))),
            "{name}"
        );
        let sol: Vec<f64> = out.solution.concat();
        assert_eq!(
            bits(&sol),
            bits(&r(&v, &key("solution"))),
            "{name} solution"
        );
        assert_eq!(
            out.state,
            r_state(&v, &key("state")),
            "{name} generator state"
        );
    }
}
