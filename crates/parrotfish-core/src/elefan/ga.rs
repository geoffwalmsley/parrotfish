//! `ELEFAN_GA`: growth parameters by maximising ELEFAN's score with a genetic algorithm
//! (TropFishR's `R/ELEFAN_GA.R`, lines 165-319 at the pinned commit).
//!
//! The genetic algorithm is GA 3.2.5's `ga()` ([`crate::ga`]), matched to R draw for draw
//! (#10, option C): with the same data, settings and seed, [`elefan_ga`] returns TropFishR's
//! estimates bit for bit.

use crate::elefan::{
    FitCurvesData, FitCurvesOptions, GrowthParams, RestructureOptions, Restructured,
    lfq_restructure,
};
use crate::error::Result;
use crate::ga::{self, Ga, GaMonitor, GaOptions};
use crate::lfq::LfqData;
use crate::par::Evaluation;
use crate::rrandom::RRng;

/// Some of the growth parameters: an R `list(Linf = , K = , ...)` that may leave any of them
/// out, as `ELEFAN_GA`'s `low_par` and `up_par`.
#[derive(Debug, Clone, Copy, Default, PartialEq)]
pub struct PartialGrowthParams {
    /// `Linf`.
    pub linf: Option<f64>,
    /// `K`.
    pub k: Option<f64>,
    /// `t_anchor`.
    pub t_anchor: Option<f64>,
    /// `C`.
    pub c: Option<f64>,
    /// `ts`.
    pub ts: Option<f64>,
}

/// The arguments of `ELEFAN_GA`, with TropFishR's defaults. The seed is an argument of
/// [`elefan_ga`] of its own.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ElefanGaOptions {
    /// `seasonalised`: fit the seasonalised VBGF (`C` and `ts` as well). Default `false`.
    pub seasonalised: bool,
    /// `low_par`: the lower bounds; a parameter left out takes the default: `Linf` half the
    /// last mid-length, `K` 0.01, `t_anchor`, `C` and `ts` 0.
    pub low_par: PartialGrowthParams,
    /// `up_par`: the upper bounds; a parameter left out takes the default: `Linf` 1.5 times the
    /// last mid-length, `K`, `t_anchor`, `C` and `ts` 1.
    pub up_par: PartialGrowthParams,
    /// `popSize`: default 100.
    pub pop_size: usize,
    /// `maxiter`: default 200.
    pub maxiter: usize,
    /// `run`: default 50.
    pub run: usize,
    /// `pmutation`: default 0.1.
    pub pmutation: f64,
    /// `pcrossover`: default 0.8.
    pub pcrossover: f64,
    /// `elitism`: default `None`, `max(1, round(popSize*0.05))` with R's rounding
    /// ([`ga::default_elitism`]).
    pub elitism: Option<usize>,
    /// `MA`: default 5.
    pub ma: usize,
    /// `addl.sqrt`: default `false`.
    pub addl_sqrt: bool,
    /// `agemax`: default `None`, computed from `Linf` and `K` for each parameter set.
    pub agemax: Option<f64>,
    /// `flagging.out`: default `true`.
    pub flagging_out: bool,
}

impl Default for ElefanGaOptions {
    fn default() -> Self {
        Self {
            seasonalised: false,
            low_par: PartialGrowthParams::default(),
            up_par: PartialGrowthParams::default(),
            pop_size: 100,
            maxiter: 200,
            run: 50,
            pmutation: 0.1,
            pcrossover: 0.8,
            elitism: None,
            ma: 5,
            addl_sqrt: false,
            agemax: None,
            flagging_out: true,
        }
    }
}

impl ElefanGaOptions {
    /// The settings `ELEFAN_GA` passes to `ga()` (`maxFitness` stays GA's default).
    #[must_use]
    pub fn ga_options(&self) -> GaOptions {
        GaOptions {
            pop_size: self.pop_size,
            maxiter: self.maxiter,
            run: self.run,
            pcrossover: self.pcrossover,
            pmutation: self.pmutation,
            elitism: self.elitism,
            max_fitness: f64::INFINITY,
        }
    }

    /// The bounds `ga()` searches (`min` and `max` in `ELEFAN_GA`, lines 185-231 and 254-255
    /// or 271-272): `Linf`, `K`, `t_anchor`, then `C` and `ts` when seasonalised. A bound left
    /// out takes its default; the default `Linf` bounds are 0.5 and 1.5 times the **last**
    /// mid-length (`classes[n_classes]`).
    #[must_use]
    pub fn bounds(&self, mid_lengths: &[f64]) -> (Vec<f64>, Vec<f64>) {
        // Linf_est <- classes[n_classes]
        let linf_est = mid_lengths.last().copied().unwrap_or(f64::NAN);
        let (lo, up) = (&self.low_par, &self.up_par);
        let mut lower = vec![
            lo.linf.unwrap_or(linf_est * 0.5),
            lo.k.unwrap_or(0.01),
            lo.t_anchor.unwrap_or(0.0),
        ];
        let mut upper = vec![
            up.linf.unwrap_or(linf_est * 1.5),
            up.k.unwrap_or(1.0),
            up.t_anchor.unwrap_or(1.0),
        ];
        if self.seasonalised {
            lower.extend([lo.c.unwrap_or(0.0), lo.ts.unwrap_or(0.0)]);
            upper.extend([up.c.unwrap_or(1.0), up.ts.unwrap_or(1.0)]);
        }
        (lower, upper)
    }
}

/// What `ELEFAN_GA` returns: the estimates, with what it adds to the `lfq` list, and the
/// genetic algorithm's run.
#[derive(Debug, Clone, PartialEq)]
pub struct ElefanGa {
    /// `par`: `Linf`, `K`, `t_anchor`, and `C` and `ts` when seasonalised (0 otherwise): the
    /// first solution of the last generation (`fit@solution[1,]`).
    pub par: GrowthParams,
    /// Whether `C` and `ts` were fitted (`seasonalised`).
    pub seasonalised: bool,
    /// `par$phiL`: `log10(K) + 2 * log10(Linf)`.
    pub phi_l: f64,
    /// `Rn_max` (also `fESP`): the best fitness of the last generation (`fit@fitnessValue`).
    pub rn_max: f64,
    /// `ncohort`: from `lfqFitCurves` at `par`.
    pub ncohort: usize,
    /// `agemax`: from `lfqFitCurves` at `par`.
    pub agemax: f64,
    /// The seed the run started from (`seed`): `Some` from [`elefan_ga`]; `None` from
    /// [`elefan_ga_with_rng`], which continues a generator, as R's `seed = NULL` does.
    pub seed: Option<i32>,
    /// The lower bounds searched, in the order of `par` (`Linf`, `K`, `t_anchor`, `C`, `ts`).
    pub lower: Vec<f64>,
    /// The upper bounds searched.
    pub upper: Vec<f64>,
    /// `rcounts`, `peaks_mat` and `ASP`: the restructured data scored.
    pub restructured: Restructured,
    /// The genetic algorithm's run (R's `ga` object): the best and mean fitness of each
    /// generation, the solutions, the last population.
    pub ga: Ga,
}

/// TropFishR's `ELEFAN_GA(lfq, ..., seed = seed)`, with `parallel = FALSE`, without plots
/// (`plot`, `plot.score`). `monitor` sees each generation and can stop the run
/// ([`ga::GaMonitor`]; [`ga::NoMonitor`] for none).
///
/// The steps, with the lines of `R/ELEFAN_GA.R`:
/// 1. The bounds (185-231): [`ElefanGaOptions::bounds`].
/// 2. `lfqRestructure(lfq, MA, addl.sqrt)` (234).
/// 3. `GA::ga()` (253-291) maximising `lfqFitCurves(lfq, par = list(Linf = par[1], K =
///    par[2], t_anchor = par[3], C = par[4], ts = par[5]))$fESP` (`sofun`, seasonalised) or
///    the same with `C = 0, ts = 0` (`fun`), with `seed`.
/// 4. `par` is the first solution (268 or 289); `lfqFitCurves` at `par` gives `ncohort` and
///    `agemax` (298-301); `phiL` (304); `Rn_max` is `ga()`'s best fitness (312).
///
/// R's `seed = NULL` seeds from the clock and cannot be reproduced; here the seed is required,
/// and a caller without one draws it ([`crate::rrandom::seed_from_random_bits`]) and reports
/// it, as [`ElefanGa::seed`] does.
///
/// # Errors
/// As R stops: `lfqRestructure`'s errors, `ga()`'s checks of its settings
/// ([`crate::Error::InvalidGaSetting`]), an invalid seed ([`crate::Error::InvalidSeed`]), and
/// `lfqFitCurves`'s errors at a parameter set (as with a `K` bound of 0); and
/// [`crate::Error::NoFitness`] for data without positive peaks.
pub fn elefan_ga<M>(
    lfq: &LfqData,
    options: &ElefanGaOptions,
    seed: i32,
    monitor: &mut M,
) -> Result<ElefanGa>
where
    M: GaMonitor + ?Sized,
{
    run(
        lfq,
        options,
        Seed::Set(seed),
        Evaluation::default(),
        monitor,
    )
}

/// `ELEFAN_GA(lfq, ..., seed = NULL)` after the generator has been set: the run continues
/// `rng`'s stream, as `ELEFAN_GA_boot` runs `ELEFAN_GA` on each resample after
/// `set.seed(seed + x)` and `lfqResample`. Otherwise [`elefan_ga`]; [`ElefanGa::seed`] is
/// `None`, and `rng` is left where R's generator is after the call.
///
/// # Errors
/// As [`elefan_ga`], apart from the seed.
pub fn elefan_ga_with_rng<M>(
    lfq: &LfqData,
    options: &ElefanGaOptions,
    rng: &mut RRng,
    monitor: &mut M,
) -> Result<ElefanGa>
where
    M: GaMonitor + ?Sized,
{
    run(
        lfq,
        options,
        Seed::Continue(rng),
        Evaluation::default(),
        monitor,
    )
}

/// `ga()`'s `seed`: set the generator, or continue one (`NULL`).
enum Seed<'a> {
    Set(i32),
    Continue(&'a mut RRng),
}

fn run<M>(
    lfq: &LfqData,
    options: &ElefanGaOptions,
    seed: Seed<'_>,
    evaluation: Evaluation,
    monitor: &mut M,
) -> Result<ElefanGa>
where
    M: GaMonitor + ?Sized,
{
    let (lower, upper) = options.bounds(lfq.mid_lengths());

    // lfq <- lfqRestructure(lfq, MA = MA, addl.sqrt = addl.sqrt)
    let restructured = lfq_restructure(
        lfq,
        RestructureOptions {
            ma: options.ma,
            addl_sqrt: options.addl_sqrt,
        },
    )?;
    let data = FitCurvesData::new(lfq, &restructured)?;
    let fit_options = FitCurvesOptions {
        agemax: options.agemax,
        flagging_out: options.flagging_out,
    };
    let seasonalised = options.seasonalised;
    // sofun (seasonalised) and fun: par[1], par[2], par[3], and par[4], par[5] or C = 0, ts = 0
    let growth = |x: &[f64]| {
        if seasonalised {
            GrowthParams {
                linf: x[0],
                k: x[1],
                t_anchor: x[2],
                c: x[3],
                ts: x[4],
            }
        } else {
            GrowthParams::new(x[0], x[1], x[2])
        }
    };
    // lfqFitCurves(...)$fESP: FitCurvesData::score gives fit's fESP bit for bit, faster
    let fitness = |x: &[f64]| Ok(data.score(&growth(x), fit_options)?.fesp);

    // ga() checks its settings before set.seed(seed)
    let ga_options = options.ga_options();
    ga_options.check(&lower, &upper)?;
    let mut own_rng;
    let (rng, seed) = match seed {
        Seed::Set(seed) => {
            own_rng = RRng::set_seed(seed)?;
            (&mut own_rng, Some(seed))
        }
        Seed::Continue(rng) => (rng, None),
    };
    // ga::ga, or ga::ga_parallel: each generation's fitness on rayon's pool, the same results
    let fit = match evaluation {
        Evaluation::Sequential => ga::ga(fitness, &lower, &upper, &ga_options, rng, monitor)?,
        Evaluation::Parallel => {
            ga::ga_parallel(fitness, &lower, &upper, &ga_options, rng, monitor)?
        }
    };

    // pars <- as.list(fit@solution[1,])
    let solution: Vec<f64> = fit.solution.row(0).to_vec();
    let par = growth(&solution);
    // final_res <- lfqFitCurves(lfq, par = pars, flagging.out, agemax)
    let final_res = data.fit(&par, fit_options)?;
    // phiL <- log10(pars$K) + 2 * log10(pars$Linf)
    let phi_l = par.k.log10() + 2.0 * par.linf.log10();

    Ok(ElefanGa {
        par,
        seasonalised,
        phi_l,
        rn_max: fit.fitness_value,
        ncohort: final_res.ncohort(),
        agemax: final_res.agemax,
        seed,
        lower,
        upper,
        restructured,
        ga: fit,
    })
}

#[cfg(test)]
mod tests {
    #![allow(clippy::float_cmp)]

    use std::ops::ControlFlow;

    use super::*;
    use crate::Error;
    use crate::ga::{GaGeneration, GaStop, NoMonitor};

    const MOCK: &str = "length,2024-01-15,2024-02-15,2024-03-15,2024-04-15\n\
        10.5,1,0,0,0\n11.5,6,1,0,0\n12.5,2,5,1,0\n13.5,0,2,6,1\n14.5,1,0,2,5\n\
        15.5,3,1,0,2\n16.5,6,3,1,0\n17.5,2,6,3,1\n18.5,0,2,5,4\n19.5,1,0,1,3\n";

    #[test]
    fn default_bounds_come_from_the_last_mid_length() {
        let mids = [10.5, 11.5, 30.0];
        let (lower, upper) = ElefanGaOptions::default().bounds(&mids);
        assert_eq!(lower, [15.0, 0.01, 0.0]);
        assert_eq!(upper, [45.0, 1.0, 1.0]);
        let o = ElefanGaOptions {
            seasonalised: true,
            low_par: PartialGrowthParams {
                linf: Some(20.0),
                ts: Some(0.5),
                ..PartialGrowthParams::default()
            },
            up_par: PartialGrowthParams {
                k: Some(2.0),
                ts: Some(0.5),
                ..PartialGrowthParams::default()
            },
            ..ElefanGaOptions::default()
        };
        let (lower, upper) = o.bounds(&mids);
        assert_eq!(lower, [20.0, 0.01, 0.0, 0.0, 0.5]);
        assert_eq!(upper, [45.0, 2.0, 1.0, 1.0, 0.5]);
    }

    #[test]
    fn defaults_are_tropfishr_s() {
        let o = ElefanGaOptions::default();
        assert_eq!((o.pop_size, o.maxiter, o.run, o.ma), (100, 200, 50, 5));
        assert_eq!((o.pmutation, o.pcrossover), (0.1, 0.8));
        assert_eq!(o.ga_options().elitism(), 5);
        assert!(o.flagging_out && !o.addl_sqrt && !o.seasonalised);
        let o = ElefanGaOptions { pop_size: 50, ..o };
        assert_eq!(o.ga_options().elitism(), 2); // round(2.5) = 2
    }

    #[test]
    fn fits_the_mock_data_and_reports_its_seed() {
        let lfq = LfqData::from_csv_str(MOCK).unwrap();
        let o = ElefanGaOptions {
            pop_size: 20,
            maxiter: 10,
            run: 5,
            ma: 3,
            ..ElefanGaOptions::default()
        };
        let mut generations = 0;
        let mut monitor = |g: &GaGeneration<'_>| {
            generations = g.iter;
            assert!(g.summary.max >= g.summary.mean);
            ControlFlow::Continue(())
        };
        let r = elefan_ga(&lfq, &o, 2024, &mut monitor).unwrap();
        assert_eq!(r.seed, Some(2024));
        // seed = s is set.seed(s), then seed = NULL
        let mut rng = RRng::set_seed(2024).unwrap();
        let continued = elefan_ga_with_rng(&lfq, &o, &mut rng, &mut NoMonitor).unwrap();
        assert_eq!(continued.seed, None);
        assert_eq!(
            ElefanGa {
                seed: Some(2024),
                ..continued
            },
            r
        );
        assert_eq!(generations, r.ga.iter);
        assert_eq!(r.ga.summary.len(), r.ga.iter);
        assert!(matches!(r.ga.stop, GaStop::Run | GaStop::MaxIter));
        assert_eq!(r.rn_max, r.ga.fitness_value);
        assert_eq!(r.rn_max, r.ga.summary.last().unwrap().max);
        assert!((r.lower[0]..=r.upper[0]).contains(&r.par.linf));
        assert_eq!((r.par.c, r.par.ts), (0.0, 0.0));
        assert_eq!(r.phi_l, r.par.k.log10() + 2.0 * r.par.linf.log10());
        // the same seed gives the same run
        let again = elefan_ga(&lfq, &o, 2024, &mut NoMonitor).unwrap();
        assert_eq!(again, r);
    }

    #[test]
    fn stops_where_r_stops() {
        let lfq = LfqData::from_csv_str(MOCK).unwrap();
        let o = ElefanGaOptions {
            ma: 3,
            ..ElefanGaOptions::default()
        };
        // lfqRestructure stops before ga() checks its settings
        assert_eq!(
            elefan_ga(
                &lfq,
                &ElefanGaOptions {
                    ma: 4,
                    maxiter: 0,
                    ..o
                },
                1,
                &mut NoMonitor
            ),
            Err(Error::InvalidMovingAverage(4))
        );
        // ga() checks its settings before set.seed()
        assert!(matches!(
            elefan_ga(
                &lfq,
                &ElefanGaOptions { maxiter: 0, ..o },
                i32::MIN,
                &mut NoMonitor
            ),
            Err(Error::InvalidGaSetting(_))
        ));
        assert_eq!(
            elefan_ga(&lfq, &o, i32::MIN, &mut NoMonitor),
            Err(Error::InvalidSeed(i32::MIN))
        );
        // K = 0 gives an infinite agemax: lfqFitCurves stops at the first individual drawn
        // with it (runif(0, 0) is 0)
        let k0 = ElefanGaOptions {
            low_par: PartialGrowthParams {
                k: Some(0.0),
                ..PartialGrowthParams::default()
            },
            up_par: PartialGrowthParams {
                k: Some(0.0),
                ..PartialGrowthParams::default()
            },
            ..o
        };
        assert!(matches!(
            elefan_ga(&lfq, &k0, 1, &mut NoMonitor),
            Err(Error::InvalidCohortCount { .. })
        ));
    }

    #[test]
    fn data_without_peaks_has_no_fitness() {
        // one count per sample: every score is 0, so ASP = 0 and fESP is NaN
        let lfq =
            LfqData::from_csv_str("length,2024-01-15,2024-02-15\n10.5,1,0\n11.5,0,0\n12.5,0,3\n")
                .unwrap();
        let o = ElefanGaOptions {
            ma: 3,
            pop_size: 10,
            ..ElefanGaOptions::default()
        };
        assert_eq!(
            elefan_ga(&lfq, &o, 1, &mut NoMonitor),
            Err(Error::NoFitness { iter: 1 })
        );
    }

    #[test]
    fn parallel_evaluation_is_sequential_bit_for_bit() {
        // ELEFAN_GA's example (synLFQ4, seasonalised) and its defaults on alba, shortened: the
        // whole result, and every generation the monitor sees, the same with ga::ga_parallel
        // (rayon's pool with the parallel feature) as with ga::ga
        let synlfq4 = LfqData::from_csv_str(include_str!(
            "../../../../reference/output/elefan_ga/elefan_ga_example/input.csv"
        ))
        .unwrap();
        let alba = LfqData::from_csv_str(include_str!(
            "../../../../reference/output/elefan_ga/elefan_ga_defaults_alba/input.csv"
        ))
        .unwrap();
        let bounds = |linf, k, t_anchor, c, ts| PartialGrowthParams {
            linf: Some(linf),
            k: Some(k),
            t_anchor: Some(t_anchor),
            c: Some(c),
            ts: Some(ts),
        };
        let example = ElefanGaOptions {
            seasonalised: true,
            low_par: bounds(70.0, 0.25, 0.0, 0.0, 0.0),
            up_par: bounds(90.0, 0.7, 1.0, 1.0, 1.0),
            pop_size: 40,
            maxiter: 15,
            run: 20,
            ma: 11,
            ..ElefanGaOptions::default()
        };
        let defaults = ElefanGaOptions {
            maxiter: 15,
            ..ElefanGaOptions::default()
        };
        for (lfq, options, seed) in [(&synlfq4, example, 1111), (&alba, defaults, 1)] {
            let run_with = |evaluation| {
                let mut generations = Vec::new();
                let fit = run(
                    lfq,
                    &options,
                    Seed::Set(seed),
                    evaluation,
                    &mut |g: &crate::ga::GaGeneration<'_>| {
                        generations.push(format!("{:?} {:?}", g.summary, g.fitness));
                        ControlFlow::Continue(())
                    },
                )
                .unwrap();
                (format!("{fit:?}"), generations)
            };
            assert_eq!(
                run_with(Evaluation::Sequential),
                run_with(Evaluation::Parallel)
            );
        }
    }
}
