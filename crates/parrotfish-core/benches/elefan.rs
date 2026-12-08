//! Benchmarks of ELEFAN's steps on `alba`, `synLFQ4` and `synLFQ5`: `lfqRestructure`, the score
//! (`lfqFitCurves`), `ELEFAN_GA` and `ELEFAN`'s response surface. Local only, not in CI (#14):
//!
//! ```sh
//! cargo bench -p parrotfish-core                     # sequential
//! cargo bench -p parrotfish-core --features parallel # ELEFAN_GA and ELEFAN on rayon's pool
//! ```
//!
//! Each benchmark is a call of a reference case (or the same arguments), so the R timings of
//! `reference/r/bench.R` time the same calls (TECHNICAL.md, "Performance").

#![allow(missing_docs)]

use std::hint::black_box;

use parrotfish_core::LfqData;
use parrotfish_core::elefan::{
    ElefanGaOptions, ElefanOptions, FitCurvesData, FitCurvesOptions, GrowthParams,
    PartialGrowthParams, RestructureOptions, elefan, elefan_ga, lfq_restructure,
};
use parrotfish_core::ga::NoMonitor;

fn main() {
    divan::main();
}

/// The data sets, as the reference cases pass them to R.
#[derive(Debug, Clone, Copy)]
enum Data {
    Alba,
    SynLfq4,
    SynLfq5,
}

const DATA: [Data; 3] = [Data::Alba, Data::SynLfq4, Data::SynLfq5];

impl Data {
    fn lfq(self) -> LfqData {
        LfqData::from_csv_str(match self {
            Data::Alba => {
                include_str!("../../../reference/output/fitcurves/fitcurves_alba_bulk/input.csv")
            }
            Data::SynLfq4 => {
                include_str!("../../../reference/output/fitcurves/fitcurves_synLFQ4_bulk/input.csv")
            }
            Data::SynLfq5 => {
                include_str!("../../../reference/output/fitcurves/fitcurves_synLFQ5_bulk/input.csv")
            }
        })
        .expect("reference input")
    }

    /// The `MA` of the `fitcurves_*_bulk` cases.
    fn ma(self) -> usize {
        match self {
            Data::Alba => 7,
            Data::SynLfq4 | Data::SynLfq5 => 11,
        }
    }

    /// The 50 random parameter sets of the `fitcurves_*_bulk` cases.
    fn par_sets(self) -> Vec<GrowthParams> {
        let csv = match self {
            Data::Alba => {
                include_str!("../../../reference/output/fitcurves/fitcurves_alba_bulk/par.csv")
            }
            Data::SynLfq4 => {
                include_str!("../../../reference/output/fitcurves/fitcurves_synLFQ4_bulk/par.csv")
            }
            Data::SynLfq5 => {
                include_str!("../../../reference/output/fitcurves/fitcurves_synLFQ5_bulk/par.csv")
            }
        };
        csv.lines()
            .skip(1)
            .map(|line| {
                let v: Vec<f64> = line
                    .split(',')
                    .map(|x| x.parse().expect("number"))
                    .collect();
                GrowthParams {
                    linf: v[0],
                    k: v[1],
                    t_anchor: v[2],
                    c: v[3],
                    ts: v[4],
                }
            })
            .collect()
    }

    /// The arguments of `args.csv` of an `elefan` case: `name -> values`.
    fn elefan_args(self) -> Vec<(String, f64)> {
        let csv = match self {
            Data::Alba => {
                include_str!("../../../reference/output/elefan/elefan_example_optimise/args.csv")
            }
            Data::SynLfq4 => {
                include_str!("../../../reference/output/elefan/elefan_seasonal/args.csv")
            }
            Data::SynLfq5 => {
                include_str!("../../../reference/output/elefan/elefan_default_k/args.csv")
            }
        };
        csv.lines()
            .skip(1)
            .map(|line| {
                let (name, value) = line.split_once(',').expect("name,value");
                (name.to_owned(), value.parse().expect("number"))
            })
            .collect()
    }

    /// `ELEFAN`: `elefan_example_optimise` (alba, 10 x 20 cells), `elefan_seasonal` (synLFQ4,
    /// 3 x 3 seasonal cells), `elefan_default_k` (synLFQ5, a K-scan of the default 100 `K`).
    fn elefan_options(self) -> ElefanOptions {
        let args = self.elefan_args();
        let values = |name: &str| -> Vec<f64> {
            args.iter()
                .filter(|(n, _)| n == name)
                .map(|&(_, v)| v)
                .collect()
        };
        let one = |name: &str| values(name).first().copied();
        let ma = match self {
            Data::Alba => 5,
            Data::SynLfq4 | Data::SynLfq5 => 11,
        };
        let linf_range = values("Linf_range");
        let k_range = values("K_range");
        ElefanOptions {
            linf_fix: one("Linf_fix"),
            linf_range: (!linf_range.is_empty()).then_some(linf_range),
            k_range: (!k_range.is_empty()).then_some(k_range),
            c: one("C").unwrap_or(0.0),
            ts: one("ts").unwrap_or(0.0),
            restructure: RestructureOptions {
                ma,
                addl_sqrt: false,
            },
            ..ElefanOptions::default()
        }
    }

    /// `ELEFAN_GA`: `elefan_ga_defaults_alba` (seed 1), `elefan_ga_example` (synLFQ4,
    /// seasonalised, popSize 40, maxiter 50, seed 1111), `elefan_ga_defaults_synLFQ5` (seed 2024).
    fn elefan_ga(self) -> (ElefanGaOptions, i32) {
        match self {
            Data::Alba => (ElefanGaOptions::default(), 1),
            Data::SynLfq4 => {
                let bounds = |linf, k, t_anchor, c, ts| PartialGrowthParams {
                    linf: Some(linf),
                    k: Some(k),
                    t_anchor: Some(t_anchor),
                    c: Some(c),
                    ts: Some(ts),
                };
                let options = ElefanGaOptions {
                    seasonalised: true,
                    low_par: bounds(70.0, 0.25, 0.0, 0.0, 0.0),
                    up_par: bounds(90.0, 0.7, 1.0, 1.0, 1.0),
                    pop_size: 40,
                    maxiter: 50,
                    run: 20,
                    ma: 11,
                    ..ElefanGaOptions::default()
                };
                (options, 1111)
            }
            Data::SynLfq5 => (ElefanGaOptions::default(), 2024),
        }
    }
}

#[divan::bench(args = DATA)]
fn restructure(bencher: divan::Bencher, data: Data) {
    let lfq = data.lfq();
    let options = RestructureOptions {
        ma: data.ma(),
        addl_sqrt: false,
    };
    bencher.bench_local(|| lfq_restructure(black_box(&lfq), options).expect("restructure"));
}

/// `FitCurvesData::new`: what a fit computes once from the data.
#[divan::bench(args = DATA)]
fn fit_curves_data(bencher: divan::Bencher, data: Data) {
    let lfq = data.lfq();
    let restructured = lfq_restructure(
        &lfq,
        RestructureOptions {
            ma: data.ma(),
            addl_sqrt: false,
        },
    )
    .expect("restructure");
    bencher.bench_local(|| FitCurvesData::new(black_box(&lfq), &restructured).expect("data"));
}

/// The score of the 50 parameter sets of `fitcurves_*_bulk` with `FitCurvesData::fit`: the
/// time per set is the time shown divided by 50.
#[divan::bench(args = DATA)]
fn fit_50(bencher: divan::Bencher, data: Data) {
    let lfq = data.lfq();
    let restructured = lfq_restructure(
        &lfq,
        RestructureOptions {
            ma: data.ma(),
            addl_sqrt: false,
        },
    )
    .expect("restructure");
    let fit_data = FitCurvesData::new(&lfq, &restructured).expect("data");
    let pars = data.par_sets();
    bencher.bench_local(|| {
        pars.iter()
            .map(|par| {
                fit_data
                    .fit(black_box(par), FitCurvesOptions::default())
                    .expect("fit")
                    .fesp
            })
            .sum::<f64>()
    });
}

#[divan::bench(args = DATA, sample_count = 10, sample_size = 1)]
fn elefan_ga_run(bencher: divan::Bencher, data: Data) {
    let lfq = data.lfq();
    let (options, seed) = data.elefan_ga();
    bencher.bench_local(|| {
        elefan_ga(black_box(&lfq), &options, seed, &mut NoMonitor).expect("elefan_ga")
    });
}

#[divan::bench(args = DATA, sample_count = 10, sample_size = 1)]
fn elefan_rsa(bencher: divan::Bencher, data: Data) {
    let lfq = data.lfq();
    let options = data.elefan_options();
    bencher.bench_local(|| elefan(black_box(&lfq), &options).expect("elefan"));
}

/// The same 50 parameter sets with `FitCurvesData::score`, the optimisers' fast path.
#[divan::bench(args = DATA)]
fn score_50(bencher: divan::Bencher, data: Data) {
    let lfq = data.lfq();
    let restructured = lfq_restructure(
        &lfq,
        RestructureOptions {
            ma: data.ma(),
            addl_sqrt: false,
        },
    )
    .expect("restructure");
    let fit_data = FitCurvesData::new(&lfq, &restructured).expect("data");
    let pars = data.par_sets();
    bencher.bench_local(|| {
        pars.iter()
            .map(|par| {
                fit_data
                    .score(black_box(par), FitCurvesOptions::default())
                    .expect("score")
                    .fesp
            })
            .sum::<f64>()
    });
}
