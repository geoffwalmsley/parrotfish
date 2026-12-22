# parrotfish

Length-based fish stock assessment for data-poor fisheries: a Rust port of the R package
[TropFishR](https://github.com/tokami/TropFishR), for use from Rust, Python and the browser. It
starts with ELEFAN (Electronic LEngth Frequency ANalysis), which estimates growth parameters from
length-frequency data.

Like its namesake, it parrots: every function is tested against TropFishR's own output, and so far
the results are identical to the last bit.

- `crates/parrotfish-core`: the methods, in pure Rust.
- `crates/parrotfish-py`: the `parrotfish` Python package (PyO3, built with maturin).
- `crates/parrotfish-wasm`: WebAssembly bindings for a web app that runs entirely in the browser.
- `web/`: that web app (Vite, React, TypeScript, Tailwind, Plotly.js); its design is `DESIGN.md`.

The R package's output at a pinned commit is kept in `reference/`; `TECHNICAL.md` describes the
code and lists every difference from R.

## Install

The Python package: `pip install parrotfish` (Python 3.10 or later, on Linux, macOS and Windows).
The web app needs no installing: <https://parrotfish.app>. `CHANGELOG.md` says what each
version has.

## Status

| Phase | Scope | State |
| --- | --- | --- |
| 1 | Data model, wide CSV input, `lfqRestructure` | Done: matches R on all 18 reference cases |
| 2 | Seasonal VBGF, `lfqFitCurves` score, GA/SA optimisation | VBGF, `lfqFitCurves`, `ELEFAN_GA`, `ELEFAN` and `ELEFAN_SA` done, matching R on every reference case (`ELEFAN_SA` also by outcome over 60 R runs) |
| 3 | Python and WebAssembly APIs | Python and JavaScript: `LfqData`, `lfqCreate`, `lfqModify`, `VBGF`, `lfqRestructure`, `lfqFitCurves`, `ELEFAN`, `ELEFAN_GA`, `ELEFAN_SA`, `M_empirical`, `catchCurve`, `Z_BevertonHolt`, `powell_wetherall`, `select_ogive`, `VPA`, `lfqRaise` and `predict_mod` (`ypr` and `ThompBell`), and the bootstrap (`lfqResample`, `ELEFAN_GA_boot`, `ELEFAN_SA_boot`, `bootSummary`, `catchCurve(boot = )`, `VPA(boot = )`, `predict_mod(boot = )`), matching R on their reference cases; in JavaScript with a Web Worker for fitting |
| 4 | Web app (Vite, React, Plotly) | The scaffold (#21): the themes and design tokens, the app bar, the workspace's frame, the WebAssembly package and its worker, the Plotly theme; the load page (#22): CSV upload with drag and drop, the examples, the data check; the workspace's plot of the restructured data with entered growth curves (#23); the `ELEFAN_GA` fit in the browser, with its progress, Stop, estimates, exports and the R and Python calls that give the same estimates (#24); `ELEFAN_SA` in the same section, with its progress per temperature step, Stop and calls (#107); `ELEFAN` there too, with its grid, the score surface and the K-scan, their table and exports (#108); the landing page, with the example data sets as demos and screenshots of the app (#180) |
| Later | More of TropFishR: mortality, selectivity, VPA, yield per recruit, production models, recruitment | `M_empirical`, `catchCurve`, `Z_BevertonHolt`, `powell_wetherall`, `select_ogive`, `VPA` (with `boot` too), `lfqRaise`, `predict_mod(type = "ypr")` and the Thompson and Bell model (`predict_mod(type = "ThompBell")`, with `Lc_change` or `tc_change` and with `FM_change` alone, on R's `smooth.spline()`), with `boot` too, `Z_CPUE`, `MstochThen`, `prod_mod` and `select`, in Rust, Python and JavaScript; `stock_sim` and `recruitment` in Rust; the rest not started |

## Setup

Needs Rust (rustup installs the pinned 1.97.1 toolchain and wasm32 target from
`rust-toolchain.toml`). Python builds use [uv](https://docs.astral.sh/uv/); WebAssembly builds
use [wasm-pack](https://github.com/wasm-bindgen/wasm-pack) 0.15.1, and their tests Node.js 20 or
later. Regenerating the R reference outputs needs Docker; running the tests does not.

```sh
cargo test --workspace                                   # unit and R parity tests
PARROTFISH_FULL_PARITY=1 cargo test --workspace          # the same, with the slow parity cases
cat .parity-summary.txt                                  # the parity summary of that run
cd crates/parrotfish-py && uvx maturin build --release   # Python wheel
cd crates/parrotfish-wasm && npm run build:web           # WebAssembly package, with its Web Worker, in pkg/
./reference/run_r_reference.sh                           # rerun TropFishR in Docker
./reference/fetch_tropfishr.sh                           # the R source, to read while porting
./reference/simulate_measurements.sh                      # simulate the lfqCreate test measurements
```

The Python package, from `crates/parrotfish-py` (uv makes `.venv` there and installs the
dev tools `uv.lock` pins; nothing is installed globally):

```sh
uv run maturin develop                       # build the module into .venv (again after Rust changes or `uv sync`)
uv run pytest                                # Python tests, R parity included (-m slow: the slow cases)
uv run ruff check && uv run ruff format --check
uv run python -m mypy.stubtest parrotfish    # the type stubs match the module
```

The WebAssembly API's tests, from `crates/parrotfish-wasm` (npm installs only TypeScript, into
`node_modules` there; nothing is installed globally):

```sh
npm ci                # TypeScript, as package-lock.json pins it
npm run build:node    # a debug build for Node.js into pkg-node/ (again after Rust changes)
npm test              # Node tests, R parity of lfqCreate, lfqModify, VBGF, lfqRestructure, lfqFitCurves, ELEFAN, ELEFAN_GA, ELEFAN_SA, M_empirical and catchCurve included
npm run test:full     # the same, with the slow ELEFAN_GA, ELEFAN_SA and bootSummary cases
npm run typecheck     # tsc checks the TypeScript types
```

The web app, from `web/` (Node.js 22.12 or later; npm installs into `node_modules` there; the
browser tests use the installed Google Chrome):

```sh
npm ci                # the dependencies, as package-lock.json pins them
npm run wasm          # the WebAssembly package for the web (again after Rust changes)
npm run dev           # the dev server (/?example=synLFQ4#/analysis opens synLFQ4 in the workspace)
npm run lint          # Biome (npm run format fixes)
npm test              # Vitest: the tokens and their contrast, the fit's settings and exports, and in Chrome axe, the package, the worker, the plots, the fit
npm run build         # tsc and vite build into dist/; npm run preview serves it
npm run screenshots   # the landing page's screenshots again, after a screen changes
```

## Example

`cargo run -p parrotfish-core --example restructure_mock` runs this
(`crates/parrotfish-core/examples/restructure_mock.rs`):

```rust
use parrotfish_core::LfqData;
use parrotfish_core::elefan::{RestructureOptions, lfq_restructure};

let lfq = LfqData::from_csv_reader(std::fs::File::open("reference/input/mock.csv")?)?;
let r = lfq_restructure(&lfq, RestructureOptions { ma: 3, addl_sqrt: false })?;
println!("ASP = {}", r.asp);   // 1.9626696832579185, as TropFishR
```

And from Python:

```python
import parrotfish
from parrotfish.elefan import restructure

lfq = parrotfish.LfqData.from_csv("reference/input/mock.csv")
# or parrotfish.LfqData(mid_lengths, dates, catch) from numpy arrays,
# or parrotfish.LfqData.from_pandas(df) for a wide DataFrame
r = restructure(lfq, ma=3)
print(r["asp"])   # 1.9626696832579185, as TropFishR
```

Individual length measurements (one row per fish, in the long CSV layout `date,length` with
an optional `frequency`) become length-frequency data with `lfq_create`, TropFishR's
`lfqCreate`, and `lfq_modify` (`lfqModify`) re-bins, subsets and aggregates it. The VBGF is in
`parrotfish.growth`:

```python
from parrotfish.growth import age_at_length, vbgf

m = parrotfish.read_measurements_csv("reference/output/lfqcreate/lfqcreate_example/measurements.csv")
# or parrotfish.lfq_create(df["length"], df["date"]) from a DataFrame's columns
lfq = parrotfish.lfq_create(**m, bin_size=0.5, length_unit="mm", aggregate_dates=True, plus_group=15.75)
print(lfq)   # LfqData(32 length classes from 0.25 to 15.75, 11 samples from 2015-10-15 to 2016-08-15)
quarterly = parrotfish.lfq_modify(lfq, bin_size=2, aggregate="quarter")   # 6 classes, 4 samples

print(vbgf({"Linf": 80, "K": 0.6, "t0": -0.1}, [1, 2, 3]))   # [38.65189324 57.30767788 67.54618957], as TropFishR
print(age_at_length({"Linf": 80, "K": 0.6, "t0": -0.1}, [40, 60]))   # [1.0552453 2.2104906]
```

Natural mortality from empirical formulas (`M_empirical`) and total mortality from a
length-converted catch curve (`catchCurve`) are in `parrotfish.mortality`. Regression points and
catch columns count from 1, as in R:

```python
import numpy as np
from parrotfish.mortality import catch_curve, catch_curve_age, m_empirical

print(m_empirical(["Then_tmax", "Pauly_Linf"], Linf=80, K_l=0.5, temp=25, tmax=30))
# {'names': ['Pauly (1980) - Length Equation', 'Then (2015) - tmax'], 'M': array([0.819, 0.217])}

# synLFQ3, as catchCurve's example; data is an LfqData or {"mid_lengths": ..., "catch": ...}
syn = "reference/output/catchcurve/catchcurve_synLFQ3_example/"
data = {"mid_lengths": np.loadtxt(syn + "midlengths.csv", skiprows=1),
        "catch": np.loadtxt(syn + "catch.csv", skiprows=1)}
cc = catch_curve(data, {"Linf": 50, "K": 0.3, "t0": 0}, reg_int=(9, 21), calc_ogive=True)
print(cc["lines"][0]["Z"], cc["ogive"]["L50"])   # 0.9847515290181467 14.609524921188221, as TropFishR
# reg_int=[(a, b), (c, d)] fits several lines, auto=True chooses the points; M=0.4 gives each line's FM
# catch_curve_age({"age": ages, "catch": catch}, reg_int=(3, 8)) takes catch at age; its ogive has
# t50 to t95 and L50 to L95 None. cc["ogive"]["warning"] is R's warning when the ogive cannot be
# estimated (its parameters are then NaN), else None
```

Total mortality from the mean length (`Z_BevertonHolt`) and from catch per unit of effort by
age (`Z_CPUE`), `Linf` and Z/K from the Powell-Wetherall plot (`powell_wetherall`), and the
gear's selection curves (`select_ogive`, in `parrotfish.selectivity`):

```python
from parrotfish.mortality import powell_wetherall, z_beverton_holt, z_cpue
from parrotfish.selectivity import select_ogive

# synLFQ2, as Z_BevertonHolt's example (catch_columns=2: the second sample)
syn2 = "reference/output/zbevertonholt/zbh_example_length/"
data2 = {"mid_lengths": np.loadtxt(syn2 + "midlengths.csv", skiprows=1),
         "catch": np.loadtxt(syn2 + "catch.csv", skiprows=1, delimiter=",")}
print(z_beverton_holt(data2, {"Linf": 100, "K": 0.3}, Lprime_tprime=47.5, catch_columns=2))
# {'Lmean': 58.89799635701275, 'Lprime': 45.0, 'Z': 0.887221494102228}, as TropFishR
pw = powell_wetherall(data, reg_int=(10, 28))   # synLFQ3, as above
print(pw["Linf_est"], pw["ZK"])   # 49.34457589781735 3.1825744780784366, as TropFishR
# synCPUE, as Z_CPUE's example: cohorts, ages and CPUE
cohort = ["1983S", "1982A", "1982S", "1981A", "1981S", "1980A"]
age, cpue = [0.64, 1.14, 1.64, 2.14, 2.64, 3.14], [182, 111, 67, 40, 24, 15]
print(z_cpue(cohort, age, cpue)["Z_mat"]["1982A"])   # [0.99  nan  nan  nan  nan], R's Z_mat column
print(z_cpue(cohort, age, cpue, method="Heincke"))   # {'Z': 0.5354233281799516}, as TropFishR
print(select_ogive({"selec_type": "trawl_ogive", "L50": 30, "L75": 35}, [25, 30, 35]))   # [0.25 0.5  0.75]
```

Selectivity from a gillnet or covered codend experiment (`select`) and Schaefer's and Fox's
surplus production models (`prod_mod`, in `parrotfish.production`):

```python
from parrotfish.production import prod_mod
from parrotfish.selectivity import select

# bream, as select's example: a covered codend of mesh size 4
bream = "reference/output/select/select_example_trawl/"
s = select(np.loadtxt(bream + "midlengths.csv", skiprows=1), "trawl_net",
           np.loadtxt(bream + "catch.csv", skiprows=1, delimiter=","), [0, 4])
print(s["L50"], s["SF"])   # 13.168332066241126 3.2920830165602815, as TropFishR
# trawl_fishery_Java, as prod_mod's example: year, Y and f
year, Y, f = np.loadtxt("reference/output/prodmod/prodmod_example/vectors.csv",
                        skiprows=1, delimiter=",", usecols=(0, 1, 2), unpack=True)
pm = prod_mod(year, Y, f=f)
print(pm["Schaefer_MSY"], pm["Fox_MSY"])   # 66.02075086850996 60.93882426962987, as TropFishR
```

Virtual population analysis and cohort analysis (`VPA`, in `parrotfish.vpa`): `vpa_age` for age
composition data, `vpa_length` for length-frequency data. R's warnings and printed messages
come back with the result, as `warnings` and `messages`. Given `landings`, `vpa_length` first
raises the sampled catch to the numbers caught (`lfqRaise`, which `lfq_raise` runs by itself):

```python
from parrotfish.vpa import lfq_raise, vpa_age, vpa_length

# hake, as VPA's example: the length-based VPA, the catch in thousands, a plus group at Linf
hake = "reference/output/vpa/vpa_hake_vpa/"
data3 = {"mid_lengths": np.loadtxt(hake + "midlengths.csv", skiprows=1),
         "catch": np.loadtxt(hake + "catch.csv", skiprows=1)}
v = vpa_length(data3, {"M": 0.28, "a": 1e-5, "b": 3, "Linf": 130, "K": 0.1},
               catch_unit="'000", terminal_E=0.5)
print(v["FM_calc"][:3], v["yieldTon"][0])   # [0.0404695  0.39209449 1.11148816] 13.28967, as TropFishR
# analysis_type="CA" is Jones' length-based cohort analysis; algorithm="old" Sparre and Venema's trial and error

# whiting, as VPA's example: the age-based VPA of its first year (catch_columns=1)
wh = "reference/output/vpa/vpa_whiting_vpa/"
ages = ["0", "1", "2", "3", "4", "5", "6", "7+"]   # R reads "7+" as 7
w = vpa_age({"age": ages, "catch": np.loadtxt(wh + "catch.csv", skiprows=1, delimiter=",")},
            {"M": 0.2, "a": 0.00984, "b": 2.926}, catch_columns=1, terminal_E=0.5)
print(w["FM_calc"][:3])   # [0.177846   0.3126018  1.25322492], as TropFishR
print(w["warnings"])   # ['You did not specify catch_unit. The Method assumes that catch is provided in numbers!']

# synLFQ7 with a plus group, as VPA's example with landings: eight samples of 2016
syn = "reference/output/vpa/vpa_landings_example/"
lfq7 = parrotfish.LfqData(np.loadtxt(syn + "midlengths.csv", skiprows=1),
                          np.loadtxt(syn + "dates.csv", skiprows=1, dtype="datetime64[D]"),
                          np.loadtxt(syn + "catch.csv", skiprows=1, delimiter=","))
# the landings in kg, one value per sample; the raised catch is summed over the year
v7 = vpa_length(lfq7, {"M": 0.2, "a": 0.015, "b": 3, "Linf": 123, "K": 0.2}, terminal_E=0.5,
                LW_unit="g", landings=np.linspace(20000, 40000, 8))
print(v7["raising"]["factor"][:2], v7["FM_calc"][:2])
# [1.3481747  1.49650136] [7.55455934e-05 6.82856047e-05], as TropFishR
# the raising by itself, with one factor for the year: a dict (or a pandas Series) names the years
raised = lfq_raise(lfq7, {2016: 240000}, by="year", a=0.015, b=3, LW_unit="g")
print(raised["raising"]["sampleWeight"], raised["raising"]["factor"])   # [122006.96316] [1.96710084]
print(raised["catch"].shape)   # (58, 8): the numbers caught per length class and sample
```

Yield per recruit and Thompson and Bell's model (`predict_mod`, in `parrotfish.prediction`):
`predict_mod_ypr` for `type = "ypr"`, `predict_mod_thomp_bell` for `type = "ThompBell"`, whose
result's `branch` says which of R's two lists it is (`"grid"` with `Lc_change` or `tc_change`,
else `"FM_change"`):

```python
from parrotfish.prediction import predict_mod_ypr

# threadfin, as predict_mod's example: age data, knife-edge selection at each tc
threadfin = {"Winf": 286, "K": 0.37, "t0": -0.2, "M": 1.1, "tr": 0.4}
ypr = predict_mod_ypr(threadfin, FM_change=np.arange(0, 61) * 0.1, tc_change=[0.2, 0.4, 0.6, 0.8, 1.0])
print(ypr["df_Es"]["Fmax"], ypr["df_Es"]["F01"])   # [0.7 0.9 1.2 1.6 2.3] [0.6 0.7 0.9 1.2 1.6], as TropFishR
```

Fitting growth parameters with ELEFAN_GA, as TropFishR's `ELEFAN_GA` example does (synLFQ4):

```python
from parrotfish.elefan import fit_curves, fit_ga

lfq = parrotfish.LfqData.from_csv("reference/output/elefan_ga/elefan_ga_example/input.csv")
fit = fit_ga(
    lfq,
    seasonalised=True,
    low_par={"Linf": 70, "K": 0.25, "t_anchor": 0, "C": 0, "ts": 0},
    up_par={"Linf": 90, "K": 0.7, "t_anchor": 1, "C": 1, "ts": 1},
    pop_size=40, maxiter=50, run=20, ma=11, seed=1111,
    progress=lambda p: print(p["iter"], p["best_fitness"]),  # optional; return False to stop
)
print(fit["Linf"], fit["K"], fit["Rn_max"])   # 75.54128182725051 0.589119498845828 0.4166137740137012, as TropFishR
print(fit_curves(lfq, fit["par"], ma=11)["fESP"])   # the score of those parameters: 0.4166137740137012
```

Without `seed`, `fit_ga` draws one and returns it as `fit["seed"]`, so the run can be repeated.
The fit runs without the GIL, and Ctrl-C stops it with `KeyboardInterrupt`.

`fit_rsa` (TropFishR's `ELEFAN`: a grid of `Linf` and `K`) and `fit_sa` (`ELEFAN_SA`: simulated
annealing) work the same way, progress, stopping and Ctrl-C included:

```python
import numpy as np
from parrotfish.elefan import fit_rsa, fit_sa, grid

alba = parrotfish.LfqData.from_csv("reference/output/elefan/elefan_example_optimise/input.csv")
rsa = fit_rsa(alba, linf_range=grid(10, 20, 10),      # R's seq(10, 20, length.out = 10)
              k_range=grid(0.1, 2, 20, log=True))     # exp(seq(log(0.1), log(2), length.out = 20))
print(rsa["Linf"], rsa["K"], rsa["Rn_max"])   # 11.1111111111111 1.06 0.324, as TropFishR
rsa["score_mat"]                              # the response surface: a row per K, a column per Linf

sa = fit_sa(lfq, seasonalised=True,           # synLFQ4, as ELEFAN_SA's example
            init_par={"Linf": 75, "K": 0.5, "t_anchor": 0.5, "C": 0.5, "ts": 0.5},
            low_par={"Linf": 70, "K": 0.3, "t_anchor": 0, "C": 0, "ts": 0},
            up_par={"Linf": 90, "K": 0.7, "t_anchor": 1, "C": 1, "ts": 1},
            sa_time=None, maxit=200, ma=11)
print(sa["Rn_max"])   # 0.46827110441128095, as TropFishR
```

The bootstrap, as `ELEFAN_GA_boot`'s example (alba, 20 resamples): `fit_ga_boot` fits
`ELEFAN_GA` to each resample (`lfq_resample`), `boot_summary` summarises the fits (R's
`bootSummary` without the plot), `catch_curve_boot` runs `catchCurve` on each resample with
its fit, `vpa_boot` the length-based VPA, with each resample's natural and fishing mortality,
`predict_mod_boot` Thompson and Bell's model (or the yield per recruit) with each resample's
selection, and `m_stoch_then` each resample's natural mortality (`MstochThen`):

```python
from parrotfish.elefan import boot_summary, fit_ga_boot, fit_sa_boot
from parrotfish.mortality import catch_curve_boot, m_stoch_then
from parrotfish.prediction import predict_mod_boot
from parrotfish.vpa import vpa_boot

boot = fit_ga_boot(alba, low_par={"Linf": 8, "K": 0.1, "t_anchor": 0},
                   up_par={"Linf": 15, "K": 5, "t_anchor": 1},
                   pop_size=30, maxiter=20, run=10, ma=7, nresamp=20, seed=1)
boot["boot_raw"]   # R's bootRaw: Linf, K, t_anchor, phiL and agemax, a value per resample
print(boot_summary(boot)["max_den"])   # {'Linf': 10.272612177936754, 'K': 2.356582170971924, ...}
print(m_stoch_then(boot)["median"])   # {'M_Then': 3.687980878810362}; resid=True adds the scatter
cc = catch_curve_boot(alba, boot, year_combine=True, calc_ogive=True)
print(cc["max_den"])   # {'Z': 2.0216087450431814, 'L50': 3.2982681623996726, 'L75': 3.92973052317401}
boot["boot_raw"]["M"] = np.full(20, 1.5)   # R's natMort column (M_empirical(boot = ) is not bound)
boot["boot_raw"]["FM"] = catch_curve_boot(alba, boot, year_combine=True, nat_mort="M")["FM"]
v = vpa_boot(alba, boot, nat_mort="M", a=0.0001, b=3, year_combine=True)
print(v["median"])   # {'N': 1564.442422459433, 'B': 0.05941765892534277}; v["warnings"]: 1 skipped
cc = catch_curve_boot(alba, boot, year_combine=True, calc_ogive=True, nat_mort="M")
boot["boot_raw"].update(FM=cc["FM"], L50=cc["L50"], L75=cc["L75"])   # R's bootSel = "catchCurve"
p = predict_mod_boot(alba, boot, type="ThompBell", FM_change=np.arange(41) * 0.1, nat_mort="M",
                     a=0.0001, b=3, Lmat=7, wmat=2)
print(p["median"]["Fmax"], p["median"]["SPR"])   # 1.9158316633266532 0.5795853164739151; 1 skipped
sa_boot = fit_sa_boot(alba, low_par={"Linf": 8, "K": 0.1, "t_anchor": 0},   # ELEFAN_SA_boot, the same way
                      up_par={"Linf": 15, "K": 5, "t_anchor": 1}, sa_time=1, ma=7, nresamp=20, seed=1)
```

The same fit from JavaScript (`npm run build:web`; TECHNICAL.md, "WebAssembly API"), with the
Python API's names in camelCase:

```js
import init, {
  ElefanGaRun, LfqData, elefanGa, elefanRsa, elefanSa, lfqCreate, lfqFitCurves, lfqModify,
  catchCurve, lfqRaise, mEmpirical, powellWetherall, predictModThompBell, predictModYpr, readMeasurementsCsv, selectOgive, vbgf, vpaAge, vpaLength,
  zBevertonHolt, bootSummary, catchCurveBoot, elefanGaBoot, elefanSaBoot, lfqResample, vpaBoot,
  predictModBoot, mStochThen, prodMod, select,
} from "parrotfish-wasm";
import { ElefanWorker } from "parrotfish-wasm/elefan-client.js";

await init();
const lfq = LfqData.fromCsv(csvText);   // reference/output/elefan_ga/elefan_ga_example/input.csv
const options = {
  seasonalised: true,
  lowPar: { Linf: 70, K: 0.25, tAnchor: 0, C: 0, ts: 0 },
  upPar: { Linf: 90, K: 0.7, tAnchor: 1, C: 1, ts: 1 },
  popSize: 40, maxiter: 50, run: 20, ma: 11, seed: 1111,
};
const fit = elefanGa(lfq, options);
console.log(fit.Linf, fit.K, fit.RnMax);   // 75.54128182725051 0.589119498845828 0.4166137740137012
console.log(lfqFitCurves(lfq, fit.par, { ma: 11 }).fESP);   // 0.4166137740137012, with the curves to plot

// Length-frequency data from individual measurements (lfqCreate), re-binned (lfqModify):
const measurements = readMeasurementsCsv(longCsvText);   // { lengths, dates, frequencies }
const created = lfqCreate(measurements, { binSize: 0.5, lengthUnit: "mm", aggregateDates: true });
const quarterly = lfqModify(created, { binSize: 2, aggregate: "quarter" });
console.log(vbgf({ Linf: 80, K: 0.6, t0: -0.1 }, [1, 2, 3]));   // Float64Array [38.65..., 57.30..., 67.54...]

// Mortality (M_empirical, catchCurve): regInt and catchColumns count from 1, as in R
mEmpirical(["Then_tmax", "Pauly_Linf"], { Linf: 80, K_l: 0.5, temp: 25, tmax: 30 });   // { names, M }
const cc = catchCurve({ midLengths, catch: synLfq3Catch }, { Linf: 50, K: 0.3, t0: 0 }, { regInt: [9, 21], calcOgive: true });
console.log(cc.lines[0].Z, cc.ogive.L50);   // 0.9847515290181467 14.609524921188221
zBevertonHolt({ midLengths, catch: synLfq3Catch }, { Linf: 50, K: 0.3 }, { LprimeTprime: 20 });   // { Lmean, Lprime, Z }
powellWetherall({ midLengths, catch: synLfq3Catch }, { regInt: [10, 28] }).Linf_est;   // 49.34457589781735
selectOgive({ selecType: "trawl_ogive", L50: 30, L75: 35 }, [25, 30, 35]);   // Float64Array [0.25, 0.5, 0.75]
// select: bream's covered codend, its catch a matrix { data, shape } (cover, codend); prod_mod: trawl_fishery_Java
select({ midLengths: breamMidLengths, type: "trawl_net", catchPerNet: breamCatch, meshSizes: [0, 4] }).L50;   // 13.168332066241126
prodMod({ year, Y, f }).Schaefer_MSY;   // 66.02075086850996

// VPA (vpaAge for age data): hake, as above; R's warnings and messages as arrays of texts
const vpa = vpaLength({ midLengths: hakeMidLengths, catch: hakeCatch }, { M: 0.28, a: 1e-5, b: 3, Linf: 130, K: 0.1 },
  { catchUnit: "'000", terminalE: 0.5 });
console.log(vpa.FM_calc[0], vpa.yieldTon[0], vpa.warnings);   // 0.040469499184367146 13.28967 []
// with landings (kg, one value per sample or year), the catch is raised first: synLFQ7 as an
// LfqData or { midLengths, catch, dates }, as VPA's example (reference/output/vpa/vpa_landings_example)
const landed = vpaLength(lfq7, { M: 0.2, a: 0.015, b: 3, Linf: 123, K: 0.2 },
  { terminalE: 0.5, LWUnit: "g", landings: Array.from({ length: 8 }, (_, i) => 20000 + (i * 20000) / 7) });
console.log(landed.raising.factor[0], landed.FM_calc[0]);   // 1.3481746983217116 0.00007554559337783349
// lfqRaise is the raising by itself: one factor for the year, the landings named by it
lfqRaise(lfq7, { 2016: 240000 }, { by: "year", a: 0.015, b: 3, LWUnit: "g" }).raising;
// { by: "year", group: ["2016"], landings: [240000], sampleWeight: [122006.96315999998], estimated: true, factor: [1.9671008423122858] }

// ELEFAN and ELEFAN_SA take the same data, with their own options:
const rsa = elefanRsa(lfq, { linfRange: [70, 75, 80, 85, 90], kRange: [0.3, 0.5, 0.7], ma: 11 });
const sa = elefanSa(lfq, { seasonalised: true, lowPar: options.lowPar, upPar: options.upPar,
  maxit: 200, saTime: null, ma: 11 });

// In a Web Worker, so the page stays responsive, with progress, a cancel and a stop button:
const fits = new ElefanWorker(
  () => new Worker(new URL("parrotfish-wasm/elefan-worker.js", import.meta.url), { type: "module" }),
);
const cancel = new AbortController();
const stop = new AbortController();
const result = await fits.elefanGa(lfq, options, {   // or fits.elefanRsa, fits.elefanSa
  onProgress: (p) => console.log(p.iter, p.bestFitness),
  signal: cancel.signal,     // cancel.abort() terminates the worker: the promise rejects
  stopSignal: stop.signal,   // stop.abort() keeps the best fit so far (stop: "cancelled"), on any host
});

// The worker runs each fit a step at a time with ElefanGaRun (ElefanRsaRun, ElefanSaRun):
const run = new ElefanGaRun(lfq, options);
while (!run.done) console.log(run.step().iter);   // what progress would see
const same = run.finish();   // elefanGa(lfq, options), bit for bit

// The bootstrap (fits.elefanGaBoot in the worker; ElefanGaBootRun a step at a time):
const alba = LfqData.fromCsv(albaCsvText);   // reference/output/elefan/elefan_example_optimise/input.csv
const boot = elefanGaBoot(alba, { lowPar: { Linf: 8, K: 0.1, tAnchor: 0 }, upPar: { Linf: 15, K: 5, tAnchor: 1 },
  popSize: 30, maxiter: 20, run: 10, ma: 7, nresamp: 20, seed: 1 });
console.log(bootSummary(boot).maxDen.Linf);   // 10.272612177936754
console.log(mStochThen(boot).median.M_Then);   // 3.687980878810362 (MstochThen)
const ccBoot = catchCurveBoot(alba, boot, { yearCombine: true, calcOgive: true });   // ccBoot.maxDen.Z, ...
const M = new Float64Array(20).fill(1.5);   // natMort a bootRaw column's name, or the values
const vBoot = vpaBoot(alba, boot, { natMort: M, FM: catchCurveBoot(alba, boot, { yearCombine: true, natMort: M }).FM,
  a: 0.0001, b: 3, yearCombine: true });   // vBoot.median.N, vBoot.FMvecVPA, vBoot.warnings
const { FM, L50, L75 } = catchCurveBoot(alba, boot, { yearCombine: true, calcOgive: true, natMort: M });
const pBoot = predictModBoot(alba, { ...boot, bootRaw: { ...boot.bootRaw, FM, L50, L75 } }, { type: "ThompBell",
  FMChange: Array.from({ length: 41 }, (_, i) => i * 0.1), natMort: M, a: 0.0001, b: 3, Lmat: 7, wmat: 2 });
console.log(pBoot.median.Fmax);   // 1.9158316633266532; bootSel: "VPA" reads boot.FMvecVPA (vpaBoot's)
const resample = lfqResample(alba, { seed: 1 });   // an LfqData; { boot } gives each resample of a run
// ELEFAN_SA_boot the same way (fits.elefanSaBoot in the worker; ElefanSaBootRun a step at a time):
const saBoot = elefanSaBoot(alba, { lowPar: { Linf: 8, K: 0.1, tAnchor: 0 }, upPar: { Linf: 15, K: 5, tAnchor: 1 },
  saTime: 1, ma: 7, nresamp: 20, seed: 1 });   // saTime per resample, measured with performance.now()
```

## Licence

GPL-3.0-only, as TropFishR, of which this is a derivative work (`LICENSE`).
