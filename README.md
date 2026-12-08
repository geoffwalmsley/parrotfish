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

The R package's output at a pinned commit is kept in `reference/`; `TECHNICAL.md` describes the
code and lists every difference from R.

## Status

| Phase | Scope | State |
| --- | --- | --- |
| 1 | Data model, wide CSV input, `lfqRestructure` | Done: matches R on all 18 reference cases |
| 2 | Seasonal VBGF, `lfqFitCurves` score, GA/SA optimisation | VBGF, `lfqFitCurves`, `ELEFAN_GA` and `ELEFAN` done, matching R on every reference case; `ELEFAN_SA` to come |
| 3 | Python and WebAssembly APIs | Python and JavaScript: `LfqData`, `lfqRestructure`, `lfqFitCurves` and `ELEFAN_GA`, matching R on their reference cases; in JavaScript with a Web Worker for fitting |
| 4 | Web app (Vite, React, Plotly) | Not started |
| Later | More of TropFishR: mortality, selectivity, yield per recruit | Not started |

## Setup

Needs Rust (rustup installs the pinned 1.97.1 toolchain and wasm32 target from
`rust-toolchain.toml`). Python builds use [uv](https://docs.astral.sh/uv/); WebAssembly builds
use [wasm-pack](https://github.com/wasm-bindgen/wasm-pack) 0.15.1, and their tests Node.js 20 or
later. Regenerating the R reference outputs needs Docker; running the tests does not.

```sh
cargo test --workspace                                   # unit and R parity tests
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
uv run pytest                                # Python tests, R parity included (-m slow: the slow case)
uv run ruff check && uv run ruff format --check
uv run python -m mypy.stubtest parrotfish    # the type stubs match the module
```

The WebAssembly API's tests, from `crates/parrotfish-wasm` (npm installs only TypeScript, into
`node_modules` there; nothing is installed globally):

```sh
npm ci                # TypeScript, as package-lock.json pins it
npm run build:node    # a debug build for Node.js into pkg-node/ (again after Rust changes)
npm test              # Node tests, R parity of lfqRestructure, lfqFitCurves and ELEFAN_GA included
npm run test:full     # the same, with the one slow ELEFAN_GA case
npm run typecheck     # tsc checks the TypeScript types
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

The same fit from JavaScript (`npm run build:web`; TECHNICAL.md, "WebAssembly API"), with the
Python API's names in camelCase:

```js
import init, { LfqData, elefanGa, lfqFitCurves } from "parrotfish-wasm";
import { ElefanGaWorker } from "parrotfish-wasm/elefan-client.js";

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

// In a Web Worker, so the page stays responsive, with progress and a cancel button:
const fits = new ElefanGaWorker(
  () => new Worker(new URL("parrotfish-wasm/elefan-worker.js", import.meta.url), { type: "module" }),
);
const cancel = new AbortController();
const result = await fits.fit(lfq, options, {
  onProgress: (p) => console.log(p.iter, p.bestFitness),
  signal: cancel.signal,   // cancel.abort() terminates the worker
});
```

## Licence

GPL-3.0-only, as TropFishR, of which this is a derivative work (`LICENSE`).
