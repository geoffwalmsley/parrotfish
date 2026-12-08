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
| 2 | Seasonal VBGF, `lfqFitCurves` score, GA/SA optimisation | Not started |
| 3 | Python and WebAssembly APIs | `LfqData` and `lfqRestructure` in Python and in JavaScript, each matching R on the 18 `lfqRestructure` cases |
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
wasm-pack build crates/parrotfish-wasm --target web      # WebAssembly package
./reference/run_r_reference.sh                           # rerun TropFishR in Docker
./reference/fetch_tropfishr.sh                           # the R source, to read while porting
./reference/simulate_measurements.sh                      # simulate the lfqCreate test measurements
```

The Python package, from `crates/parrotfish-py` (uv makes `.venv` there and installs the
dev tools `uv.lock` pins; nothing is installed globally):

```sh
uv run maturin develop                       # build the module into .venv (again after Rust changes or `uv sync`)
uv run pytest                                # Python tests, R parity of restructure included
uv run ruff check && uv run ruff format --check
uv run python -m mypy.stubtest parrotfish    # the type stubs match the module
```

The WebAssembly API's tests, from `crates/parrotfish-wasm` (npm installs only TypeScript, into
`node_modules` there; nothing is installed globally):

```sh
npm ci                # TypeScript, as package-lock.json pins it
npm run build:node    # a debug build for Node.js into pkg-node/ (again after Rust changes)
npm test              # Node tests, R parity of lfqRestructure included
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

## Licence

GPL-3.0-only, as TropFishR, of which this is a derivative work (`LICENSE`).
