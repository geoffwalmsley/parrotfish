# R reference

Runs TropFishR in Docker, so no local R install is needed, and writes the outputs the Rust
parity tests compare against (`crates/parrotfish-core/tests/parity.rs`).

```sh
./reference/run_r_reference.sh                     # build the image, run every case in cases.csv
./reference/run_r_reference.sh mock_ma3 alba_ma7   # only the named cases
./reference/fetch_tropfishr.sh                     # clone the R source to reference/TropFishR, to read it
```

## What is pinned

| What | Where | Value |
| --- | --- | --- |
| TropFishR | [`TROPFISHR_COMMIT`](TROPFISHR_COMMIT) | `15cf896` (2026-11-15, version 1.7.7, the GitHub development version) |
| R | [`r/Dockerfile`](r/Dockerfile) | 4.6.1 (`rocker/r-ver:4.6.1`, Ubuntu 24.04) |
| TropFishR's CRAN dependencies | [`r/Dockerfile`](r/Dockerfile) | Posit Package Manager snapshot of 2026-11-16 |
| Platform | [`run_r_reference.sh`](run_r_reference.sh) | `linux/amd64` (80-bit long double), override with `PLATFORM` |

The port follows the development version, not CRAN's release, because it has fixes the port
should have (for example `lfqRestructure`'s `addl.sqrt`, upstream commit `7ef59e4`). The image
installs TropFishR from a `git` checkout of the pinned commit. Each run writes
`output/provenance.txt` (R version, platform, TropFishR commit, CRAN snapshot) and
`output/r-package-versions.csv`; a parity test checks the outputs come from the pinned commit.

Moving the pin is a change of its own: read `git -C reference/TropFishR diff <old> <new> -- R/`
for every ported function, rerun every case, and record the changes in `TECHNICAL.md`.

## Cases

Each row of [`cases.csv`](cases.csv) is one call of `lfqRestructure`:

| Column | Meaning |
| --- | --- |
| `case` | Case name. Outputs go to `output/restructure/<case>/` |
| `source` | `data:<name>`: a TropFishR data set; `csv:<file>`: a file in `input/`, in the wide CSV layout |
| `MA`, `addl_sqrt` | The arguments (`addl_sqrt` is `TRUE` or `FALSE`) |
| `covers` | Why the case exists: the example, test or R behaviour it exercises |

Cases cover every `MA` the TropFishR examples, vignettes and tests use (5, 7, 9, 11, 15), the
data sets they use (`alba`, `synLFQ4` to `synLFQ8`), `addl.sqrt`, both ways `lfqRestructure`
stops, and the hand-checked mock data of the unit tests (`input/mock.csv`, derived in
`TECHNICAL.md`, "lfqRestructure").

## Outputs

`output/restructure/<case>/` holds:

| File | Content |
| --- | --- |
| `input.csv` | The data passed to R, in the wide layout (`NA` kept). The Rust test reads it, so both sides start from the same numbers |
| `rcounts.csv` | `lfq$rcounts`, the restructured scores |
| `peaks_mat.csv` | `lfq$peaks_mat`, the numbered peaks |
| `summary.csv` | `ASP`, `MA`, `addl_sqrt` |
| `error.txt` | Instead of the three above, R's message when `lfqRestructure` stops |
| `warnings.txt` | Only when R warns (no case does yet) |

Numbers are written with `%.17g`, which round-trips every double exactly. The wide layout is a
header of `length` and the sampling dates (`YYYY-MM-DD`), then one row per length class: its
mid-length and one value per date.

The outputs are committed so the tests run without Docker. Never edit them by hand, and only
commit a rerun when the R outputs are meant to change (new cases, a new pinned commit), never to
make a failing test pass.
