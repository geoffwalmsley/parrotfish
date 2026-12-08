"""R parity of parrotfish.elefan.fit_ga: the ELEFAN_GA reference cases.

Reads R's arguments and outputs (reference/output/elefan_ga/<case>/) and compares at the tiers
of TECHNICAL.md, "Tolerance tiers", as crates/parrotfish-core/tests/parity/elefan_ga.rs does
in Rust:

- EXACT, bit for bit: the bounds searched, the estimates (Linf, K, t_anchor, C, ts), ncohort,
  agemax, the generations run, the solutions and the last population; whether R stops, and
  why. (The generator's state after the run, which Rust also compares, is not in the Python
  API.)
- CLOSE: phiL, Rn_max, the best and mean fitness of each generation (from the result and from
  the progress callback) and the last generation's fitness,
  |python - r| <= 1e-12 |r| + 1e-12.

CI runs a debug build, where a whole ELEFAN_GA run can take seconds: the slowest case is
marked `slow` and runs with `pytest -m slow` (or `-m ""` for everything).
"""

import csv
import re
from pathlib import Path

import numpy as np
import pytest

from parrotfish import LfqData, ParrotfishError
from parrotfish.elefan import GaProgress, fit_ga

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
OUTPUT = REFERENCE / "output" / "elefan_ga"
CLOSE_REL = 1e-12
CLOSE_ABS = 1e-12
NAMES = ["Linf", "K", "t_anchor", "C", "ts"]

with (REFERENCE / "cases" / "elefan_ga.csv").open(newline="") as f:
    CASES = [row["case"] for row in csv.DictReader(f)]

# The cases left to `pytest -m slow`; every other case runs in CI. TropFishR's defaults on
# synLFQ5 run 90 generations of 100 fits to 1750 cells: about half the time of every other case
# together in a debug build (4 s of 7.5 s, 2026-12-09, aarch64 macOS), and
# elefan_ga_defaults_alba covers the defaults.
SLOW = {"elefan_ga_defaults_synLFQ5"}

# Where R stops, the start of the message parrotfish gives.
MESSAGES = {
    "The maximum number of iterations must be at least 1.": "maxiter must be at least 1",
    "The elitism cannot be larger that population size.": "elitism (11) cannot be larger",
    "Probability of crossover must be between 0 and 1.": "probability of crossover",
    "If numeric probability of mutation must be between 0 and 1.": "probability of mutation",
}

# args.csv's names, as fit_ga's keywords
KEYWORDS = {
    "popSize": "pop_size",
    "MA": "ma",
    "addl.sqrt": "addl_sqrt",
    "flagging.out": "flagging_out",
}


def r_number(text: str) -> float:
    return float("nan") if text == "NA" else float(text)


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def read_matrix(path: Path) -> np.ndarray:
    rows = read_rows(path)
    return np.array([[r_number(v) for v in row.values()] for row in rows])


def read_args(folder: Path) -> dict:
    """The arguments R passed (args.csv), as fit_ga's keyword arguments."""
    kwargs: dict = {}
    for row in read_rows(folder / "args.csv"):
        name, value = row["name"], row["value"]
        if name.startswith(("low_", "up_")):
            side, par = name.split("_", 1)
            kwargs.setdefault(f"{side}_par", {})[par] = r_number(value)
        elif value in ("TRUE", "FALSE"):
            kwargs[KEYWORDS.get(name, name)] = value == "TRUE"
        elif name in ("pmutation", "pcrossover", "agemax"):
            kwargs[name] = r_number(value)
        else:
            kwargs[KEYWORDS.get(name, name)] = int(value)
    return kwargs


def assert_close(python: np.ndarray | float, r: np.ndarray | float, what: str) -> None:
    python, r = np.asarray(python), np.asarray(r)
    assert python.shape == r.shape, f"{what}: shape {python.shape} vs R {r.shape}"
    ok = (np.abs(python - r) <= CLOSE_REL * np.abs(r) + CLOSE_ABS) | (
        np.isnan(python) & np.isnan(r)
    )
    assert ok.all(), f"{what}: {python[~ok][:5]} vs R {r[~ok][:5]}"


def assert_identical(python: np.ndarray | float, r: np.ndarray | float, what: str) -> None:
    """Bit for bit, NaN where NaN (and -0 apart from 0)."""
    python, r = np.asarray(python, dtype=np.float64), np.asarray(r, dtype=np.float64)
    assert python.shape == r.shape, f"{what}: shape {python.shape} vs R {r.shape}"
    same = (python.view(np.int64) == r.view(np.int64)) | (np.isnan(python) & np.isnan(r))
    assert same.all(), f"{what}: {python[~same][:5]} vs R {r[~same][:5]}"


def test_every_case_has_an_output_folder_and_back() -> None:
    assert len(CASES) == 21
    assert sorted(CASES) == sorted(p.name for p in OUTPUT.iterdir())
    assert SLOW <= set(CASES)


@pytest.mark.parametrize(
    "case", [pytest.param(c, marks=[pytest.mark.slow] if c in SLOW else []) for c in CASES]
)
def test_fit_ga_matches_r(case: str) -> None:
    folder = OUTPUT / case
    lfq = LfqData.from_csv(folder / "input.csv")
    kwargs = read_args(folder)

    error = folder / "error.txt"
    if error.exists():
        expected = MESSAGES[error.read_text().strip()]
        with pytest.raises(ParrotfishError, match=re.escape(expected)):
            fit_ga(lfq, **kwargs)
        return

    seen: list[GaProgress] = []
    fit = fit_ga(lfq, progress=seen.append, **kwargs)
    assert fit["seed"] == kwargs["seed"]

    # EXACT: the bounds, the estimates, ncohort, agemax, the generations
    bounds = read_rows(folder / "bounds.csv")
    names = [b["name"] for b in bounds]
    assert list(fit["low_par"]) == names == list(fit["up_par"])
    for b in bounds:
        assert_identical(fit["low_par"][b["name"]], r_number(b["lower"]), f"lower {b['name']}")
        assert_identical(fit["up_par"][b["name"]], r_number(b["upper"]), f"upper {b['name']}")
    r_par = {row["name"]: r_number(row["value"]) for row in read_rows(folder / "par.csv")}
    assert list(fit["par"]) == list(r_par)
    for name in NAMES:
        expected = r_par.get(name, 0.0)  # not seasonalised: C and ts are 0
        assert_identical(fit[name], expected, name)
        if name in r_par:
            assert_identical(fit["par"][name], expected, f"par {name}")
    assert fit["seasonalised"] == ("C" in r_par)
    [result] = read_rows(folder / "result.csv")
    assert_identical(fit["agemax"], r_number(result["agemax"]), "agemax")
    assert fit["ncohort"] == int(result["ncohort"])
    assert fit["iter"] == int(result["iter"])
    assert fit["stop"] in ("run", "maxiter")
    assert_identical(fit["solution"], read_matrix(folder / "solution.csv"), "solution")
    assert_identical(fit["population"], read_matrix(folder / "population.csv"), "population")

    # CLOSE: phiL, Rn_max, the fitness
    assert_close(fit["phiL"], r_par["phiL"], "phiL")
    assert fit["par"]["phiL"] == fit["phiL"]
    assert_close(fit["Rn_max"], r_number(result["Rn_max"]), "Rn_max")
    summary = read_rows(folder / "summary.csv")
    assert_close(fit["best_fitness"], [r_number(s["max"]) for s in summary], "best fitness")
    assert_close(fit["mean_fitness"], [r_number(s["mean"]) for s in summary], "mean fitness")
    r_fitness = [r_number(r["fitness"]) for r in read_rows(folder / "fitness.csv")]
    assert_close(fit["fitness"], r_fitness, "fitness")

    # The progress callback saw every generation, with the result's summary
    assert [p["iter"] for p in seen] == list(range(1, fit["iter"] + 1))
    assert {p["maxiter"] for p in seen} == {kwargs.get("maxiter", 200)}
    np.testing.assert_array_equal([p["best_fitness"] for p in seen], fit["best_fitness"])
    np.testing.assert_array_equal([p["mean_fitness"] for p in seen], fit["mean_fitness"])
