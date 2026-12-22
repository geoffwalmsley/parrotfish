"""R parity of parrotfish.elefan.fit_sa: the ELEFAN_SA reference cases.

Reads R's arguments and outputs (reference/output/elefansa/<case>/) and compares at the tiers
of TECHNICAL.md, "Tolerance tiers", as crates/parrotfish-core/tests/parity/elefansa.rs does in
Rust. R's GenSA always uses the seed 100377, fit_sa's default, so each run replays R's:

- On the platforms where every run was measured to replay R's (#104), x86_64 Linux with glibc
  (R's platform, and CI's) and aarch64 macOS, EXACT, bit for bit: every score evaluated
  (score_trace), the estimates, phiL and Rn_max.
- Elsewhere PATH. C's maths functions are glibc's on every platform (TECHNICAL.md, "Maths
  library"), so the runs replay R's, but should a last bit differ a visiting step that
  depends on it leaves R's path: the scores must be identical up to the first that differs,
  the estimates, phiL and Rn_max within |python - r| <= 1e-6 |r| + 1e-12.
- Everywhere: the number of evaluations, ncohort and agemax identical; whether R stops, and
  why.

The cases with starts (20 R runs from random starting values) replay the first start, as the
Rust parity test does; the statistical acceptance over all of them is Rust's alone
(`elefan_sa_matches_r_statistically`). CI runs a debug build: the cases that take longest are
marked `slow` and run with `pytest -m slow` (or `-m ""` for everything).
"""

import csv
import platform
import re
import sys
from pathlib import Path

import numpy as np
import pytest

from parrotfish import LfqData, ParrotfishError
from parrotfish.elefan import SaProgress, fit_sa

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
OUTPUT = REFERENCE / "output" / "elefansa"
NAMES = ["Linf", "K", "t_anchor", "C", "ts"]

# Where a run was measured to replay R's bit for bit (as gensa.rs's REPLAYS_R)
REPLAYS_R = (
    sys.platform == "linux"
    and platform.machine() in ("x86_64", "AMD64")
    and platform.libc_ver()[0] == "glibc"
) or (sys.platform == "darwin" and platform.machine() == "arm64")
PATH_REL = 1e-6
PATH_ABS = 1e-12

with (REFERENCE / "cases" / "elefansa.csv").open(newline="") as f:
    CASES = list(csv.DictReader(f))

# The cases left to `pytest -m slow`; every other case runs in CI. The replays of a start on
# synLFQ5 and synLFQ4 run 1000 steps on 1750 and 3000 cells: 2.3 and 2.2 s of a debug build,
# against 1.6 s for the other 13 cases together (2026-12-09, aarch64 macOS); sa_alba_starts
# (0.1 s) covers the replay of a start, and the single runs the rest.
SLOW = {"sa_synlfq5_starts", "sa_synlfq4_starts"}

# Where R stops, part of the message parrotfish gives.
MESSAGES = {
    "Lower and upper bounds are not consistent (lower >= upper)": "not consistent",
    "par contains NA, NAN or Inf": "it must be finite",
    "MA must be an odd integer": "MA must be an odd integer",
}


def r_number(text: str) -> float:
    """R's number; NA, and the empty cell of a parameter not fitted, are NaN."""
    return float("nan") if text in ("NA", "") else float(text)


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def fit_sa_kwargs(case: dict[str, str], folder: Path) -> dict:
    """ELEFAN_SA's arguments (options.csv, par.csv), as fit_sa's keywords; no time limit."""
    options = {r["name"]: r["value"] for r in read_rows(folder / "options.csv")}
    kwargs: dict = {"sa_time": None, "ma": int(options["MA"])}
    for r_name, keyword in [
        ("addl_sqrt", "addl_sqrt"),
        ("seasonalised", "seasonalised"),
        ("flagging_out", "flagging_out"),
    ]:
        if options.get(r_name):
            kwargs[keyword] = options[r_name] == "TRUE"
    for r_name, keyword in [("maxit", "maxit"), ("nb_stop_improvement", "nb_stop_improvement")]:
        if options.get(r_name):
            kwargs[keyword] = int(options[r_name])
    for r_name, keyword in [("SA_temp", "sa_temp"), ("agemax", "agemax")]:
        if options.get(r_name):
            kwargs[keyword] = r_number(options[r_name])
    if case["init_par"] == "NULL":
        kwargs["init_par"] = None
    for row in read_rows(folder / "par.csv"):
        kwargs[row["which"]] = {n: r_number(row[n]) for n in NAMES if row[n] != ""}
    return kwargs


class PathCompare:
    """The comparison of a run with R's: EXACT where REPLAYS_R, PATH elsewhere."""

    def __init__(self) -> None:
        self.problems: list[str] = []

    def trace(self, python: np.ndarray, r: np.ndarray) -> None:
        if len(python) != len(r):
            self.problems.append(f"{len(python)} evaluations, R {len(r)}")
        n = min(len(python), len(r))
        same = (python[:n].view(np.int64) == r[:n].view(np.int64)) | (
            np.isnan(python[:n]) & np.isnan(r[:n])
        )
        if REPLAYS_R and not same.all():
            i = int(np.flatnonzero(~same)[0])
            self.problems.append(f"evaluation {i + 1}: {python[i]!r} vs R {r[i]!r}")

    def exact(self, what: str, python: float, r: float) -> None:
        if not (python == r or (np.isnan(python) and np.isnan(r))):
            self.problems.append(f"{what} {python!r} vs R {r!r}")

    def close(self, what: str, python: float, r: float) -> None:
        if python == r or (np.isnan(python) and np.isnan(r)):
            return
        if REPLAYS_R or not abs(python - r) <= PATH_REL * abs(r) + PATH_ABS:
            self.problems.append(f"{what} {python!r} vs R {r!r}")

    def check(self) -> None:
        assert not self.problems, "; ".join(self.problems[:10])


def test_every_case_has_an_output_folder_and_back() -> None:
    assert len(CASES) == 15
    assert sorted(c["case"] for c in CASES) == sorted(p.name for p in OUTPUT.iterdir())
    assert SLOW <= {c["case"] for c in CASES}


@pytest.mark.parametrize(
    "case",
    [pytest.param(c, marks=[pytest.mark.slow] if c["case"] in SLOW else []) for c in CASES],
    ids=[c["case"] for c in CASES],
)
def test_fit_sa_matches_r(case: dict[str, str]) -> None:
    folder = OUTPUT / case["case"]
    lfq = LfqData.from_csv(folder / "input.csv")
    kwargs = fit_sa_kwargs(case, folder)

    error = folder / "error.txt"
    if error.exists():
        expected = MESSAGES[error.read_text().strip()]
        with pytest.raises(ParrotfishError, match=re.escape(expected)):
            fit_sa(lfq, **kwargs)
        return

    run = read_rows(folder / "runs.csv")[0]
    seasonalised = kwargs.get("seasonalised", False)
    starts = case["starts"] != ""
    if starts:  # R's first start
        fitted = NAMES if seasonalised else NAMES[:3]
        kwargs["init_par"] = {n: r_number(run[f"init_{n}"]) for n in fitted}

    seen: list[SaProgress] = []
    fit = fit_sa(lfq, progress=seen.append, **kwargs)
    assert fit["seed"] == 100377
    assert fit["seasonalised"] == seasonalised
    assert fit["stop"] in ("maxit", "nb_stop_improvement")

    cmp = PathCompare()
    if not starts:
        r_trace = np.array([r_number(r["fESP"]) for r in read_rows(folder / "trace.csv")])
        cmp.trace(fit["score_trace"], r_trace)
    for name in NAMES:
        r = r_number(run[name])
        if np.isnan(r):  # not fitted: 0, and not in par
            assert fit[name] == 0.0
            assert name not in fit["par"]
        else:
            cmp.close(name, fit[name], r)
            assert fit["par"][name] == fit[name]
    cmp.close("phiL", fit["phiL"], r_number(run["phiL"]))
    cmp.close("Rn_max", fit["Rn_max"], r_number(run["Rn_max"]))
    cmp.exact("ncohort", fit["ncohort"], int(run["ncohort"]))
    cmp.exact("agemax", fit["agemax"], r_number(run["agemax"]))
    cmp.exact("evaluations", len(fit["score_trace"]), int(run["evaluations"]))
    cmp.check()
    assert fit["par"]["phiL"] == fit["phiL"]

    # progress saw each temperature step (maxit steps run maxit - 1 Markov chains; a
    # re-annealing skips a step number), with the best fit so far (by GenSA's energy, which
    # penalises points outside the bounds, so not always the highest score of the trace)
    steps = [p["iter"] for p in seen]
    assert steps == sorted(set(steps))
    assert not seen or (steps[0] == 1 and steps[-1] <= fit["iter"])
    assert {p["maxit"] for p in seen} <= {kwargs["maxit"]}
    evaluations = [p["evaluations"] for p in seen]
    assert evaluations == sorted(evaluations)
    assert all(e <= len(fit["score_trace"]) for e in evaluations)
    for p in seen:
        assert list(p["par"]) == list(fit["par"])[:-1]  # without phiL
    if fit["stop"] == "maxit" and seen:
        assert seen[-1]["Rn_max"] == fit["Rn_max"]
