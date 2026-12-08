"""R parity of parrotfish.elefan.fit_curves: the lfqFitCurves reference cases.

Reads the cases (reference/cases/fitcurves.csv), the parameter sets R scored and R's outputs
(reference/output/fitcurves/<case>/) and compares at the tiers of TECHNICAL.md, "Tolerance
tiers", as crates/parrotfish-core/tests/parity.rs does in Rust:

- EXACT: agemax, ncohort, the number of curve points, their times and cohorts, the cells hit;
  whether R stops, and why.
- CLOSE: ESP, fASP, fESP, and the curve points' lengths and relative ages,
  |python - r| <= 1e-12 |r| + 1e-12.
"""

import csv
import re
from pathlib import Path

import numpy as np
import pytest

from parrotfish import LfqData, ParrotfishError
from parrotfish.elefan import fit_curves

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
OUTPUT = REFERENCE / "output" / "fitcurves"
CLOSE_REL = 1e-12
CLOSE_ABS = 1e-12

with (REFERENCE / "cases" / "fitcurves.csv").open(newline="") as f:
    CASES = list(csv.DictReader(f))

# Where R stops, the start of the message parrotfish gives (TECHNICAL.md, "Errors").
MESSAGES = {
    "'from' must be a finite number": "cannot lay out the anchor times of inf cohorts",
    "wrong sign in 'by' argument": "the number is negative",
    "'by' argument is much too small": "the number is above 2^31 - 1",
    "You have to provide either Linf or Winf.": "Linf is missing (NaN)",
    "'vec' must be sorted non-decreasingly and not contain NAs": "the length-bin limits",
}


def r_number(text: str) -> float:
    return float("nan") if text == "NA" else float(text)


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def assert_close(python: float, r: float, what: str) -> None:
    if np.isnan(r):
        assert np.isnan(python), f"{what}: {python} vs R NaN"
    else:
        assert abs(python - r) <= CLOSE_REL * abs(r) + CLOSE_ABS, f"{what}: {python} vs R {r}"


def hit_string(hit: np.ndarray) -> str:
    """The cells hit, as R writes them: `cell:count`, 1-based and column-major."""
    cells = hit.flatten(order="F")
    return " ".join(f"{i + 1}:{h}" for i, h in enumerate(cells) if h != 0)


def test_every_case_has_an_output_folder_and_back() -> None:
    assert len(CASES) == 38
    assert sorted(c["case"] for c in CASES) == sorted(p.name for p in OUTPUT.iterdir())


@pytest.mark.parametrize("case", CASES, ids=[c["case"] for c in CASES])
def test_fit_curves_matches_r(case: dict[str, str]) -> None:
    folder = OUTPUT / case["case"]
    lfq = LfqData.from_csv(folder / "input.csv")
    kwargs = {
        "ma": int(case["MA"]),
        "addl_sqrt": {"TRUE": True, "FALSE": False}[case["addl_sqrt"]],
        "flagging_out": {"TRUE": True, "FALSE": False}[case["flagging_out"]],
        "agemax": r_number(case["agemax"]) if case["agemax"] else None,
    }
    # An empty cell is a parameter R left out (C and ts: VBGF's default 0)
    pars = [
        {k: (r_number(v) if v else None) for k, v in row.items()}
        for row in read_rows(folder / "par.csv")
    ]

    error = folder / "error.txt"
    if error.exists():
        [par] = pars
        expected = MESSAGES[error.read_text().strip()]
        with pytest.raises(ParrotfishError, match=re.escape(expected)):
            fit_curves(lfq, par, **kwargs)
        return

    scores = read_rows(folder / "scores.csv")
    assert len(scores) == len(pars)
    fits = [fit_curves(lfq, par, **kwargs) for par in pars]
    for k, (fit, r) in enumerate(zip(fits, scores, strict=True)):
        what = f"set {k + 1}"
        assert fit["agemax"] == r_number(r["agemax"]), what  # EXACT
        assert fit["ncohort"] == int(r["ncohort"]), what  # EXACT
        assert len(fit["curves"]["t"]) == int(r["n_points"]), what  # EXACT
        assert fit["hit"].dtype == np.int64
        assert hit_string(fit["hit"]) == r["hit"], what  # EXACT
        for name in ("ESP", "fASP", "fESP"):  # CLOSE
            assert_close(fit[name], r_number(r[name]), f"{what}: {name}")
        np.testing.assert_equal(fit["Rn_max"], fit["fESP"])

    # The curve points, for a case with one parameter set
    if len(fits) == 1:
        curves = fits[0]["curves"]
        rows = read_rows(folder / "Lt.csv")
        assert len(rows) == len(curves["t"])
        np.testing.assert_array_equal(curves["t"], [float(r["t"]) for r in rows])  # EXACT
        np.testing.assert_array_equal(curves["cohort"] + 1, [int(r["ct"]) for r in rows])
        for i, r in enumerate(rows):  # CLOSE
            assert_close(curves["Lt"][i], float(r["Lt"]), f"Lt[{i}]")
            assert_close(curves["rel_age"][i], float(r["rel_age"]), f"rel_age[{i}]")
