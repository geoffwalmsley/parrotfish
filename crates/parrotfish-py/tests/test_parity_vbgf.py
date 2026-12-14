"""R parity of parrotfish.growth.vbgf and age_at_length: the VBGF reference cases.

Reads the cases (reference/cases/vbgf.csv, ageatlength.csv) and R's inputs and outputs
(reference/output/vbgf/<case>/, ageatlength/<case>/) and compares at the tiers of
TECHNICAL.md, "Tolerance tiers", as crates/parrotfish-core/tests/parity.rs does in Rust:

- CLOSE: the lengths and the ages, |python - r| <= 1e-12 |r| + 1e-12, or both the same
  non-finite value (NaN, inf). On x86_64 Linux (as CI) they are bit-identical; elsewhere a few
  differ in the last bits, where the maths library does (TECHNICAL.md, "Maths library").
- EXACT: whether R stops, and why.
"""

import csv
import re
from pathlib import Path

import numpy as np
import pytest

from parrotfish import ParrotfishError
from parrotfish.growth import age_at_length, vbgf

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
OUTPUT = REFERENCE / "output"
CLOSE_REL = 1e-12
CLOSE_ABS = 1e-12


def read_cases(family: str) -> list[dict[str, str]]:
    with (REFERENCE / "cases" / f"{family}.csv").open(newline="") as f:
        return list(csv.DictReader(f))


VBGF_CASES = read_cases("vbgf")
AGE_CASES = read_cases("ageatlength")

# Where R stops, R's message and the start of the message parrotfish gives (a regular
# expression), as same_error in crates/parrotfish-core/tests/parity.rs pairs them.
MESSAGES = [
    ("Either length L or age t has to be provided", "VBGF needs (ages|lengths), and the first"),
    ("You have to provide either Linf or Winf.", re.escape("Linf is missing (NaN)")),
    (
        "'vec' must be sorted non-decreasingly and not contain NAs",
        "VBGF's lookup table of lengths is not sorted",
    ),
    ("wrong sign in 'by' argument", "cannot lay out VBGF's lookup table .*: the last age is below"),
    ("'from' must be a finite number", "cannot lay out VBGF's lookup table .*: the first age"),
]


def raises_as_r(error: ParrotfishError, r_message: str) -> bool:
    return any(r in r_message and re.match(p, str(error)) for r, p in MESSAGES)


def r_number(text: str) -> float:
    return float("nan") if text == "NA" else float(text)


def read_column(path: Path) -> np.ndarray:
    """A file of one column under a header, R's numbers (NA, NaN, Inf)."""
    lines = path.read_text().splitlines()[1:]
    return np.array([r_number(v) for v in lines], dtype=np.float64)


def read_param(folder: Path) -> dict[str, float]:
    """The param list R passed to VBGF (`param.csv`, `name,value`)."""
    with (folder / "param.csv").open(newline="") as f:
        return {row["name"]: r_number(row["value"]) for row in csv.DictReader(f)}


def assert_close(python: np.ndarray, r: np.ndarray, what: str) -> None:
    assert python.dtype == np.float64
    assert python.shape == r.shape, f"{what}: {python.shape} values, R {r.shape}"
    same = (python == r) | (np.isnan(python) & np.isnan(r))
    finite = np.isfinite(python) & np.isfinite(r)
    near = np.zeros_like(finite)
    near[finite] = np.abs(python[finite] - r[finite]) <= CLOSE_REL * np.abs(r[finite]) + CLOSE_ABS
    bad = ~(same | near)
    assert not bad.any(), f"{what}: {python[bad][:5]} vs R {r[bad][:5]}"


def test_every_case_has_an_output_folder_and_back() -> None:
    for family, cases in (("vbgf", VBGF_CASES), ("ageatlength", AGE_CASES)):
        assert sorted(c["case"] for c in cases) == sorted(
            p.name for p in (OUTPUT / family).iterdir()
        )
    assert (len(VBGF_CASES), len(AGE_CASES)) == (26, 27)


@pytest.mark.parametrize("case", VBGF_CASES, ids=[c["case"] for c in VBGF_CASES])
def test_vbgf_matches_r(case: dict[str, str]) -> None:
    folder = OUTPUT / "vbgf" / case["case"]
    param = read_param(folder)
    t = read_column(folder / "t.csv")
    error = folder / "error.txt"
    if error.exists():
        r_message = error.read_text().strip()
        with pytest.raises(ParrotfishError) as raised:
            vbgf(param, t)
        assert raises_as_r(raised.value, r_message), f"R: {r_message}; Python: {raised.value}"
        return
    assert_close(vbgf(param, t), read_column(folder / "Lt.csv"), "Lt")


@pytest.mark.parametrize("case", AGE_CASES, ids=[c["case"] for c in AGE_CASES])
def test_age_at_length_matches_r(case: dict[str, str]) -> None:
    folder = OUTPUT / "ageatlength" / case["case"]
    param = read_param(folder)
    lengths = read_column(folder / "L.csv")
    error = folder / "error.txt"
    if error.exists():
        r_message = error.read_text().strip()
        with pytest.raises(ParrotfishError) as raised:
            age_at_length(param, lengths)
        assert raises_as_r(raised.value, r_message), f"R: {r_message}; Python: {raised.value}"
        return
    assert_close(age_at_length(param, lengths), read_column(folder / "t.csv"), "t")
