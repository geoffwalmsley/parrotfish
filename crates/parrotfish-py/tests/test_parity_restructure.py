"""R parity of parrotfish.elefan.restructure: the lfqRestructure reference cases.

Reads the cases (reference/cases/restructure.csv) and R's outputs
(reference/output/restructure/<case>/) and compares at the tiers of TECHNICAL.md, "Tolerance
tiers", as crates/parrotfish-core/tests/parity.rs does in Rust:

- EXACT: peaks_mat; which scores are positive, negative and zero; whether R stops, and why.
- CLOSE: rcounts and ASP, |python - r| <= 1e-12 |r| + 1e-12.
"""

import csv
import re
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from parrotfish import LfqData, ParrotfishError
from parrotfish.elefan import restructure

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
OUTPUT = REFERENCE / "output" / "restructure"
CLOSE_REL = 1e-12
CLOSE_ABS = 1e-12

with (REFERENCE / "cases" / "restructure.csv").open(newline="") as f:
    CASES = list(csv.DictReader(f))


def read_wide(path: Path) -> tuple[np.ndarray, list[str], np.ndarray]:
    """A table in the wide CSV layout, any values: mid-lengths, dates and values (NA as NaN)."""
    with path.open(newline="") as f:
        rows = list(csv.reader(f))
    dates = rows[0][1:]
    lengths = np.array([float(r[0]) for r in rows[1:]])
    values = np.array([[np.nan if c == "NA" else float(c) for c in r[1:]] for r in rows[1:]])
    return lengths, dates, values.reshape(len(lengths), len(dates))


def assert_close(python: np.ndarray, r: np.ndarray, what: str) -> None:
    bad = ~(np.abs(python - r) <= CLOSE_REL * np.abs(r) + CLOSE_ABS)
    assert not bad.any(), f"{what}: {python[bad][:5]} vs R {r[bad][:5]}"


def python_message_for(r_message: str) -> str:
    """The start of the message parrotfish gives where R stops with `r_message`."""
    if "MA must be an odd integer" in r_message:
        return "MA must be an odd integer"
    m = re.match(r"Sample (\d+) \(Date: ([0-9-]+)\) contains only zeros", r_message)
    assert m, f"no Python message known for R's '{r_message}'"
    return f"sample {m[1]} (date {m[2]}) contains only zeros"


def test_every_case_has_an_output_folder_and_back() -> None:
    assert len(CASES) == 18
    assert sorted(c["case"] for c in CASES) == sorted(p.name for p in OUTPUT.iterdir())


@pytest.mark.parametrize("case", CASES, ids=[c["case"] for c in CASES])
def test_restructure_matches_r(case: dict[str, str]) -> None:
    folder = OUTPUT / case["case"]
    lfq = LfqData.from_csv(folder / "input.csv")
    ma = int(case["MA"])
    addl_sqrt = {"TRUE": True, "FALSE": False}[case["addl_sqrt"]]

    error = folder / "error.txt"
    if error.exists():
        expected = python_message_for(error.read_text().strip())
        with pytest.raises(ParrotfishError, match=re.escape(expected)):
            restructure(lfq, ma=ma, addl_sqrt=addl_sqrt)
        return

    result = restructure(lfq, ma=ma, addl_sqrt=addl_sqrt)
    _, r_dates, r_rcounts = read_wide(folder / "rcounts.csv")
    _, _, r_peaks = read_wide(folder / "peaks_mat.csv")
    with (folder / "summary.csv").open(newline="") as f:
        summary = next(csv.DictReader(f))

    assert [str(d) for d in lfq.dates] == r_dates
    rcounts = result["rcounts"]
    assert rcounts.shape == r_rcounts.shape
    assert rcounts.dtype == np.float64
    np.testing.assert_array_equal(np.sign(rcounts), np.sign(r_rcounts))  # EXACT
    assert_close(rcounts, r_rcounts, "rcounts")  # CLOSE
    assert result["peaks_mat"].dtype == np.int64
    np.testing.assert_array_equal(result["peaks_mat"], r_peaks)  # EXACT
    assert_close(np.array(result["asp"]), np.array(float(summary["ASP"])), "ASP")  # CLOSE
    assert result["ma"] == int(summary["MA"])
    assert result["addl_sqrt"] == (summary["addl_sqrt"] == "TRUE")


@pytest.mark.parametrize("case", CASES, ids=[c["case"] for c in CASES])
def test_numpy_and_pandas_inputs_read_the_same_data(case: dict[str, str]) -> None:
    """The case's input through numpy arrays and pandas gives the data from_csv reads."""
    path = OUTPUT / case["case"] / "input.csv"
    from_csv = LfqData.from_csv(path)
    lengths, dates, catch = read_wide(path)
    from_numpy = LfqData(lengths, dates, catch)
    from_pandas = LfqData.from_pandas(pd.read_csv(path, index_col=0))
    for lfq in (from_numpy, from_pandas):
        np.testing.assert_array_equal(lfq.mid_lengths, from_csv.mid_lengths)
        np.testing.assert_array_equal(lfq.dates, from_csv.dates)
        np.testing.assert_array_equal(lfq.catch, from_csv.catch)  # NaN where NaN
