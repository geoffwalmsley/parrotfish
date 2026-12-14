"""R parity of parrotfish.lfq_create and parrotfish.lfq_modify: the lfqCreate and lfqModify
reference cases.

Reads the cases (reference/cases/lfqcreate.csv, lfqmodify.csv) and R's inputs and outputs
(reference/output/lfqcreate/<case>/, lfqmodify/<case>/) and compares at the tiers of
TECHNICAL.md, "Tolerance tiers", as crates/parrotfish-core/tests/parity.rs does in Rust:

- EXACT: the mid-lengths, the dates and the catch (bit for bit, NaN equal to NaN); whether R
  stops, and why. Where R returns data without samples or length classes, or a catch that fits
  neither (shape.txt), parrotfish raises (TECHNICAL.md, "Input validation").
"""

import csv
import re
from pathlib import Path

import numpy as np
import pytest

from parrotfish import (
    LfqData,
    ParrotfishError,
    lfq_create,
    lfq_modify,
    read_measurements_csv,
)

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
OUTPUT = REFERENCE / "output"


def read_cases(family: str) -> list[dict[str, str]]:
    with (REFERENCE / "cases" / f"{family}.csv").open(newline="") as f:
        return list(csv.DictReader(f))


CREATE_CASES = read_cases("lfqcreate")
MODIFY_CASES = read_cases("lfqmodify")

# Where R stops, R's message and the start of each message parrotfish may give for it (a
# regular expression), as
# same_error in crates/parrotfish-core/tests/parity.rs pairs them (TECHNICAL.md, "Errors").
MESSAGES = [
    ("'from' must be a finite number", "Lmin must be a finite number"),
    ("'to' must be a finite number", "no measurements left"),
    ("'to' must be a finite number", "the largest length is"),
    ("'to' must be a finite number", "bin_size must be finite and positive"),
    ("'to' must be a finite number", "cannot re-bin the mid-length"),
    ("wrong sign in 'by' argument", r"Lmin \(\S+\) is above the largest length"),
    ("wrong sign in 'by' argument", "bin_size must be finite and positive"),
    ("wrong sign in 'by' argument", "cannot re-bin the negative mid-length"),
    ("invalid '(to - from)/by'", "bin_size must be finite and positive"),
    ("invalid '(to - from)/by'", r"bin_size \S+ makes \d+ length classes"),
    ("'by' argument is much too small", r"bin_size \S+ makes \d+ length classes"),
    ("arguments must have same length", r"the sample of \S+ has a length of \S+, below Lmin"),
    ("arguments must have same length", "cannot re-bin the negative mid-length"),
    ("arguments must have same length", "cannot re-bin two samples of the same date"),
    ("argument of length 0", r"the plus group \S+ is not one of the mid-lengths"),
    (" is not an element of midLengths", r"the plus group \S+ is not one of the mid-lengths"),
    (
        "The specified bin_size is smaller than the bin size",
        r"bin_size \S+ is smaller than the width of the length classes",
    ),
    ("missing value where TRUE/FALSE needed", "re-binning needs at least two length classes"),
    ("missing value where TRUE/FALSE needed", "the aggregated counts are all zero or missing"),
    ("missing value where TRUE/FALSE needed", "the subsets leave"),
    ("missing value where TRUE/FALSE needed", "cannot re-bin the mid-length"),
    ("incorrect number of dimensions", "lfqModify cannot "),
    ("'x' must be an array of at least two dimensions", "lfqModify cannot "),
]

# Where R returns data without samples or length classes (shape.txt), what parrotfish raises.
NO_RESULT = re.compile("the subsets leave|a plus group needs a catch matrix")


def raises_as_r(error: ParrotfishError, r_message: str) -> bool:
    message = str(error)
    return any(r in r_message and re.match(p, message) for r, p in MESSAGES)


def r_number(text: str) -> float:
    return float("nan") if text == "NA" else float(text)


def read_options(folder: Path) -> list[tuple[str, str]]:
    """The arguments R was called with (`options.csv`, `name,value`; `years` repeats)."""
    with (folder / "options.csv").open(newline="") as f:
        return [(row["name"], row["value"]) for row in csv.DictReader(f)]


def read_wide(path: Path) -> tuple[np.ndarray, list[str], np.ndarray]:
    """A table in the wide CSV layout: mid-lengths, dates and values (NA as NaN)."""
    with path.open(newline="") as f:
        rows = list(csv.reader(f))
    dates = rows[0][1:]
    lengths = np.array([float(r[0]) for r in rows[1:]])
    values = np.array([[r_number(c) for c in r[1:]] for r in rows[1:]])
    return lengths, dates, values.reshape(len(lengths), len(dates))


def assert_same_lfq(lfq: LfqData, folder: Path) -> None:
    """EXACT: the mid-lengths, the dates and the catch of R's `catch.csv`."""
    r_lengths, r_dates, r_catch = read_wide(folder / "catch.csv")
    assert [str(d) for d in lfq.dates] == r_dates
    assert lfq.catch.shape == r_catch.shape
    np.testing.assert_array_equal(lfq.mid_lengths, r_lengths)
    np.testing.assert_array_equal(lfq.catch, r_catch)  # NaN where NaN


def create_kwargs(folder: Path) -> dict[str, object]:
    kwargs: dict[str, object] = {}
    for name, value in read_options(folder):
        if name == "bin_size":
            kwargs["bin_size"] = r_number(value)
        elif name == "Lmin":
            kwargs["lmin"] = r_number(value)
        elif name == "length_unit":
            kwargs["length_unit"] = value
        elif name == "aggregate_dates":
            kwargs["aggregate_dates"] = value == "TRUE"
        elif name == "plus_group":
            kwargs["plus_group"] = False if value == "FALSE" else r_number(value)
        else:
            raise AssertionError(f"unknown lfqCreate argument {name}")
    return kwargs


def modify_kwargs(folder: Path) -> dict[str, object]:
    kwargs: dict[str, object] = {}
    years: list[int] = []
    names = {"bin_size": "bin_size", "Lmin": "lmin", "Lmax": "lmax"}
    for name, value in read_options(folder):
        if name in names:
            kwargs[names[name]] = None if value == "NA" else r_number(value)
        elif name in ("minDate", "maxDate"):
            kwargs["min_date" if name == "minDate" else "max_date"] = (
                None if value == "NA" else value
            )
        elif name == "aggregate":
            kwargs["aggregate"] = None if value == "NA" else value
        elif name == "plus_group":
            kwargs["plus_group"] = None if value == "FALSE" else r_number(value)
        elif name == "years":
            if value != "NA":  # R skips years when years[1] is NA
                years.append(int(value))
        else:
            raise AssertionError(f"unknown lfqModify argument {name}")
    kwargs["years"] = years or None
    return kwargs


def test_every_case_has_an_output_folder_and_back() -> None:
    for family, cases in (("lfqcreate", CREATE_CASES), ("lfqmodify", MODIFY_CASES)):
        assert sorted(c["case"] for c in cases) == sorted(
            p.name for p in (OUTPUT / family).iterdir()
        )
    assert (len(CREATE_CASES), len(MODIFY_CASES)) == (37, 73)


@pytest.mark.parametrize("case", CREATE_CASES, ids=[c["case"] for c in CREATE_CASES])
def test_lfq_create_matches_r(case: dict[str, str]) -> None:
    folder = OUTPUT / "lfqcreate" / case["case"]
    measurements = read_measurements_csv(folder / "measurements.csv")
    kwargs = create_kwargs(folder)

    error = folder / "error.txt"
    if error.exists():
        r_message = error.read_text().strip()
        with pytest.raises(ParrotfishError) as raised:
            lfq_create(**measurements, **kwargs)  # type: ignore[arg-type]
        assert raises_as_r(raised.value, r_message), f"R: {r_message}; Python: {raised.value}"
        return
    assert_same_lfq(lfq_create(**measurements, **kwargs), folder)  # type: ignore[arg-type]


@pytest.mark.parametrize("case", CREATE_CASES, ids=[c["case"] for c in CREATE_CASES])
def test_lfq_create_takes_columns_as_lists(case: dict[str, str]) -> None:
    """The measurements as Python lists (dates as strings, None where missing) give the
    data read_measurements_csv gives."""
    folder = OUTPUT / "lfqcreate" / case["case"]
    kwargs = create_kwargs(folder)
    if (folder / "error.txt").exists():
        return
    with (folder / "measurements.csv").open(newline="") as f:
        rows = list(csv.DictReader(f))
    lengths = [r_number(r["length"]) for r in rows]
    dates = [None if r["date"] == "NA" else r["date"] for r in rows]
    frequencies = [r_number(r["frequency"]) for r in rows] if "frequency" in rows[0] else None
    lfq = lfq_create(lengths, dates, frequencies, **kwargs)  # type: ignore[arg-type]
    assert_same_lfq(lfq, folder)


@pytest.mark.parametrize("case", MODIFY_CASES, ids=[c["case"] for c in MODIFY_CASES])
def test_lfq_modify_matches_r(case: dict[str, str]) -> None:
    folder = OUTPUT / "lfqmodify" / case["case"]
    lfq = LfqData.from_csv(folder / "input.csv")
    kwargs = modify_kwargs(folder)

    error = folder / "error.txt"
    shape = folder / "shape.txt"
    if error.exists():
        r_message = error.read_text().strip()
        with pytest.raises(ParrotfishError) as raised:
            lfq_modify(lfq, **kwargs)  # type: ignore[arg-type]
        assert raises_as_r(raised.value, r_message), f"R: {r_message}; Python: {raised.value}"
        return
    if shape.exists():
        with pytest.raises(ParrotfishError, match=NO_RESULT):
            lfq_modify(lfq, **kwargs)  # type: ignore[arg-type]
        return
    assert_same_lfq(lfq_modify(lfq, **kwargs), folder)  # type: ignore[arg-type]
