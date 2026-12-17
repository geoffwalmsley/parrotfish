"""R parity of parrotfish.vpa.lfq_raise: the lfqRaise reference cases.

Reads the cases (reference/cases/lfqraise.csv) and R's inputs and outputs (reference/output/
lfqraise/<case>/) and compares at the tiers of TECHNICAL.md, "Tolerance tiers", as
crates/parrotfish-core/tests/parity/lfqraise.rs does in Rust:

- CLOSE: the raised catch and the raising table's landings, sample weights and factors,
  |python - r| <= 1e-12 |r| + 1e-12, or both the same non-finite value. Every value is
  bit-identical on x86_64 Linux (as CI) and on aarch64 macOS.
- EXACT: whether the raised catch is a vector or a matrix, and its shape; the raising table's
  first column's name, its groups and ``estimated``; whether R stops, and why (the core's
  message for R's, with the same names, numbers, years and samples).

Named landings and sample weights (R's ``c("2016" = 240000)``) go in as dicts, a data frame
catch as a pandas DataFrame; where the data makes an ``LfqData``, the case runs through it too.
"""

import csv
import math
import re
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from parrotfish import LfqData, ParrotfishError
from parrotfish.vpa import Raised, lfq_raise

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
OUTPUT = REFERENCE / "output" / "lfqraise"
CLOSE_REL = 1e-12
CLOSE_ABS = 1e-12

with (REFERENCE / "cases" / "lfqraise.csv").open(newline="") as f:
    CASES = list(csv.DictReader(f))

# R's stop() messages and the core's (crates/parrotfish-core/src/error.rs), which keep R's
# names, numbers, years and samples: each pattern's groups fill the core's message.
MESSAGES = [
    (
        r"'(\w+)' has to have one value per (\w+) \((\d+)\), but has (\d+)\.",
        "{0} has to have one value per {1} ({2}), but has {3}",
    ),
    (
        r"The names of '(\w+)' do not match the years of the lfq data \((.*)\)\.",
        "the names of {0} do not match the years of the data ({1})",
    ),
    (r"'(\w+)' has to be finite and >= 0\.", "{0} has to be finite and >= 0"),
    (
        r"The following samples have no fish \(or weight\) but positive landings and cannot be"
        r" raised: (.*)\.",
        "these samples have no fish (or weight) but positive landings and cannot be raised: {0}",
    ),
    (
        r"by = 'year' requires the dates of the samples \(lfq\$dates\)\.",
        "raising by year needs the date of every sample",
    ),
    (
        r"Please provide the sample weight \(sampleWeight\) or the parameters of the"
        r" length-weight relationship \(a and b\)\.",
        "raising needs the sample weight or the length-weight relationship's a and b",
    ),
]
ROWS = "The number of rows of the catch matrix does not match the number of length classes."


def raises_as_r(error: ParrotfishError, r_message: str) -> bool:
    if r_message == ROWS:
        rows = r"the catch has \d+ rows, but there are \d+ length classes"
        return re.fullmatch(rows, str(error)) is not None
    for pattern, message in MESSAGES:
        found = re.fullmatch(pattern, r_message)
        if found is not None:
            return str(error) == message.format(*found.groups())
    return False


def r_number(text: str) -> float:
    if text in ("NA", "NaN"):
        return math.nan
    if text in ("Inf", "-Inf"):
        return math.inf if text == "Inf" else -math.inf
    return float(text)


def name_values(path: Path) -> list[tuple[str, str]]:
    """The rows of a ``name,value`` file R wrote."""
    return [
        (name, value)
        for name, value in (line.split(",", 1) for line in path.read_text().splitlines()[1:])
    ]


def per_group(path: Path) -> list[float] | dict[str, float]:
    """landings.csv or sampleweight.csv: a column ``value``, or ``name,value`` for R's named
    vector, a dict here."""
    if path.read_text().splitlines()[0] == "value":
        return [r_number(v) for v in path.read_text().splitlines()[1:]]
    return {name: r_number(value) for name, value in name_values(path)}


def read_catch(path: Path) -> Any:
    """A catch R wrote: a vector (header ``catch``), a matrix (``catch1``, ...) or a data frame
    (``frame1``, ...)."""
    lines = path.read_text().splitlines()
    header = lines[0].split(",")
    values = np.array([[r_number(v) for v in line.split(",")] for line in lines[1:]])
    if header == ["catch"]:
        return values[:, 0]
    if header[0].startswith("frame"):
        pandas = pytest.importorskip("pandas")
        return pandas.DataFrame(values, columns=header)
    return values


def inputs(folder: Path) -> tuple[dict[str, Any], Any, dict[str, Any]]:
    """R's data, landings and other arguments as the binding takes them."""
    mid_lengths = [r_number(v) for v in (folder / "midlengths.csv").read_text().split()[1:]]
    data: dict[str, Any] = {"mid_lengths": mid_lengths, "catch": read_catch(folder / "catch.csv")}
    dates = folder / "dates.csv"
    if dates.exists():
        data["dates"] = dates.read_text().split()[1:]
    options: dict[str, Any] = {}
    weight = folder / "sampleweight.csv"
    if weight.exists():
        options["sample_weight"] = per_group(weight)
    for name, value in name_values(folder / "lw.csv"):
        options[name] = r_number(value)
    for name, value in name_values(folder / "options.csv"):
        options[name] = value
    return data, per_group(folder / "landings.csv"), options


def as_lfq_data(data: dict[str, Any]) -> LfqData | None:
    """The data as an ``LfqData``, where it is one: a catch matrix with a date per sample."""
    catch = data["catch"]
    if not (isinstance(catch, np.ndarray) and catch.ndim == 2 and "dates" in data):
        return None
    try:
        return LfqData(data["mid_lengths"], data["dates"], catch)
    except ParrotfishError:
        return None


def problems_of(raised: Raised, folder: Path) -> list[str]:
    problems: list[str] = []

    def check(what: str, x: float, rv: float) -> None:
        if x == rv or (math.isnan(x) and math.isnan(rv)):
            return
        finite = math.isfinite(x) and math.isfinite(rv)
        if not (finite and abs(x - rv) <= CLOSE_REL * abs(rv) + CLOSE_ABS):
            problems.append(f"{what}: {x!r} vs R {rv!r}")

    # EXACT: a vector stays a vector, a matrix or data frame becomes a matrix
    r_raised = read_catch(folder / "raised.csv")
    catch = raised["catch"]
    assert catch.dtype == np.float64
    assert catch.shape == r_raised.shape
    for i, (x, rv) in enumerate(zip(catch.ravel(), r_raised.ravel(), strict=True)):
        check(f"catch[{i + 1}]", x, rv)

    with (folder / "raising.csv").open(newline="") as f:
        rows = list(csv.reader(f))
    raising = raised["raising"]
    # EXACT: the first column's name, the groups and estimated
    assert rows[0] == [raising["by"], "landings", "sampleWeight", "estimated", "factor"]
    assert raising["group"] == [row[0] for row in rows[1:]]
    assert {row[3] for row in rows[1:]} == {"TRUE" if raising["estimated"] else "FALSE"}
    for column, key in ((1, "landings"), (2, "sampleWeight"), (4, "factor")):
        values = raising[key]  # type: ignore[literal-required]
        assert values.dtype == np.float64
        assert len(values) == len(rows) - 1, key
        for i, (x, row) in enumerate(zip(values, rows[1:], strict=True)):
            check(f"raising {key}[{i + 1}]", x, r_number(row[column]))
    return problems


def test_every_case_has_an_output_folder_and_back() -> None:
    assert sorted(c["case"] for c in CASES) == sorted(p.name for p in OUTPUT.iterdir())
    assert len(CASES) == 38


@pytest.mark.parametrize("case", CASES, ids=[c["case"] for c in CASES])
def test_lfq_raise_matches_r(case: dict[str, str]) -> None:
    folder = OUTPUT / case["case"]
    data, landings, options = inputs(folder)
    lfq = as_lfq_data(data)
    error = folder / "error.txt"
    if error.exists():
        r_message = error.read_text().strip()
        for d in (data, lfq):
            if d is None:
                continue
            with pytest.raises(ParrotfishError) as raised_error:
                lfq_raise(d, landings, **options)
            assert raises_as_r(raised_error.value, r_message), (
                f"R: {r_message}; Python: {raised_error.value}"
            )
        return
    raised = lfq_raise(data, landings, **options)
    assert problems_of(raised, folder)[:10] == []
    if lfq is not None:
        from_lfq = lfq_raise(lfq, landings, **options)
        np.testing.assert_array_equal(from_lfq["catch"], raised["catch"])
        assert from_lfq["raising"]["group"] == raised["raising"]["group"]
        np.testing.assert_array_equal(from_lfq["raising"]["factor"], raised["raising"]["factor"])


def test_cases_run_through_lfq_data_too() -> None:
    """Most cases are a catch matrix with a date per sample: they run through LfqData."""
    through = [c["case"] for c in CASES if as_lfq_data(inputs(OUTPUT / c["case"])[0]) is not None]
    assert len(through) == 30
