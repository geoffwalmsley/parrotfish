"""R parity of parrotfish.vpa: the VPA reference cases.

Reads the cases (reference/cases/vpa.csv) and R's inputs and outputs (reference/output/vpa/
<case>/) and compares at the tiers of TECHNICAL.md, "Tolerance tiers", as
crates/parrotfish-core/tests/parity/vpa.rs does in Rust:

- CLOSE: every output (``classes.num``, ``catch.cohort``, ``catch_numbers``, ``FM_calc``,
  ``Z``, ``survivors_L1``, ``survivors_L2``, ``annualMeanNr``, ``natLoss``,
  ``meanBodyWeight``, ``meanBiomassTon``, ``yieldTon``) and the raising table's landings,
  sample weights and factors, |python - r| <= 1e-12 |r| + 1e-12, or both the same non-finite
  value. Every value is bit-identical on x86_64 Linux (as CI) and on aarch64 macOS.
- EXACT: which outputs R's result has; R's warnings and printed messages, word for word and in
  order; the raising table's first column's name, its groups and ``estimated``; whether R
  stops, and why.

The 25 cases with ``landings`` (#134) pass R's ``landings``, ``sampleWeight`` and ``raiseBy``,
named vectors as dicts, and the data's dates in its dict.
"""

import csv
import math
import re
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from parrotfish import ParrotfishError
from parrotfish.vpa import vpa_age, vpa_length

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
OUTPUT = REFERENCE / "output" / "vpa"
CLOSE_REL = 1e-12
CLOSE_ABS = 1e-12

with (REFERENCE / "cases" / "vpa.csv").open(newline="") as f:
    CASES = list(csv.DictReader(f))

# R's names of the outputs, and the binding's
OUTPUTS = {
    "classes.num": "classes_num",
    "catch.cohort": "catch_cohort",
    "catch_numbers": "catch_numbers",
    "FM_calc": "FM_calc",
    "Z": "Z",
    "survivors_L1": "survivors_L1",
    "survivors_L2": "survivors_L2",
    "annualMeanNr": "annualMeanNr",
    "natLoss": "natLoss",
    "meanBodyWeight": "meanBodyWeight",
    "meanBiomassTon": "meanBiomassTon",
    "yieldTon": "yieldTon",
}

# Where R stops, R's message (a part of it) and the message parrotfish gives (a regular
# expression), as same_error in crates/parrotfish-core/tests/parity/vpa.rs pairs them.
MESSAGES = [
    ("Please provide either the terminal exploitation rate", "VPA needs the terminal fishing"),
    ("'terminalF' has to be > 0.", "^terminalF has to be > 0$"),
    ("'terminalE' has to be > 0 and < 1.", "^terminalE has to be > 0 and < 1$"),
    ("'terminalF' has to be a finite number.", "^terminalF has to be a finite number$"),
    ("'terminalE' has to be a finite number.", "^terminalE has to be a finite number$"),
    ("incorrect number of dimensions", "catch_columns selects columns of a catch matrix"),
    ("subscript out of bounds", r"catch column \d+ is not in the catch matrix"),
    ("undefined columns selected", r"catch column \d+ is not in the catch matrix"),
    ("VPA requires information about the length-weight", "VPA needs the length-weight"),
    ("Please provide a natural mortality estimate", "VPA needs the natural mortality M"),
    ("classes and catch do not have the same length!", r"\d+ length or age classes, but \d+"),
    ("Midlengths and catch do not have the same length!", r"\d+ length or age classes, but \d+"),
    ("invalid 'times' argument", "the cohort on the catch matrix's diagonal has"),
    ("not applicable to catch in weight", "need the catch in numbers, not in weight"),
    ("Cohort analysis is not applicable to length", "needs a catch vector, or catch_columns"),
    ("replacement has length zero", "the length-based VPA needs Linf"),
    ("argument is of length zero", "the length-based VPA needs Linf|more than one class"),
    ("result would be too long a vector", "VPA needs a catch in at least one class"),
    ("invalid function value in 'optimize'", "the VPA needs more than one class"),
    ("missing value where TRUE/FALSE needed", "a missing value where VPA needs TRUE or FALSE"),
    # landings (lfqRaise's stops, as test_parity_lfqraise.py pairs them)
    ("'landings' is only available for the length-based", "^landings are only available for"),
    ("With 'landings', the catch is raised to numbers", "^with landings, the catch is raised"),
    ("Please provide the sample weight (sampleWeight)", "^raising needs the sample weight or"),
    (
        "'landings' has to have one value per sample (8), but has 2.",
        r"^landings has to have one value per sample \(8\), but has 2$",
    ),
    (
        "cannot be raised: 2016-04-02.",
        "^these samples have no fish .* and cannot be raised: 2016-04-02$",
    ),
]


def raises_as_r(error: ParrotfishError, r_message: str) -> bool:
    unit = re.match(r"^(.*) not known\. Please use either", r_message)
    if unit is not None:
        return str(error) == f"catch_unit {unit[1]} is not known"
    for r, pattern in MESSAGES:
        if r in r_message:
            return re.search(pattern, str(error)) is not None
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


def lines_of(path: Path) -> list[str]:
    return path.read_text().splitlines() if path.exists() else []


def per_group(path: Path) -> list[float] | dict[str, float]:
    """landings.csv or sampleweight.csv: a column ``value``, or ``name,value`` for R's named
    vector, a dict here."""
    if path.read_text().splitlines()[0] == "value":
        return [r_number(v) for v in path.read_text().splitlines()[1:]]
    return {name: r_number(value) for name, value in name_values(path)}


def inputs(folder: Path) -> tuple[bool, dict[str, Any], dict[str, Any], dict[str, Any]]:
    """Whether the data are ages, and R's data, parameters and options as the binding takes
    them."""
    lines = (folder / "catch.csv").read_text().splitlines()
    header = lines[0].split(",")
    values = np.array([[r_number(v) for v in line.split(",")] for line in lines[1:]])
    catch: Any
    if header == ["catch"]:
        catch = values[:, 0] if len(values) else np.array([], dtype=np.float64)
    elif header[0].startswith("frame"):
        pandas = pytest.importorskip("pandas")
        catch = pandas.DataFrame(values, columns=header)
    else:
        catch = values
    ages = folder / "ages.csv"
    data: dict[str, Any]
    if ages.exists():
        age_lines = ages.read_text().splitlines()
        age: list[Any] = (
            [r_number(a) for a in age_lines[1:]] if age_lines[0] == "age" else age_lines[1:]
        )
        data = {"age": age, "catch": catch}
    else:
        mid_lengths = [r_number(v) for v in (folder / "midlengths.csv").read_text().split()[1:]]
        data = {"mid_lengths": mid_lengths, "catch": catch}
        dates = folder / "dates.csv"
        if dates.exists():
            data["dates"] = dates.read_text().split()[1:]

    par: dict[str, Any] = {}
    for name, value in name_values(folder / "param.csv"):
        if name == "M":
            par.setdefault("M", []).append(r_number(value))
        else:
            par[name] = r_number(value)

    names = {
        "catch_corFac": "catch_cor_fac",
        "terminalF": "terminal_F",
        "terminalE": "terminal_E",
    }
    options: dict[str, Any] = {}
    for name, value in name_values(folder / "options.csv"):
        if name == "catch_columns":
            options[name] = None if value == "NA" else [int(c) for c in value.split(" ")]
        elif name == "catch_unit":
            options[name] = None if value == "NA" else value
        elif name in names:
            options[names[name]] = r_number(value)
        elif name == "plus_group":
            options[name] = value == "TRUE"
        else:
            options[name] = value
    # landings, sampleWeight and raiseBy, when the case has landings
    landings = folder / "landings.csv"
    if landings.exists():
        options["landings"] = per_group(landings)
        weight = folder / "sampleweight.csv"
        if weight.exists():
            options["sample_weight"] = per_group(weight)
        for name, value in name_values(folder / "raise.csv"):
            assert name == "raiseBy"
            options["raise_by"] = value
    return ages.exists(), data, par, options


def r_results(folder: Path) -> dict[str, list[float]]:
    results: dict[str, list[float]] = {}
    for line in (folder / "results.csv").read_text().splitlines()[1:]:
        output, _, value = line.split(",")
        results.setdefault(output, []).append(r_number(value))
    return results


def test_every_case_has_an_output_folder_and_back() -> None:
    assert sorted(c["case"] for c in CASES) == sorted(p.name for p in OUTPUT.iterdir())
    assert len(CASES) == 114
    assert len([c for c in CASES if c["landings"]]) == 25


@pytest.mark.parametrize("case", CASES, ids=[c["case"] for c in CASES])
def test_vpa_matches_r(case: dict[str, str]) -> None:
    folder = OUTPUT / case["case"]
    is_age, data, par, options = inputs(folder)
    vpa = vpa_age if is_age else vpa_length
    error = folder / "error.txt"
    if error.exists():
        r_message = error.read_text().strip()
        with pytest.raises(ParrotfishError) as raised:
            vpa(data, par, **options)
        assert raises_as_r(raised.value, r_message), f"R: {r_message}; Python: {raised.value}"
        return
    result = vpa(data, par, **options)
    # EXACT: R's warnings and printed messages, in order
    assert result["warnings"] == lines_of(folder / "warnings.txt")
    messages = [line for m in result["messages"] for line in m.splitlines()]
    assert messages == lines_of(folder / "messages.txt")
    # CLOSE: every output R's result has, and none it does not
    r = r_results(folder)
    problems: list[str] = []
    for r_name, key in OUTPUTS.items():
        values = result[key]  # type: ignore[literal-required]
        if r_name not in r:
            assert values is None, f"{key}: R has none"
            continue
        assert values is not None, f"{key}: Python has none"
        assert values.dtype == np.float64
        assert len(values) == len(r[r_name]), key
        for i, (x, rv) in enumerate(zip(values, r[r_name], strict=True)):
            if x == rv or (math.isnan(x) and math.isnan(rv)):
                continue
            finite = math.isfinite(x) and math.isfinite(rv)
            if not (finite and abs(x - rv) <= CLOSE_REL * abs(rv) + CLOSE_ABS):
                problems.append(f"{r_name}[{i + 1}]: {x!r} vs R {rv!r}")
    assert set(r) <= set(OUTPUTS), f"unknown outputs in results.csv: {set(r) - set(OUTPUTS)}"
    # the raising table, when R's result has one: its groups EXACT, its numbers CLOSE
    raising = result["raising"]
    if not (folder / "raising.csv").exists():
        assert raising is None, "raising: R has none"
    else:
        assert raising is not None, "raising: Python has none"
        with (folder / "raising.csv").open(newline="") as f:
            rows = list(csv.reader(f))
        assert rows[0] == [raising["by"], "landings", "sampleWeight", "estimated", "factor"]
        assert raising["group"] == [row[0] for row in rows[1:]]
        assert {row[3] for row in rows[1:]} == {"TRUE" if raising["estimated"] else "FALSE"}
        for column, key in ((1, "landings"), (2, "sampleWeight"), (4, "factor")):
            numbers = raising[key]  # type: ignore[literal-required]
            assert numbers.dtype == np.float64
            assert len(numbers) == len(rows) - 1, key
            for i, (x, row) in enumerate(zip(numbers, rows[1:], strict=True)):
                rv = r_number(row[column])
                if not (x == rv or abs(x - rv) <= CLOSE_REL * abs(rv) + CLOSE_ABS):
                    problems.append(f"raising {key}[{i + 1}]: {x!r} vs R {rv!r}")
    assert problems[:10] == []
