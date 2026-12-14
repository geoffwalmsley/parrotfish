"""R parity of parrotfish.mortality: the M_empirical and catchCurve reference cases.

Reads the cases (reference/cases/mempirical.csv, catchcurve.csv) and R's inputs and outputs
(reference/output/mempirical/<case>/, catchcurve/<case>/) and compares at the tiers of
TECHNICAL.md, "Tolerance tiers", as crates/parrotfish-core/tests/parity.rs does in Rust:

- CLOSE: M_empirical's estimates; catchCurve's re-binned classes and catch, points, lines
  (intercept, slope, its standard error, r.squared, Z, se, the confidence interval, FM) and
  selection ogive, |python - r| <= 1e-12 |r| + 1e-12, or both the same non-finite value. On
  x86_64 Linux (as CI) they are bit-identical; elsewhere a few differ in the last bits, where
  the maths library does (TECHNICAL.md, "Maths library").
- EXACT: M_empirical's row names and body lengths; each line's first and last point and its
  residual degrees of freedom; whether there is a selection ogive, whether it has L50 to L95
  (not for age data), R's names of its values, and whether it warns that the ogive could not
  be estimated; whether R stops, and why.
"""

import csv
import math
import re
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from parrotfish import ParrotfishError
from parrotfish.mortality import catch_curve, catch_curve_age, m_empirical

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
OUTPUT = REFERENCE / "output"
CLOSE_REL = 1e-12
# R's warning when the selection ogive cannot be estimated, word for word
OGIVE_NOT_ESTIMATED = (
    "The selection ogive could not be estimated: fewer than two length or age classes below the"
    " regression interval have an observed selectivity between 0 and 1. The selection parameters"
    " (t50, L50, ...) are NA. Try a regression interval (reg_int) that starts at a larger length"
    " or age."
)
CLOSE_ABS = 1e-12


def read_cases(family: str) -> list[dict[str, str]]:
    with (REFERENCE / "cases" / f"{family}.csv").open(newline="") as f:
        return list(csv.DictReader(f))


M_CASES = read_cases("mempirical")
CC_CASES = read_cases("catchcurve")

# Where R stops, R's message and the start of the message parrotfish gives (a regular
# expression), as same_error in crates/parrotfish-core/tests/parity.rs pairs them.
MESSAGES = [
    # M_empirical: R's message, two of which the core corrects (TECHNICAL.md, "Errors")
    ("RikhterEfanov requires K_l and tm50", "RikhterEfanov requires tm50$"),
    ("Then_max requires tmax", "Then_tmax requires tmax$"),
    # catchCurve
    ("'to' must be a finite number", "bin_size must be finite and positive"),
    ("0 (non-NA) cases", "the regression has no points without a missing value"),
    (
        "Age/length classes and catch vector do not have the same length!",
        r"\d+ length or age classes, but \d+ catches",
    ),
    ("incorrect length for 'group'", r"\d+ length or age classes, but \d+ catches"),
    ("Either length L or age t has to be provided", "VBGF needs lengths, and the first"),
    (
        "It is not possible to estimate the selection ogive for the cumulative",
        "the selection ogive cannot be estimated from the cumulative catch curve",
    ),
    ("NA/NaN argument", "auto finds no regression line"),
    ("NA/NaN/Inf in 'x'", "the regression has an infinite x"),
    ("NA/NaN/Inf in 'y'", "the regression has an infinite y"),
    ("The catch curve with constant time interval", "a catch matrix needs catch_columns"),
    (
        "The specified binSize is smaller than the bin size",
        r"bin_size \S+ is smaller than the width of the length classes",
    ),
    ("You need to assign values to Linf and K", "the catch curve of length-frequency data needs"),
    ("binSize requires length-frequency data", "binSize re-bins length classes"),
    ("catch_columns has to contain column numbers", r"catch column \d+ is not in the catch"),
    ("catch_columns selects columns of a catch matrix", "catch_columns selects columns"),
    ("invalid 'times' argument", "the cohort"),
    ("missing value where TRUE/FALSE needed", "re-binning needs at least two length classes"),
    ("number of items to replace is not a multiple", "cannot re-bin the negative mid-length"),
    ("reg_int has to contain the numbers", r"regression line from point \d+ to \d+"),
    # M_empirical's other messages are R's (last: "binSize requires" is catchCurve's)
    (" requires ", r"^\w+ requires [\w, ]+$"),
]


def raises_as_r(error: ParrotfishError, r_message: str) -> bool:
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


def read_rows(path: Path) -> list[list[str]]:
    """The rows of a CSV file R wrote, below its header."""
    return [line.split(",") for line in path.read_text().splitlines()[1:]]


def r_error(folder: Path) -> str | None:
    error = folder / "error.txt"
    return error.read_text().strip() if error.exists() else None


class CloseCount:
    """Values compared at CLOSE, and how many are bit-identical."""

    def __init__(self) -> None:
        self.problems: list[str] = []

    def check(self, what: str, python: float, r: float) -> None:
        if python == r or (math.isnan(python) and math.isnan(r)):
            return
        finite = math.isfinite(python) and math.isfinite(r)
        if not (finite and abs(python - r) <= CLOSE_REL * abs(r) + CLOSE_ABS):
            self.problems.append(f"{what}: {python!r} vs R {r!r}")

    def assert_ok(self) -> None:
        assert self.problems[:10] == []


# ---- M_empirical ----------------------------------------------------------------------------


def m_inputs(folder: Path) -> tuple[list[str], dict[str, Any]]:
    """R's arguments: ``method.csv``, ``inputs.csv`` and ``Bl.csv``."""
    kwargs: dict[str, Any] = {}
    for name, value in read_rows(folder / "inputs.csv"):
        kwargs[name] = value == "TRUE" if name == "schooling" else r_number(value)
    if (folder / "Bl.csv").exists():
        kwargs["Bl"] = [r_number(r[0]) for r in read_rows(folder / "Bl.csv")]
    method = [r[0] for r in read_rows(folder / "method.csv")]
    return method, kwargs


def test_every_case_has_an_output_folder_and_back() -> None:
    for family, cases in (("mempirical", M_CASES), ("catchcurve", CC_CASES)):
        assert sorted(c["case"] for c in cases) == sorted(
            p.name for p in (OUTPUT / family).iterdir()
        )
    assert (len(M_CASES), len(CC_CASES)) == (33, 85)


@pytest.mark.parametrize("case", M_CASES, ids=[c["case"] for c in M_CASES])
def test_m_empirical_matches_r(case: dict[str, str]) -> None:
    folder = OUTPUT / "mempirical" / case["case"]
    method, kwargs = m_inputs(folder)
    r_message = r_error(folder)
    if r_message is not None:
        with pytest.raises(ParrotfishError) as raised:
            m_empirical(method, **kwargs)
        assert raises_as_r(raised.value, r_message), f"R: {r_message}; Python: {raised.value}"
        return
    result = m_empirical(method, **kwargs)
    count = CloseCount()
    if (folder / "Ml.csv").exists():
        assert "Ml" in result
        rows = read_rows(folder / "Ml.csv")
        assert len(result["Ml"]) == len(rows)
        for b, m, (r_b, r_m) in zip(result["Bl"], result["Ml"], rows, strict=True):
            assert b == r_number(r_b)
            count.check(f"Ml at Bl = {b}", m, r_number(r_m))
    else:
        assert "M" in result
        rows = [line.rsplit(",", 1) for line in (folder / "M.csv").read_text().splitlines()[1:]]
        assert result["names"] == [None if n == "NA" else n for n, _ in rows]
        assert result["M"].dtype == np.float64
        for name, m, (_, r_m) in zip(result["names"], result["M"], rows, strict=True):
            count.check(str(name), m, r_number(r_m))
    count.assert_ok()


# ---- catchCurve -----------------------------------------------------------------------------


def cc_inputs(folder: Path) -> tuple[dict[str, Any], dict[str, float], dict[str, Any], bool]:
    """R's data (as the binding takes it), growth parameters and options, and whether the data
    are ages."""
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
    if ages.exists():
        age_lines = ages.read_text().splitlines()
        age: Any = [r_number(v) for v in age_lines[1:]] if age_lines[0] == "age" else age_lines[1:]
        data: dict[str, Any] = {"age": age, "catch": catch}
    else:
        mid_lengths = [r_number(r[0]) for r in read_rows(folder / "midlengths.csv")]
        data = {"mid_lengths": mid_lengths, "catch": catch}

    par: dict[str, float] = {}
    kwargs: dict[str, Any] = {}
    for name, value in read_rows(folder / "param.csv"):
        if name == "M":
            kwargs["M"] = r_number(value)
        else:
            par[name] = r_number(value)
    for name, value in read_rows(folder / "options.csv"):
        if name == "catch_columns" and value != "NA":
            kwargs["catch_columns"] = [int(v) for v in value.split(" ")]
        elif name in ("cumulative", "calc_ogive", "auto"):
            kwargs[name] = value == "TRUE"
        elif name == "reg_int" and value:
            kwargs["reg_int"] = [tuple(int(v) for v in p.split(" ")) for p in value.split(";")]
        elif name == "binSize":
            kwargs["bin_size"] = r_number(value)
    return data, par, kwargs, ages.exists()


def run_catch_curve(folder: Path) -> Any:
    data, par, kwargs, is_age = cc_inputs(folder)
    if is_age:
        assert par == {}
        return catch_curve_age(data, **kwargs)
    return catch_curve(data, par, **kwargs)


def compare_catch_curve(result: Any, folder: Path) -> None:
    count = CloseCount()
    rebinned = folder / "rebinned.csv"
    assert (result["rebinned"] is not None) == rebinned.exists()
    if rebinned.exists():
        rows = read_rows(rebinned)
        catch = np.asarray(result["rebinned"]["catch"])
        if catch.ndim == 1:
            catch = catch[:, None]
        assert catch.shape == (len(rows), len(rows[0]) - 1)
        for i, row in enumerate(rows):
            count.check(f"midLengths[{i}]", result["rebinned"]["mid_lengths"][i], r_number(row[0]))
            for j, v in enumerate(row[1:]):
                count.check(f"catch[{i}, {j}]", catch[i, j], r_number(v))

    points = read_rows(folder / "points.csv")
    assert len(result["x"]) == len(result["y"]) == len(points)
    for i, (x, y) in enumerate(points):
        count.check(f"x[{i}]", result["x"][i], r_number(x))
        count.check(f"y[{i}]", result["y"][i], r_number(y))

    lines = read_rows(folder / "lines.csv")
    assert len(result["lines"]) == len(lines)
    for i, (line, r) in enumerate(zip(result["lines"], lines, strict=True)):
        # from, to and df: EXACT
        assert [str(p) for p in line["reg_int"][:2]] == r[:2], f"line {i}"
        assert str(line["df_residual"]) == r[6], f"line {i}"
        fm = math.nan if line["FM"] is None else line["FM"]
        values = [
            ("intercept", line["intercept"], r[2]),
            ("slope", line["slope"], r[3]),
            ("se_slope", line["se_slope"], r[4]),
            ("r_squared", line["r_squared"], r[5]),
            ("Z", line["Z"], r[7]),
            ("se", line["se"], r[8]),
            ("ci_low", line["confidence_int"][0], r[9]),
            ("ci_high", line["confidence_int"][1], r[10]),
            ("FM", fm, r[11]),
        ]
        for what, a, b in values:
            count.check(f"line {i} {what}", a, r_number(b))

    ogive = folder / "ogive.csv"
    assert (result["ogive"] is not None) == ogive.exists()
    if ogive.exists():
        o = result["ogive"]
        names = ["intercept", "T1", "T2", "t50", "t75", "t95"]
        # age data has no L50, L75 or L95, and R's result no element of that name
        lengths = [o["L50"], o["L75"], o["L95"]]
        assert all(v is None for v in lengths) or all(v is not None for v in lengths)
        if o["L50"] is not None:
            names += ["L50", "L75", "L95"]
        rows = read_rows(ogive)
        assert [r[0] for r in rows] == names
        for name, row in zip(names, rows, strict=True):
            # R's names for its values (T1 and T2 are not in its result)
            if name not in ("T1", "T2"):
                assert row[2] == name, f"R names {name} {row[2]!r}"
            count.check(name, o[name], r_number(row[1]))
        # R's warning that the ogive could not be estimated, and parrotfish's
        warnings = folder / "warnings.txt"
        r_warning = (
            OGIVE_NOT_ESTIMATED
            if warnings.exists() and OGIVE_NOT_ESTIMATED in warnings.read_text()
            else None
        )
        assert o["warning"] == r_warning
        sobs = read_rows(folder / "sobs.csv")
        assert len(o["Sobs"]) == len(o["ln_1_S_1"]) == len(sobs)
        for i, (s, ln) in enumerate(sobs):
            count.check(f"Sobs[{i}]", o["Sobs"][i], r_number(s))
            count.check(f"ln_1_S_1[{i}]", o["ln_1_S_1"][i], r_number(ln))
        sest = read_rows(folder / "sest.csv")
        assert len(o["Sest"]) == len(sest)
        for i, (s,) in enumerate(sest):
            count.check(f"Sest[{i}]", o["Sest"][i], r_number(s))
    count.assert_ok()


@pytest.mark.parametrize("case", CC_CASES, ids=[c["case"] for c in CC_CASES])
def test_catch_curve_matches_r(case: dict[str, str]) -> None:
    folder = OUTPUT / "catchcurve" / case["case"]
    r_message = r_error(folder)
    if r_message is not None:
        with pytest.raises(ParrotfishError) as raised:
            run_catch_curve(folder)
        assert raises_as_r(raised.value, r_message), f"R: {r_message}; Python: {raised.value}"
        return
    compare_catch_curve(run_catch_curve(folder), folder)
