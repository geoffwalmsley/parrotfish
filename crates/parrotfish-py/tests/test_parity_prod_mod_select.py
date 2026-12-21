"""R parity of parrotfish.production.prod_mod and parrotfish.selectivity.select: the prod_mod
and select reference cases.

Reads the cases (reference/cases/prodmod.csv, select.csv) and R's inputs and outputs
(reference/output/<family>/<case>/) and compares at the tiers of
crates/parrotfish-core/tests/parity/prod_mod.rs and select.rs (TECHNICAL.md, "Tolerance
tiers"):

- CLOSE (|python - r| <= 1e-12 |r| + 1e-12, or both the same non-finite value): ``prod_mod``'s
  ``year``, ``Y``, ``f``, ``CPUE``, ``ln_CPUE``, both regressions' ``a`` and ``b``, MSY, fMSY
  and virgin biomass; ``select``'s vectors, regression coefficients and scalars of both
  experiments. On x86_64 Linux (as CI) they are bit-identical.
- EXACT: whether R stops, and why.

The inputs the core rejects (TECHNICAL.md, "Differences between Rust and R") are checked
against what R does with them, as in Rust: ``lm()``'s "variable lengths differ" for ``prod_mod``
vectors of different lengths and for an empty mid-length label; results of length 0 for
``select`` without mesh sizes.
"""

import csv
import math
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from parrotfish import ParrotfishError
from parrotfish.production import prod_mod
from parrotfish.selectivity import select

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
OUTPUT = REFERENCE / "output"
CLOSE_REL = 1e-12
CLOSE_ABS = 1e-12


def read_cases(family: str) -> list[dict[str, str]]:
    with (REFERENCE / "cases" / f"{family}.csv").open(newline="") as f:
        return list(csv.DictReader(f))


PRODMOD_CASES = read_cases("prodmod")
SELECT_CASES = read_cases("select")


def r_number(text: str) -> float:
    if text in ("NA", "NaN"):
        return math.nan
    if text in ("Inf", "-Inf"):
        return math.inf if text == "Inf" else -math.inf
    return float(text)


def read_lines(path: Path) -> list[list[str]]:
    """Every row of a CSV file R wrote, its header first."""
    with path.open(newline="") as f:
        return list(csv.reader(f))


def r_error(folder: Path) -> str | None:
    error = folder / "error.txt"
    return error.read_text().strip() if error.exists() else None


def same(python: float, r: float) -> bool:
    if python == r or (math.isnan(python) and math.isnan(r)):
        return True
    finite = math.isfinite(python) and math.isfinite(r)
    return finite and abs(python - r) <= CLOSE_REL * abs(r) + CLOSE_ABS


# R's stop, and the start of the message the core gives for it (or for the input it rejects
# where R stops later, as `same_error` and the families' checks in the Rust parity tests).
R_STOPS = {
    "0 (non-NA) cases": ["the regression has no points without a missing value"],
    "NA/NaN/Inf in 'x'": ["the regression has an infinite x"],
    "NA/NaN/Inf in 'y'": ["the regression has an infinite y"],
    "variable lengths differ (found for 'f')": ["prod_mod's Y ("],
    "variable lengths differ (found for 'classes.num')": [
        "age class ",
        "0 length classes and ",
        "10 length classes and 9 rows",
    ],
    "The method requires midpoints of length classes (midLengths).": [
        "The method requires midpoints of length classes (midLengths)."
    ],
    "Please indicate if a gillnet or trawl selectivity experiment was peroformed "
    "(see 'param$type').": [
        "Please indicate if a gillnet or trawl selectivity experiment was performed"
    ],
    "subscript out of bounds": ["CatchPerNet_mat needs a column per net, two, got 1"],
    "object 'res2' not found": ['select\'s type must be "gillnet" or "trawl_net", got'],
}


def assert_stops_as_r(message: str, r_message: str) -> None:
    starts = R_STOPS.get(r_message)
    assert starts is not None, f"R stops with {r_message!r}, Python with {message!r}"
    assert any(message.startswith(s) for s in starts), f"R: {r_message!r}, Python: {message!r}"


class Count:
    def __init__(self) -> None:
        self.problems: list[str] = []

    def close(self, what: str, python: float, r: float) -> None:
        if not same(python, r):
            self.problems.append(f"{what}: {python!r} vs R {r!r}")

    def vectors(self, folder: Path, result: dict[str, Any], names: list[tuple[str, str]]) -> None:
        """``vectors.csv``: a column per vector, by its R name (``names``: R's, Python's)."""
        header, *rows = read_lines(folder / "vectors.csv")
        assert header == [r for r, _ in names], f"vectors.csv: {header}"
        for j, (r_name, key) in enumerate(names):
            values = result[key]
            assert isinstance(values, np.ndarray), key
            assert values.dtype == np.float64, key
            if len(values) != len(rows):
                self.problems.append(f"{r_name}: {len(values)} values vs R {len(rows)}")
                continue
            for i, (v, row) in enumerate(zip(values, rows, strict=True)):
                self.close(f"{r_name}[{i + 1}]", float(v), r_number(row[j]))

    def scalars(self, folder: Path, scalars: list[tuple[str, float]]) -> None:
        """``result.csv``: ``name,value``, in this order."""
        r_rows = read_lines(folder / "result.csv")[1:]
        assert [n for n, _ in r_rows] == [n for n, _ in scalars], f"result.csv: {r_rows}"
        for (name, v), (_, r) in zip(scalars, r_rows, strict=True):
            self.close(name, v, r_number(r))

    def assert_ok(self) -> None:
        assert not self.problems, "\n".join(self.problems[:20])


def test_every_case_has_an_output_folder_and_back() -> None:
    for family, cases in (("prodmod", PRODMOD_CASES), ("select", SELECT_CASES)):
        assert sorted(c["case"] for c in cases) == sorted(
            p.name for p in (OUTPUT / family).iterdir()
        )
    assert (len(PRODMOD_CASES), len(SELECT_CASES)) == (18, 32)


# ---- prod_mod -------------------------------------------------------------------------------


def prod_mod_inputs(folder: Path) -> dict[str, list[float]]:
    """``input.csv``: ``name,value``, a column repeating its name."""
    columns: dict[str, list[float]] = {}
    for name, value in read_lines(folder / "input.csv")[1:]:
        columns.setdefault(name, []).append(r_number(value))
    return columns


@pytest.mark.parametrize("case", PRODMOD_CASES, ids=[c["case"] for c in PRODMOD_CASES])
def test_prod_mod_matches_r(case: dict[str, str]) -> None:
    folder = OUTPUT / "prodmod" / case["case"]
    data = prod_mod_inputs(folder)
    r_message = r_error(folder)
    error: ParrotfishError | None = None
    try:
        p: Any = prod_mod(
            data.get("year", []), data.get("Y", []), f=data.get("f"), CPUE=data.get("CPUE")
        )
    except ParrotfishError as e:
        error = e
    if error is not None:
        assert r_message is not None, f"Python raises ({error}), R does not stop"
        assert_stops_as_r(str(error), r_message)
        return
    assert r_message is None, f"R stops ({r_message}), Python does not"
    assert list(p) == [
        "year",
        "Y",
        "f",
        "CPUE",
        "Schaefer_lm",
        "Fox_lm",
        "Schaefer_MSY",
        "Schaefer_fMSY",
        "Schaefer_Bv",
        "ln_CPUE",
        "Fox_MSY",
        "Fox_fMSY",
        "Fox_Bv",
    ]
    count = Count()
    vectors = ["year", "Y", "f", "CPUE", "ln_CPUE"]
    count.vectors(folder, p, [(name, name) for name in vectors])
    count.scalars(
        folder,
        [
            ("Schaefer_a", p["Schaefer_lm"][0]),
            ("Schaefer_b", p["Schaefer_lm"][1]),
            ("Fox_a", p["Fox_lm"][0]),
            ("Fox_b", p["Fox_lm"][1]),
            ("Schaefer_MSY", p["Schaefer_MSY"]),
            ("Schaefer_fMSY", p["Schaefer_fMSY"]),
            ("Schaefer_Bv", p["Schaefer_Bv"]),
            ("Fox_MSY", p["Fox_MSY"]),
            ("Fox_fMSY", p["Fox_fMSY"]),
            ("Fox_Bv", p["Fox_Bv"]),
        ],
    )
    count.assert_ok()


def test_prod_mod_takes_f_or_cpue_or_both() -> None:
    year, y, f = [2001, 2002, 2003], [10.0, 18.0, 23.0], np.array([2.0, 4.0, 6.0])
    from_f = prod_mod(year, y, f=f)
    from_cpue = prod_mod(year, y, CPUE=from_f["CPUE"])
    np.testing.assert_array_equal(from_cpue["f"], f)
    both = prod_mod(year, [math.nan] * 3, f=f, CPUE=from_f["CPUE"])
    assert both["Schaefer_lm"] == from_f["Schaefer_lm"]
    assert isinstance(from_f["Schaefer_lm"], tuple)
    np.testing.assert_array_equal(from_f["year"], year)


def test_prod_mod_rejects_what_r_has_no_result_for() -> None:
    with pytest.raises(ParrotfishError, match=r"Y \(3\), f \(2\) and CPUE \(0\) values"):
        prod_mod([1, 2, 3], [1.0, 2.0, 3.0], f=[1.0, 2.0])
    with pytest.raises(ParrotfishError, match="no points without a missing value"):
        prod_mod([1, 2, 3], [1.0, 2.0, 3.0])
    with pytest.raises(ParrotfishError, match="f must be a number or have 1 dimension"):
        prod_mod([1, 2], [1.0, 2.0], f=[[1.0, 2.0]])


# ---- select ---------------------------------------------------------------------------------


def select_inputs(folder: Path) -> tuple[Any, str | None, np.ndarray, list[float] | None]:
    """R's ``midLengths`` (numbers or labels; no file for ``NULL``), ``type``,
    ``CatchPerNet_mat`` and ``meshSizes``."""
    path = folder / "midlengths.csv"
    mid_lengths: Any = None
    if path.exists():
        header, *rows = read_lines(path)
        if header == ["length"]:
            mid_lengths = [r_number(row[0]) for row in rows]
        else:
            assert header == ["label"], f"midlengths.csv: {header}"
            # an empty label is an empty line, which csv.reader gives as []
            mid_lengths = [row[0] if row else "" for row in rows]
    _, *rows = read_lines(folder / "catch.csv")
    catch = np.array([[r_number(c) for c in row] for row in rows], dtype=float)
    select_type, mesh_sizes = None, None
    for name, value in read_lines(folder / "param.csv")[1:]:
        if name == "type":
            select_type = value
        elif name == "meshSizes":
            mesh_sizes = [r_number(v) for v in value.split(" ")]
        else:
            raise AssertionError(f"param.csv: {name}")
    return mid_lengths, select_type, catch, mesh_sizes


GILLNET_VECTORS = [
    ("classes.num", "classes_num"),
    ("SNet1", "SNet1"),
    ("SNet2", "SNet2"),
    ("lnNet2_Net1", "lnNet2_Net1"),
]
TRAWL_VECTORS = [
    ("classes.num", "classes_num"),
    ("SLobs", "SLobs"),
    ("SLest", "SLest"),
    ("lnSL", "lnSL"),
]


@pytest.mark.parametrize("case", SELECT_CASES, ids=[c["case"] for c in SELECT_CASES])
def test_select_matches_r(case: dict[str, str]) -> None:
    folder = OUTPUT / "select" / case["case"]
    mid_lengths, select_type, catch, mesh_sizes = select_inputs(folder)
    r_message = r_error(folder)
    error: ParrotfishError | None = None
    try:
        s: Any = select(mid_lengths, select_type, catch, mesh_sizes)
    except ParrotfishError as e:
        error = e
    if error is not None:
        message = str(error)
        if message == "select needs the mesh sizes (meshSizes)":
            # R computes with NULL: results of length 0
            assert (folder / "lengths.csv").exists(), f"Python raises ({message}); R gives results"
            return
        assert r_message is not None, f"Python raises ({message}), R does not stop"
        assert_stops_as_r(message, r_message)
        return
    assert r_message is None, f"R stops ({r_message}), Python does not"
    count = Count()
    if s["type"] == "gillnet":
        assert list(s) == ["type"] + [k for _, k in GILLNET_VECTORS] + [
            "linear_mod",
            "LmNet1",
            "LmNet2",
            "SF",
            "stand_dev",
        ]
        count.vectors(folder, s, GILLNET_VECTORS)
        scalars = [
            ("lm_a", s["linear_mod"][0]),
            ("lm_b", s["linear_mod"][1]),
            ("LmNet1", s["LmNet1"]),
            ("LmNet2", s["LmNet2"]),
            ("SF", s["SF"]),
            ("stand.dev", s["stand_dev"]),
        ]
    else:
        assert s["type"] == "trawl_net"
        assert list(s) == ["type"] + [k for _, k in TRAWL_VECTORS] + [
            "linear_mod",
            "S1",
            "S2",
            "L25",
            "L50",
            "L75",
            "SF",
        ]
        count.vectors(folder, s, TRAWL_VECTORS)
        scalars = [
            ("lm_a", s["linear_mod"][0]),
            ("lm_b", s["linear_mod"][1]),
        ] + [(k, s[k]) for k in ("S1", "S2", "L25", "L50", "L75", "SF")]
    count.scalars(folder, scalars)
    count.assert_ok()


def test_select_reads_lengths_as_numbers_or_labels() -> None:
    catch = [[50.0, 1.0], [45.0, 3.0], [40.0, 8.0], [30.0, 15.0]]
    numeric = select([6.5, 7.5, 8.5, 9.5], "trawl_net", catch, [1.0, 3.0])
    labels = select(["6.5", "7.5", "8.5", "9.5+"], "trawl_net", np.array(catch), np.array([1, 3]))
    assert numeric["type"] == labels["type"] == "trawl_net"
    np.testing.assert_array_equal(labels["classes_num"], [6.5, 7.5, 8.5, 9.5])
    assert numeric["L50"] == labels["L50"]
    # Fortran order is read by its indices, not its memory
    swapped = select([6.5, 7.5, 8.5, 9.5], "trawl_net", np.asfortranarray(catch), [1.0, 3.0])
    assert swapped["L50"] == numeric["L50"]


def test_select_rejects_what_r_has_no_result_for() -> None:
    catch = [[5.0, 1.0], [4.0, 3.0], [2.0, 6.0]]
    with pytest.raises(ParrotfishError, match="needs the mesh sizes"):
        select([10, 12, 14], "gillnet", catch, None)
    with pytest.raises(ParrotfishError, match="needs the mesh sizes"):
        select([10, 12, 14], "gillnet", catch, [])
    with pytest.raises(ParrotfishError, match="age class 2 is empty"):
        select(["10", "", "14"], "gillnet", catch, [4.0, 5.0])
    with pytest.raises(ParrotfishError, match='got "Gillnet"'):
        select([10, 12, 14], "Gillnet", catch, [4.0, 5.0])
    with pytest.raises(ParrotfishError, match="catch_per_net must have 2 dimensions"):
        select([10, 12, 14], "gillnet", [5.0, 4.0, 2.0], [4.0, 5.0])
    with pytest.raises(ParrotfishError, match="mid_lengths must be a number or have 1 dimension"):
        select([[10, 12, 14]], "gillnet", catch, [4.0, 5.0])
