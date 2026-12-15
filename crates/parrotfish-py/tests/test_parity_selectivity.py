"""R parity of parrotfish.selectivity: the select_ogive reference cases.

Reads the cases (reference/cases/selectogive.csv) and R's inputs and outputs
(reference/output/selectogive/<case>/) and compares at the tiers of TECHNICAL.md, "Tolerance
tiers", as crates/parrotfish-core/tests/parity/selectivity.rs does in Rust:

- CLOSE: the selection of each length, |python - r| <= 1e-12 |r| + 1e-12, or both the same
  non-finite value (the knife edge's 0 and 1 are close only when identical: EXACT).
- EXACT: which values are NaN; whether R stops, and why. Where ``s_list`` lacks a parameter
  of the curve, R returns an empty selection (all zeros for the knife edge) and parrotfish
  raises (TECHNICAL.md, "Input validation").
"""

import csv
import math
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from parrotfish import ParrotfishError
from parrotfish.selectivity import select_ogive

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
OUTPUT = REFERENCE / "output" / "selectogive"
CLOSE_REL = 1e-12
CLOSE_ABS = 1e-12

with (REFERENCE / "cases" / "selectogive.csv").open(newline="") as f:
    CASES = list(csv.DictReader(f))

# R's names in s_list, and the binding's
KEYS = {"selecType": "selec_type", "meshSizes": "mesh_sizes"}


def r_number(text: str) -> float:
    if text in ("NA", "NaN"):
        return math.nan
    if text in ("Inf", "-Inf"):
        return math.inf if text == "Inf" else -math.inf
    return float(text)


def read_column(path: Path) -> list[float]:
    return [r_number(line) for line in path.read_text().splitlines()[1:] if line != ""]


def inputs(folder: Path) -> tuple[dict[str, Any], list[float], float | None]:
    """R's ``s_list`` (as the binding takes it, ``tc`` too), ``Lt`` and ``Lc``."""
    s_list: dict[str, Any] = {}
    for line in (folder / "s_list.csv").read_text().splitlines()[1:]:
        name, value = line.split(",", 1)
        key = KEYS.get(name, name)
        if key == "selec_type":
            s_list[key] = value
        elif key == "mesh_sizes":
            s_list[key] = [r_number(v) for v in value.split()]
        else:
            s_list[key] = r_number(value)
    lt = read_column(folder / "Lt.csv")
    lc_file = folder / "Lc.csv"
    lc = read_column(lc_file)[0] if lc_file.exists() else None
    return s_list, lt, lc


def test_every_case_has_an_output_folder_and_back() -> None:
    assert sorted(c["case"] for c in CASES) == sorted(p.name for p in OUTPUT.iterdir())
    assert len(CASES) == 49


@pytest.mark.parametrize("case", CASES, ids=[c["case"] for c in CASES])
def test_select_ogive_matches_r(case: dict[str, str]) -> None:
    folder = OUTPUT / case["case"]
    s_list, lt, lc = inputs(folder)
    error = folder / "error.txt"
    if error.exists():
        r_message = error.read_text()
        with pytest.raises(ParrotfishError) as raised:
            select_ogive(s_list, lt, lc)
        assert "not recognised, possible curve types are" in r_message
        assert str(raised.value).startswith(
            f"{s_list['selec_type']} not recognised, possible curve types are"
        )
        return
    r_sel = read_column(folder / "sel.csv")
    raised: ParrotfishError | None = None
    try:
        sel = select_ogive(s_list, lt, lc)
    except ParrotfishError as e:
        raised = e
    if raised is not None:
        # R computes with NULL: an empty selection, or the knife edge's zeros
        assert "selection curve needs" in str(raised)
        assert r_sel == [] or (
            s_list["selec_type"] == "knife_edge" and all(v == 0.0 for v in r_sel)
        ), f"Python raises ({raised}), R returns {r_sel[:5]}"
        return
    assert sel.dtype == np.float64
    assert len(sel) == len(r_sel)
    problems = []
    for i, (x, r) in enumerate(zip(sel, r_sel, strict=True)):
        if x == r or (math.isnan(x) and math.isnan(r)):
            continue
        finite = math.isfinite(x) and math.isfinite(r)
        if not (finite and abs(x - r) <= CLOSE_REL * abs(r) + CLOSE_ABS):
            problems.append(f"sel[{i}] of Lt {lt[i]}: {x!r} vs R {r!r}")
    assert problems[:10] == []
