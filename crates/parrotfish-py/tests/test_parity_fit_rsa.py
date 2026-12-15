"""R parity of parrotfish.elefan.fit_rsa: the ELEFAN reference cases.

Reads R's arguments and outputs (reference/output/elefan/<case>/) and compares at the tiers of
TECHNICAL.md, "Tolerance tiers", as crates/parrotfish-core/tests/parity/elefan.rs does in Rust:

- EXACT, bit for bit: the names of score_mat (R's dimnames); the estimates' Linf, K, C, ts,
  ncohort and agemax; whether R stops, and why.
- CLOSE: score_mat; the estimates' t_anchor, phiL and Rn_max; each cell's t_anchor and ESP
  (esp_mat, t_anchor_mat) against R's last evaluation of that cell,
  |python - r| <= 1e-12 |r| + 1e-12.

The Rust test also compares every evaluation of the score, which the Python API does not
return. The progress callback must see every cell, with the values of the result.
"""

import csv
import itertools
import re
from collections import Counter
from pathlib import Path

import numpy as np
import pytest

from parrotfish import LfqData, ParrotfishError
from parrotfish.elefan import RsaProgress, fit_rsa, grid

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
OUTPUT = REFERENCE / "output" / "elefan"
CLOSE_REL = 1e-12
CLOSE_ABS = 1e-12

with (REFERENCE / "cases" / "elefan.csv").open(newline="") as f:
    CASES = list(csv.DictReader(f))

# Where R stops (in seq(), laying out the cohorts or the cross method's anchors, or reading
# the best cell), part of the message parrotfish gives.
MESSAGES = {
    "'from' must be a finite number": "the number is not finite",
    "wrong sign in 'by' argument": "the number is negative",
    "'by' argument is much too small": "the number is above 2^31 - 1",
    "subscript out of bounds": "no cell of the ELEFAN grid has a score",
}


def r_number(text: str) -> float:
    return float("nan") if text == "NA" else float(text)


def read_rows(path: Path) -> list[dict[str, str]]:
    with path.open(newline="") as f:
        return list(csv.DictReader(f))


def read_named(path: Path) -> dict[str, list[str]]:
    """`name,value` rows; a vector repeats its name."""
    named: dict[str, list[str]] = {}
    for row in read_rows(path):
        named.setdefault(row["name"], []).append(row["value"])
    return named


def fit_rsa_kwargs(case: dict[str, str], folder: Path) -> dict:
    """The arguments R used (args.csv and the case's columns), as fit_rsa's keywords."""
    args = read_named(folder / "args.csv")
    kwargs: dict = {
        "ma": int(case["MA"]),
        "addl_sqrt": case["addl_sqrt"] == "TRUE",
        "flagging_out": case["flagging_out"] == "TRUE",
        "method": case["method"],
        "cross_max": case["cross_max"] == "TRUE",
    }
    for r_name, keyword in [("Linf_fix", "linf_fix"), ("C", "C"), ("ts", "ts")]:
        if r_name in args:
            kwargs[keyword] = r_number(args[r_name][0])
    if "agemax" in args:
        kwargs["agemax"] = r_number(args["agemax"][0])
    for r_name, keyword in [("Linf_range", "linf_range"), ("K_range", "k_range")]:
        if r_name in args:
            kwargs[keyword] = np.array([r_number(v) for v in args[r_name]])
    if "cross_date" in args:
        kwargs["cross_date"] = args["cross_date"][0]
        kwargs["cross_mid_length"] = r_number(args["cross_midLength"][0])
    return kwargs


def assert_close(python, r, what: str) -> None:
    python, r = np.asarray(python, dtype=np.float64), np.asarray(r, dtype=np.float64)
    assert python.shape == r.shape, f"{what}: shape {python.shape} vs R {r.shape}"
    ok = (np.abs(python - r) <= CLOSE_REL * np.abs(r) + CLOSE_ABS) | (
        np.isnan(python) & np.isnan(r)
    )
    assert ok.all(), f"{what}: {python[~ok][:5]} vs R {r[~ok][:5]}"


def assert_identical(python, r, what: str) -> None:
    """Bit for bit, NaN where NaN."""
    python, r = np.asarray(python, dtype=np.float64), np.asarray(r, dtype=np.float64)
    same = (python.view(np.int64) == r.view(np.int64)) | (np.isnan(python) & np.isnan(r))
    assert same.all(), f"{what}: {python} vs R {r}"


def test_every_case_has_an_output_folder_and_back() -> None:
    assert len(CASES) == 25
    assert sorted(c["case"] for c in CASES) == sorted(p.name for p in OUTPUT.iterdir())


@pytest.mark.parametrize("case", CASES, ids=[c["case"] for c in CASES])
def test_fit_rsa_matches_r(case: dict[str, str]) -> None:
    folder = OUTPUT / case["case"]
    lfq = LfqData.from_csv(folder / "input.csv")
    kwargs = fit_rsa_kwargs(case, folder)

    error = folder / "error.txt"
    if error.exists():
        expected = MESSAGES[error.read_text().strip()]
        with pytest.raises(ParrotfishError, match=re.escape(expected)):
            fit_rsa(lfq, **kwargs)
        return

    seen: list[RsaProgress] = []
    fit = fit_rsa(lfq, progress=seen.append, **kwargs)
    assert not fit["cancelled"]

    # score_mat: its names EXACT, its scores CLOSE
    with (folder / "score_mat.csv").open(newline="") as f:
        rows = list(csv.reader(f))
    assert fit["linf_names"] == rows[0][1:]
    assert fit["k_names"] == [r[0] for r in rows[1:]]
    r_score_mat = np.array([[r_number(v) for v in r[1:]] for r in rows[1:]])
    assert_close(fit["score_mat"], r_score_mat, "score_mat")
    n_k, n_linf = fit["score_mat"].shape
    assert fit["ks"].shape == (n_k,)
    assert fit["linfs"].shape == (n_linf,)
    assert fit["esp_mat"].shape == fit["t_anchor_mat"].shape == (n_k, n_linf)
    assert fit["score_mat"][fit["best"]] == fit["Rn_max"]

    # the estimates
    r = {k: r_number(v[0]) for k, v in read_named(folder / "result.csv").items()}
    for name in ("Linf", "K", "C", "ts", "agemax"):
        assert_identical(fit[name], r[name], name)
        if name != "agemax":
            assert_identical(fit["par"][name], r[name], f"par {name}")
    assert fit["ncohort"] == int(r["ncohort"])
    for name in ("t_anchor", "phiL", "Rn_max"):
        assert_close(fit[name], r[name], name)
    assert_close(fit["Rn_max"], r["fESP"], "fESP")
    assert list(fit["par"]) == ["Linf", "K", "t_anchor", "C", "ts", "phiL"]
    assert fit["par"]["t_anchor"] == fit["t_anchor"]
    assert fit["par"]["phiL"] == fit["phiL"]

    # Each cell's t_anchor and ESP: R's last evaluation of the cell (by its Linf and K, where
    # no other cell has the same; the last row of evals.csv is the fit of the estimates)
    evals = read_rows(folder / "evals.csv")[:-1]
    last = {(r_number(e["Linf"]), round(r_number(e["K"]), 12)): e for e in evals}
    cells = Counter((linf, round(k, 12)) for linf in fit["linfs"] for k in fit["ks"])
    compared = 0
    for (ki, k), (li, linf) in itertools.product(enumerate(fit["ks"]), enumerate(fit["linfs"])):
        key = (linf, round(k, 12))
        if cells[key] > 1:
            continue  # a K repeated in K_range: the same cell twice
        e = last[key]
        assert_close(fit["t_anchor_mat"][ki, li], r_number(e["t_anchor"]), f"t_anchor {key}")
        assert_close(fit["esp_mat"][ki, li], r_number(e["ESP"]), f"ESP {key}")
        compared += 1
    assert compared > 0

    # progress saw every cell, in R's order (Linf outer, K inner), with the result's values
    assert [p["cell"] for p in seen] == list(range(1, n_k * n_linf + 1))
    assert {p["n_cells"] for p in seen} == {n_k * n_linf}
    assert [(p["row"], p["column"]) for p in seen] == [
        (ki, li) for li in range(n_linf) for ki in range(n_k)
    ]
    for p in seen:
        cell = (p["row"], p["column"])
        assert (p["Linf"], p["K"]) == (fit["linfs"][cell[1]], fit["ks"][cell[0]])
        assert_identical(p["score"], fit["score_mat"][cell], "progress score")
        assert_identical(p["ESP"], fit["esp_mat"][cell], "progress ESP")
        assert_identical(p["t_anchor"], fit["t_anchor_mat"][cell], "progress t_anchor")


def grid_expr(expr: str) -> tuple[float, float, int, bool] | None:
    """A case's Linf_range or K_range written as "from, to, steps", as grid's arguments."""
    e = re.sub(r"\s", "", expr)
    m = re.fullmatch(
        r"exp\(seq\((?:from=)?log\(([^()]+)\),(?:to=)?log\(([^()]+)\),length\.out=(\d+)\)\)", e
    ) or re.fullmatch(r"seq\((?:from=)?([^(),]+),(?:to=)?([^(),]+),length\.out=(\d+)\)", e)
    if m is None:
        return None
    return float(m[1]), float(m[2]), int(m[3]), e.startswith("exp(")


def test_grid_gives_rs_linf_range_and_k_range() -> None:
    """parrotfish.elefan.grid against R's Linf_range and K_range, bit for bit (#128)."""
    n = 0
    for case in CASES:
        args = read_named(OUTPUT / case["case"] / "args.csv")
        for name in ("Linf_range", "K_range"):
            spec = grid_expr(case[name])
            if spec is None or name not in args:
                continue
            from_, to, length_out, log = spec
            x = grid(from_, to, length_out, log=log)
            r = np.array([r_number(v) for v in args[name]])
            assert x.dtype == np.float64
            assert np.array_equal(x, r), f"{case['case']} {name}"
            n += len(x)
    assert n >= 160
    np.testing.assert_array_equal(grid(3, 9, 2), [3, 9])
    assert grid(3, 9, 0).shape == (0,)
    with pytest.raises(ParrotfishError, match="'from' must be a finite number"):
        grid(0, 4, 30, log=True)
    with pytest.raises(ValueError, match="length_out"):
        grid(1, 2, -1)
