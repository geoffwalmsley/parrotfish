"""R parity of parrotfish.prediction: the predict_mod reference cases.

Reads the cases (reference/cases/predictmod_ypr.csv, predictmod_tb_grid.csv and
predictmod_tb_fm.csv) and R's inputs and outputs (reference/output/<family>/<case>/) and
compares at the tiers of TECHNICAL.md, "Tolerance tiers", as
crates/parrotfish-core/tests/parity/prediction.rs and thomp_bell.rs do in Rust:

- CLOSE: every value of the result, |python - r| <= 1e-12 |r| + 1e-12, or both the same
  non-finite value. Every value is bit-identical on x86_64 Linux (as CI), but one yield of
  ``predictmod_tb_grid`` and one value of ``predictmod_tb_fm`` (TECHNICAL.md, "Summation").
- EXACT: the Thompson and Bell reference points ``F01``, ``Fmax``, ``F05`` and ``F04``; which
  columns R has, the shapes, and where R keeps the error of the spline of the SPR; whether R
  stops, and why (the core's message for R's, which the Rust parity tests pair with R's).

R's ``param`` lists go in as dicts (``mid_lengths``, ``mean_weight`` and ``mean_value`` in
snake case), R's ``s_list`` as ``select_ogive`` takes it (a list of one element as a dict of
one entry, the knife edge).
"""

import csv
import math
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from parrotfish import ParrotfishError
from parrotfish.prediction import predict_mod_thomp_bell, predict_mod_ypr

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
OUTPUT = REFERENCE / "output"
CLOSE_REL = 1e-12
CLOSE_ABS = 1e-12
FAMILIES = ["predictmod_ypr", "predictmod_tb_grid", "predictmod_tb_fm"]


def read_cases(family: str) -> list[dict[str, str]]:
    with (REFERENCE / "cases" / f"{family}.csv").open(newline="") as f:
        return list(csv.DictReader(f))


CASES = [(family, case["case"]) for family in FAMILIES for case in read_cases(family)]

# Where R stops, the core's message, which the Rust parity tests pair with R's (same_error in
# crates/parrotfish-core/tests/parity.rs). An LW_unit R rejects is the binding's own error.
MESSAGES = {
    "ypr_e_change_single": "run 1: Fmax cannot be found, its values are all missing",
    "ypr_curr_no_linf": "curr.tc (VBGF of curr.Lc) cannot be computed without Linf",
    "ypr_fm_relative": "ypr does not work with relative changes in FM, please provide absolute values.",  # noqa: E501
    "ypr_no_tr_lr": "Either the age or the length at recruitment (tr or Lr) has to be provided in param!",  # noqa: E501
    "ypr_no_tc_lc": "run 1: no age at first capture (tc, or Lc with Linf)",
    "ypr_lc_no_linf": "run 1: no age at first capture (tc, or Lc with Linf)",
    "ypr_two_length_classes": "ypr_sel needs at least 3 length classes, got 2",
    "ypr_no_winf_currents": "the currents cannot be computed without Winf and tr",
    "ypr_lmin_above_linf": "no length classes from Lmin = 400 to Linf * 0.98 = 302.82 by Lincr = 8",
    "ypr_tc_shorter_knife": "run 3: Fmax cannot be found, its values are all missing",
    "tbgrid_single_lc": "the Thompson and Bell model with Lc_change or tc_change needs at least 2 lengths at first capture, got 1",  # noqa: E501
    "tbgrid_single_lc_no_yield": "the Thompson and Bell model with Lc_change or tc_change needs at least 2 lengths at first capture, got 1",  # noqa: E501
    "tbgrid_lc_tc_mismatch": "2 lengths and 3 ages at first capture do not fit together (with Linf, K is needed to convert them)",  # noqa: E501
    "tbgrid_no_linf": "the Thompson and Bell model with Lc_change or tc_change needs both the lengths and the ages at first capture: give Linf and K to convert one into the other, or both",  # noqa: E501
    "tbgrid_no_linf_tc": "the Thompson and Bell model with Lc_change or tc_change needs both the lengths and the ages at first capture: give Linf and K to convert one into the other, or both",  # noqa: E501
    "tbgrid_no_linf_curr": "curr.tc cannot be computed without Linf",
    "tbgrid_no_k": "2 lengths and 0 ages at first capture do not fit together (with Linf, K is needed to convert them)",  # noqa: E501
    "tbgrid_no_k_tc": "the Thompson and Bell model with Lc_change or tc_change needs both the lengths and the ages at first capture: give Linf and K to convert one into the other, or both",  # noqa: E501
    "tbgrid_e_change_single": "the Thompson and Bell model with Lc_change or tc_change needs at least 3 fishing mortalities (FM_change), got 1",  # noqa: E501
    "tbgrid_fm_two": "the Thompson and Bell model with Lc_change or tc_change needs at least 3 fishing mortalities (FM_change), got 2",  # noqa: E501
    "tbgrid_no_mortality": "Either M or Z has to be provided (in 'param$par' or 'param')!",
    "tbgrid_par_t0_missing": "t0 (param has a t0, so R reads par$t0) cannot be computed without par$t0",  # noqa: E501
    "tbgrid_lc_na_first": "VBGF needs lengths, and the first must not be missing (NaN)",
    "tbgrid_age_tc_change": "the Thompson and Bell model with Lc_change or tc_change needs both the lengths and the ages at first capture: give Linf and K to convert one into the other, or both",  # noqa: E501
    "tbgrid_age_lc_change": "the Thompson and Bell model with Lc_change or tc_change needs length data (midLengths): stock_sim gives no spawning stock biomass for age data",  # noqa: E501
    "tbgrid_age_both": "the Thompson and Bell model with Lc_change or tc_change needs length data (midLengths): stock_sim gives no spawning stock biomass for age data",  # noqa: E501
    "tbgrid_age_linf": "the Thompson and Bell model with Lc_change or tc_change needs length data (midLengths): stock_sim gives no spawning stock biomass for age data",  # noqa: E501
    "tbgrid_age_plus_beyond": "plus_group has to be an age class after the first (2 to 13), got 14",
    "tbfm_scalar_fm_no_sel_stop": "Please provide either fishing mortality FM (in 'param') per length class or a Lc value!",  # noqa: E501
    "tbfm_scalar_fm_s_list_len1_stop": "Please provide either fishing mortality FM (in 'param') per length class or a Lc value!",  # noqa: E501
    "tbfm_no_fm_stop": "Please provide either fishing mortality FM (in 'param') per length class or a Lc value!",  # noqa: E501
    "tbfm_e_change_single_stop": "missing or infinite values in inputs are not allowed",
    "tbfm_fm_and_e_change_mismatch": "2 exploitation rates (E_change) for 21 fishing mortalities (FM_change): give as many, or a divisor of them",  # noqa: E501
    "tbfm_m_vector_short_fm_stop": "14 exploitation rates (E_change) for 9 fishing mortalities (FM_change): give as many, or a divisor of them",  # noqa: E501
    "tbfm_no_mortality_stop": "Either M or Z has to be provided (in 'param$par' or 'param')!",
    "tbfm_curr_age_stop": "the current state (curr.E) of the Thompson and Bell model needs length data (midLengths)",  # noqa: E501
    "tbfm_curr_age_lc_stop": "the current state (curr.E) of the Thompson and Bell model needs length data (midLengths)",  # noqa: E501
    "tbfm_scalar_fm_age_lc_curr_stop": "the current state (curr.E) of the Thompson and Bell model needs length data (midLengths)",  # noqa: E501
    "tbfm_curr_no_linf_stop": "curr.tc cannot be computed without Linf",
    "tbfm_curr_no_k_stop": "curr.tc cannot be computed without K",
    "tbfm_too_few_fm_stop": "need at least four unique 'x' values, got 3",
    "tbfm_fm_na_stop": "missing or infinite values in inputs are not allowed",
    "tbfm_fm_constant_stop": "'tol' must be strictly positive and finite, got 0",
    "tbfm_df_es_lc_no_k_stop": "1 lengths and 0 ages at first capture do not fit together (with Linf, K is needed to convert them)",  # noqa: E501
    "tbfm_plus_beyond_stop": "plus_group has to be an age class after the first (2 to 13), got 14",
    "tbfm_fm_empty_stop": "the Thompson and Bell model needs at least one fishing mortality (FM_change)",  # noqa: E501
}

LW_UNIT = 'LW_unit must be "kg" or "g" (or R\'s prefix "k"), got "{}"'

# R's names of param's elements and of s_list's, and the binding's
RENAMED = {
    "midLengths": "mid_lengths",
    "meanWeight": "mean_weight",
    "meanValue": "mean_value",
    "selecType": "selec_type",
    "meshSizes": "mesh_sizes",
}
SCALARS = {"Linf", "Winf", "K", "t0", "tr", "Lr", "tc", "Lc", "Lmat", "wmat", "a", "b"}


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


def numbers(value: str) -> list[float]:
    return [r_number(v) for v in value.split()]


def read_list(path: Path, scalars: set[str]) -> dict[str, Any]:
    """param.csv, par.csv or s_list.csv: a dict by the binding's names."""
    values: dict[str, Any] = {}
    for name, value in name_values(path):
        if name in ("selecType",):
            values[RENAMED[name]] = value
        elif name in scalars:
            values[name] = r_number(value)
        else:
            values[RENAMED.get(name, name)] = numbers(value)
    return values


def read_param(folder: Path, family: str) -> dict[str, Any]:
    if family == "predictmod_ypr":
        return read_list(folder / "param.csv", SCALARS | {"M"})
    param = read_list(folder / "param.csv", SCALARS)
    ages = folder / "ages.csv"
    if ages.exists():
        header, *rows = ages.read_text().splitlines()
        param["age"] = rows if header == "label" else [r_number(r) for r in rows]
    else:
        param["mid_lengths"] = [
            r_number(v) for v in (folder / "midlengths.csv").read_text().split()[1:]
        ]
    if (folder / "par.csv").exists():
        par = read_list(folder / "par.csv", SCALARS)
        # R reads neither from par
        par.pop("mean_weight", None)
        par.pop("mean_value", None)
        param["par"] = par
    return param


def read_options(folder: Path) -> dict[str, Any]:
    options: dict[str, Any] = {}
    for name, value in name_values(folder / "args.csv"):
        if name in ("FM_change", "E_change", "Lc_change", "tc_change"):
            options[name] = numbers(value)
        elif name in ("curr.E", "curr.Lc", "Lmin", "Lincr", "stock_size_1"):
            options[name.replace(".", "_")] = r_number(value)
        elif name == "FM_relative":
            options[name] = value == "TRUE"
        elif name == "plus_group":
            options[name] = int(value)
        elif name in ("age_unit", "LW_unit"):
            options[name] = value
        elif name == "s_list_length":
            options["s_list"] = read_list(
                folder / "s_list.csv", {"Lc", "L50", "L75", "select_p1", "select_p2", "tc"}
            )
            assert len(options["s_list"]) == int(value)
        else:
            raise AssertionError(f"args.csv: {name}")
    return options


def read_frame(path: Path) -> tuple[list[str], list[list[str]]]:
    header, *rows = path.read_text().splitlines()
    return header.split(","), [row.split(",") for row in rows]


class Compare:
    """CLOSE (or EXACT) comparisons, collecting the problems."""

    def __init__(self) -> None:
        self.problems: list[str] = []

    def value(self, what: str, x: float, r: float, exact: bool = False) -> None:
        if x == r or (math.isnan(x) and math.isnan(r)):
            return
        close = (
            math.isfinite(x) and math.isfinite(r) and abs(x - r) <= CLOSE_REL * abs(r) + CLOSE_ABS
        )
        if exact or not close:
            self.problems.append(f"{what}: {x!r} vs R {r!r}")

    def vector(self, what: str, x: Any, r: list[float]) -> None:
        assert isinstance(x, np.ndarray), what
        assert x.dtype == np.float64, what
        assert x.ndim == 1, what
        if len(x) != len(r):
            self.problems.append(f"{what}: {len(x)} values vs R {len(r)}")
            return
        for i, (a, b) in enumerate(zip(x, r, strict=True)):
            self.value(f"{what}[{i + 1}]", float(a), b)

    def file(self, what: str, x: Any, path: Path) -> None:
        """A vector R has only when its file is there: ``None`` here otherwise."""
        if not path.exists():
            if x is not None:
                self.problems.append(f"{what}: Python has it, R's is NULL")
            return
        self.vector(what, x, [r_number(v) for v in path.read_text().split()[1:]])

    def columns(
        self, what: str, x: dict[str, Any], path: Path, exact: frozenset[str] = frozenset()
    ) -> None:
        """A data frame R wrote, against a dict of columns (``None`` for those R lacks)."""
        header, rows = read_frame(path)
        names = [name for name, v in x.items() if v is not None]
        if names != header:
            self.problems.append(f"{what}: columns {names} vs R {header}")
            return
        for c, name in enumerate(header):
            values = np.atleast_1d(np.asarray(x[name], dtype=np.float64))
            if len(values) != len(rows):
                self.problems.append(f"{what} {name}: {len(values)} values vs R {len(rows)}")
                continue
            for i, (v, row) in enumerate(zip(values, rows, strict=True)):
                self.value(f"{what} {name}[{i + 1}]", float(v), r_number(row[c]), name in exact)


def tb_currents(currents: dict[str, Any] | None) -> dict[str, Any] | None:
    """The Thompson and Bell currents as R's data frame: a row per ``curr_F``."""
    if currents is None:
        return None
    rows = len(currents["curr_F"])
    return {
        k.replace("curr_", "curr."): v if k == "curr_F" else [v] * rows for k, v in currents.items()
    }


def compare_currents(compare: Compare, currents: dict[str, Any] | None, folder: Path) -> None:
    path = folder / "currents.csv"
    if currents is None or not path.exists():
        if (currents is None) != (not path.exists()):
            compare.problems.append(f"currents: Python {currents is not None}, R {path.exists()}")
        return
    compare.columns("currents", currents, path)


def compare_ypr(result: Any, folder: Path) -> list[str]:
    compare = Compare()
    compare.file("FM_change", result["FM_change"], folder / "FM_change.csv")
    compare.file("Lc", result["Lc"], folder / "Lc.csv")
    compare.file("tc", result["tc"], folder / "tc.csv")
    header, rows = read_frame(folder / "runs.csv")
    runs = result["list_Lc_runs"]
    by_run = [[row[1:] for row in rows if int(row[0]) == i + 1] for i in range(len(runs))]
    assert sum(map(len, by_run)) == len(rows)
    names = {"Y_R.rel": "Y_R_rel", "B_R.rel": "B_R_rel", "B_R.percent": "B_R_percent"}
    for i, (run, r_rows) in enumerate(zip(runs, by_run, strict=True)):
        present = [n for n, v in run.items() if v is not None]
        if present != [names.get(n, n) for n in header[1:]]:
            compare.problems.append(f"run {i + 1}: columns {present} vs R {header[1:]}")
            continue
        for c, name in enumerate(present):
            compare.vector(f"run {i + 1} {name}", run[name], [r_number(r[c]) for r in r_rows])
    compare.columns("df_Es", result["df_Es"], folder / "df_Es.csv")
    currents = result["currents"]
    if currents is not None:
        currents = {
            k.replace("curr_", "curr.").replace("_rel", ".rel"): v for k, v in currents.items()
        }
    compare_currents(compare, currents, folder)
    return compare.problems


def compare_grid(result: Any, folder: Path) -> list[str]:
    compare = Compare()
    assert result["branch"] == "grid"
    for name in ("FM_change", "E_change", "Lt", "sel", "Lc_change", "tc_change"):
        compare.file(name, result[name], folder / f"{name}.csv")
    shape = None
    for name in ("C", "Y", "V", "B", "SSB", "SPR"):
        matrix = result[f"mat_FM_Lc_com_{name}"]
        assert matrix.dtype == np.float64
        assert matrix.ndim == 2
        header, rows = read_frame(folder / f"mat_{name}.csv")
        assert matrix.shape == (len(rows), len(header)), name
        shape = matrix.shape
        for (i, j), v in np.ndenumerate(matrix):
            compare.value(f"mat_{name}[{i + 1}, {j + 1}]", float(v), r_number(rows[i][j]))
    assert shape is not None
    assert len(result["Lc"]) == shape[1]
    compare.columns(
        "df_Es", result["df_Es"], folder / "df_Es.csv", frozenset({"F01", "Fmax", "F05"})
    )
    compare_currents(compare, tb_currents(result["currents"]), folder)
    return compare.problems


def compare_fm(result: Any, folder: Path) -> list[str]:
    compare = Compare()
    assert result["branch"] == "FM_change"
    totals = {
        name: result[name]
        for name in ("totC", "totY", "totV", "meanB", "meanSSB", "SPR", "FM_change", "E_change")
    }
    compare.columns("totals", totals, folder / "totals.csv")
    header, rows = read_frame(folder / "df_Es.csv")
    df_es = {k: v for k, v in result["df_Es"].items() if v is not None}
    if list(df_es) != header or len(rows) != 1:
        compare.problems.append(f"df_Es: columns {list(df_es)} vs R {header}")
        return compare.problems
    for name, r in zip(header, rows[0], strict=True):
        if r == "try-error":
            # R's character error object: NaN here, and the spline's error
            if not math.isnan(df_es[name]) or result["spr_spline_error"] is None:
                compare.problems.append(f"df_Es {name}: {df_es[name]} vs R's try-error")
            continue
        exact = name in ("F01", "Fmax", "F05", "F04")
        compare.value(f"df_Es {name}", df_es[name], r_number(r), exact)
    compare_currents(compare, tb_currents(result["currents"]), folder)
    return compare.problems


def test_every_case_has_an_output_folder_and_back() -> None:
    for family in FAMILIES:
        cases = sorted(c["case"] for c in read_cases(family))
        assert cases == sorted(p.name for p in (OUTPUT / family).iterdir()), family
    assert len(CASES) == 191


@pytest.mark.parametrize(("family", "case"), CASES, ids=[c for _, c in CASES])
def test_predict_mod_matches_r(family: str, case: str) -> None:
    folder = OUTPUT / family / case
    param = read_param(folder, family)
    options = read_options(folder)
    run = predict_mod_ypr if family == "predictmod_ypr" else predict_mod_thomp_bell
    if (folder / "error.txt").exists():
        unit = options.get("LW_unit")
        expected = LW_UNIT.format(unit) if unit not in (None, "kg", "g") else MESSAGES[case]
        with pytest.raises(ParrotfishError) as error:
            run(param, **options)
        assert str(error.value) == expected, f"R: {(folder / 'error.txt').read_text().strip()}"
        return
    assert case not in MESSAGES
    result: Any = run(param, **options)
    if family == "predictmod_ypr":
        problems = compare_ypr(result, folder)
    elif family == "predictmod_tb_grid":
        problems = compare_grid(result, folder)
    else:
        problems = compare_fm(result, folder)
    assert problems[:10] == []


def test_every_error_case_has_its_message() -> None:
    errors = {c for f, c in CASES if (OUTPUT / f / c / "error.txt").exists()}
    assert set(MESSAGES) < errors
    assert len(errors - set(MESSAGES)) == 3  # the unknown LW_unit of each family
