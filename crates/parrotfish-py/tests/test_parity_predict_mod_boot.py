"""R parity of parrotfish.prediction.predict_mod_boot: the predict_mod(boot = ) reference cases.

Reads the cases (reference/cases/predictmod_boot.csv) and R's inputs and outputs
(reference/output/predictmod_boot/<case>/) and compares at the tiers of
crates/parrotfish-core/tests/parity/predict_mod_boot.rs (TECHNICAL.md, "Tolerance tiers"):

- EXACT: each resample's skip reason; the names of the added columns; R's warnings, word for
  word and in order; which resamples have a yield and biomass curve (``misc$totY``,
  ``misc$meanB``); ``maxDen`` of each added column (a point of ks::kde's grid), bit for bit;
  whether R stops, and why.
- CLOSE (|python - r| <= 1e-12 |r| + 1e-12, or both NaN): each resample's ``FMcurr`` and added
  columns (``SPR``, ``F01``, ..., ``FF04``); the medians and confidence intervals;
  ``misc$FM_change`` and the curves. Every value is bit-identical on x86_64 Linux but seven
  yields (TECHNICAL.md, "Summation").

As in Rust, maxDen (which moves with the last bits of the values) is compared with
boot_uni_summary of R's values where this platform's resamples are not R's to the bit.

The boot object is R's ``boot.csv``: the seeds, ``Linf``, ``K``, ``FM``, ``L50`` and ``L75`` of
``boot_raw``, the natural mortality as the ``boot_raw`` column ``natMort`` names, and with
``bootSel = "VPA"`` R's ``misc$FMvecVPA`` (``fmvec.csv``) as ``FMvecVPA``, as ``vpa_boot``
returns it.
"""

import csv
import math
import re
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from parrotfish import LfqData, ParrotfishError
from parrotfish.boot import boot_uni_summary
from parrotfish.prediction import predict_mod_boot

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
OUTPUT = REFERENCE / "output" / "predictmod_boot"
CLOSE_REL = 1e-12
CLOSE_ABS = 1e-12

with (REFERENCE / "cases" / "predictmod_boot.csv").open(newline="") as f:
    CASES = list(csv.DictReader(f))

# Where R stops, R's message and the message parrotfish gives (a regular expression), as
# same_boot_error in crates/parrotfish-core/tests/parity/predict_mod_boot.rs pairs them: the
# core's message is R's but for a missing Linf (R's if (NA)).
MESSAGES = [
    ("missing value where TRUE/FALSE needed", r"^resample \d+ has a missing Linf \(NaN\)$"),
]


def r_number(text: str) -> float:
    if text in ("NA", "NaN"):
        return math.nan
    if text in ("Inf", "-Inf"):
        return math.inf if text == "Inf" else -math.inf
    return float(text)


def read_rows(path: Path) -> list[list[str]]:
    with path.open(newline="") as f:
        return list(csv.reader(f))[1:]


def lines_of(path: Path) -> list[str]:
    return path.read_text().splitlines() if path.exists() else []


def inputs(folder: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    """The boot object (``boot.csv``, ``fmvec.csv``) and predict_mod_boot's arguments
    (``param.csv``, ``options.csv``)."""
    rows = read_rows(folder / "boot.csv")
    column = lambda j: np.array([r_number(row[j]) for row in rows])  # noqa: E731
    raw: dict[str, Any] = {"Linf": column(2), "K": column(3)}
    raw.update(FM=column(5), L50=column(6), L75=column(7))
    boot: dict[str, Any] = {"boot_raw": raw, "seed": [int(r_number(row[1])) for row in rows]}
    kwargs: dict[str, Any] = {}
    for name, value in read_rows(folder / "param.csv"):
        kwargs[name] = r_number(value)
    for name, value in read_rows(folder / "options.csv"):
        if name == "natMort":
            # R's natMort names a column of bootRaw
            raw[value] = column(4)
            kwargs["nat_mort"] = value
        elif name == "type":
            kwargs["type"] = value
        elif name == "FM_change":
            fm = [r_number(v) for v in value.split(" ") if v]
            # R's default NA is None here
            kwargs["FM_change"] = None if len(fm) == 1 and math.isnan(fm[0]) else fm
        elif name == "bootSel":
            kwargs["boot_sel"] = value
            if value == "VPA":
                fm_vec: list[Any] = [None] * len(rows)
                for x, _, length, fm_x in read_rows(folder / "fmvec.csv"):
                    f = fm_vec[int(x) - 1] or {"midLengths": [], "FM": []}
                    f["midLengths"].append(r_number(length))
                    f["FM"].append(r_number(fm_x))
                    fm_vec[int(x) - 1] = f
                boot["FMvecVPA"] = fm_vec
        elif name in ("LW_unit", "age_unit"):
            kwargs[name] = value
        elif name == "stock_size_1" and value:
            kwargs["stock_size_1"] = r_number(value)
        elif name == "binSize" and value:
            kwargs["bin_size"] = r_number(value)
        elif name == "CI":
            kwargs["ci"] = r_number(value)
        elif name not in ("stock_size_1", "binSize"):
            raise AssertionError(f"options.csv: {name}")
    return boot, kwargs


def same(python: float, r: float) -> bool:
    if math.isnan(r) or math.isinf(r):
        return math.isnan(python) if math.isnan(r) else python == r
    return abs(python - r) <= CLOSE_REL * abs(r) + CLOSE_ABS


def same_bits(python: float, r: float) -> bool:
    return np.float64(python).tobytes() == np.float64(r).tobytes() or (
        math.isnan(python) and math.isnan(r)
    )


class Count:
    def __init__(self) -> None:
        self.problems: list[str] = []

    def close(self, what: str, python: float, r: float) -> None:
        if not same(python, r):
            self.problems.append(f"{what}: {python!r} vs R {r!r}")

    def check(self, what: str, condition: bool) -> None:
        if not condition:
            self.problems.append(what)

    def assert_ok(self) -> None:
        assert not self.problems, "\n".join(self.problems[:20])


def raises_as_r(error: ParrotfishError, r_message: str) -> bool:
    for r, pattern in MESSAGES:
        if r == r_message:
            return re.search(pattern, str(error)) is not None
    return str(error) == r_message


@pytest.mark.parametrize("case", CASES, ids=lambda c: c["case"])
def test_predict_mod_boot(case: dict[str, str]) -> None:
    folder = OUTPUT / case["case"]
    lfq = LfqData.from_csv(folder / "input.csv")
    boot, kwargs = inputs(folder)
    error = folder / "error.txt"
    if error.exists():
        r_message = error.read_text().strip()
        with pytest.raises(ParrotfishError) as raised:
            predict_mod_boot(lfq, boot, **kwargs)
        assert raises_as_r(raised.value, r_message), f"R: {r_message!r}, Python: {raised.value}"
        return
    p: Any = predict_mod_boot(lfq, boot, **kwargs)
    count = Count()

    # EXACT: the warnings, in order
    r_warnings = lines_of(folder / "warnings.txt")
    count.check(f"warnings {p['warnings']} vs R {r_warnings}", p["warnings"] == r_warnings)

    # resamples.csv: x,skip,FMcurr,<added columns>
    with (folder / "resamples.csv").open(newline="") as f:
        header = next(csv.reader(f))
    names = header[3:]
    assert p["columns"] == names, f"columns {p['columns']}, R {names}"
    for name in ("SPR", "F01", "Fmax", "F05", "F04", "FF01", "FFmax", "FF05", "FF04"):
        assert (name in p) == (name in names), f"{name} in the result: {name in p}"
    rows = read_rows(folder / "resamples.csv")
    assert len(rows) == len(p["FMcurr"]), f"{len(p['FMcurr'])} resamples, R {len(rows)}"
    r_columns: dict[str, list[float]] = {name: [] for name in names}
    bits = dict.fromkeys(names, True)
    for x, row in enumerate(rows):
        what = f"resample {x + 1}"
        count.check(
            f"{what}: skipped {p['skip'][x]!r}, R {row[1]}", (p["skip"][x] or "NA") == row[1]
        )
        count.close(f"{what} FMcurr", float(p["FMcurr"][x]), r_number(row[2]))
        for name, value in zip(names, row[3:], strict=True):
            python, r = float(p[name][x]), r_number(value)
            count.close(f"{what} {name}", python, r)
            r_columns[name].append(r)
            bits[name] &= same_bits(python, r)

    # summary.csv: what,name,value
    compared = 0
    for what, name, value in read_rows(folder / "summary.csv"):
        r = r_number(value)
        compared += 1
        if what == "maxDen":
            # a point of ks::kde's grid, EXACT; of R's values where ours differ in the last bits
            python = (
                p["max_den"][name]
                if bits[name]
                else boot_uni_summary(r_columns[name], kwargs.get("ci", 95.0))["max_den"]
            )
            count.check(f"maxDen {name}: {python!r} vs R {r!r}", same_bits(python, r))
        elif what == "median":
            count.close(f"median {name}", p["median"][name], r)
        else:
            count.close(f"{what} {name}", p["ci"][name][0 if what == "CI_lo" else 1], r)
    count.check(f"{compared} summary values, for {len(names)} columns", compared == 4 * len(names))

    # fm_change.csv: misc$FM_change, when not NULL
    fm_path = folder / "fm_change.csv"
    count.check(
        f"misc$FM_change: Python {p['FM_change'] is not None}, R {fm_path.exists()}",
        (p["FM_change"] is not None) == fm_path.exists(),
    )
    if fm_path.exists() and p["FM_change"] is not None:
        r_grid = [r_number(row[0]) for row in read_rows(fm_path)]
        count.check(
            f"{len(p['FM_change'])} FM_change, R {len(r_grid)}", len(r_grid) == len(p["FM_change"])
        )
        for i, (g, r) in enumerate(zip(p["FM_change"], r_grid, strict=False)):
            count.close(f"FM_change[{i + 1}]", float(g), r)

    # curves.csv: what,pos,i,value; pos is the resample (no element of R's list is dropped)
    curves = read_rows(folder / "curves.csv")
    for what in ("totY", "meanB"):
        r_curves: list[list[float]] = []
        for w, pos, i, value in curves:
            if w != what:
                continue
            if pos == "length":
                count.check(f"misc${what} has {i} elements in R", int(i) == len(p[what]))
                r_curves = [[] for _ in range(int(i))]
            else:
                r_curves[int(pos) - 1].append(r_number(value))
        for x, (curve, r_curve) in enumerate(zip(p[what], r_curves, strict=False)):
            python_curve = [] if curve is None else list(curve)
            if len(python_curve) != len(r_curve):
                count.check(
                    f"{what}[[{x + 1}]]: {len(python_curve)} values, R {len(r_curve)}", False
                )
                continue
            for i, (a, b) in enumerate(zip(python_curve, r_curve, strict=True)):
                count.close(f"{what}[[{x + 1}]][{i + 1}]", float(a), b)
    count.check(f"predType {p['predType']}, R {kwargs['type']}", p["predType"] == kwargs["type"])
    count.assert_ok()


def test_predict_mod_boot_reads_nat_mort_given_as_values() -> None:
    folder = OUTPUT / "pmboot_tb"
    lfq = LfqData.from_csv(folder / "input.csv")
    boot, kwargs = inputs(folder)
    expected = predict_mod_boot(lfq, boot, **kwargs)
    values = predict_mod_boot(
        lfq, boot, **{**kwargs, "nat_mort": boot["boot_raw"][kwargs["nat_mort"]]}
    )
    np.testing.assert_array_equal(values["F01"], expected["F01"])
    assert values["skip"] == expected["skip"]


def test_predict_mod_boot_stops_as_r_without_its_inputs() -> None:
    folder = OUTPUT / "pmboot_tb"
    lfq = LfqData.from_csv(folder / "input.csv")
    boot, kwargs = inputs(folder)
    with pytest.raises(ParrotfishError, match="natMort"):
        predict_mod_boot(lfq, boot, **{**kwargs, "nat_mort": None})
    with pytest.raises(ParrotfishError, match="type has to be either"):
        predict_mod_boot(lfq, boot, **{**kwargs, "type": "YPR"})
    without_l50 = {**boot, "boot_raw": {k: c for k, c in boot["boot_raw"].items() if k != "L50"}}
    with pytest.raises(ParrotfishError, match=r"requires selectivity .* \(L50, L75, FM\)"):
        predict_mod_boot(lfq, without_l50, **kwargs)
    with pytest.raises(ParrotfishError, match="run VPA with boot first"):
        predict_mod_boot(lfq, boot, **{**kwargs, "boot_sel": "V"})
    with pytest.raises(ParrotfishError, match="natMort has 2 values, but there are 15 resamples"):
        predict_mod_boot(lfq, boot, **{**kwargs, "nat_mort": [0.5, 0.5]})
