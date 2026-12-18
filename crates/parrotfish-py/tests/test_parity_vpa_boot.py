"""R parity of parrotfish.vpa.vpa_boot: the VPA(boot = ) reference cases.

Reads the cases (reference/cases/vpa_boot.csv) and R's inputs and outputs (reference/output/
vpa_boot/<case>/) and compares at the tiers of crates/parrotfish-core/tests/parity/vpa_boot.rs
(TECHNICAL.md, "Tolerance tiers"):

- EXACT: each resample's skip reason, whether it got a plus group, and the number of its
  length classes (``FMvecVPA``); R's warnings, word for word and in order; ``maxDen`` of N and B
  (a point of ks::kde's grid), bit for bit; whether R stops, and why.
- CLOSE (|python - r| <= 1e-12 |r| + 1e-12, or both NaN): each resample's N and B, its
  mid-lengths and fishing mortality at length; the medians and confidence intervals.

As in Rust, maxDen (which moves with the last bits of the values) is compared with
boot_uni_summary of R's values where this platform's resamples are not R's to the bit.

The boot object is R's ``boot.csv``: the seeds, ``Linf`` and ``K`` of ``boot_raw``, the natural
mortality as the ``boot_raw`` column ``natMort`` names, and ``FM``.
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
from parrotfish.vpa import vpa_boot

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
OUTPUT = REFERENCE / "output" / "vpa_boot"
CLOSE_REL = 1e-12
CLOSE_ABS = 1e-12

with (REFERENCE / "cases" / "vpa_boot.csv").open(newline="") as f:
    CASES = list(csv.DictReader(f))

# Where R stops, R's message (a part of it) and the message parrotfish gives (a regular
# expression), as same_boot_error in crates/parrotfish-core/tests/parity/vpa_boot.rs pairs them.
MESSAGES = [
    ("With 'landings', the catch is raised to numbers", "^with landings, the catch is raised"),
    ("catch_corFac has to be a single value", "^catch_corFac has to be a single value"),
    (
        "'landings' has to have one value per sample (7), but has 2.",
        r"^landings has to have one value per sample \(7\), but has 2$",
    ),
    ("missing value where TRUE/FALSE needed", r"^the plus group of resample \d+ needs its Linf"),
    ("VPA requires information about the length-weight", "VPA needs the length-weight"),
    ("Catch is not of class matrix", "^the catch is not a matrix"),
    ("is not an element of midLengths", r"^the plus group [\d.]+ is not one of the mid-lengths"),
    ("The lfq data spans several years", "^the lfq data spans several years"),
    ("The selected year(s) 1980 are not in the lfq data", r"^the selected year\(s\) \[1980\]"),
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


def name_values(path: Path) -> list[tuple[str, str]]:
    """The rows of a ``name,value`` file R wrote."""
    return [(row[0], row[1]) for row in read_rows(path)]


def lines_of(path: Path) -> list[str]:
    return path.read_text().splitlines() if path.exists() else []


def per_group(path: Path) -> list[float] | dict[str, float]:
    """landings.csv or sampleweight.csv: a column ``value``, or ``name,value`` for R's named
    vector, a dict here."""
    if path.read_text().splitlines()[0] == "value":
        return [r_number(v) for v in path.read_text().splitlines()[1:]]
    return {name: r_number(value) for name, value in name_values(path)}


def inputs(folder: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    """The boot object (``boot.csv``) and vpa_boot's options (``options.csv``, and with
    landings ``landings.csv``, ``sampleweight.csv`` and ``raise.csv``)."""
    rows = read_rows(folder / "boot.csv")
    column = lambda j: np.array([r_number(row[j]) for row in rows])  # noqa: E731
    raw: dict[str, Any] = {"Linf": column(2), "K": column(3), "FM": column(5)}
    kwargs: dict[str, Any] = {}
    for name, value in name_values(folder / "options.csv"):
        if value == "" and name != "catch_unit":
            continue
        if name == "natMort":
            # R's natMort names a column of bootRaw
            raw[value] = column(4)
            kwargs["nat_mort"] = value
        elif name in ("a", "b"):
            kwargs[name] = r_number(value)
        elif name == "catch_unit":
            kwargs["catch_unit"] = value or None
        elif name == "catch_corFac":
            kwargs["catch_cor_fac"] = [r_number(v) for v in value.split(" ")]
        elif name in ("LW_unit", "analysis_type", "algorithm"):
            kwargs[name] = value
        elif name == "yearSel":
            kwargs.setdefault("year_sel", []).append(int(r_number(value)))
        elif name == "yearCombine":
            kwargs["year_combine"] = value == "TRUE"
        elif name == "binSize":
            kwargs["bin_size"] = r_number(value)
        elif name == "CI":
            kwargs["ci"] = r_number(value)
        else:
            raise AssertionError(f"options.csv: {name}")
    if (folder / "landings.csv").exists():
        kwargs["landings"] = per_group(folder / "landings.csv")
        if (folder / "sampleweight.csv").exists():
            kwargs["sample_weight"] = per_group(folder / "sampleweight.csv")
        for name, value in name_values(folder / "raise.csv"):
            assert name == "raiseBy", f"raise.csv: {name}"
            kwargs["raise_by"] = value
    return {"boot_raw": raw, "seed": [int(r_number(row[1])) for row in rows]}, kwargs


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
        if r in r_message:
            return re.search(pattern, str(error)) is not None
    return False


@pytest.mark.parametrize("case", CASES, ids=lambda c: c["case"])
def test_vpa_boot(case: dict[str, str]) -> None:
    folder = OUTPUT / case["case"]
    lfq = LfqData.from_csv(folder / "input.csv")
    boot, kwargs = inputs(folder)
    error = folder / "error.txt"
    if error.exists():
        r_message = error.read_text().strip()
        with pytest.raises(ParrotfishError) as raised:
            vpa_boot(lfq, boot, **kwargs)
        assert raises_as_r(raised.value, r_message), f"R: {r_message!r}, Python: {raised.value}"
        return
    v = vpa_boot(lfq, boot, **kwargs)
    count = Count()

    # EXACT: the warnings, in order
    r_warnings = lines_of(folder / "warnings.txt")
    count.check(f"warnings {v['warnings']} vs R {r_warnings}", v["warnings"] == r_warnings)

    # resamples.csv: x,N,B,plus_group,skip
    rows = read_rows(folder / "resamples.csv")
    count.check(f"{len(v['N'])} resamples, R {len(rows)}", len(rows) == len(v["N"]))
    r_columns: dict[str, list[float]] = {"N": [], "B": []}
    bits = {"N": True, "B": True}
    for i, (_, n, b, plus_group, skip) in enumerate(rows):
        what = f"resample {i + 1}"
        count.check(f"{what}: skipped {v['skip'][i]!r}, R {skip}", (v["skip"][i] or "NA") == skip)
        pg = {True: "TRUE", False: "FALSE", None: "NA"}[v["plus_group"][i]]
        count.check(f"{what}: plus group {pg}, R {plus_group}", pg == plus_group)
        for name, value in (("N", n), ("B", b)):
            python, r = float(v[name][i]), r_number(value)
            count.close(f"{what} {name}", python, r)
            r_columns[name].append(r)
            bits[name] &= same_bits(python, r)

    # fmvec.csv: x,i,midLength,FM
    classes = [
        (x + 1, length, fm)
        for x, f in enumerate(v["FMvecVPA"])
        if f is not None
        for length, fm in zip(f["midLengths"], f["FM"], strict=True)
    ]
    fmvec = read_rows(folder / "fmvec.csv")
    count.check(f"{len(classes)} length classes, R {len(fmvec)}", len(classes) == len(fmvec))
    for (x, length, fm), (rx, i, r_length, r_fm) in zip(classes, fmvec, strict=False):
        count.check(f"FMvecVPA: a class of resample {x}, R {rx}", str(x) == rx)
        count.close(f"FMvecVPA {x} midLengths[{i}]", float(length), r_number(r_length))
        count.close(f"FMvecVPA {x} FM[{i}]", float(fm), r_number(r_fm))

    # summary.csv: what,name,value
    compared = 0
    for what, name, value in read_rows(folder / "summary.csv"):
        r = r_number(value)
        compared += 1
        if what == "maxDen":
            # a point of ks::kde's grid, EXACT; of R's values where ours differ in the last bits
            python = (
                v["max_den"][name]
                if bits[name]
                else boot_uni_summary(r_columns[name], kwargs.get("ci", 95.0))["max_den"]
            )
            count.check(f"maxDen {name}: {python!r} vs R {r!r}", same_bits(python, r))
        elif what == "median":
            count.close(f"median {name}", v["median"][name], r)
        else:
            count.close(f"{what} {name}", v["ci"][name][0 if what == "CI_lo" else 1], r)
    count.check(f"{compared} summary values, for N and B", compared == 8)
    count.assert_ok()


def test_vpa_boot_reads_fm_and_nat_mort_given_as_values() -> None:
    folder = OUTPUT / "vpaboot_alba"
    lfq = LfqData.from_csv(folder / "input.csv")
    boot, kwargs = inputs(folder)
    expected = vpa_boot(lfq, boot, **kwargs)
    raw = boot["boot_raw"]
    given = {"seed": boot["seed"], "boot_raw": {"Linf": raw["Linf"], "K": raw["K"]}}
    values = vpa_boot(
        lfq, given, **{**kwargs, "nat_mort": raw[kwargs["nat_mort"]], "fm": raw["FM"]}
    )
    np.testing.assert_array_equal(values["N"], expected["N"])
    np.testing.assert_array_equal(values["B"], expected["B"])
    assert values["skip"] == expected["skip"]


def test_vpa_boot_stops_as_r_without_nat_mort_or_fm() -> None:
    folder = OUTPUT / "vpaboot_alba"
    lfq = LfqData.from_csv(folder / "input.csv")
    boot, kwargs = inputs(folder)
    with pytest.raises(ParrotfishError, match="natMort"):
        vpa_boot(lfq, boot, **{**kwargs, "nat_mort": None})
    without_fm = {**boot, "boot_raw": {k: c for k, c in boot["boot_raw"].items() if k != "FM"}}
    with pytest.raises(ParrotfishError, match=r"requires the column\(s\) FM"):
        vpa_boot(lfq, without_fm, **kwargs)
    with pytest.raises(ParrotfishError, match="natMort has 2 values, but there are 15 resamples"):
        vpa_boot(lfq, boot, **{**kwargs, "nat_mort": [0.5, 0.5]})
