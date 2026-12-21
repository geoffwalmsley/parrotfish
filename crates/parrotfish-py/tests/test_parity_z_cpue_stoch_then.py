"""R parity of parrotfish.mortality.z_cpue and m_stoch_then: the Z_CPUE and MstochThen
reference cases.

Reads the cases (reference/cases/zcpue.csv, mstochthen.csv) and R's inputs and outputs
(reference/output/<family>/<case>/) and compares at the tiers of
crates/parrotfish-core/tests/parity/z_cpue.rs and m_stoch_then.rs (TECHNICAL.md, "Tolerance
tiers"):

- CLOSE (|python - r| <= 1e-12 |r| + 1e-12, or both the same non-finite value): every Z of
  ``Z_mat`` and Heincke's and Robson and Chapman's ``Z``; each resample's ``M_Then``, its median
  and confidence interval. On x86_64 Linux (as CI) they are bit-identical.
- EXACT: the names and kinds of ``Z_mat``'s columns and the cohort labels; ``maxDen`` of
  ``M_Then`` (a point of ks::kde's grid), bit for bit, of R's values where this platform's
  differ in the last bits; whether R stops, and why.

The inputs the core rejects (TECHNICAL.md, "Differences between Rust and R") are checked
against what R does with them, as in Rust: ``NULL`` for an unknown method, NA or a stop for too
few age groups, a stop or a result for vectors of different lengths. ``mstochthen_then_boot``,
the embedded ``thenBoot`` against R's, has no binding: the core's parity test checks it.
"""

import csv
import math
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from parrotfish import ParrotfishError
from parrotfish.boot import boot_uni_summary
from parrotfish.mortality import m_stoch_then, z_cpue

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
OUTPUT = REFERENCE / "output"
CLOSE_REL = 1e-12
CLOSE_ABS = 1e-12


def read_cases(family: str) -> list[dict[str, str]]:
    with (REFERENCE / "cases" / f"{family}.csv").open(newline="") as f:
        return list(csv.DictReader(f))


ZCPUE_CASES = read_cases("zcpue")
MSTOCH_CASES = read_cases("mstochthen")
# the embedded thenBoot: no binding reads it
THEN_BOOT = "mstochthen_then_boot"


def r_number(text: str) -> float:
    if text in ("NA", "NaN"):
        return math.nan
    if text in ("Inf", "-Inf"):
        return math.inf if text == "Inf" else -math.inf
    return float(text)


def read_rows(path: Path) -> list[list[str]]:
    """The rows of a CSV file R wrote, below its header."""
    with path.open(newline="") as f:
        return list(csv.reader(f))[1:]


def r_error(folder: Path) -> str | None:
    error = folder / "error.txt"
    return error.read_text().strip() if error.exists() else None


def same(python: float, r: float) -> bool:
    if python == r or (math.isnan(python) and math.isnan(r)):
        return True
    finite = math.isfinite(python) and math.isfinite(r)
    return finite and abs(python - r) <= CLOSE_REL * abs(r) + CLOSE_ABS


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


def test_every_case_has_an_output_folder_and_back() -> None:
    for family, cases in (("zcpue", ZCPUE_CASES), ("mstochthen", MSTOCH_CASES)):
        assert sorted(c["case"] for c in cases) == sorted(
            p.name for p in (OUTPUT / family).iterdir()
        )
    assert (len(ZCPUE_CASES), len(MSTOCH_CASES)) == (44, 20)


# ---- Z_CPUE ---------------------------------------------------------------------------------


def z_cpue_inputs(folder: Path) -> tuple[list[str], Any, list[float], dict[str, Any]]:
    """R's ``param$cohort``, ``param$age`` (numbers, or labels), ``param$CPUE`` and the
    arguments."""
    cohort = [row[0] for row in read_rows(folder / "cohort.csv")]
    ages_path = folder / "ages.csv"
    header = ages_path.read_text().splitlines()[0]
    rows = read_rows(ages_path)
    if header == "age":
        age: Any = [r_number(row[0]) for row in rows]
    else:
        assert header == "label", f"ages.csv: {header!r}"
        age = [row[0] for row in rows]
    cpue = [r_number(row[0]) for row in read_rows(folder / "cpue.csv")]
    kwargs: dict[str, Any] = {}
    for name, value in read_rows(folder / "param.csv"):
        if name == "method":
            kwargs["method"] = value
        elif name == "omit_age1":
            kwargs["omit_age1"] = value == "TRUE"
        else:
            raise AssertionError(f"param.csv: {name}")
    return cohort, age, cpue, kwargs


def r_z(folder: Path) -> float:
    rows = read_rows(folder / "result.csv")
    assert len(rows) == 1, f"result.csv: {rows}"
    assert rows[0][0] == "Z", f"result.csv: {rows}"
    return r_number(rows[0][1])


def rejected_as_r(folder: Path, message: str, r_message: str | None) -> None:
    """An input the core rejects (or R's stop), against what R does with it."""
    if message.startswith("Z_CPUE's method must be"):
        assert (folder / "null.txt").exists(), f"Python rejects ({message}); R does not give NULL"
    elif message.startswith("Z_CPUE needs at least two age groups"):
        if r_message is not None:
            assert "attempt to select less than one element" in r_message, r_message
        else:
            z = r_z(folder)
            assert math.isnan(z), f"Python rejects ({message}); R gives {z}"
    elif "CPUE values; they must be as many" in message:
        if r_message is not None:
            assert "replacement has" in r_message, r_message
        else:
            assert (folder / "Z_mat.csv").exists(), f"Python rejects ({message}); R gives no Z_mat"
    else:
        raise AssertionError(f"Python raises {message!r}; R: {r_message!r}")


@pytest.mark.parametrize("case", ZCPUE_CASES, ids=[c["case"] for c in ZCPUE_CASES])
def test_z_cpue_matches_r(case: dict[str, str]) -> None:
    folder = OUTPUT / "zcpue" / case["case"]
    cohort, age, cpue, kwargs = z_cpue_inputs(folder)
    r_message = r_error(folder)
    error: ParrotfishError | None = None
    try:
        result: Any = z_cpue(cohort, age, cpue, **kwargs)
    except ParrotfishError as e:
        error = e
    if error is not None:
        rejected_as_r(folder, str(error), r_message)
        return
    assert r_message is None, f"R stops ({r_message}), Python does not"
    count = Count()
    if "Z" in result:
        assert list(result) == ["Z"]
        count.close("Z", result["Z"], r_z(folder))
        count.assert_ok()
        return
    assert list(result) == ["Z_mat"]
    z_mat = result["Z_mat"]
    kinds = read_rows(folder / "columns.csv")
    with (folder / "Z_mat.csv").open(newline="") as f:
        lines = list(csv.reader(f))
    header, rows = lines[0], lines[1:]
    assert list(z_mat) == [name for name, _ in kinds] == header
    for j, (name, kind) in enumerate(kinds):
        values = z_mat[name]
        if kind == "label":
            count.check(
                f"{name}: {values} vs R {[r[j] for r in rows]}",
                values == [r[j] for r in rows],
            )
            continue
        assert kind == "Z", kind
        assert isinstance(values, np.ndarray), name
        assert values.dtype == np.float64, name
        assert len(values) == len(rows), f"{name}: {len(values)} rows, R {len(rows)}"
        for k, (v, row) in enumerate(zip(values, rows, strict=True)):
            count.close(f"{name}[{k + 1}]", float(v), r_number(row[j]))
    count.assert_ok()


def test_z_cpue_reads_ages_as_numbers_or_labels() -> None:
    cohort, age, cpue = ["a", "b", "c"], [1, 2, 4], [800.0, 200.0, 50.0]
    numeric: Any = z_cpue(cohort, age, cpue)
    labels: Any = z_cpue(cohort, ["1", "2", "4+"], cpue)
    as_array: Any = z_cpue(np.array(cohort), np.array(age), np.array(cpue))
    for result in (labels, as_array):
        assert list(result["Z_mat"]) == ["cohort", "b", "c"]
        np.testing.assert_array_equal(result["Z_mat"]["c"], numeric["Z_mat"]["c"])
    assert numeric["Z_mat"]["cohort"] == ["a", "b"]
    np.testing.assert_array_equal(numeric["Z_mat"]["b"], [1.39, math.nan])


def test_z_cpue_rejects_what_r_has_no_result_for() -> None:
    with pytest.raises(ParrotfishError, match="method must be"):
        z_cpue(["a", "b"], [1, 2], [2.0, 1.0], method="heincke")  # type: ignore[call-overload]
    with pytest.raises(ParrotfishError, match="at least two age groups, got 1 once omit_age1"):
        z_cpue([], [], [2.0, 1.0], method="Heincke", omit_age1=True)
    with pytest.raises(ParrotfishError, match="3 cohorts, 3 ages and 2 CPUE values"):
        z_cpue(["a", "b", "c"], [1, 2, 3], [2.0, 1.0])
    with pytest.raises(ParrotfishError, match="age class 2 is empty"):
        z_cpue(["a", "b"], ["1", ""], [2.0, 1.0])
    with pytest.raises(ParrotfishError, match="cohort must be a sequence of strings"):
        z_cpue("ab", [1, 2], [2.0, 1.0])
    with pytest.raises(ParrotfishError, match="cohort must be a sequence of strings"):
        z_cpue([2001, 2002], [1, 2], [2.0, 1.0])  # type: ignore[list-item]


# ---- MstochThen -----------------------------------------------------------------------------


def m_stoch_then_inputs(folder: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    """R's ``boot`` (``bootraw.csv`` and ``seed.csv``; no seed is R's ``NULL``) and the
    arguments."""
    with (folder / "bootraw.csv").open(newline="") as f:
        lines = list(csv.reader(f))
    names, rows = lines[0], lines[1:]
    boot_raw = {name: [r_number(row[j]) for row in rows] for j, name in enumerate(names)}
    boot: dict[str, Any] = {"boot_raw": boot_raw}
    seeds = [int(r_number(row[0])) for row in read_rows(folder / "seed.csv")]
    if seeds:
        boot["seed"] = seeds
    kwargs: dict[str, Any] = {}
    for name, value in read_rows(folder / "args.csv"):
        if name == "resid":
            kwargs["resid"] = value == "TRUE"
        elif name == "seed":
            kwargs["seed"] = int(r_number(value)) if value else None
        elif name == "CI":
            kwargs["ci"] = r_number(value)
        else:
            raise AssertionError(f"args.csv: {name}")
    return boot, kwargs


@pytest.mark.parametrize(
    "case",
    [c for c in MSTOCH_CASES if c["case"] != THEN_BOOT],
    ids=[c["case"] for c in MSTOCH_CASES if c["case"] != THEN_BOOT],
)
def test_m_stoch_then_matches_r(case: dict[str, str]) -> None:
    folder = OUTPUT / "mstochthen" / case["case"]
    boot, kwargs = m_stoch_then_inputs(folder)
    r_message = r_error(folder)
    if r_message is not None:
        with pytest.raises(ParrotfishError) as raised:
            m_stoch_then(boot, **kwargs)
        message = str(raised.value)
        if r_message == "supplied seed is not a valid integer":
            assert "above 2^31 - 1" in message or "R's missing integer" in message, message
        else:
            # checkBoot's and the seed count's: R's messages, word for word
            assert message == r_message, f"R: {r_message!r}, Python: {message!r}"
        return
    m: Any = m_stoch_then(boot, **kwargs)
    assert list(m) == ["M_Then", "max_den", "median", "ci"]
    count = Count()
    rows = read_rows(folder / "resamples.csv")
    assert len(m["M_Then"]) == len(rows), f"{len(m['M_Then'])} resamples, R {len(rows)}"
    r_m = []
    for x, (python, row) in enumerate(zip(m["M_Then"], rows, strict=True)):
        r = r_number(row[4])
        count.close(f"resample {x + 1} M_Then", float(python), r)
        r_m.append(r)
    bits = all(same_bits(float(a), b) for a, b in zip(m["M_Then"], r_m, strict=True))
    compared = 0
    for what, value in read_rows(folder / "summary.csv"):
        r = r_number(value)
        compared += 1
        if what == "maxDen":
            # a point of ks::kde's grid, EXACT; of R's values where ours differ in the last bits
            python = (
                m["max_den"]["M_Then"]
                if bits
                else boot_uni_summary(r_m, kwargs.get("ci", 95.0))["max_den"]
            )
            count.check(f"maxDen: {python!r} vs R {r!r}", same_bits(python, r))
        elif what == "median":
            count.close("median", m["median"]["M_Then"], r)
        else:
            count.close(what, m["ci"]["M_Then"][0 if what == "CI_lo" else 1], r)
    count.check(f"{compared} summary values", compared == 4)
    count.assert_ok()


def test_m_stoch_then_uses_seed_without_boot_seeds() -> None:
    boot = {"boot_raw": {"Linf": [10.0, 11.0, 12.0], "K": [2.0, 2.0, 2.0]}}
    with pytest.raises(ParrotfishError, match="one seed per resample"):
        m_stoch_then(boot)
    with_none = m_stoch_then({**boot, "seed": None}, seed=0)
    given = m_stoch_then({**boot, "seed": [1, 2, 3]})
    np.testing.assert_array_equal(with_none["M_Then"], given["M_Then"])
    np.testing.assert_array_equal(m_stoch_then(boot, seed=0)["M_Then"], given["M_Then"])


def test_m_stoch_then_rejects_what_r_has_no_result_for() -> None:
    with pytest.raises(ParrotfishError, match="column K has 2 values, but its first column has 3"):
        m_stoch_then({"boot_raw": {"Linf": [10.0, 11.0, 12.0], "K": [2.0, 2.0]}, "seed": [1, 2, 3]})
    with pytest.raises(ParrotfishError, match="boot must have boot_raw"):
        m_stoch_then({"seed": [1]})
    with pytest.raises(ParrotfishError, match="seed must be an integer"):
        m_stoch_then({"boot_raw": {"Linf": [10.0], "K": [2.0]}}, seed=2**31)
    with pytest.raises(ParrotfishError, match="boot\\['seed'\\] must be integers"):
        m_stoch_then({"boot_raw": {"Linf": [10.0], "K": [2.0]}, "seed": [1.5]})
