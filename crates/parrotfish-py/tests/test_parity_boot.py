"""R parity of the bootstrap: lfqResample, ELEFAN_GA_boot, ELEFAN_SA_boot, bootSummary,
bootUniSummary and catchCurve(boot = ) through Python.

Reads the cases (reference/cases/lfqresample.csv, elefan_ga_boot.csv, elefan_sa_boot.csv,
bootsummary.csv, bootunisummary.csv, catchcurve_boot.csv) and R's inputs and outputs
(reference/output/<family>/<case>/) and compares at the tiers of
crates/parrotfish-core/tests/parity/boot.rs, sa_boot.rs, boot_summary.rs, boot_uni_summary.rs and
catchcurve_boot.rs (TECHNICAL.md, "Tolerance tiers"):

- EXACT, bit for bit: the resampled counts; each resample's seed, Linf, K, t_anchor, C, ts,
  agemax, generations and ncohort, and its data (lfq_resample with the result as boot); the
  rounded Rn_max, maxDen and multiCI of the parameters and agemax, and R's warning; bootUniSummary's
  maxDen; each resample's regression points, skip reason and knife-edge selection, the number of
  its points and the number of failed ogives; whether R stops, and why.
- CLOSE (|python - r| <= 1e-12 |r| + 1e-12): phiL and Rn_max of each resample; median and CI,
  and phiL's maxDen and multiCI; Z, FM, L50, L75, the intercepts and the regression points; the
  catch curve's medians, CIs and regint.
- KDE: bootSummary's bandwidth matrix and densities (|python - r| <= 1e-9 |r|, H_ij relative to
  sqrt(H_ii H_jj)).

ELEFAN_SA_boot at elefansa's tiers (as test_parity_fit_sa.py): on x86_64 Linux with glibc (R's
platform, and CI's) and aarch64 macOS EXACT, bit for bit; elsewhere PATH: each resample's Linf, K,
t_anchor, C, ts, phiL and Rn_max within |python - r| <= 1e-6 |r| + 1e-12, and the scores of the
first resample's search identical up to the first that differs. Everywhere EXACT: each resample's
seed, agemax, evaluations, ncohort and data. Its summary is compared at bootSummary's tiers, of
Python's fits, or of R's where they are not R's to the bit (PATH), as in Rust.

What the Rust tests compare but Python does not expose: the generator's state, the unwrapped
times of the year and bootUniSummary's density. As in Rust, catchCurve's maxDen (a point of
ks::kde's grid, which moves with the last bits of the values) is compared with
boot_uni_summary of R's values where this platform's resamples are not R's to the bit.
"""

import csv
import math
import platform
import re
import sys
from pathlib import Path
from typing import Any

import numpy as np
import pytest

from parrotfish import LfqData, ParrotfishError, lfq_resample
from parrotfish.boot import boot_uni_summary
from parrotfish.elefan import boot_summary, fit_ga_boot, fit_sa, fit_sa_boot
from parrotfish.mortality import catch_curve_boot

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
OUTPUT = REFERENCE / "output"
CLOSE_REL = 1e-12
CLOSE_ABS = 1e-12
KDE_REL = 1e-9
SUMMARY_WARNING = "The bootstrap results cannot be summarised"
# Where an annealing was measured to replay R's bit for bit (test_parity_fit_sa.py)
REPLAYS_R = (
    sys.platform == "linux"
    and platform.machine() in ("x86_64", "AMD64")
    and platform.libc_ver()[0] == "glibc"
) or (sys.platform == "darwin" and platform.machine() == "arm64")
PATH_REL = 1e-6
PATH_ABS = 1e-12

# Where R stops, R's message and the start of the message parrotfish gives (a regular
# expression), as same_error in crates/parrotfish-core/tests/parity.rs pairs them.
MESSAGES = [
    ("NA in probability vector", r"probability \d+ is not finite"),
    ("number of items to replace is not a multiple", "the bin limits of the"),
    ("invalid number of 'breaks'", "resampling needs at least two length classes"),
    ("too few positive probabilities", "no probability is positive"),
    ("invalid 'size' argument", r"sample \d+: cannot draw"),
    ("supplied seed is not a valid integer", r"the seed \d+ of a resample is above"),
    ("undefined columns selected", "nresamp must be at least 1"),
    ("The lfq data spans several years", "the lfq data spans several years"),
    (
        "It is not possible to estimate the selection ogive for the cumulative",
        "the selection ogive cannot be estimated from the cumulative catch curve",
    ),
    ("are not in the lfq data", r"the selected year\(s\) .* are not in the lfq data"),
    ("Catch is not of class matrix", "the catch is not a matrix"),
]


def raises_as_r(error: ParrotfishError, r_message: str) -> bool:
    for r, pattern in MESSAGES:
        if r in r_message:
            return re.search(pattern, str(error)) is not None
    return False


def read_cases(family: str) -> list[dict[str, str]]:
    with (REFERENCE / "cases" / f"{family}.csv").open(newline="") as f:
        return list(csv.DictReader(f))


def r_number(text: str) -> float:
    if text in ("NA", "NaN", ""):
        return math.nan
    if text in ("Inf", "-Inf"):
        return math.inf if text == "Inf" else -math.inf
    return float(text)


def read_rows(path: Path) -> list[list[str]]:
    """The rows of a CSV file R wrote, below its header."""
    return [line.split(",") for line in path.read_text().splitlines()[1:]]


def read_pairs(path: Path) -> list[tuple[str, str]]:
    """``name,value`` rows."""
    return [(name, value) for name, value in read_rows(path)]


def r_error(folder: Path) -> str | None:
    error = folder / "error.txt"
    return error.read_text().strip() if error.exists() else None


def r_summary_warning(folder: Path) -> str | None:
    """bootSummary's warning, word for word (warnings.txt can hold others before it)."""
    path = folder / "warnings.txt"
    lines = path.read_text().splitlines() if path.exists() else []
    return next((line for line in lines if line.startswith(SUMMARY_WARNING)), None)


def same(python: float, r: float) -> bool:
    return python == r or (math.isnan(python) and math.isnan(r))


class Count:
    """Values compared at their tiers; the problems found."""

    def __init__(self) -> None:
        self.problems: list[str] = []

    def exact(self, what: str, python: float, r: float) -> None:
        if not same(python, r):
            self.problems.append(f"{what}: {python!r} vs R {r!r} (EXACT)")

    def close(self, what: str, python: float, r: float) -> None:
        if same(python, r):
            return
        finite = math.isfinite(python) and math.isfinite(r)
        if not (finite and abs(python - r) <= CLOSE_REL * abs(r) + CLOSE_ABS):
            self.problems.append(f"{what}: {python!r} vs R {r!r}")

    def path(self, what: str, python: float, r: float) -> None:
        """EXACT where REPLAYS_R, PATH elsewhere."""
        if same(python, r):
            return
        if REPLAYS_R or not abs(python - r) <= PATH_REL * abs(r) + PATH_ABS:
            self.problems.append(f"{what}: {python!r} vs R {r!r} (PATH)")

    def kde(self, what: str, python: float, r: float, scale: float) -> None:
        if python == r:
            return
        rel = abs(python - r) / scale
        if not rel <= KDE_REL:
            self.problems.append(f"{what}: {python!r} vs R {r!r} (rel {rel:.1e})")

    def check(self, what: str, condition: bool) -> None:
        if not condition:
            self.problems.append(what)

    def assert_ok(self) -> None:
        assert self.problems[:10] == []


def read_lfq(folder: Path) -> LfqData:
    return LfqData.from_csv(folder / "input.csv")


def compare_lfq(count: Count, what: str, python: LfqData, path: Path) -> None:
    """Resampled data against R's (``catch.csv`` and the like), bit for bit."""
    r = LfqData.from_csv(path)
    count.check(f"{what}: mid-lengths", np.array_equal(python.mid_lengths, r.mid_lengths))
    count.check(f"{what}: dates", np.array_equal(python.dates, r.dates))
    count.check(f"{what}: catch", np.array_equal(python.catch, r.catch, equal_nan=True))


def raises_like_r(call: Any, message: str) -> None:
    with pytest.raises(ParrotfishError) as info:
        call()
    assert raises_as_r(info.value, message), (str(info.value), message)


# ---- lfqResample ----------------------------------------------------------------------------


@pytest.mark.parametrize("case", read_cases("lfqresample"), ids=lambda c: c["case"])
def test_lfq_resample(case: dict[str, str]) -> None:
    folder = OUTPUT / "lfqresample" / case["case"]
    lfq = read_lfq(folder)
    seed, samp_size, boot_seeds = None, None, []
    for name, value in read_pairs(folder / "options.csv"):
        if name == "seed":
            seed = int(value)
        elif name == "sampSize":
            samp_size = r_number(value)
        elif name == "boot_seed":
            boot_seeds.append(int(value))
        else:
            raise AssertionError(f"options.csv: {name}")

    def run() -> list[LfqData]:
        if boot_seeds:
            return lfq_resample(lfq, samp_size=samp_size, boot={"seed": boot_seeds})
        assert seed is not None
        return [lfq_resample(lfq, samp_size=samp_size, seed=seed)]

    if (message := r_error(folder)) is not None:
        raises_like_r(run, message)
        return
    count = Count()
    for i, data in enumerate(run()):
        file = f"catch_{i + 1}.csv" if boot_seeds else "catch.csv"
        compare_lfq(count, file, data, folder / file)
    count.assert_ok()


# ---- ELEFAN_GA_boot -------------------------------------------------------------------------

GA_ARGS = {
    "popSize": "pop_size",
    "maxiter": "maxiter",
    "run": "run",
    "elitism": "elitism",
    "MA": "ma",
    "nresamp": "nresamp",
    "seed": "seed",
}


def boot_args(folder: Path) -> dict[str, Any]:
    """R's arguments (``args.csv``) as fit_ga_boot's."""
    kwargs: dict[str, Any] = {}
    low: dict[str, float] = {}
    up: dict[str, float] = {}
    for name, value in read_pairs(folder / "args.csv"):
        if name in GA_ARGS:
            kwargs[GA_ARGS[name]] = int(r_number(value))
        elif name in ("seasonalised", "addl.sqrt", "flagging.out"):
            kwargs[name.replace(".", "_")] = value == "TRUE"
        elif name in ("pmutation", "pcrossover", "agemax"):
            kwargs[name] = r_number(value)
        elif name == "bin_size":
            kwargs["bin_size"] = r_number(value)
        elif name == "parallel":
            pass  # R's parallel run gives the serial run's fits
        elif name.startswith("low_"):
            low[name[4:]] = r_number(value)
        elif name.startswith("up_"):
            up[name[3:]] = r_number(value)
        else:
            raise AssertionError(f"args.csv: {name}")
    if low:
        kwargs["low_par"] = low
    if up:
        kwargs["up_par"] = up
    return kwargs


def compare_summary(count: Count, s: dict[str, Any], folder: Path, with_kde: bool) -> None:
    """A summary against R's ``boot.csv``, ``warnings.txt`` and (``with_kde``) ``kde.csv``."""
    names = s["names"]
    seen = 0
    rn: list[float] = []
    columns = {
        "maxDen": s["max_den"],
        "median": s["median"],
        "CI_lo": {n: v[0] for n, v in s["ci"].items()},
        "CI_up": {n: v[1] for n, v in s["ci"].items()},
        "multiCI_lo": {n: v[0] for n, v in s["multi_ci"].items()},
        "multiCI_up": {n: v[1] for n, v in s["multi_ci"].items()},
    }
    for what, name, value in read_rows(folder / "boot.csv"):
        r = r_number(value)
        if what == "Rn_max":
            rn.append(r)
            continue
        if name not in names:
            count.check(f"boot.csv: R has {what} {name}, Python {names}", False)
            continue
        seen += 1
        python = columns[what][name]
        label = f"{what} {name}"
        if what in ("median", "CI_lo", "CI_up") or name == "phiL":
            count.close(label, python, r)
        else:
            count.exact(label, python, r)
    count.check(f"{seen} values, Python {6 * len(names)}", seen == 6 * len(names))
    rounded = s["Rn_max"]
    count.check("Rn_max", len(rn) == len(rounded))
    for i, (python, r) in enumerate(zip(rounded, rn, strict=False)):
        count.exact(f"Rn_max {i + 1}", float(python), r)
    count.check(
        f"warning: Python {s['warning']!r}, R {r_summary_warning(folder)!r}",
        s["warning"] == r_summary_warning(folder),
    )
    kde = folder / "kde.csv"
    if not with_kde:
        return
    density = s["density"]
    count.check("the density is estimated where R estimates it", (density is None) != kde.exists())
    if density is None or not kde.exists():
        return
    rows = read_rows(kde)
    r_h = [r_number(v) for what, _, v in rows if what == "H"]
    r_est = [r_number(v) for what, _, v in rows if what == "estimate"]
    h = density["H"]
    d = h.shape[0]
    count.check("H's size", len(r_h) == d * d)
    count.check("the densities", len(r_est) == len(density["estimate"]))
    # R writes H by column
    for k, r in enumerate(r_h):
        i, j = k % d, k // d
        scale = math.sqrt(abs(r_h[i * d + i] * r_h[j * d + j]))
        count.kde(f"H {k + 1}", float(h[i, j]), r, scale)
    for k, (python, r) in enumerate(zip(density["estimate"], r_est, strict=False)):
        count.kde(f"estimate {k + 1}", float(python), r, abs(r))


@pytest.mark.parametrize("case", read_cases("elefan_ga_boot"), ids=lambda c: c["case"])
def test_fit_ga_boot(case: dict[str, str]) -> None:
    folder = OUTPUT / "elefan_ga_boot" / case["case"]
    lfq = read_lfq(folder)
    kwargs = boot_args(folder)
    progress: list[dict[str, Any]] = []
    if (message := r_error(folder)) is not None:
        raises_like_r(lambda: fit_ga_boot(lfq, **kwargs), message)
        return
    boot = fit_ga_boot(lfq, progress=progress.append, **kwargs)
    count = Count()
    rows = read_rows(folder / "resamples.csv")
    header = (folder / "resamples.csv").read_text().splitlines()[0].split(",")
    count.check(f"{len(boot['seed'])} resamples, R {len(rows)}", len(rows) == len(boot["seed"]))
    expected = ["x", "Linf", "K", "t_anchor", "phiL", "agemax", "seed", "Rn_max"]
    if boot["seasonalised"]:
        expected[4:4] = ["C", "ts"]
    count.check(f"resamples.csv columns {header}", header == expected)
    raw = boot["boot_raw"]
    count.check(
        f"boot_raw's keys {list(raw)}",
        list(raw) == [h for h in expected if h not in ("x", "seed", "Rn_max")],
    )
    for i, row in enumerate(rows):
        for name, cell in zip(header, row, strict=True):
            r = r_number(cell)
            what = f"resample {i + 1}: {name}"
            if name == "x":
                count.exact(what, i + 1, r)
            elif name == "seed":
                count.exact(what, float(boot["seed"][i]), r)
            elif name == "Rn_max":
                count.close(what, float(boot["Rn_max"][i]), r)
            elif name == "phiL":
                count.close(what, float(raw["phiL"][i]), r)
            else:
                count.exact(what, float(raw[name][i]), r)
    fits = folder / "fits.csv"
    if fits.exists():
        datasets = lfq_resample(lfq, boot=boot)
        for x, iterations, _, ncohort in read_rows(fits):
            i = int(x) - 1
            count.exact(f"resample {x}: generations", float(boot["iter"][i]), float(iterations))
            count.exact(f"resample {x}: ncohort", float(boot["ncohort"][i]), float(ncohort))
            compare_lfq(count, f"resample {x}", datasets[i], folder / f"resample_{x}.csv")
    # progress: every generation of every resample, then the resample's fit
    done = [p for p in progress if p["kind"] == "resample"]
    count.check(
        "progress saw each resample", [p["resample"] for p in done] == list(range(1, len(rows) + 1))
    )
    count.check(
        "progress saw each generation",
        sum(p["kind"] == "generation" for p in progress) == int(boot["iter"].sum()),
    )
    for p in done:
        i = p["resample"] - 1
        count.check(f"progress's fit {i + 1}", p["fit"]["Rn_max"] == boot["Rn_max"][i])
    summary = boot_summary(boot, agemax=kwargs.get("agemax"))
    compare_summary(count, summary, folder, with_kde=False)
    count.assert_ok()


# ---- ELEFAN_SA_boot -------------------------------------------------------------------------

SA_BOOT_PARAMETERS = ("Linf", "K", "t_anchor", "C", "ts")


def sa_boot_args(folder: Path) -> dict[str, Any]:
    """R's arguments (``args.csv``) as fit_sa_boot's; every case runs with ``SA_time = NULL``."""
    kwargs: dict[str, Any] = {"sa_time": None}
    init: dict[str, float] | None = None
    low: dict[str, float] = {}
    up: dict[str, float] = {}
    for name, value in read_pairs(folder / "args.csv"):
        if name in ("maxit", "MA", "nresamp", "seed"):
            kwargs[name.lower()] = int(r_number(value))
        elif name in ("seasonalised", "addl.sqrt", "flagging.out"):
            kwargs[name.replace(".", "_")] = value == "TRUE"
        elif name in ("SA_temp", "agemax"):
            kwargs[name.lower()] = r_number(value)
        elif name == "parallel":
            pass  # R's parallel run gives the serial run's fits
        elif name == "init_par" and value == "NULL":
            kwargs["init_par"] = None
        elif name.startswith("init_"):
            init = init or {}
            init[name[5:]] = r_number(value)
        elif name.startswith("low_"):
            low[name[4:]] = r_number(value)
        elif name.startswith("up_"):
            up[name[3:]] = r_number(value)
        else:
            raise AssertionError(f"args.csv: {name}")
    if init is not None:
        kwargs["init_par"] = init
    if low:
        kwargs["low_par"] = low
    if up:
        kwargs["up_par"] = up
    return kwargs


@pytest.mark.parametrize("case", read_cases("elefan_sa_boot"), ids=lambda c: c["case"])
def test_fit_sa_boot(case: dict[str, str]) -> None:
    folder = OUTPUT / "elefan_sa_boot" / case["case"]
    lfq = read_lfq(folder)
    kwargs = sa_boot_args(folder)
    if (message := r_error(folder)) is not None:
        raises_like_r(lambda: fit_sa_boot(lfq, **kwargs), message)
        return
    progress: list[dict[str, Any]] = []
    boot = fit_sa_boot(lfq, progress=progress.append, **kwargs)
    count = Count()
    rows = read_rows(folder / "resamples.csv")
    header = (folder / "resamples.csv").read_text().splitlines()[0].split(",")
    count.check(f"{len(boot['seed'])} resamples, R {len(rows)}", len(rows) == len(boot["seed"]))
    expected = ["x", "Linf", "K", "t_anchor", "phiL", "agemax", "seed", "Rn_max"]
    if boot["seasonalised"]:
        expected[4:4] = ["C", "ts"]
    count.check(f"resamples.csv columns {header}", header == expected)
    raw = boot["boot_raw"]
    count.check(
        f"boot_raw's keys {list(raw)}",
        list(raw) == [h for h in expected if h not in ("x", "seed", "Rn_max")],
    )
    # R's fits, for the summary where Python's are not R's to the bit
    r_raw: dict[str, list[float]] = {n: [] for n in SA_BOOT_PARAMETERS if n in raw}
    r_rn_max: list[float] = []
    all_same = True
    for i, row in enumerate(rows):
        for name, cell in zip(header, row, strict=True):
            r = r_number(cell)
            what = f"resample {i + 1}: {name}"
            if name == "x":
                count.exact(what, i + 1, r)
            elif name == "seed":
                count.exact(what, float(boot["seed"][i]), r)
            elif name == "agemax":
                count.exact(what, float(raw["agemax"][i]), r)
            else:
                python = float(boot["Rn_max"][i] if name == "Rn_max" else raw[name][i])
                count.path(what, python, r)
                if name == "Rn_max":
                    r_rn_max.append(r)
                elif name != "phiL":
                    r_raw[name].append(r)
                if name != "phiL":
                    all_same &= same(python, r)
    fits = folder / "fits.csv"
    if fits.exists():
        datasets = lfq_resample(lfq, boot=boot)
        for x, evaluations, ncohort in read_rows(fits):
            i = int(x) - 1
            count.exact(
                f"resample {x}: evaluations", float(boot["evaluations"][i]), float(evaluations)
            )
            count.exact(f"resample {x}: ncohort", float(boot["ncohort"][i]), float(ncohort))
            compare_lfq(count, f"resample {x}", datasets[i], folder / f"resample_{x}.csv")
        # the first resample's search, score by score: fit_sa on its data is fit_sa_boot's
        sa_kwargs = {k: v for k, v in kwargs.items() if k not in ("nresamp", "seed")}
        sa = fit_sa(datasets[0], **sa_kwargs)
        count.check(
            "resample 1: fit_sa_boot differs from fit_sa on its data",
            (sa["Linf"], sa["Rn_max"]) == (raw["Linf"][0], boot["Rn_max"][0]),
        )
        trace = sa["score_trace"]
        r_trace = [r_number(line) for line in (folder / "trace_1.csv").read_text().split()[1:]]
        count.check(f"trace: {len(trace)} scores, R {len(r_trace)}", len(trace) == len(r_trace))
        differ = next(
            (k for k, (a, b) in enumerate(zip(trace, r_trace, strict=False)) if a != b), None
        )
        count.check(
            f"trace: score {differ} differs",
            differ is None or not REPLAYS_R,
        )
    # progress: the temperature steps of each resample (all but the one that ends its search),
    # then the resample's fit
    done = [p for p in progress if p["kind"] == "resample"]
    count.check(
        "progress saw each resample", [p["resample"] for p in done] == list(range(1, len(rows) + 1))
    )
    x = 1
    for p in progress:
        count.check(f"progress: {p['kind']} of resample {p['resample']}", p["resample"] == x)
        if p["kind"] == "resample":
            x += 1
        else:
            count.check(
                "progress: a step's evaluations", p["evaluations"] <= boot["evaluations"][x - 1]
            )
    for p in done:
        i = p["resample"] - 1
        count.check(f"progress's fit {i + 1}", p["fit"]["Rn_max"] == boot["Rn_max"][i])
    summary_of = boot if all_same else {"boot_raw": r_raw, "Rn_max": r_rn_max}
    summary = boot_summary(summary_of, agemax=kwargs.get("agemax"))
    compare_summary(count, summary, folder, with_kde=False)
    count.assert_ok()


# ---- bootSummary ----------------------------------------------------------------------------


# The cases left to `pytest -m slow`; every other case runs in CI. bootsummary_binned3_blocks:
# kdde.binned.nd's blocks, 90 fft()s of 128^3 points (about 70 s of a debug build).
SLOW = {"bootsummary_binned3_blocks"}


@pytest.mark.parametrize(
    "case",
    [
        pytest.param(c, marks=[pytest.mark.slow] if c["case"] in SLOW else [])
        for c in read_cases("bootsummary")
    ],
    ids=lambda c: c["case"],
)
def test_boot_summary(case: dict[str, str]) -> None:
    folder = OUTPUT / "bootsummary" / case["case"]
    lines = (folder / "input.csv").read_text().splitlines()
    header = lines[0].split(",")
    values = np.array([[r_number(v) for v in line.split(",")] for line in lines[1:]])
    raw = {name: values[:, j] for j, name in enumerate(header) if name not in ("seed", "Rn_max")}
    boot = {"boot_raw": raw, "Rn_max": values[:, header.index("Rn_max")]}
    kwargs: dict[str, Any] = {}
    for name, value in read_pairs(folder / "args.csv"):
        kwargs[{"CI": "ci", "agemax": "agemax"}[name]] = r_number(value)
    if (message := r_error(folder)) is not None:
        raises_like_r(lambda: boot_summary(boot, **kwargs), message)
        return
    summary = boot_summary(boot, **kwargs)
    count = Count()
    compare_summary(count, summary, folder, with_kde=True)
    count.assert_ok()


# ---- bootUniSummary -------------------------------------------------------------------------


@pytest.mark.parametrize("case", read_cases("bootunisummary"), ids=lambda c: c["case"])
def test_boot_uni_summary(case: dict[str, str]) -> None:
    folder = OUTPUT / "bootunisummary" / case["case"]
    x = [r_number(line) for line in (folder / "input.csv").read_text().splitlines()[1:]]
    ci = 95.0
    for name, value in read_pairs(folder / "args.csv"):
        assert name == "CI"
        ci = r_number(value)
    s = boot_uni_summary(x, ci)
    count = Count()
    r = {what: r_number(value) for what, value in read_rows(folder / "summary.csv")}
    count.exact("maxDen", s["max_den"], r["maxDen"])
    count.close("median", s["median"], r["median"])
    count.close("CI_lo", s["ci"][0], r["CI_lo"])
    count.close("CI_up", s["ci"][1], r["CI_up"])
    count.assert_ok()


# ---- catchCurve(boot = ) --------------------------------------------------------------------


def cc_inputs(folder: Path) -> tuple[dict[str, Any], dict[str, Any]]:
    """The boot object (``boot.csv``) and catch_curve_boot's options (``options.csv``)."""
    kwargs: dict[str, Any] = {}
    seasonal = nat_mort = False
    for name, value in read_pairs(folder / "options.csv"):
        if value == "":
            continue
        if name in ("cumulative", "calc_ogive", "robustReg", "yearCombine"):
            key = {"robustReg": "robust_reg", "yearCombine": "year_combine"}.get(name, name)
            kwargs[key] = value == "TRUE"
        elif name in ("reg_int", "agerange"):
            pair = [r_number(v) for v in value.split(" ")]
            kwargs[name] = [int(v) for v in pair] if name == "reg_int" else pair
        elif name == "natMort":
            nat_mort = True
        elif name == "yearSel":
            kwargs.setdefault("year_sel", []).append(int(r_number(value)))
        elif name == "binSize":
            kwargs["bin_size"] = r_number(value)
        elif name == "CI":
            kwargs["ci"] = r_number(value)
        elif name == "seasonal":
            seasonal = value == "TRUE"
        else:
            raise AssertionError(f"options.csv: {name}")
    rows = read_rows(folder / "boot.csv")
    column = lambda j: np.array([r_number(row[j]) for row in rows])  # noqa: E731
    raw: dict[str, Any] = {"Linf": column(2), "K": column(3)}
    if seasonal:
        raw["C"], raw["ts"] = column(4), column(5)
    if nat_mort:
        # R's natMort names a column of bootRaw: here "M"
        raw["M"] = column(6)
        kwargs["nat_mort"] = "M"
    return {"boot_raw": raw, "seed": [int(r_number(row[1])) for row in rows]}, kwargs


@pytest.mark.parametrize("case", read_cases("catchcurve_boot"), ids=lambda c: c["case"])
def test_catch_curve_boot(case: dict[str, str]) -> None:
    folder = OUTPUT / "catchcurve_boot" / case["case"]
    lfq = read_lfq(folder)
    boot, kwargs = cc_inputs(folder)
    if (message := r_error(folder)) is not None:
        raises_like_r(lambda: catch_curve_boot(lfq, boot, **kwargs), message)
        return
    cc = catch_curve_boot(lfq, boot, **kwargs)
    count = Count()
    rows = read_rows(folder / "resamples.csv")
    count.check(f"{len(cc['Z'])} resamples, R {len(rows)}", len(rows) == len(cc["Z"]))
    names = ["Z", "FM", "L50", "L75"]
    r_columns: dict[str, list[float]] = {n: [] for n in names}
    same_bits = dict.fromkeys(names, True)
    for i, (_, z, fm, l50, l75, intercept, knife, skip, start, end) in enumerate(rows):
        what = f"resample {i + 1}"
        count.check(f"{what}: skipped {cc['skip'][i]!r}, R {skip}", (cc["skip"][i] or "NA") == skip)
        r_reg = None if start == "NA" else (int(start), int(end))
        count.check(f"{what}: points {cc['reg_int'][i]}, R {r_reg}", cc["reg_int"][i] == r_reg)
        knife_python = bool(cc["knife_edge"][i]) if cc["knife_edge"] is not None else False
        count.check(f"{what}: knife-edge", str(knife_python).upper() == knife)
        for name, value in zip(names, (z, fm, l50, l75), strict=True):
            column = cc[name]
            python = float(column[i]) if column is not None else math.nan
            r = r_number(value)
            count.close(f"{what} {name}", python, r)
            r_columns[name].append(r)
            same_bits[name] &= np.float64(python).tobytes() == np.float64(r).tobytes() or (
                math.isnan(python) and math.isnan(r)
            )
        count.close(f"{what} intercept", float(cc["intercept"][i]), r_number(intercept))
    # misc$datcc: x, i, px, py
    points = [
        (x + 1, px, py)
        for x, p in enumerate(cc["points"])
        for px, py in zip(p["x"], p["y"], strict=True)
    ]
    datcc = read_rows(folder / "datcc.csv")
    count.check(f"{len(points)} regression points, R {len(datcc)}", len(points) == len(datcc))
    for (x, px, py), (rx, i, rpx, rpy) in zip(points, datcc, strict=False):
        count.check(f"datcc: a point of resample {x}, R {rx}", str(x) == rx)
        count.close(f"datcc {x} x[{i}]", float(px), r_number(rpx))
        count.close(f"datcc {x} y[{i}]", float(py), r_number(rpy))
    compared = 0
    ci = kwargs.get("ci", 95.0)
    for what, name, value in read_rows(folder / "summary.csv"):
        r = r_number(value)
        if what == "regint":
            count.close(f"regint {name}", cc["regint"][0 if name == "lo" else 1], r)
        elif what == "noOgive":
            count.check(f"noOgive {cc['no_ogive']}, R {value}", str(cc["no_ogive"]) == value)
        elif name not in cc["median"]:
            count.check(f"summary.csv: R has {what} of {name}, Python not", False)
        else:
            compared += 1
            if what == "maxDen":
                # a point of ks::kde's grid, EXACT; of R's values where ours differ in the last bits
                python = (
                    cc["max_den"][name]
                    if same_bits[name]
                    else boot_uni_summary(r_columns[name], ci)["max_den"]
                )
                count.exact(f"maxDen {name}", python, r)
            elif what == "median":
                count.close(f"median {name}", cc["median"][name], r)
            else:
                count.close(f"{what} {name}", cc["ci"][name][0 if what == "CI_lo" else 1], r)
    count.check(f"{compared} summary values", compared == 4 * len(cc["median"]))
    count.assert_ok()
