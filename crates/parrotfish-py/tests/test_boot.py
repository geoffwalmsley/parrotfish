"""The bootstrap: fit_ga_boot, boot_summary, boot_uni_summary, lfq_resample, catch_curve_boot
and m_stoch_then.

Their arguments, defaults, results, errors, progress, cancelling, Ctrl-C and the GIL (R parity
is in test_parity_boot.py).
"""

import _thread
import math
import threading
import time
from pathlib import Path
from typing import Any

import numpy as np
import pytest

import parrotfish
from parrotfish import LfqData, ParrotfishError, lfq_resample
from parrotfish.boot import boot_uni_summary
from parrotfish.elefan import BootProgress, boot_summary, fit_ga_boot
from parrotfish.mortality import catch_curve_boot, m_stoch_then

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
ALBA = REFERENCE / "output" / "elefan_ga_boot" / "boot_example" / "input.csv"
# boot_example's settings, with fewer resamples
EXAMPLE: dict[str, Any] = {
    "low_par": {"Linf": 8, "K": 0.1, "t_anchor": 0},
    "up_par": {"Linf": 15, "K": 5, "t_anchor": 1},
    "pop_size": 30,
    "maxiter": 20,
    "run": 10,
    "ma": 7,
}
SMALL: dict[str, Any] = {"pop_size": 10, "maxiter": 4, "run": 3, "ma": 7}


@pytest.fixture(scope="module")
def alba() -> LfqData:
    return LfqData.from_csv(ALBA)


@pytest.fixture(scope="module")
def boot(alba: LfqData) -> dict[str, Any]:
    return dict(fit_ga_boot(alba, seed=1, nresamp=8, **EXAMPLE))


def test_names_are_in_their_modules() -> None:
    assert parrotfish.elefan.fit_ga_boot is fit_ga_boot
    assert parrotfish.elefan.boot_summary is boot_summary
    assert parrotfish.boot.boot_uni_summary is boot_uni_summary
    assert parrotfish.lfq.lfq_resample is lfq_resample
    assert parrotfish.lfq_resample is lfq_resample
    assert parrotfish.mortality.catch_curve_boot is catch_curve_boot
    assert parrotfish.mortality.m_stoch_then is m_stoch_then


# ---- fit_ga_boot ----------------------------------------------------------------------------


def test_fit_ga_boot_result(boot: dict[str, Any]) -> None:
    assert set(boot) == {
        "boot_raw",
        "seed",
        "Rn_max",
        "seasonalised",
        "base_seed",
        "cancelled",
        "ncohort",
        "iter",
        "stop",
    }
    raw = boot["boot_raw"]
    assert list(raw) == ["Linf", "K", "t_anchor", "phiL", "agemax"]
    for column in raw.values():
        assert column.dtype == np.float64
        assert column.shape == (8,)
    # resample x uses seed + x
    assert boot["seed"].dtype == np.int64
    assert boot["seed"].tolist() == list(range(2, 10))
    assert boot["base_seed"] == 1
    assert not boot["seasonalised"]
    assert not boot["cancelled"]
    np.testing.assert_allclose(raw["phiL"], np.log10(raw["K"]) + 2 * np.log10(raw["Linf"]))
    assert boot["ncohort"].dtype == np.int64
    assert boot["iter"].dtype == np.int64
    assert set(boot["stop"]) <= {"run", "max_fitness", "maxiter"}
    # boot_example's first fit, R's
    assert raw["Linf"][0] == 10.761332258582115
    assert boot["Rn_max"][0] == 0.50599641382153737


def test_fit_ga_boot_defaults_are_elefan_ga_boot_s(alba: LfqData) -> None:
    progress: list[BootProgress] = []
    fit_ga_boot(alba, seed=3, nresamp=1, ma=7, progress=progress.append)
    first = progress[0]
    assert first["kind"] == "generation"
    assert first["maxiter"] == 50  # ELEFAN_GA_boot's default, not ELEFAN_GA's 200


def test_fit_ga_boot_seasonalised(alba: LfqData) -> None:
    b = fit_ga_boot(alba, seasonalised=True, seed=2, nresamp=2, **SMALL)
    assert list(b["boot_raw"]) == ["Linf", "K", "t_anchor", "C", "ts", "phiL", "agemax"]
    assert b["seasonalised"]


def test_fit_ga_boot_arguments_are_keywords(alba: LfqData) -> None:
    with pytest.raises(TypeError):
        fit_ga_boot(alba, False)  # type: ignore[misc]


def test_fit_ga_boot_bin_size_none_and_nan_are_r_s_na(alba: LfqData) -> None:
    plain = fit_ga_boot(alba, seed=5, nresamp=2, **SMALL)
    nan = fit_ga_boot(alba, seed=5, nresamp=2, bin_size=math.nan, **SMALL)
    assert plain["boot_raw"]["Linf"].tolist() == nan["boot_raw"]["Linf"].tolist()
    rebinned = fit_ga_boot(alba, seed=5, nresamp=2, bin_size=2, **SMALL)
    assert rebinned["boot_raw"]["Linf"].tolist() != plain["boot_raw"]["Linf"].tolist()


def test_a_seed_repeats_the_run_and_none_draws_one(alba: LfqData) -> None:
    drawn = fit_ga_boot(alba, nresamp=2, **SMALL)
    again = fit_ga_boot(alba, seed=drawn["base_seed"], nresamp=2, **SMALL)
    assert drawn["boot_raw"]["Linf"].tolist() == again["boot_raw"]["Linf"].tolist()
    assert (drawn["seed"] - drawn["base_seed"]).tolist() == [1, 2]


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"nresamp": 0}, "nresamp must be at least 1"),
        ({"nresamp": -1}, "nresamp must be a whole number of at least 0"),
        ({"seed": 2**31}, "seed must be an integer"),
        ({"seed": 2**31 - 2, "nresamp": 2}, "the seed 2147483648 of a resample is above"),
        ({"pop_size": 0}, "cannot be larger than the population size"),
    ],
)
def test_fit_ga_boot_errors(alba: LfqData, kwargs: dict[str, Any], message: str) -> None:
    args = {**SMALL, "seed": 1, "nresamp": 1, **kwargs}
    with pytest.raises(ParrotfishError, match=message):
        fit_ga_boot(alba, **args)


def test_progress_sees_each_generation_then_each_resample(alba: LfqData) -> None:
    progress: list[BootProgress] = []
    b = fit_ga_boot(alba, seed=1, nresamp=3, progress=progress.append, **SMALL)
    kinds = [(p["kind"], p["resample"]) for p in progress]
    expected = []
    for x, iterations in enumerate(b["iter"], start=1):
        expected += [("generation", x)] * int(iterations) + [("resample", x)]
    assert kinds == expected
    for p in progress:
        assert p["nresamp"] == 3
        if p["kind"] == "resample":
            fit = p["fit"]
            i = p["resample"] - 1
            assert fit["Linf"] == b["boot_raw"]["Linf"][i]
            assert fit["seed"] == b["seed"][i]
            assert fit["Rn_max"] == b["Rn_max"][i]
            assert fit["C"] == 0
            assert fit["stop"] == b["stop"][i]
        else:
            assert set(p) == {
                "kind",
                "resample",
                "nresamp",
                "iter",
                "maxiter",
                "best_fitness",
                "mean_fitness",
                "run",
            }


def test_false_after_a_resample_returns_the_fits_so_far(alba: LfqData) -> None:
    full = fit_ga_boot(alba, seed=1, nresamp=3, **SMALL)
    b = fit_ga_boot(
        alba,
        seed=1,
        nresamp=3,
        progress=lambda p: not (p["kind"] == "resample" and p["resample"] == 2),
        **SMALL,
    )
    assert b["cancelled"]
    assert b["seed"].tolist() == [2, 3]
    assert b["boot_raw"]["Linf"].tolist() == full["boot_raw"]["Linf"][:2].tolist()


def test_false_during_a_resample_drops_it(alba: LfqData) -> None:
    def stop(p: BootProgress) -> bool:
        return not (p["kind"] == "generation" and p["resample"] == 2 and p["iter"] == 1)

    b = fit_ga_boot(alba, seed=1, nresamp=3, progress=stop, **SMALL)
    assert b["cancelled"]
    assert b["seed"].tolist() == [2]


def test_false_at_a_resample_s_last_generation_keeps_it_and_stops(alba: LfqData) -> None:
    full = fit_ga_boot(alba, seed=1, nresamp=3, **SMALL)
    last = int(full["iter"][0])
    calls: list[tuple[str, int]] = []

    def stop(p: BootProgress) -> bool:
        calls.append((p["kind"], p["resample"]))
        return not (p["kind"] == "generation" and p["iter"] == last)

    b = fit_ga_boot(alba, seed=1, nresamp=3, progress=stop, **SMALL)
    # the genetic algorithm had stopped by its own rules: the fit is R's and is kept, and the
    # run stops there without calling progress again
    assert b["cancelled"]
    assert b["seed"].tolist() == [2]
    assert calls[-1] == ("generation", 1)


def test_an_exception_in_progress_stops_the_run_and_propagates(alba: LfqData) -> None:
    class Stop(Exception):
        pass

    def fail(p: BootProgress) -> None:
        if p["kind"] == "resample":
            raise Stop("enough")

    with pytest.raises(Stop, match="enough"):
        fit_ga_boot(alba, seed=1, nresamp=3, progress=fail, **SMALL)


def test_progress_must_be_callable(alba: LfqData) -> None:
    with pytest.raises(TypeError, match="progress must be callable or None, got int"):
        fit_ga_boot(alba, seed=1, nresamp=1, progress=1, **SMALL)  # type: ignore[arg-type]


def test_ctrl_c_stops_a_run(alba: LfqData) -> None:
    timer = threading.Timer(0.2, _thread.interrupt_main)
    timer.start()
    start = time.perf_counter()
    try:
        with pytest.raises(KeyboardInterrupt):
            # without the interrupt, this runs for hours
            fit_ga_boot(alba, seed=1, nresamp=10**6, pop_size=10, maxiter=10**6, run=10**6, ma=7)
    finally:
        timer.cancel()
    assert time.perf_counter() - start < 10


def test_the_gil_is_released_during_a_run(alba: LfqData) -> None:
    count = 0
    done = threading.Event()

    def spin() -> None:
        nonlocal count
        while not done.is_set():
            count += 1

    thread = threading.Thread(target=spin)
    thread.start()
    try:
        time.sleep(0.01)
        before = count
        fit_ga_boot(alba, seed=1, nresamp=6, **EXAMPLE)
        during = count - before
    finally:
        done.set()
        thread.join()
    assert during > 1000


# ---- boot_summary ---------------------------------------------------------------------------


def test_boot_summary_of_fit_ga_boot(boot: dict[str, Any]) -> None:
    s = boot_summary(boot)
    assert s["names"] == ["Linf", "K", "t_anchor", "phiL", "agemax"]
    assert s["Rn_max"].tolist() == np.round(boot["Rn_max"], 3).tolist()
    for key in ("max_den", "median", "ci", "multi_ci"):
        assert list(s[key]) == s["names"]
    lo, up = s["ci"]["K"]
    assert lo <= s["median"]["K"] <= up
    density = s["density"]
    assert density is not None
    assert density["H"].shape == (3, 3)
    np.testing.assert_allclose(density["H"], density["H"].T, rtol=1e-12)
    assert density["estimate"].shape == (8,)
    assert density["in_ci"].dtype == np.bool_
    i = density["max_index"]
    assert s["max_den"]["Linf"] == boot["boot_raw"]["Linf"][i]
    assert s["warning"] is None
    # ci and agemax
    narrow = boot_summary(boot, ci=50, agemax=4)
    assert narrow["ci"]["K"][0] >= lo
    assert narrow["max_den"]["agemax"] == 4


def test_boot_summary_falls_back_with_r_s_warning(boot: dict[str, Any]) -> None:
    few = {
        "boot_raw": {k: v[:3] for k, v in boot["boot_raw"].items()},
        "Rn_max": boot["Rn_max"][:3],
    }
    s = boot_summary(few)
    assert s["density"] is None
    assert s["warning"] is not None
    assert s["warning"].startswith("The bootstrap results cannot be summarised")
    assert math.isnan(s["max_den"]["Linf"])
    assert math.isnan(s["multi_ci"]["K"][0])
    assert not math.isnan(s["median"]["K"])


def test_boot_summary_takes_plain_sequences() -> None:
    raw = {
        "Linf": [20.1, 19.5, 21.0, 20.4, 19.9],
        "K": [0.8, 0.75, 0.9, 0.85, 0.7],
        "t_anchor": [0.3, 0.35, 0.25, 0.3, 0.32],
    }
    s = boot_summary({"boot_raw": raw, "Rn_max": [0.5, 0.6, 0.55, 0.52, 0.58]})
    assert s["density"] is not None


@pytest.mark.parametrize(
    ("change", "message"),
    [
        (
            {"boot_raw": {"Linf": [1.0], "K": [1.0], "t_anchor": [0.1], "M": [1.0]}},
            "unknown column 'M'",
        ),
        ({"boot_raw": {"Linf": [1.0], "K": [1.0]}}, "it has no t_anchor"),
        ({"boot_raw": {"Linf": [1.0], "K": [1.0], "t_anchor": [0.1], "C": [0.5]}}, "both C and ts"),
        ({"Rn_max": [0.5, 0.6]}, r"boot\['Rn_max'\] has 2 values, for 1 resamples"),
        ({"Rn_max": []}, "has 0 values"),
    ],
)
def test_boot_summary_errors(change: dict[str, Any], message: str) -> None:
    boot = {"boot_raw": {"Linf": [1.0], "K": [1.0], "t_anchor": [0.1]}, "Rn_max": [0.5], **change}
    with pytest.raises(ParrotfishError, match=message):
        boot_summary(boot)


def test_boot_summary_stops_as_r(boot: dict[str, Any]) -> None:
    empty = {"boot_raw": {"Linf": [], "K": [], "t_anchor": []}, "Rn_max": []}
    with pytest.raises(ParrotfishError, match="nresamp must be at least 1"):
        boot_summary(empty)
    with pytest.raises(ParrotfishError, match="CI must be between 0 and 100"):
        boot_summary(boot, ci=101)
    with pytest.raises(ParrotfishError, match="boot must have Rn_max"):
        boot_summary({"boot_raw": boot["boot_raw"]})
    with pytest.raises(ParrotfishError, match="boot must have boot_raw"):
        boot_summary({"Rn_max": [0.5]})
    with pytest.raises(TypeError, match="boot must be a dict"):
        boot_summary([1, 2])  # type: ignore[arg-type]


# ---- boot_uni_summary -----------------------------------------------------------------------


def test_boot_uni_summary() -> None:
    s = boot_uni_summary([math.nan, 7.0, math.inf, 7.0])
    assert s == {"max_den": 7.0, "median": 7.0, "ci": (7.0, 7.0)}
    none = boot_uni_summary([math.nan, math.inf])
    assert math.isnan(none["max_den"])
    assert math.isnan(none["median"])
    spread = boot_uni_summary(np.linspace(0, 1, 50), ci=90)
    assert spread["ci"] == pytest.approx((0.05, 0.95))
    assert 0 <= spread["max_den"] <= 1
    assert boot_uni_summary(3.0)["median"] == 3.0


# ---- lfq_resample ---------------------------------------------------------------------------


def test_lfq_resample_with_a_seed_or_boot(alba: LfqData, boot: dict[str, Any]) -> None:
    one = lfq_resample(alba, seed=2)
    assert isinstance(one, LfqData)
    assert one.mid_lengths.tolist() == alba.mid_lengths.tolist()
    assert one.dates.tolist() == alba.dates.tolist()
    # each sample keeps its number of fish
    assert one.catch.sum(axis=0).tolist() == alba.catch.sum(axis=0).tolist()
    sets = lfq_resample(alba, boot=boot)
    assert isinstance(sets, list)
    assert len(sets) == 8
    assert sets[0].catch.tolist() == one.catch.tolist()  # boot's first seed is 2
    assert lfq_resample(alba, boot={"seed": [2]})[0].catch.tolist() == one.catch.tolist()


def test_lfq_resample_samp_size(alba: LfqData) -> None:
    ten = lfq_resample(alba, seed=1, samp_size=10)
    assert ten.catch.sum(axis=0).tolist() == [10] * alba.n_samples
    nan = lfq_resample(alba, seed=1, samp_size=math.nan)
    assert nan.catch.tolist() == lfq_resample(alba, seed=1).catch.tolist()


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({}, "give seed .* or boot"),
        ({"seed": 1, "boot": {"seed": [1]}}, "not both"),
        ({"seed": 2**31}, "seed must be an integer"),
        ({"seed": -(2**31)}, "seed"),
        ({"boot": {"boot_raw": {}}}, "boot must have seed"),
        ({"boot": {"seed": [1.5]}}, "must be integers"),
        ({"boot": {"seed": []}}, "seed"),
        ({"seed": 1, "samp_size": -1}, "cannot draw"),
    ],
)
def test_lfq_resample_errors(alba: LfqData, kwargs: dict[str, Any], message: str) -> None:
    with pytest.raises(ParrotfishError, match=message):
        lfq_resample(alba, **kwargs)


# ---- catch_curve_boot -----------------------------------------------------------------------


def test_catch_curve_boot_result(alba: LfqData, boot: dict[str, Any]) -> None:
    cc = catch_curve_boot(alba, boot, calc_ogive=True, year_combine=True)
    assert cc["Z"].shape == (8,)
    assert cc["FM"] is None
    assert cc["L50"] is not None
    assert cc["L75"] is not None
    assert list(cc["median"]) == ["Z", "L50", "L75"]
    assert list(cc["max_den"]) == ["Z", "L50", "L75"]
    lo, up = cc["ci"]["Z"]
    assert lo <= cc["median"]["Z"] <= up
    assert len(cc["points"]) == 8
    assert cc["knife_edge"] is not None
    assert cc["knife_edge"].dtype == np.bool_
    # points counted from 1, as R's
    first, last = cc["reg_int"][0]
    assert 1 <= first < last
    assert len(cc["points"][0]["x"]) == last - first + 1
    assert cc["skip"] == [None] * 8
    assert cc["no_ogive"] == 0
    assert not cc["non_integer_catch"]
    plain = catch_curve_boot(alba, boot, year_combine=True)
    assert plain["L50"] is None
    assert plain["knife_edge"] is None
    assert list(plain["median"]) == ["Z"]


def test_catch_curve_boot_nat_mort_is_a_column_or_values(
    alba: LfqData, boot: dict[str, Any]
) -> None:
    m = np.full(8, 0.5)
    with_column = {**boot, "boot_raw": {**boot["boot_raw"], "M": m}}
    by_name = catch_curve_boot(alba, with_column, nat_mort="M", year_combine=True)
    by_value = catch_curve_boot(alba, boot, nat_mort=m, year_combine=True)
    assert by_name["FM"] is not None
    assert by_value["FM"] is not None
    assert by_name["FM"].tolist() == by_value["FM"].tolist()
    assert by_name["FM"].tolist() == (by_name["Z"] - 0.5).tolist()
    assert list(by_name["median"]) == ["Z", "FM"]


def test_catch_curve_boot_reg_int_counts_from_1(alba: LfqData, boot: dict[str, Any]) -> None:
    cc = catch_curve_boot(alba, boot, reg_int=(5, 9), year_combine=True)
    assert cc["reg_int"] == [(5, 9)] * 8
    with pytest.raises(ParrotfishError, match="counted from 1"):
        catch_curve_boot(alba, boot, reg_int=(0, 9), year_combine=True)


def test_catch_curve_boot_seeds_are_the_boot_s(alba: LfqData, boot: dict[str, Any]) -> None:
    # the first resample of the boot object, on its own
    one = {"boot_raw": {k: v[:1] for k, v in boot["boot_raw"].items()}, "seed": boot["seed"][:1]}
    first = catch_curve_boot(alba, one, year_combine=True)
    every = catch_curve_boot(alba, boot, year_combine=True)
    assert first["Z"][0] == every["Z"][0]


@pytest.mark.parametrize(
    ("boot", "kwargs", "message"),
    [
        (
            {"boot_raw": {"Linf": [10.0]}, "seed": [1]},
            {},
            r"The boot object requires the column\(s\) K \(in boot\$bootRaw\)",
        ),
        (
            {"boot_raw": {"Linf": [10.0], "K": [2.0]}, "seed": [1]},
            {"nat_mort": "M"},
            r"requires the column\(s\) M",
        ),
        ({"boot_raw": {"Linf": [10.0], "K": [2.0]}}, {}, "boot must have seed"),
        ({"boot_raw": {"Linf": [10.0, 11.0], "K": [2.0]}, "seed": [1]}, {}, "has 2 values"),
        (
            {"boot_raw": {"Linf": [10.0], "K": [2.0]}, "seed": [1]},
            {"nat_mort": [1.0, 2.0]},
            "natMort has 2 values",
        ),
        ({"boot_raw": {"Linf": [10.0], "K": [2.0]}, "seed": [1]}, {}, "spans several years"),
        (
            {"boot_raw": {"Linf": [10.0], "K": [2.0]}, "seed": [1]},
            {"calc_ogive": True, "cumulative": True},
            "cumulative catch curve",
        ),
        (
            {"boot_raw": {"Linf": [10.0], "K": [2.0]}, "seed": [1]},
            {"year_sel": 1980},
            r"the selected year\(s\) \[1980\] are not in the lfq data",
        ),
        (
            {"boot_raw": {"Linf": [10.0], "K": [2.0]}, "seed": [1]},
            {"reg_int": (1, 2, 3), "year_combine": True},
            "reg_int must be a pair",
        ),
    ],
)
def test_catch_curve_boot_errors(
    alba: LfqData, boot: dict[str, Any], kwargs: dict[str, Any], message: str
) -> None:
    with pytest.raises(ParrotfishError, match=message):
        catch_curve_boot(alba, boot, **kwargs)


# ---- m_stoch_then ---------------------------------------------------------------------------


def test_m_stoch_then_takes_fit_ga_boot_s_result(boot: dict[str, Any]) -> None:
    m = m_stoch_then(boot)
    assert m["M_Then"].dtype == np.float64
    assert m["M_Then"].shape == (8,)
    assert (m["M_Then"] > 0).all()
    assert m["median"]["M_Then"] == np.median(m["M_Then"])
    lo, up = m["ci"]["M_Then"]
    assert lo <= m["median"]["M_Then"] <= up
    # the boot_raw columns and seeds alone are the same boot object
    alone = m_stoch_then({"boot_raw": boot["boot_raw"], "seed": boot["seed"]})
    np.testing.assert_array_equal(alone["M_Then"], m["M_Then"])
    # resid draws a residual after the coefficients: another M, the same coefficient set
    resid = m_stoch_then(boot, resid=True)
    assert not np.array_equal(resid["M_Then"], m["M_Then"])
    with pytest.raises(TypeError):
        m_stoch_then(boot, True)  # type: ignore[misc]
