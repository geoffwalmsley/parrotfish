"""parrotfish.elefan.fit_curves and fit_ga: arguments, results, errors, the seed, progress,
cancellation and the GIL (R parity is in test_parity_fit_curves.py and test_parity_fit_ga.py)."""

import _thread
import threading
import time
import types
from pathlib import Path

import numpy as np
import pytest

from parrotfish import LfqData, ParrotfishError
from parrotfish.elefan import GaProgress, fit_curves, fit_ga, restructure

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
MOCK = REFERENCE / "input" / "mock.csv"
ALBA = REFERENCE / "output" / "elefan_ga" / "elefan_ga_alba" / "input.csv"
MOCK_PAR = {"Linf": 20, "K": 1, "t_anchor": 0.5}
SMALL = {"pop_size": 10, "maxiter": 5, "ma": 7}


@pytest.fixture(scope="module")
def mock() -> LfqData:
    return LfqData.from_csv(MOCK)


@pytest.fixture(scope="module")
def alba() -> LfqData:
    return LfqData.from_csv(ALBA)


# ---- fit_curves ---------------------------------------------------------------------------


def test_fit_curves_scores_the_mock_data_as_worked_by_hand(mock: LfqData) -> None:
    """TECHNICAL.md, "lfqFitCurves", "The mock data, scored by hand"."""
    r = fit_curves(mock, MOCK_PAR, ma=3)
    assert set(r) == {
        "ESP",
        "fASP",
        "fESP",
        "Rn_max",
        "agemax",
        "ncohort",
        "curves",
        "anchors",
        "hit",
    }
    assert r["ESP"] == pytest.approx(851 / 884, rel=1e-15)
    assert r["fASP"] == pytest.approx(851 / 1735, rel=1e-15)
    assert r["fESP"] == r["Rn_max"] == pytest.approx(10 ** (851 / 1735) / 10, rel=1e-15)
    assert (r["agemax"], r["ncohort"]) == (3.0, 4)
    np.testing.assert_array_equal(r["anchors"], [2020.5, 2021.5, 2022.5, 2023.5])
    assert r["hit"].dtype == np.int64
    assert r["hit"].shape == mock.catch.shape
    assert r["hit"].sum() == 4
    curves = r["curves"]
    assert set(curves) == {"t", "Lt", "cohort", "rel_age"}
    assert curves["cohort"].dtype == np.int64
    assert len({len(v) for v in curves.values()}) == 1
    np.testing.assert_allclose(curves["rel_age"], curves["t"] - r["anchors"][curves["cohort"]])


def test_fit_curves_defaults_are_tropfishr_s(mock: LfqData) -> None:
    default = fit_curves(mock)
    given = fit_curves(
        mock,
        {"Linf": 100, "K": 0.1, "t_anchor": 0.25, "C": 0, "ts": 0},
        agemax=None,
        flagging_out=True,
        ma=5,
        addl_sqrt=False,
    )
    assert default["fESP"] == given["fESP"]
    assert default["agemax"] == given["agemax"] == 30.0  # ceiling(-log(0.05) / 0.1)


def test_fit_curves_options_change_the_score(mock: LfqData) -> None:
    base = fit_curves(mock, MOCK_PAR, ma=3)
    assert fit_curves(mock, MOCK_PAR, ma=3, agemax=1)["ncohort"] < base["ncohort"]
    assert fit_curves(mock, MOCK_PAR, ma=3, addl_sqrt=True)["fESP"] != base["fESP"]
    with pytest.raises(TypeError):
        fit_curves(mock, MOCK_PAR, 3)  # type: ignore[misc]


def test_fit_curves_par_takes_none_phil_and_any_mapping(mock: LfqData) -> None:
    base = fit_curves(mock, MOCK_PAR, ma=3)
    for par in (
        {**MOCK_PAR, "C": None, "ts": None},
        {**MOCK_PAR, "C": 0.0, "ts": 0.0, "phiL": 123.0},
        types.MappingProxyType(MOCK_PAR),
        {"Linf": np.float64(20), "K": np.int32(1), "t_anchor": 0.5},
    ):
        assert fit_curves(mock, par, ma=3)["ESP"] == base["ESP"]


def test_fit_curves_takes_the_par_of_fit_ga(alba: LfqData) -> None:
    fit = fit_ga(alba, seasonalised=True, seed=1, **SMALL)
    again = fit_curves(alba, fit["par"], ma=7)
    assert (again["ncohort"], again["agemax"]) == (fit["ncohort"], fit["agemax"])


@pytest.mark.parametrize(
    ("par", "error", "message"),
    [
        ({"Linf": 20, "K": 1}, ParrotfishError, "Linf, K and t_anchor have to be provided"),
        ({**MOCK_PAR, "Linf": None}, ParrotfishError, "Linf, K and t_anchor have to be provided"),
        ({**MOCK_PAR, "linf": 20}, ParrotfishError, "par: unknown parameter 'linf'"),
        ({**MOCK_PAR, "K": "one"}, ParrotfishError, "par: K must be a number, got 'one'"),
        ({**MOCK_PAR, 1: 2}, ParrotfishError, "par: keys must be strings, got 1"),
        ([20, 1, 0.5], TypeError, "par must be a dict"),
    ],
)
def test_fit_curves_par_errors(mock: LfqData, par, error, message) -> None:
    with pytest.raises(error, match=message):
        fit_curves(mock, par, ma=3)


def test_fit_curves_stops_as_r(mock: LfqData) -> None:
    with pytest.raises(ParrotfishError, match="cannot lay out the anchor times of inf cohorts"):
        fit_curves(mock, {**MOCK_PAR, "K": 0}, ma=3)
    with pytest.raises(ParrotfishError, match="MA must be an odd integer of at least 1, got -1"):
        fit_curves(mock, MOCK_PAR, ma=-1)


# ---- fit_ga: arguments and results ---------------------------------------------------------


def test_fit_ga_result(alba: LfqData) -> None:
    fit = fit_ga(alba, seed=3, **SMALL)
    assert set(fit) == {
        "Linf", "K", "t_anchor", "C", "ts", "phiL", "Rn_max", "par", "ncohort", "agemax",
        "seasonalised", "seed", "low_par", "up_par", "iter", "stop", "best_fitness",
        "mean_fitness", "solution", "population", "fitness",
    }  # fmt: skip
    assert list(fit["par"]) == ["Linf", "K", "t_anchor", "phiL"]
    assert (fit["C"], fit["ts"], fit["seasonalised"]) == (0.0, 0.0, False)
    assert [fit[k] for k in ("Linf", "K", "t_anchor")] == list(fit["solution"][0])
    assert fit["phiL"] == pytest.approx(np.log10(fit["K"]) + 2 * np.log10(fit["Linf"]))
    assert fit["Rn_max"] == fit["best_fitness"][-1] == fit_curves(alba, fit["par"], ma=7)["fESP"]
    # TropFishR's default bounds: Linf from the last mid-length (14.5)
    assert fit["low_par"] == {"Linf": 7.25, "K": 0.01, "t_anchor": 0.0}
    assert fit["up_par"] == {"Linf": 21.75, "K": 1.0, "t_anchor": 1.0}
    assert (fit["iter"], fit["stop"], fit["seed"]) == (5, "maxiter", 3)
    assert fit["population"].shape == (10, 3)
    assert fit["fitness"].shape == (10,)
    assert fit["best_fitness"].shape == fit["mean_fitness"].shape == (5,)


def test_fit_ga_seasonalised_and_bounds(alba: LfqData) -> None:
    fit = fit_ga(
        alba,
        seasonalised=True,
        low_par={"Linf": 10, "ts": 0.5, "C": None},
        up_par={"K": 2, "ts": 0.5},
        seed=3,
        **SMALL,
    )
    assert list(fit["par"]) == ["Linf", "K", "t_anchor", "C", "ts", "phiL"]
    assert fit["low_par"] == {"Linf": 10, "K": 0.01, "t_anchor": 0, "C": 0, "ts": 0.5}
    assert fit["up_par"] == {"Linf": 21.75, "K": 2, "t_anchor": 1, "C": 1, "ts": 0.5}
    assert fit["ts"] == fit["par"]["ts"] == 0.5  # fixed by equal bounds


def test_fit_ga_arguments_are_keywords(alba: LfqData) -> None:
    with pytest.raises(TypeError):
        fit_ga(alba, True)  # type: ignore[misc]


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"maxiter": 0}, "maxiter must be at least 1"),
        ({"pop_size": -1}, "pop_size must be a whole number of at least 0, got -1"),
        ({"elitism": 11}, r"elitism \(11\) cannot be larger than the population size \(10\)"),
        ({"pmutation": 1.5}, "probability of mutation must be between 0 and 1, got 1.5"),
        ({"pcrossover": -0.1}, "probability of crossover must be between 0 and 1"),
        ({"low_par": {"Linf": 10, "k": 1}}, "low_par: unknown parameter 'k'"),
        ({"up_par": {"phiL": 2}}, "up_par: unknown parameter 'phiL'"),
        ({"seed": 2**31}, "seed must be an integer from -2147483647 to 2147483647"),
        ({"seed": -(2**31)}, "the seed -2147483648 is R's missing integer"),
        ({"ma": 4}, "MA must be an odd integer of at least 1, got 4"),
    ],
)
def test_fit_ga_errors(alba: LfqData, kwargs, message) -> None:
    with pytest.raises(ParrotfishError, match=message):
        fit_ga(alba, **{**SMALL, "seed": 1, **kwargs})


def test_fit_ga_needs_positive_peaks() -> None:
    lfq = LfqData([10.5, 11.5, 12.5], ["2024-01-15", "2024-04-15"], [[0, 0], [5, 0], [0, 3]])
    assert restructure(lfq)["asp"] == 0
    with pytest.raises(ParrotfishError, match="every fitness value of generation 1 is missing"):
        fit_ga(lfq, seed=1, pop_size=5, maxiter=3)


# ---- the seed --------------------------------------------------------------------------------


def test_a_seed_repeats_the_run(alba: LfqData) -> None:
    a, b = fit_ga(alba, seed=42, **SMALL), fit_ga(alba, seed=42, **SMALL)
    np.testing.assert_array_equal(a["population"], b["population"])
    assert fit_ga(alba, seed=43, **SMALL)["Linf"] != a["Linf"]


def test_without_a_seed_one_is_drawn_and_reported(alba: LfqData) -> None:
    fits = [fit_ga(alba, **SMALL) for _ in range(3)]
    seeds = [f["seed"] for f in fits]
    assert all(isinstance(s, int) and 0 <= s < 2**31 for s in seeds)
    assert len(set(seeds)) == 3  # a collision has probability about 1.4e-9
    again = fit_ga(alba, seed=seeds[0], **SMALL)
    np.testing.assert_array_equal(again["population"], fits[0]["population"])
    assert again["Linf"] == fits[0]["Linf"]


# ---- progress and cancellation ---------------------------------------------------------------


def test_progress_sees_every_generation(alba: LfqData) -> None:
    seen: list[GaProgress] = []
    fit = fit_ga(alba, seed=1, progress=seen.append, **SMALL)
    assert [p["iter"] for p in seen] == [1, 2, 3, 4, 5]
    assert set(seen[0]) == {"iter", "maxiter", "best_fitness", "mean_fitness", "run"}
    assert {p["maxiter"] for p in seen} == {5}
    assert seen[0]["run"] == 1
    np.testing.assert_array_equal([p["best_fitness"] for p in seen], fit["best_fitness"])
    np.testing.assert_array_equal([p["mean_fitness"] for p in seen], fit["mean_fitness"])


def test_progress_returning_false_stops_with_the_result_so_far(alba: LfqData) -> None:
    def stop_at_3(p: GaProgress) -> bool | None:
        return False if p["iter"] == 3 else None

    stopped = fit_ga(alba, seed=1, progress=stop_at_3, **{**SMALL, "maxiter": 50})
    assert (stopped["iter"], stopped["stop"]) == (3, "cancelled")
    # the run maxiter = 3 makes
    short = fit_ga(alba, seed=1, **{**SMALL, "maxiter": 3})
    assert short["stop"] == "maxiter"
    for key in ("Linf", "K", "t_anchor", "Rn_max", "ncohort", "agemax"):
        assert stopped[key] == short[key]
    np.testing.assert_array_equal(stopped["population"], short["population"])


@pytest.mark.parametrize("answer", [None, True, 0, "no", 1.0])
def test_progress_returning_anything_but_false_goes_on(alba: LfqData, answer) -> None:
    assert fit_ga(alba, seed=1, progress=lambda _: answer, **SMALL)["iter"] == 5


def test_an_exception_in_progress_stops_the_fit_and_propagates(alba: LfqData) -> None:
    class Stop(Exception):
        pass

    calls = []

    def fail_at_2(p: GaProgress) -> None:
        calls.append(p["iter"])
        if p["iter"] == 2:
            raise Stop("enough")

    with pytest.raises(Stop, match="enough"):
        fit_ga(alba, seed=1, progress=fail_at_2, **SMALL)
    assert calls == [1, 2]


def test_progress_must_be_callable(alba: LfqData) -> None:
    with pytest.raises(TypeError, match="progress must be callable or None, got int"):
        fit_ga(alba, seed=1, progress=1, **SMALL)  # type: ignore[arg-type]


def test_ctrl_c_stops_a_fit(alba: LfqData) -> None:
    """SIGINT, as Ctrl-C sends it, raises KeyboardInterrupt between generations."""
    timer = threading.Timer(0.2, _thread.interrupt_main)
    timer.start()
    start = time.perf_counter()
    try:
        with pytest.raises(KeyboardInterrupt):
            # without the interrupt, this runs for minutes
            fit_ga(alba, seed=1, pop_size=10, maxiter=10**6, run=10**6, ma=7)
    finally:
        timer.cancel()
    assert time.perf_counter() - start < 10


def test_the_gil_is_released_during_a_fit(alba: LfqData) -> None:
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
        fit_ga(alba, seed=1, pop_size=50, maxiter=40, run=40, ma=7)
        during = count - before
    finally:
        done.set()
        thread.join()
    assert during > 1000
