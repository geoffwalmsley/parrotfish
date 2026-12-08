"""parrotfish.elefan.fit_rsa and fit_sa: arguments, results, errors, progress, cancelling,
Ctrl-C and the GIL (R parity is in test_parity_fit_rsa.py and test_parity_fit_sa.py)."""

import _thread
import datetime
import threading
import time
from pathlib import Path

import numpy as np
import pytest

from parrotfish import LfqData, ParrotfishError
from parrotfish.elefan import RsaProgress, SaProgress, fit_curves, fit_rsa, fit_sa

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
ALBA = REFERENCE / "output" / "elefan_ga" / "elefan_ga_alba" / "input.csv"
GRID = {"linf_range": [12, 13, 14], "k_range": [0.5, 1, 1.5], "ma": 7}
SA = {"maxit": 30, "sa_time": None, "ma": 7}


@pytest.fixture(scope="module")
def alba() -> LfqData:
    return LfqData.from_csv(ALBA)


# ---- fit_rsa ---------------------------------------------------------------------------------


def test_fit_rsa_result(alba: LfqData) -> None:
    fit = fit_rsa(alba, **GRID)
    assert set(fit) == {
        "Linf", "K", "t_anchor", "C", "ts", "phiL", "Rn_max", "par", "ncohort", "agemax",
        "score_mat", "linfs", "ks", "linf_names", "k_names", "best", "esp_mat",
        "t_anchor_mat", "cancelled",
    }  # fmt: skip
    assert fit["score_mat"].shape == fit["esp_mat"].shape == fit["t_anchor_mat"].shape == (3, 3)
    np.testing.assert_array_equal(fit["linfs"], [12, 13, 14])
    np.testing.assert_array_equal(fit["ks"], [0.5, 1, 1.5])
    assert fit["linf_names"] == ["12", "13", "14"]
    assert fit["k_names"] == ["0.5", "1", "1.5"]
    row, column = fit["best"]
    assert (fit["Linf"], fit["K"]) == (fit["linfs"][column], fit["ks"][row])
    assert fit["Rn_max"] == fit["score_mat"].max() == fit["score_mat"][row, column]
    assert list(fit["par"]) == ["Linf", "K", "t_anchor", "C", "ts", "phiL"]
    assert (fit["C"], fit["ts"], fit["cancelled"]) == (0.0, 0.0, False)
    # the estimates' curves, as fit_curves draws them
    curves = fit_curves(alba, fit["par"], ma=7)
    assert (curves["ncohort"], curves["agemax"]) == (fit["ncohort"], fit["agemax"])


def test_fit_rsa_defaults_are_tropfishr_s(alba: LfqData) -> None:
    fit = fit_rsa(alba, linf_fix=14, ma=7)
    # Linf_fix: a K-scan; the default K_range, 100 values from 0.1 to 10
    assert fit["score_mat"].shape == (100, 1)
    assert fit["ks"][0] == pytest.approx(0.1)
    assert fit["ks"][-1] == pytest.approx(10)
    # the default Linf_range: the largest mid-length (14.5) plus or minus 5, by 1
    fit = fit_rsa(alba, k_range=[1], ma=7)
    np.testing.assert_array_equal(fit["linfs"], np.arange(9.5, 20.5))
    # NaN is R's NA: no Linf_fix
    assert fit_rsa(alba, linf_fix=float("nan"), **GRID)["score_mat"].shape == (3, 3)


def test_fit_rsa_cross(alba: LfqData) -> None:
    by_date = fit_rsa(alba, method="cross", cross_date=alba.dates[2], cross_mid_length=4.5, **GRID)
    for date in (str(alba.dates[2]), datetime.date(1976, 9, 19)):
        again = fit_rsa(alba, method="cross", cross_date=date, cross_mid_length=4.5, **GRID)
        np.testing.assert_array_equal(again["t_anchor_mat"], by_date["t_anchor_mat"])
    # every cross t_anchor is on a grid of 0.01 years
    t = by_date["t_anchor_mat"]
    np.testing.assert_allclose(t, np.round(t, 2), atol=1e-9)
    # cross.max overrides cross.date and cross.midLength
    by_max = fit_rsa(alba, method="cross", cross_max=True, cross_date="2000-01-01", **GRID)
    np.testing.assert_array_equal(
        by_max["t_anchor_mat"],
        fit_rsa(alba, method="cross", cross_max=True, **GRID)["t_anchor_mat"],
    )


def test_fit_rsa_seasonal(alba: LfqData) -> None:
    fit = fit_rsa(alba, C=0.5, ts=0.25, **GRID)
    assert (fit["C"], fit["ts"]) == (0.5, 0.25)
    assert (fit["par"]["C"], fit["par"]["ts"]) == (0.5, 0.25)


def test_fit_rsa_arguments_are_keywords(alba: LfqData) -> None:
    with pytest.raises(TypeError):
        fit_rsa(alba, 14)  # type: ignore[misc]


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"method": "cross"}, "Must define both 'cross.date' and 'cross.midLength'"),
        (
            {"method": "cross", "cross_date": "1976-09-19"},
            "Must define both 'cross.date' and 'cross.midLength'",
        ),
        ({"method": "optimize"}, 'method must be "optimise" or "cross", got "optimize"'),
        (
            {"method": "cross", "cross_date": "1976-09-19T12:00", "cross_mid_length": 4.5},
            "cross_date must be whole days",
        ),
        ({"k_range": []}, "ELEFAN needs at least one Linf and one K value"),
        ({"k_range": [[1, 2]]}, "k_range must have 1 dimension"),
        ({"k_range": [0.0]}, "the number is not finite"),
        ({"ma": 4}, "MA must be an odd integer of at least 1, got 4"),
    ],
)
def test_fit_rsa_errors(alba: LfqData, kwargs, message) -> None:
    with pytest.raises(ParrotfishError, match=message):
        fit_rsa(alba, **{**GRID, **kwargs})


def test_fit_rsa_needs_positive_peaks() -> None:
    lfq = LfqData([10.5, 11.5, 12.5], ["2024-01-15", "2024-04-15"], [[0, 0], [5, 0], [0, 3]])
    with pytest.raises(ParrotfishError, match="no cell of the ELEFAN grid has a score"):
        fit_rsa(lfq, linf_fix=20, k_range=[0.5, 1])


# ---- fit_sa ----------------------------------------------------------------------------------


def test_fit_sa_result(alba: LfqData) -> None:
    fit = fit_sa(alba, **SA)
    assert set(fit) == {
        "Linf", "K", "t_anchor", "C", "ts", "phiL", "Rn_max", "par", "ncohort", "agemax",
        "seasonalised", "seed", "iter", "stop", "score_trace",
    }  # fmt: skip
    assert list(fit["par"]) == ["Linf", "K", "t_anchor", "phiL"]
    assert (fit["C"], fit["ts"], fit["seasonalised"]) == (0.0, 0.0, False)
    assert (fit["seed"], fit["iter"], fit["stop"]) == (100377, 30, "maxit")
    assert fit["phiL"] == pytest.approx(np.log10(fit["K"]) + 2 * np.log10(fit["Linf"]))
    assert fit["Rn_max"] == fit_curves(alba, fit["par"], ma=7)["fESP"]
    assert fit["Rn_max"] == np.nanmax(fit["score_trace"])
    # within TropFishR's default bounds: Linf from the last mid-length (14.5)
    assert 7.25 <= fit["Linf"] <= 21.75
    assert 0.01 <= fit["K"] <= 1


def test_fit_sa_init_par(alba: LfqData) -> None:
    trace = lambda **kw: fit_sa(alba, **SA, **kw)["score_trace"]  # noqa: E731
    default = trace()
    # R's default init_par starts Linf at 50, outside alba's bounds (a penalised start)
    np.testing.assert_array_equal(
        default, trace(init_par={"Linf": 50, "K": 0.5, "t_anchor": 0.5, "C": 0, "ts": 0})
    )
    # None is R's NULL: Linf starts at the last mid-length, as an init_par without Linf does
    null = trace(init_par=None)
    np.testing.assert_array_equal(null, trace(init_par={}))
    np.testing.assert_array_equal(null, trace(init_par={"K": 0.5, "Linf": None}))
    np.testing.assert_array_equal(null, trace(init_par={"Linf": 14.5}))
    assert len(null) != len(default) or not np.array_equal(null, default, equal_nan=True)


def test_fit_sa_seasonalised_and_bounds(alba: LfqData) -> None:
    fit = fit_sa(
        alba,
        seasonalised=True,
        init_par={"Linf": 12, "K": 1, "t_anchor": 0.5, "C": 0.5, "ts": 0.5},
        low_par={"Linf": 10, "K": 0.5},
        up_par={"Linf": 16, "K": 2},
        **SA,
    )
    assert list(fit["par"]) == ["Linf", "K", "t_anchor", "C", "ts", "phiL"]
    assert 10 <= fit["Linf"] <= 16
    assert 0.5 <= fit["K"] <= 2
    assert 0 <= fit["C"] <= 1


def test_a_seed_gives_another_run(alba: LfqData) -> None:
    a = fit_sa(alba, seed=1, **SA)
    np.testing.assert_array_equal(a["score_trace"], fit_sa(alba, seed=1, **SA)["score_trace"])
    assert a["seed"] == 1
    b = fit_sa(alba, **SA)
    assert not np.array_equal(a["score_trace"][:50], b["score_trace"][:50], equal_nan=True)


def test_fit_sa_stops(alba: LfqData) -> None:
    assert fit_sa(alba, nb_stop_improvement=2, **{**SA, "maxit": 500})["stop"] in (
        "nb_stop_improvement",
        "maxit",
    )
    # a time limit, on the system's clock
    start = time.perf_counter()
    fit = fit_sa(alba, sa_time=0.05, ma=7)
    assert fit["stop"] == "sa_time"
    assert time.perf_counter() - start < 10


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"low_par": {"Linf": 20}, "up_par": {"Linf": 10}}, "not consistent"),
        ({"init_par": {"Linf": float("nan")}}, "it must be finite"),
        ({"low_par": {"linf": 10}}, "low_par: unknown parameter 'linf'"),
        ({"init_par": {"phiL": 2}}, "init_par: unknown parameter 'phiL'"),
        ({"seed": -1}, "seed must be an integer from 0 to 4294967295, got -1"),
        ({"seed": 2**32}, "seed must be an integer from 0 to 4294967295"),
        ({"maxit": -1}, "maxit must be an integer from 0 to 4294967295, got -1"),
        ({"nb_stop_improvement": 2**31}, "nb_stop_improvement must be an integer from"),
        ({"ma": 4}, "MA must be an odd integer of at least 1, got 4"),
    ],
)
def test_fit_sa_errors(alba: LfqData, kwargs, message) -> None:
    with pytest.raises(ParrotfishError, match=message):
        fit_sa(alba, **{**SA, **kwargs})


def test_fit_sa_arguments_are_keywords(alba: LfqData) -> None:
    with pytest.raises(TypeError):
        fit_sa(alba, True)  # type: ignore[misc]
    with pytest.raises(TypeError):
        fit_sa(alba, init_par=[50, 0.5, 0.5])  # type: ignore[arg-type]


# ---- progress and cancellation ---------------------------------------------------------------


def test_rsa_progress_sees_every_cell(alba: LfqData) -> None:
    seen: list[RsaProgress] = []
    fit = fit_rsa(alba, progress=seen.append, **GRID)
    assert [p["cell"] for p in seen] == list(range(1, 10))
    assert set(seen[0]) == {
        "cell", "n_cells", "row", "column", "Linf", "K", "t_anchor", "ESP", "score",
    }  # fmt: skip
    assert {p["n_cells"] for p in seen} == {9}
    # R's order: Linf in the outer loop, K in the inner
    assert [(p["row"], p["column"]) for p in seen[:4]] == [(0, 0), (1, 0), (2, 0), (0, 1)]
    for p in seen:
        assert p["score"] == fit["score_mat"][p["row"], p["column"]]


def test_rsa_progress_returning_false_keeps_the_cells_so_far(alba: LfqData) -> None:
    whole = fit_rsa(alba, **GRID)
    stopped = fit_rsa(alba, progress=lambda p: p["cell"] != 4, **GRID)
    assert stopped["cancelled"]
    reached = np.zeros((3, 3), dtype=bool)
    reached[:, 0] = True
    reached[0, 1] = True
    np.testing.assert_array_equal(np.isnan(stopped["score_mat"]), ~reached)
    np.testing.assert_array_equal(stopped["score_mat"][reached], whole["score_mat"][reached])
    assert stopped["Rn_max"] == whole["score_mat"][reached].max()
    # stopping at the last cell is the whole fit
    last = fit_rsa(alba, progress=lambda p: p["cell"] != 9, **GRID)
    assert not last["cancelled"]
    np.testing.assert_array_equal(last["score_mat"], whole["score_mat"])


def test_sa_progress_sees_every_step(alba: LfqData) -> None:
    seen: list[SaProgress] = []
    fit = fit_sa(alba, progress=seen.append, **SA)
    assert [p["iter"] for p in seen] == list(range(1, 30))  # maxit steps, maxit - 1 chains
    assert set(seen[0]) == {"iter", "maxit", "temperature", "evaluations", "Rn_max", "par"}
    assert {p["maxit"] for p in seen} == {30}
    temperatures = [p["temperature"] for p in seen]
    assert temperatures == sorted(temperatures, reverse=True)
    assert seen[-1]["Rn_max"] == fit["Rn_max"]
    assert seen[-1]["par"] == {k: fit[k] for k in ("Linf", "K", "t_anchor")}


def test_sa_progress_returning_false_stops_with_the_best_so_far(alba: LfqData) -> None:
    seen: list[SaProgress] = []

    def stop_at_5(p: SaProgress) -> bool:
        seen.append(p)
        return p["iter"] != 5

    stopped = fit_sa(alba, progress=stop_at_5, **{**SA, "maxit": 1000})
    assert (stopped["stop"], stopped["iter"]) == ("cancelled", 5)
    assert stopped["Rn_max"] == seen[-1]["Rn_max"]
    assert len(stopped["score_trace"]) == seen[-1]["evaluations"]
    # the same evaluations as the first five steps of a longer run
    longer = fit_sa(alba, **{**SA, "maxit": 10})
    np.testing.assert_array_equal(
        stopped["score_trace"], longer["score_trace"][: len(stopped["score_trace"])]
    )


@pytest.mark.parametrize("answer", [None, True, 0, "no"])
def test_progress_returning_anything_but_false_goes_on(alba: LfqData, answer) -> None:
    assert not fit_rsa(alba, progress=lambda _: answer, **GRID)["cancelled"]
    assert fit_sa(alba, progress=lambda _: answer, **SA)["stop"] == "maxit"


@pytest.mark.parametrize("fit", [fit_rsa, fit_sa])
def test_an_exception_in_progress_stops_the_fit_and_propagates(alba: LfqData, fit) -> None:
    class Stop(Exception):
        pass

    calls = []

    def fail_at_2(p) -> None:
        calls.append(p)
        if len(calls) == 2:
            raise Stop("enough")

    kwargs = GRID if fit is fit_rsa else SA
    with pytest.raises(Stop, match="enough"):
        fit(alba, progress=fail_at_2, **kwargs)
    assert len(calls) == 2


@pytest.mark.parametrize("fit", [fit_rsa, fit_sa])
def test_progress_must_be_callable(alba: LfqData, fit) -> None:
    with pytest.raises(TypeError, match="progress must be callable or None, got int"):
        fit(alba, progress=1, ma=7)


@pytest.mark.parametrize(
    ("fit", "kwargs"),
    [
        # without the interrupt, each runs for minutes
        (fit_rsa, {"linf_range": np.linspace(10, 20, 1000), "k_range": np.linspace(0.1, 2, 1000)}),
        (fit_sa, {"maxit": 10**9, "sa_time": None}),
    ],
    ids=["rsa", "sa"],
)
def test_ctrl_c_stops_a_fit(alba: LfqData, fit, kwargs) -> None:
    """SIGINT, as Ctrl-C sends it, raises KeyboardInterrupt between cells or steps."""
    timer = threading.Timer(0.05, _thread.interrupt_main)
    timer.start()
    start = time.perf_counter()
    try:
        with pytest.raises(KeyboardInterrupt):
            fit(alba, ma=7, **kwargs)
    finally:
        timer.cancel()
    assert time.perf_counter() - start < 10


@pytest.mark.parametrize(
    ("fit", "kwargs"),
    [
        # few progress reports: each waits for the spinning thread to give up the GIL
        (fit_rsa, {"linf_range": np.linspace(10, 20, 4), "k_range": np.linspace(0.1, 2, 4)}),
        (fit_sa, {"maxit": 20, "sa_time": None}),
    ],
    ids=["rsa", "sa"],
)
def test_the_gil_is_released_during_a_fit(alba: LfqData, fit, kwargs) -> None:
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
        fit(alba, ma=7, **kwargs)
        during = count - before
    finally:
        done.set()
        thread.join()
    assert during > 1000
