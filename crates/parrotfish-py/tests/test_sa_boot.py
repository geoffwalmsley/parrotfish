"""fit_sa_boot: the bootstrapped ELEFAN_SA.

Its arguments, defaults, result, errors, progress, cancelling, Ctrl-C and the GIL (R parity is in
test_parity_boot.py).
"""

import _thread
import threading
import time
from pathlib import Path
from typing import Any

import numpy as np
import pytest

import parrotfish
from parrotfish import LfqData, ParrotfishError, lfq_resample
from parrotfish.elefan import SaBootProgress, boot_summary, fit_sa, fit_sa_boot

REFERENCE = Path(__file__).resolve().parents[3] / "reference"
ALBA = REFERENCE / "output" / "elefan_sa_boot" / "sa_boot_example" / "input.csv"
# sa_boot_example's settings, with fewer steps
EXAMPLE: dict[str, Any] = {
    "init_par": {"Linf": 10, "K": 1, "t_anchor": 0.5},
    "low_par": {"Linf": 8, "K": 0.1, "t_anchor": 0},
    "up_par": {"Linf": 15, "K": 5, "t_anchor": 1},
    "sa_time": None,
    "maxit": 10,
    "ma": 7,
}


@pytest.fixture(scope="module")
def alba() -> LfqData:
    return LfqData.from_csv(ALBA)


@pytest.fixture(scope="module")
def boot(alba: LfqData) -> dict[str, Any]:
    return dict(fit_sa_boot(alba, seed=1, nresamp=6, **EXAMPLE))


def test_the_name_is_in_its_module() -> None:
    assert parrotfish.elefan.fit_sa_boot is fit_sa_boot


def test_fit_sa_boot_result(boot: dict[str, Any]) -> None:
    assert set(boot) == {
        "boot_raw",
        "seed",
        "Rn_max",
        "seasonalised",
        "base_seed",
        "cancelled",
        "ncohort",
        "evaluations",
        "iter",
        "stop",
    }
    raw = boot["boot_raw"]
    assert list(raw) == ["Linf", "K", "t_anchor", "phiL", "agemax"]
    for column in raw.values():
        assert column.dtype == np.float64
        assert column.shape == (6,)
    # resample x uses seed + x
    assert boot["seed"].dtype == np.int64
    assert boot["seed"].tolist() == list(range(2, 8))
    assert boot["base_seed"] == 1
    assert not boot["seasonalised"]
    assert not boot["cancelled"]
    np.testing.assert_allclose(raw["phiL"], np.log10(raw["K"]) + 2 * np.log10(raw["Linf"]))
    for key in ("ncohort", "evaluations", "iter"):
        assert boot[key].dtype == np.int64
    assert boot["iter"].tolist() == [10] * 6
    assert boot["stop"] == ["maxit"] * 6


def test_each_resample_is_fit_sa_on_lfq_resample(alba: LfqData, boot: dict[str, Any]) -> None:
    settings = {k: v for k, v in EXAMPLE.items()}
    for i, data in enumerate(lfq_resample(alba, boot=boot)):
        # GenSA's seed is R's in every resample, whatever the bootstrap's seed
        sa = fit_sa(data, **settings)
        assert sa["Linf"] == boot["boot_raw"]["Linf"][i]
        assert sa["t_anchor"] == boot["boot_raw"]["t_anchor"][i]
        assert sa["Rn_max"] == boot["Rn_max"][i]
        assert sa["ncohort"] == boot["ncohort"][i]
        assert len(sa["score_trace"]) == boot["evaluations"][i]
        assert sa["agemax"] == boot["boot_raw"]["agemax"][i]


def test_fit_sa_boot_defaults_are_elefan_sa_boot_s(alba: LfqData) -> None:
    progress: list[SaBootProgress] = []

    def first(p: SaBootProgress) -> bool:
        progress.append(p)
        return False

    b = fit_sa_boot(alba, seed=3, nresamp=1, progress=first)
    p = progress[0]
    assert p["kind"] == "iteration"
    # GenSA's maxit and ELEFAN_SA's SA_temp; init_par starts Linf at 50
    assert (p["maxit"], p["temperature"]) == (5000, 1e5)
    assert b["cancelled"]
    assert b["seed"].tolist() == []


def test_fit_sa_boot_seasonalised(alba: LfqData) -> None:
    b = fit_sa_boot(alba, seasonalised=True, seed=2, nresamp=2, sa_time=None, maxit=3, ma=7)
    assert list(b["boot_raw"]) == ["Linf", "K", "t_anchor", "C", "ts", "phiL", "agemax"]
    assert b["seasonalised"]
    summary = boot_summary(b)
    assert summary["names"] == ["Linf", "K", "t_anchor", "C", "ts", "phiL", "agemax"]


def test_fit_sa_boot_arguments_are_keywords(alba: LfqData) -> None:
    with pytest.raises(TypeError):
        fit_sa_boot(alba, False)  # type: ignore[misc]


def test_fit_sa_boot_takes_no_gensa_seed_or_nb_stop_improvement(alba: LfqData) -> None:
    # ELEFAN_SA_boot has neither: seed is the bootstrap's
    with pytest.raises(TypeError):
        fit_sa_boot(alba, nb_stop_improvement=5)  # type: ignore[call-arg]


def test_a_seed_repeats_the_run_and_none_draws_one(alba: LfqData) -> None:
    drawn = fit_sa_boot(alba, nresamp=2, **EXAMPLE)
    again = fit_sa_boot(alba, seed=drawn["base_seed"], nresamp=2, **EXAMPLE)
    assert drawn["boot_raw"]["Linf"].tolist() == again["boot_raw"]["Linf"].tolist()
    assert (drawn["seed"] - drawn["base_seed"]).tolist() == [1, 2]


def test_each_resample_has_its_own_time_limit(alba: LfqData) -> None:
    settings = {**EXAMPLE, "sa_time": 0.05, "maxit": 10**6}
    b = fit_sa_boot(alba, seed=1, nresamp=2, **settings)
    assert b["stop"] == ["sa_time", "sa_time"]
    assert all(i > 1 for i in b["iter"])


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"nresamp": 0}, "nresamp must be at least 1"),
        ({"nresamp": -1}, "nresamp must be a whole number of at least 0"),
        ({"seed": 2**31}, "seed must be an integer"),
        ({"seed": 2**31 - 2, "nresamp": 2}, "the seed 2147483648 of a resample is above"),
        ({"ma": 4}, "MA must be an odd integer"),
        ({"maxit": -1}, "maxit must be"),
        ({"low_par": {"Linf": 20}}, "not consistent"),
    ],
)
def test_fit_sa_boot_errors(alba: LfqData, kwargs: dict[str, Any], message: str) -> None:
    args = {**EXAMPLE, "seed": 1, "nresamp": 1, **kwargs}
    with pytest.raises(ParrotfishError, match=message):
        fit_sa_boot(alba, **args)


def test_progress_sees_each_step_then_each_resample(alba: LfqData) -> None:
    progress: list[SaBootProgress] = []
    b = fit_sa_boot(alba, seed=1, nresamp=3, progress=progress.append, **EXAMPLE)
    kinds = [(p["kind"], p["resample"]) for p in progress]
    expected = []
    for x, iterations in enumerate(b["iter"], start=1):
        # every temperature step but the one that ends the search, as fit_sa's progress
        expected += [("iteration", x)] * (int(iterations) - 1) + [("resample", x)]
    assert kinds == expected
    for p in progress:
        assert p["nresamp"] == 3
        if p["kind"] == "resample":
            fit = p["fit"]
            i = p["resample"] - 1
            assert fit["Linf"] == b["boot_raw"]["Linf"][i]
            assert fit["seed"] == b["seed"][i]
            assert fit["Rn_max"] == b["Rn_max"][i]
            assert fit["evaluations"] == b["evaluations"][i]
            assert fit["C"] == 0
            assert fit["stop"] == b["stop"][i]
        else:
            assert set(p) == {
                "kind",
                "resample",
                "nresamp",
                "iter",
                "maxit",
                "temperature",
                "evaluations",
                "Rn_max",
                "par",
            }
            assert list(p["par"]) == ["Linf", "K", "t_anchor"]


def test_false_after_a_resample_returns_the_fits_so_far(alba: LfqData) -> None:
    full = fit_sa_boot(alba, seed=1, nresamp=3, **EXAMPLE)
    b = fit_sa_boot(
        alba,
        seed=1,
        nresamp=3,
        progress=lambda p: not (p["kind"] == "resample" and p["resample"] == 2),
        **EXAMPLE,
    )
    assert b["cancelled"]
    assert b["seed"].tolist() == [2, 3]
    assert b["boot_raw"]["Linf"].tolist() == full["boot_raw"]["Linf"][:2].tolist()


def test_false_during_a_resample_drops_it_and_stops(alba: LfqData) -> None:
    calls: list[tuple[str, int]] = []

    def stop(p: SaBootProgress) -> bool:
        calls.append((p["kind"], p["resample"]))
        return not (p["kind"] == "iteration" and p["resample"] == 2 and p["iter"] == 1)

    b = fit_sa_boot(alba, seed=1, nresamp=3, progress=stop, **EXAMPLE)
    assert b["cancelled"]
    assert b["seed"].tolist() == [2]
    # progress is not called again once it has stopped the run
    assert calls[-1] == ("iteration", 2)


def test_false_at_the_last_resample_is_the_whole_run(alba: LfqData) -> None:
    full = fit_sa_boot(alba, seed=1, nresamp=2, **EXAMPLE)
    b = fit_sa_boot(alba, seed=1, nresamp=2, progress=lambda p: p["kind"] != "resample", **EXAMPLE)
    assert b["seed"].tolist() == [2]
    assert b["cancelled"]
    b = fit_sa_boot(
        alba,
        seed=1,
        nresamp=2,
        progress=lambda p: not (p["kind"] == "resample" and p["resample"] == 2),
        **EXAMPLE,
    )
    assert not b["cancelled"]
    assert b["boot_raw"]["Linf"].tolist() == full["boot_raw"]["Linf"].tolist()


def test_an_exception_in_progress_stops_the_run_and_propagates(alba: LfqData) -> None:
    class Stop(Exception):
        pass

    def fail(p: SaBootProgress) -> None:
        if p["kind"] == "resample":
            raise Stop("enough")

    with pytest.raises(Stop, match="enough"):
        fit_sa_boot(alba, seed=1, nresamp=3, progress=fail, **EXAMPLE)


def test_progress_must_be_callable(alba: LfqData) -> None:
    with pytest.raises(TypeError, match="progress must be callable or None, got int"):
        fit_sa_boot(alba, seed=1, nresamp=1, progress=1, **EXAMPLE)  # type: ignore[arg-type]


def test_ctrl_c_stops_a_run(alba: LfqData) -> None:
    timer = threading.Timer(0.2, _thread.interrupt_main)
    timer.start()
    start = time.perf_counter()
    try:
        with pytest.raises(KeyboardInterrupt):
            # without the interrupt, this runs for hours
            fit_sa_boot(alba, seed=1, nresamp=10**6, sa_time=None, maxit=10**6, ma=7)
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
        fit_sa_boot(alba, seed=1, nresamp=4, **{**EXAMPLE, "maxit": 50})
        during = count - before
    finally:
        done.set()
        thread.join()
    assert during > 1000
