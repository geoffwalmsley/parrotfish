"""The arguments, defaults, results and errors of parrotfish.prediction.

R parity is in test_parity_prediction.py; these test the conversions.
"""

import math

import numpy as np
import pytest

import parrotfish
from parrotfish import ParrotfishError
from parrotfish.prediction import predict_mod_thomp_bell, predict_mod_ypr

# TropFishR's threadfin example (age data, knife edge)
THREADFIN = {"Winf": 286.0, "K": 0.37, "t0": -0.2, "M": 1.1, "tr": 0.4}
# A small length-based stock
STOCK = {
    "mid_lengths": [10.0, 20.0, 30.0, 40.0, 50.0, 60.0],
    "Linf": 80.0,
    "K": 0.3,
    "M": 0.4,
    "a": 0.01,
    "b": 3.0,
    "FM": [0.0, 0.1, 0.3, 0.5, 0.5, 0.5],
    "mean_value": [1.0, 1.0, 2.0, 2.0, 3.0, 3.0],
}
TRAWL = {"selec_type": "trawl_ogive", "L50": 30.0, "L75": 36.0}


def test_names_are_in_the_module() -> None:
    assert parrotfish.prediction.predict_mod_ypr is predict_mod_ypr
    assert parrotfish.prediction.predict_mod_thomp_bell is predict_mod_thomp_bell


def test_ypr_result() -> None:
    ypr = predict_mod_ypr(THREADFIN, FM_change=np.arange(0, 61) * 0.1, tc_change=[0.2, 0.4])
    assert ypr["tc"].tolist() == [0.2, 0.4]
    assert len(ypr["list_Lc_runs"]) == 2
    run = ypr["list_Lc_runs"][0]
    assert run["FM"].dtype == np.float64
    assert len(run["FM"]) == 61
    # age data without Linf: no lengths in the runs
    assert run["Ly"] is None
    assert ypr["df_Es"]["Fmax"][0] == pytest.approx(0.7)
    assert ypr["currents"] is None
    # FM_change by default seq(0, 10, 0.1); a number is one value
    assert len(predict_mod_ypr(THREADFIN, tc_change=0.4)["FM_change"]) == 101


def test_ypr_currents_and_s_list() -> None:
    hake = {**STOCK, "M": 0.4, "Lr": 5.0}
    del hake["FM"], hake["mean_value"]
    ypr = predict_mod_ypr(
        hake, FM_change=[0, 0.5, 1, 2], Lc_change=[30, 40], s_list=TRAWL, curr_E=0.5, curr_Lc=30
    )
    assert ypr["currents"] is not None
    assert set(ypr["currents"]) == {
        "curr_Lc",
        "curr_tc",
        "curr_E",
        "curr_F",
        "curr_YPR",
        "curr_YPR_rel",
        "curr_BPR",
        "curr_BPR_rel",
    }
    # a dict of one entry is R's list of length 1: the knife edge, as s_list = None
    one = predict_mod_ypr(hake, FM_change=[0, 1], Lc_change=[30], s_list={"selec_type": "x"})
    none = predict_mod_ypr(hake, FM_change=[0, 1], Lc_change=[30])
    np.testing.assert_array_equal(one["list_Lc_runs"][0]["Y_R"], none["list_Lc_runs"][0]["Y_R"])
    # LW_unit as R's match.arg takes it, the prefix "k" too
    kg = predict_mod_ypr(hake, FM_change=[0, 1], Lc_change=[30], LW_unit="k")  # type: ignore[arg-type]
    np.testing.assert_array_equal(kg["list_Lc_runs"][0]["Y_R"], none["list_Lc_runs"][0]["Y_R"])


def test_ypr_errors() -> None:
    with pytest.raises(ParrotfishError, match="param needs K and M"):
        predict_mod_ypr({"Winf": 286.0, "K": 0.37})
    with pytest.raises(ParrotfishError, match="unknown key 'Q'"):
        predict_mod_ypr({**THREADFIN, "Q": 1.0})
    with pytest.raises(TypeError, match="param must be a dict"):
        predict_mod_ypr([1.0])  # type: ignore[arg-type]
    with pytest.raises(ParrotfishError, match="LW_unit"):
        predict_mod_ypr(THREADFIN, tc_change=0.4, LW_unit="lb")  # type: ignore[arg-type]
    with pytest.raises(ParrotfishError, match="relative changes"):
        predict_mod_ypr(THREADFIN, tc_change=0.4, FM_relative=True)
    # an ELEFAN fit's other parameters are ignored
    fit = {**THREADFIN, "C": 0.0, "ts": 0.0, "t_anchor": 0.5, "phiL": 1.0}
    assert predict_mod_ypr(fit, tc_change=0.4)["df_Es"]["Fmax"].tolist() == (
        predict_mod_ypr(THREADFIN, tc_change=0.4)["df_Es"]["Fmax"].tolist()
    )


def test_thomp_bell_grid() -> None:
    grid = predict_mod_thomp_bell(
        STOCK, FM_change=np.arange(0, 21) * 0.1, Lc_change=[20, 30, 40], s_list=TRAWL, curr_E=0.4
    )
    assert grid["branch"] == "grid"
    assert grid["mat_FM_Lc_com_Y"].shape == (21, 3)
    assert grid["Lc"].tolist() == [20, 30, 40]
    assert grid["tc_change"] is not None
    assert len(grid["df_Es"]["F01"]) == 3
    assert grid["currents"] is not None
    assert math.isnan(grid["currents"]["curr_Lc"])
    assert grid["currents"]["curr_F"].tolist() == pytest.approx([0.4 * 0.4 / 0.6])


def test_thomp_bell_fm_change() -> None:
    fm = predict_mod_thomp_bell(STOCK, FM_change=np.arange(1, 31) * 0.1)
    assert fm["branch"] == "FM_change"
    assert len(fm["totY"]) == 30
    # without Lmat and wmat the SPR is 0/0 and its spline fails, as in R
    assert fm["spr_spline_error"] is not None
    assert math.isnan(fm["df_Es"]["F04"])
    assert fm["df_Es"]["Lc"] is None
    assert fm["currents"] is None


def test_thomp_bell_age_data() -> None:
    shrimps = {
        "age": ["0", "1", "2", "3+"],
        "mean_weight": [5.0, 10.0, 15.0, 20.0],
        "mean_value": [1.0, 1.0, 1.0, 1.0],
        "FM": [0.5, 1.0, 1.0, 1.0],
        "M": 1.5,
    }
    fm = predict_mod_thomp_bell(shrimps, FM_change=np.arange(1, 21) * 0.2, age_unit="month")
    assert fm["branch"] == "FM_change"
    assert fm["meanSSB"] is None
    assert fm["SPR"] is None
    # plus_group counts from 1, as R's row index
    plus = predict_mod_thomp_bell(shrimps, FM_change=np.arange(1, 21) * 0.2, plus_group=3)
    assert plus["branch"] == "FM_change"
    with pytest.raises(ParrotfishError, match="plus_group"):
        predict_mod_thomp_bell(shrimps, FM_change=[1, 2, 3, 4], plus_group=0)
    with pytest.raises(ParrotfishError, match="age_unit"):
        predict_mod_thomp_bell(shrimps, FM_change=[1, 2, 3, 4], age_unit="week")  # type: ignore[arg-type]
    with pytest.raises(ParrotfishError, match=r"either age .* or mid_lengths"):
        predict_mod_thomp_bell({"M": 1.0})
    with pytest.raises(ParrotfishError, match="par: unknown key 'meanWeight'"):
        predict_mod_thomp_bell({**shrimps, "par": {"meanWeight": 1.0}})
