"""The arguments, defaults, results and errors of parrotfish.mortality.

R parity is in test_parity_mortality.py; these test the conversions.
"""

import math
import sys

import numpy as np
import pytest

import parrotfish
from parrotfish import LfqData, ParrotfishError
from parrotfish.mortality import (
    catch_curve,
    catch_curve_age,
    m_empirical,
    powell_wetherall,
    z_beverton_holt,
    z_beverton_holt_age,
)

MID_LENGTHS = np.arange(10.5, 30.0, 1.0)
CATCH = np.round(1e4 * np.exp(-0.3 * MID_LENGTHS))
PAR = {"Linf": 40.0, "K": 0.5}
DATA = {"mid_lengths": MID_LENGTHS, "catch": CATCH}
AGES = {"age": [1, 2, 3, 4, 5, 6], "catch": [800.0, 1200.0, 600.0, 300.0, 140.0, 70.0]}


def test_names_are_at_the_top_level_and_in_the_module() -> None:
    assert parrotfish.mortality.m_empirical is m_empirical
    assert parrotfish.mortality.catch_curve is catch_curve
    assert parrotfish.mortality.catch_curve_age is catch_curve_age
    assert parrotfish.mortality.z_beverton_holt is z_beverton_holt
    assert parrotfish.mortality.z_beverton_holt_age is z_beverton_holt_age
    assert parrotfish.mortality.powell_wetherall is powell_wetherall


# ---- m_empirical ----------------------------------------------------------------------------


def test_m_empirical_the_example_of_r() -> None:
    m = m_empirical(["Pauly_Linf", "Hoenig"], Linf=80, K_l=0.5, temp=25, tmax=30)
    assert "M" in m
    assert m["names"] == [
        "Hoenig (1983) - Joint Equation",
        "Hoenig (1983) - Fish Equation",
        "Pauly (1980) - Length Equation",
    ]
    assert m["M"].dtype == np.float64
    assert m["M"].tolist() == [0.15, 0.139, 0.819]


def test_m_empirical_takes_one_name_or_a_sequence() -> None:
    one = m_empirical("Then_tmax", tmax=20)
    assert "M" in one
    many = m_empirical(("Then_tmax",), tmax=20)
    assert "M" in many
    assert one["M"].tolist() == many["M"].tolist()
    empty = m_empirical([], Linf=80)
    assert "M" in empty
    assert empty["names"] == []
    assert empty["M"].shape == (0,)


def test_m_empirical_duplicates_and_gunderson_dygert_are_na() -> None:
    m = m_empirical(["GundersonDygert", "Roff", "Roff"], GSI=0.08, K_l=0.6, tm50=2)
    assert "M" in m
    assert m["names"] == ["Gunderson and Dygert (1988)", "Roff (1984)", None]
    assert math.isnan(m["M"][0])
    assert math.isnan(m["M"][2])


def test_m_empirical_nan_is_r_na_and_none_is_null() -> None:
    m = m_empirical("Then_growth", Linf=math.nan, K_l=0.5)
    assert "M" in m
    assert math.isnan(m["M"][0])
    with pytest.raises(ParrotfishError, match=r"^Then_growth requires Linf and K_l$"):
        m_empirical("Then_growth", Linf=None, K_l=0.5)


def test_m_empirical_gislason_replaces_the_matrix() -> None:
    m = m_empirical(["Hoenig", "Gislason"], tmax=10, Linf=80, K_l=0.5, Bl=[10, 20])
    assert "Ml" in m
    assert m["Bl"].tolist() == [10.0, 20.0]
    assert m["Ml"].tolist() == [11.703, 3.834]
    one = m_empirical("Gislason", Linf=80, K_l=0.5, Bl=10)
    assert "Ml" in one
    assert one["Ml"].tolist() == [11.703]


def test_m_empirical_schooling() -> None:
    plain = m_empirical("Pauly_Linf", Linf=80, K_l=0.5, temp=25)
    schooling = m_empirical("Pauly_Linf", Linf=80, K_l=0.5, temp=25, schooling=True)
    assert "M" in plain
    assert "M" in schooling
    assert schooling["M"][0] == plain["M"][0] * 0.8


def test_m_empirical_rejects_unknown_methods_and_wrong_types() -> None:
    with pytest.raises(ParrotfishError, match="unknown method 'Pauly'; the methods are"):
        m_empirical("Pauly", Linf=80)
    with pytest.raises(ParrotfishError, match="names must be strings"):
        m_empirical(["Hoenig", 3], tmax=10)
    with pytest.raises(TypeError, match="method must be a method name"):
        m_empirical(3, tmax=10)  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        m_empirical("Hoenig", tmax="old")  # type: ignore[arg-type]
    with pytest.raises(TypeError):
        m_empirical("Hoenig", 10)  # type: ignore[misc]


# ---- catch_curve ----------------------------------------------------------------------------


def test_catch_curve_result() -> None:
    cc = catch_curve(DATA, PAR, reg_int=(5, 15))
    assert set(cc) == {"x", "y", "lines", "ogive", "rebinned"}
    assert cc["x"].shape == cc["y"].shape == MID_LENGTHS.shape
    assert cc["ogive"] is None
    assert cc["rebinned"] is None
    [line] = cc["lines"]
    assert set(line) == {
        "reg_int",
        "intercept",
        "slope",
        "se_slope",
        "r_squared",
        "df_residual",
        "Z",
        "se",
        "confidence_int",
        "FM",
    }
    assert line["reg_int"] == [5, 15]
    assert line["df_residual"] == 9
    assert line["Z"] == abs(line["slope"])
    low, high = line["confidence_int"]
    assert low < line["Z"] < high
    assert line["FM"] is None


def test_catch_curve_points_count_from_one_in_either_order() -> None:
    a = catch_curve(DATA, PAR, reg_int=(5, 15))
    b = catch_curve(DATA, PAR, reg_int=[(15, 5)])
    c = catch_curve(DATA, PAR, reg_int=np.array([5.0, 15.0]))
    assert a["lines"] == b["lines"] == c["lines"]
    # the first point is 1, the last the number of points
    whole = catch_curve(DATA, PAR, reg_int=(1, len(MID_LENGTHS) - 1))
    assert whole["lines"][0]["reg_int"] == [1, len(MID_LENGTHS) - 1]
    with pytest.raises(ParrotfishError, match="counted from 1"):
        catch_curve(DATA, PAR, reg_int=(0, 5))
    with pytest.raises(ParrotfishError, match="counted from 1"):
        catch_curve(DATA, PAR, reg_int=(2.5, 5))
    with pytest.raises(ParrotfishError, match="lie between 1 and 20"):
        catch_curve(DATA, PAR, reg_int=(5, 21))
    with pytest.raises(ParrotfishError, match="a pair"):
        catch_curve(DATA, PAR, reg_int=(1, 2, 3))
    with pytest.raises(ParrotfishError, match="no regression line"):
        catch_curve(DATA, PAR, reg_int=[])


def test_catch_curve_several_lines() -> None:
    cc = catch_curve(DATA, PAR, reg_int=[(2, 7), (9, 15)])
    assert [line["reg_int"] for line in cc["lines"]] == [[2, 7], [9, 15]]
    one = catch_curve(DATA, PAR, reg_int=(9, 15))
    assert cc["lines"][1] == one["lines"][0]


def test_catch_curve_needs_reg_int_or_auto_but_not_both() -> None:
    with pytest.raises(ParrotfishError, match="choose the points"):
        catch_curve(DATA, PAR)
    with pytest.raises(ParrotfishError, match="not both"):
        catch_curve(DATA, PAR, reg_int=(5, 15), auto=True)
    auto = catch_curve(DATA, PAR, auto=True)
    assert len(auto["lines"]) == 1


def test_catch_curve_par() -> None:
    plain = catch_curve(DATA, PAR, reg_int=(5, 15))
    fit = {"Linf": 40.0, "K": 0.5, "t_anchor": 0.3, "C": 0.0, "ts": 0.0, "phiL": 2.9}
    assert catch_curve(DATA, fit, reg_int=(5, 15))["lines"] == plain["lines"]
    with_none = {"Linf": 40.0, "K": 0.5, "t0": None, "C": None}
    assert catch_curve(DATA, with_none, reg_int=(5, 15))["lines"] == plain["lines"]
    seasonal = catch_curve(DATA, {**PAR, "C": 0.5, "ts": 0.2}, reg_int=(5, 15))
    assert seasonal["x"].tolist() != plain["x"].tolist()
    with pytest.raises(ParrotfishError, match="needs Linf and K"):
        catch_curve(DATA, {"K": 0.5}, reg_int=(5, 15))
    with pytest.raises(ParrotfishError, match="needs Linf and K"):
        catch_curve(DATA, {"Linf": 40.0, "K": None}, reg_int=(5, 15))
    with pytest.raises(ParrotfishError, match="unknown parameter 'linf'"):
        catch_curve(DATA, {"linf": 40.0, "K": 0.5}, reg_int=(5, 15))
    with pytest.raises(ParrotfishError, match="unknown parameter 'D'"):
        catch_curve(DATA, {**PAR, "D": 1.0}, reg_int=(5, 15))
    with pytest.raises(ParrotfishError, match="K must be a number"):
        catch_curve(DATA, {"Linf": 40.0, "K": "fast"}, reg_int=(5, 15))
    with pytest.raises(TypeError, match="par must be a dict"):
        catch_curve(DATA, [40.0, 0.5], reg_int=(5, 15))  # type: ignore[arg-type]


def test_catch_curve_m_gives_fm() -> None:
    cc = catch_curve(DATA, PAR, reg_int=(5, 15), M=0.4)
    line = cc["lines"][0]
    assert line["FM"] == line["Z"] - 0.4


def test_catch_curve_cumulative_multiplies_z_by_k() -> None:
    cc = catch_curve(DATA, PAR, reg_int=(5, 15), cumulative=True)
    line = cc["lines"][0]
    assert line["Z"] == abs(line["slope"]) * 0.5


def test_catch_curve_ogive() -> None:
    # fewer of the small fish are caught: a selection ogive below the line
    selected = CATCH / (1 + np.exp(-(MID_LENGTHS - 13.0)))
    cc = catch_curve({**DATA, "catch": selected}, PAR, reg_int=(5, 15), calc_ogive=True)
    o = cc["ogive"]
    assert o is not None
    assert set(o) == {
        "intercept",
        "T1",
        "T2",
        "Sobs",
        "ln_1_S_1",
        "Sest",
        "t50",
        "t75",
        "t95",
        "L50",
        "L75",
        "L95",
        "warning",
    }
    assert o["warning"] is None
    assert o["Sobs"].shape == o["ln_1_S_1"].shape == (4,)
    assert o["Sest"].shape == MID_LENGTHS.shape
    assert 0 < o["t50"] < o["t75"] < o["t95"]
    assert o["L50"] is not None
    assert o["L75"] is not None
    assert o["L95"] is not None
    assert 0 < o["L50"] < o["L75"] < o["L95"] < PAR["Linf"]
    # one point before the line: R warns that the ogive could not be estimated, and the
    # selection parameters are NaN
    one = catch_curve({**DATA, "catch": selected}, PAR, reg_int=(2, 15), calc_ogive=True)
    o = one["ogive"]
    assert o is not None
    assert o["warning"] is not None
    assert o["warning"].startswith("The selection ogive could not")
    assert math.isnan(o["t50"])
    assert o["L50"] is not None
    assert math.isnan(o["L50"])
    with pytest.raises(ParrotfishError, match="cumulative"):
        catch_curve(DATA, PAR, reg_int=(5, 15), calc_ogive=True, cumulative=True)


def test_catch_curve_of_lfq_data_and_a_matrix() -> None:
    dates = ["2024-01-15", "2024-04-15", "2024-07-15"]
    catch = np.column_stack([CATCH, 2 * CATCH, CATCH + 1])
    lfq = LfqData(MID_LENGTHS, dates, catch)
    matrix = {"mid_lengths": MID_LENGTHS, "catch": catch}
    a = catch_curve(lfq, PAR, catch_columns=2, reg_int=(5, 15))
    b = catch_curve(matrix, PAR, catch_columns=[2], reg_int=(5, 15))
    c = catch_curve({"mid_lengths": MID_LENGTHS, "catch": 2 * CATCH}, PAR, reg_int=(5, 15))
    assert a["lines"] == b["lines"] == c["lines"]
    # several columns are summed
    summed = catch_curve(lfq, PAR, catch_columns=[1, 3], reg_int=(5, 15))
    vector = {"mid_lengths": MID_LENGTHS, "catch": 2 * CATCH + 1}
    assert summed["lines"] == catch_curve(vector, PAR, reg_int=(5, 15))["lines"]
    with pytest.raises(ParrotfishError, match="a catch matrix needs catch_columns"):
        catch_curve(lfq, PAR, reg_int=(5, 15))
    with pytest.raises(ParrotfishError, match="catch column 4 is not in the catch matrix"):
        catch_curve(lfq, PAR, catch_columns=4, reg_int=(5, 15))
    with pytest.raises(ParrotfishError, match="counted from 1"):
        catch_curve(lfq, PAR, catch_columns=0, reg_int=(5, 15))
    with pytest.raises(ParrotfishError, match="but the catch is a vector"):
        catch_curve(DATA, PAR, catch_columns=1, reg_int=(5, 15))


def test_catch_curve_bin_size() -> None:
    vector = catch_curve(DATA, PAR, reg_int=(2, 8), bin_size=2)
    rb = vector["rebinned"]
    assert rb is not None
    assert rb["mid_lengths"].tolist() == [11.0 + 2 * i for i in range(10)]
    assert rb["catch"].shape == (10,)
    assert rb["catch"][0] == CATCH[0] + CATCH[1]
    lfq = LfqData(MID_LENGTHS, ["2024-01-15", "2024-04-15"], np.column_stack([CATCH, CATCH]))
    matrix = catch_curve(lfq, PAR, catch_columns=1, reg_int=(2, 8), bin_size=2)
    assert matrix["rebinned"] is not None
    assert matrix["rebinned"]["catch"].shape == (10, 2)
    assert matrix["lines"] == vector["lines"]
    nan = catch_curve(DATA, PAR, reg_int=(5, 15), bin_size=math.nan)
    assert nan["rebinned"] is None
    with pytest.raises(ParrotfishError, match="smaller than the width"):
        catch_curve(DATA, PAR, reg_int=(5, 15), bin_size=0.5)


def test_catch_curve_data() -> None:
    with pytest.raises(ParrotfishError, match="unknown key 'midLengths'"):
        catch_curve({"midLengths": MID_LENGTHS, "catch": CATCH}, PAR, reg_int=(5, 15))
    with pytest.raises(ParrotfishError, match="data has no 'catch'"):
        catch_curve({"mid_lengths": MID_LENGTHS}, PAR, reg_int=(5, 15))
    with pytest.raises(ParrotfishError, match="data has no 'mid_lengths'"):
        catch_curve({"catch": CATCH}, PAR, reg_int=(5, 15))
    with pytest.raises(TypeError, match="an LfqData or a dict"):
        catch_curve(MID_LENGTHS, PAR, reg_int=(5, 15))  # type: ignore[arg-type]
    with pytest.raises(ParrotfishError, match=r"1 dimension .* or 2"):
        catch_curve({**DATA, "catch": np.zeros((20, 2, 2))}, PAR, reg_int=(5, 15))
    with pytest.raises(ParrotfishError, match="20 length or age classes, but 19 catches"):
        catch_curve({**DATA, "catch": CATCH[1:]}, PAR, reg_int=(5, 15))
    # lists and missing catches (None, NaN) are read as numpy reads them
    listed = catch_curve(
        {"mid_lengths": MID_LENGTHS.tolist(), "catch": CATCH.tolist()}, PAR, reg_int=(5, 15)
    )
    assert listed["lines"] == catch_curve(DATA, PAR, reg_int=(5, 15))["lines"]
    missing = catch_curve({**DATA, "catch": [None, *CATCH[1:]]}, PAR, reg_int=(5, 15))
    assert math.isnan(missing["y"][0])


def test_catch_curve_takes_a_data_frame_as_r_s() -> None:
    pandas = pytest.importorskip("pandas")
    catch = np.column_stack([CATCH, 2 * CATCH])
    frame = pandas.DataFrame(catch, columns=["a", "b"])
    a = catch_curve({**DATA, "catch": frame}, PAR, catch_columns=2, reg_int=(5, 15))
    b = catch_curve({**DATA, "catch": catch}, PAR, catch_columns=2, reg_int=(5, 15))
    assert a["lines"] == b["lines"]


# ---- catch_curve_age ------------------------------------------------------------------------


def test_catch_curve_age() -> None:
    cc = catch_curve_age(AGES, reg_int=(2, 6))
    assert cc["x"][:5].tolist() == [1.5, 2.5, 3.5, 4.5, 5.5]
    assert np.isnan(cc["x"][-1])  # no dt for the last age
    assert np.isnan(cc["y"][-1])
    assert cc["ogive"] is None
    assert cc["rebinned"] is None
    assert cc["lines"][0]["reg_int"] == [2, 6]
    # ages as text, a plus group among them
    labels = catch_curve_age({**AGES, "age": ["1", "2", "3", "4", "5", "6+"]}, reg_int=(2, 6))
    assert labels["lines"] == cc["lines"]
    text = np.array(["1", "2", "3", "4", "5", "6+"])
    numpy_labels = catch_curve_age({**AGES, "age": text}, reg_int=(2, 6))
    assert numpy_labels["lines"] == cc["lines"]
    with pytest.raises(ParrotfishError, match="age class 2 is empty"):
        catch_curve_age({**AGES, "age": ["1", "", "3", "4", "5", "6"]}, reg_int=(2, 6))


def test_catch_curve_age_cumulative_and_constant_parameter_system() -> None:
    cum = catch_curve_age(AGES, reg_int=(2, 6), cumulative=True)
    assert cum["x"].tolist() == [1, 2, 3, 4, 5, 6]
    matrix = np.column_stack([AGES["catch"]] * 6)
    constant = catch_curve_age({"age": AGES["age"], "catch": matrix}, reg_int=(2, 6))
    assert constant["y"].tolist() == np.log(AGES["catch"]).tolist()
    column = catch_curve_age({"age": AGES["age"], "catch": matrix}, catch_columns=1, auto=True)
    assert len(column["lines"]) == 1


def test_catch_curve_age_ogive() -> None:
    # fewer of the young fish are caught: t50 to t95, but no lengths (R has no growth parameters)
    ages = {
        "age": [0, 1, 2, 3, 4, 5, 6, 7],
        "catch": [100.0, 400.0, 700.0, 600.0, 300.0, 150.0, 75.0, 30.0],
    }
    cc = catch_curve_age(ages, reg_int=(4, 7), calc_ogive=True)
    o = cc["ogive"]
    assert o is not None
    assert (o["L50"], o["L75"], o["L95"], o["warning"]) == (None, None, None, None)
    assert o["Sobs"].shape == (3,)
    assert 0 < o["t50"] < o["t75"] < o["t95"]
    with pytest.raises(ParrotfishError, match="cumulative"):
        catch_curve_age(ages, reg_int=(4, 7), calc_ogive=True, cumulative=True)


def test_catch_curve_age_stops_as_r() -> None:
    with pytest.raises(ParrotfishError, match="requires length-frequency data"):
        catch_curve_age(AGES, reg_int=(2, 6), bin_size=2)
    with pytest.raises(ParrotfishError, match="unknown key 'mid_lengths'"):
        catch_curve_age({**AGES, "mid_lengths": [1.0]}, reg_int=(2, 6))
    with pytest.raises(TypeError, match="data must be a dict"):
        catch_curve_age([1, 2, 3], reg_int=(2, 6))  # type: ignore[arg-type]
    with pytest.raises(ParrotfishError, match="age must be a number or have 1 dimension"):
        catch_curve_age({**AGES, "age": [[1, 2], [3, 4]]}, reg_int=(1, 2))
    # PyO3 names the argument in a note, which exceptions have from Python 3.11
    message = "'M'" if sys.version_info >= (3, 11) else "must be real number"
    with pytest.raises(TypeError, match=message):
        catch_curve_age(AGES, reg_int=(2, 6), M="high")  # type: ignore[arg-type]


# ---- z_beverton_holt ------------------------------------------------------------------------

ZBH = {"mid_lengths": [10.0, 12.0, 14.0, 16.0, 18.0], "catch": [100.0, 80.0, 60.0, 40.0, 20.0]}


def test_z_beverton_holt_result() -> None:
    z = z_beverton_holt(ZBH, {"Linf": 30, "K": 0.5}, Lprime_tprime=14)
    assert list(z) == ["Lmean", "Lprime", "Z"]
    # (60 * 14 + 40 * 16 + 20 * 18) / 120, 14 - 1, 0.5 * (30 - Lmean) / (Lmean - 13)
    assert z["Lmean"] == pytest.approx(46 / 3)
    assert z["Lprime"] == 13.0
    assert z["Z"] == pytest.approx(0.5 * (30 - 46 / 3) / (46 / 3 - 13))
    # the class nearest Lprime_tprime, but Lprime_tprime less half a class
    off = z_beverton_holt(ZBH, {"Linf": 30, "K": 0.5}, Lprime_tprime=14.4)
    assert off["Lmean"] == z["Lmean"]
    assert off["Lprime"] == pytest.approx(13.4)


def test_z_beverton_holt_par() -> None:
    fit_par = {"Linf": 30, "K": 0.5, "t_anchor": 0.3, "C": 0, "ts": 0, "phiL": 2.65}
    z = z_beverton_holt(ZBH, {"Linf": 30, "K": 0.5}, Lprime_tprime=14)
    assert z_beverton_holt(ZBH, fit_par, Lprime_tprime=14) == z
    assert math.isnan(z_beverton_holt(ZBH, {"Linf": math.nan, "K": 0.5}, Lprime_tprime=14)["Z"])
    with pytest.raises(ParrotfishError, match="par needs Linf and K"):
        z_beverton_holt(ZBH, {"Linf": 30}, Lprime_tprime=14)
    with pytest.raises(ParrotfishError, match="par needs Linf and K"):
        z_beverton_holt(ZBH, {"Linf": 30, "K": None}, Lprime_tprime=14)
    with pytest.raises(ParrotfishError, match="unknown parameter 'Winf'"):
        z_beverton_holt(ZBH, {"Linf": 30, "K": 0.5, "Winf": 1}, Lprime_tprime=14)
    with pytest.raises(TypeError, match="par must be a dict"):
        z_beverton_holt(ZBH, [30, 0.5], Lprime_tprime=14)  # type: ignore[arg-type]
    with pytest.raises(TypeError, match="Lprime_tprime"):
        z_beverton_holt(ZBH, {"Linf": 30, "K": 0.5})  # type: ignore[call-arg]


def test_z_beverton_holt_catch_columns() -> None:
    catch = np.column_stack([ZBH["catch"], [1.0, 2.0, 3.0, 4.0, 5.0]])
    lfq = LfqData(ZBH["mid_lengths"], ["2024-01-15", "2024-04-15"], catch)
    par = {"Linf": 30, "K": 0.5}
    first = z_beverton_holt(lfq, par, Lprime_tprime=14, catch_columns=1)
    assert first == z_beverton_holt(ZBH, par, Lprime_tprime=14)
    summed = z_beverton_holt(lfq, par, Lprime_tprime=14, catch_columns=[1, 2])
    vector = {"mid_lengths": ZBH["mid_lengths"], "catch": catch.sum(axis=1)}
    assert summed == z_beverton_holt(vector, par, Lprime_tprime=14)
    # a vector ignores catch_columns, as in R
    assert z_beverton_holt(ZBH, par, Lprime_tprime=14, catch_columns=5) == z_beverton_holt(
        ZBH, par, Lprime_tprime=14
    )
    with pytest.raises(ParrotfishError, match="Please provide numbers indicating which column"):
        z_beverton_holt(lfq, par, Lprime_tprime=14)
    with pytest.raises(ParrotfishError, match="Please provide numbers indicating which column"):
        z_beverton_holt(lfq, par, Lprime_tprime=14, catch_columns=[])
    with pytest.raises(ParrotfishError, match="catch column 3 is not in the catch matrix"):
        z_beverton_holt(lfq, par, Lprime_tprime=14, catch_columns=3)
    with pytest.raises(ParrotfishError, match="counted from 1"):
        z_beverton_holt(lfq, par, Lprime_tprime=14, catch_columns=0)


def test_z_beverton_holt_stops_as_r() -> None:
    par = {"Linf": 30, "K": 0.5}
    with pytest.raises(ParrotfishError, match="5 length or age classes, but 4 catches"):
        z_beverton_holt({**ZBH, "catch": ZBH["catch"][1:]}, par, Lprime_tprime=14)
    with pytest.raises(ParrotfishError, match="nearest to Lprime_tprime NaN"):
        z_beverton_holt(ZBH, par, Lprime_tprime=math.nan)
    with pytest.raises(ParrotfishError, match="data has no 'catch'"):
        z_beverton_holt({"mid_lengths": [1.0]}, par, Lprime_tprime=14)


def test_z_beverton_holt_age() -> None:
    z = z_beverton_holt_age(AGES, Lprime_tprime=3)
    assert list(z) == ["tmean", "tprime", "Z"]
    tmean = (3 * 600 + 4 * 300 + 5 * 140 + 6 * 70) / (600 + 300 + 140 + 70)
    assert z["tmean"] == pytest.approx(tmean)
    assert z["tprime"] == 2.5
    assert z["Z"] == pytest.approx(1 / (tmean - 2.5))
    labels = z_beverton_holt_age({**AGES, "age": ["1", "2", "3", "4", "5", "6+"]}, Lprime_tprime=3)
    assert labels == z
    matrix = {"age": AGES["age"], "catch": np.column_stack([AGES["catch"], AGES["catch"]])}
    assert z_beverton_holt_age(matrix, Lprime_tprime=3, catch_columns=2) == z
    with pytest.raises(ParrotfishError, match="Please provide numbers indicating which column"):
        z_beverton_holt_age(matrix, Lprime_tprime=3)
    with pytest.raises(ParrotfishError, match="unknown key 'midAge'"):
        z_beverton_holt_age({"midAge": AGES["age"], "catch": AGES["catch"]}, Lprime_tprime=3)


# ---- powell_wetherall -----------------------------------------------------------------------

PW = {"mid_lengths": [10.0, 12.0, 14.0, 16.0, 18.0], "catch": [100.0, 80.0, 60.0, 40.0, 20.0]}


def test_powell_wetherall_result() -> None:
    pw = powell_wetherall(PW, reg_int=(1, 4))
    assert list(pw) == [
        "Lmean_Lprime",
        "Lprime",
        "Linf_est",
        "se_Linf",
        "confidenceInt_Linf",
        "ZK",
        "se_ZK",
        "confidenceInt_ZK",
        "intercept",
        "slope",
        "r_squared",
        "df_residual",
    ]
    assert pw["Lprime"].tolist() == [9.0, 11.0, 13.0, 15.0, 17.0]
    assert pw["Lmean_Lprime"].dtype == np.float64
    assert pw["Lmean_Lprime"][-1] == 1.0
    # the points lie on a line: Lmean - Lprime = 20/3 - Lprime/3
    assert pw["intercept"] == pytest.approx(20 / 3)
    assert pw["slope"] == pytest.approx(-1 / 3)
    assert pw["Linf_est"] == pytest.approx(-pw["intercept"] / pw["slope"])
    assert pw["ZK"] == pytest.approx(2.0)
    assert pw["df_residual"] == 2
    assert pw["r_squared"] == pytest.approx(1.0)
    assert isinstance(pw["confidenceInt_ZK"], tuple)


def test_powell_wetherall_reg_int_and_catch_columns() -> None:
    a = powell_wetherall(PW, reg_int=(1, 4))
    assert powell_wetherall(PW, reg_int=[4, 1])["Linf_est"] == pytest.approx(a["Linf_est"])
    # rows beyond the classes are missing, and left out
    assert powell_wetherall(PW, reg_int=(1, 9))["df_residual"] == 3
    catch = np.column_stack([PW["catch"], [1.0, 2.0, 3.0, 4.0, 5.0]])
    lfq = LfqData(PW["mid_lengths"], ["2024-01-15", "2024-04-15"], catch)
    first = powell_wetherall(lfq, reg_int=(1, 4), catch_columns=1)
    assert first["Lmean_Lprime"].tolist() == a["Lmean_Lprime"].tolist()
    with pytest.raises(ParrotfishError, match="Please provide numbers indicating which column"):
        powell_wetherall(lfq, reg_int=(1, 4))
    with pytest.raises(ParrotfishError, match="reg_int must be a pair"):
        powell_wetherall(PW, reg_int=(1, 2, 3))
    with pytest.raises(ParrotfishError, match="counted from 1"):
        powell_wetherall(PW, reg_int=(0, 3))
    with pytest.raises(TypeError, match="reg_int"):
        powell_wetherall(PW)  # type: ignore[call-arg]


def test_powell_wetherall_stops_as_r() -> None:
    with pytest.raises(ParrotfishError, match=r"the regression line .* is not finite"):
        powell_wetherall(PW, reg_int=(2, 2))
    with pytest.raises(ParrotfishError, match="no points without a missing value"):
        powell_wetherall(PW, reg_int=(7, 9))
    with pytest.raises(ParrotfishError, match="5 length or age classes, but 4 catches"):
        powell_wetherall({**PW, "catch": PW["catch"][1:]}, reg_int=(1, 4))
