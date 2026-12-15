"""The arguments, defaults, results and errors of parrotfish.vpa.

R parity is in test_parity_vpa.py; these test the conversions.
"""

import numpy as np
import pytest

import parrotfish
from parrotfish import LfqData, ParrotfishError
from parrotfish.vpa import vpa_age, vpa_length

# whiting's first year (TropFishR's data set), and its parameters
WHITING = {
    "age": ["0", "1", "2", "3", "4", "5", "6", "7+"],
    "catch": [599.0, 678.0, 1097.0, 275.0, 40.0, 6.0, 1.0, 6.0],
}
WHITING_PAR = {"M": 0.2, "a": 0.00984, "b": 2.926}
MID_LENGTHS = np.arange(10.0, 60.0, 5.0)
CATCH = np.array([50.0, 400.0, 900.0, 800.0, 500.0, 300.0, 150.0, 60.0, 20.0, 5.0])
LENGTH_DATA = {"mid_lengths": MID_LENGTHS, "catch": CATCH}
LENGTH_PAR = {"M": 0.3, "a": 1e-5, "b": 3.0, "Linf": 65.0, "K": 0.25}
NO_UNIT = "You did not specify catch_unit. The Method assumes that catch is provided in numbers!"
OUTPUTS = [
    "classes_num",
    "catch_cohort",
    "catch_numbers",
    "FM_calc",
    "Z",
    "survivors_L1",
    "survivors_L2",
    "annualMeanNr",
    "natLoss",
    "meanBodyWeight",
    "meanBiomassTon",
    "yieldTon",
    "warnings",
    "messages",
]


def test_names_are_in_the_module() -> None:
    assert parrotfish.vpa.vpa_age is vpa_age
    assert parrotfish.vpa.vpa_length is vpa_length


def test_vpa_age_result() -> None:
    res = vpa_age(WHITING, WHITING_PAR, terminal_E=0.5)
    assert sorted(res) == sorted(OUTPUTS)
    np.testing.assert_array_equal(res["classes_num"], np.arange(8.0))
    assert res["catch_cohort"] is not None
    np.testing.assert_array_equal(res["catch_cohort"], WHITING["catch"])
    np.testing.assert_array_equal(res["catch_numbers"], WHITING["catch"])
    for key in ("FM_calc", "Z", "survivors_L1", "survivors_L2", "annualMeanNr", "natLoss"):
        assert res[key].dtype == np.float64  # type: ignore[literal-required]
        assert len(res[key]) == 8  # type: ignore[literal-required]
    np.testing.assert_allclose(res["Z"], res["FM_calc"] + 0.2, rtol=1e-15)
    # the plus group: F of the last age from terminalE = F / Z
    assert res["FM_calc"][-1] == pytest.approx(0.2)
    assert res["survivors_L2"][-1] == 0.0
    assert res["meanBodyWeight"] is None
    assert res["meanBiomassTon"] is None
    assert res["yieldTon"] is None
    assert res["warnings"] == [NO_UNIT]
    assert res["messages"] == []


def test_vpa_age_defaults_are_rs() -> None:
    res = vpa_age(WHITING, WHITING_PAR, terminal_E=0.5)
    explicit = vpa_age(
        WHITING,
        WHITING_PAR,
        catch_columns=None,
        catch_unit=None,
        catch_cor_fac=None,
        terminal_F=None,
        terminal_E=0.5,
        analysis_type="VPA",
        algorithm="new",
        plus_group=True,
        LW_unit="kg",
    )
    for key in ("FM_calc", "survivors_L1"):
        np.testing.assert_array_equal(res[key], explicit[key])  # type: ignore[literal-required]


def test_vpa_age_numeric_ages_and_options() -> None:
    data = {"age": np.arange(8.0), "catch": np.array(WHITING["catch"])}
    ca = vpa_age(data, WHITING_PAR, terminal_F=0.4, analysis_type="CA", catch_unit="'000")
    assert ca["warnings"] == []
    old = vpa_age(data, WHITING_PAR, terminal_E=0.5, algorithm="old", plus_group=False)
    assert len(old["FM_calc"]) == 8
    raised = vpa_age(data, WHITING_PAR, terminal_E=0.5, catch_cor_fac=2.0, catch_unit="'000")
    np.testing.assert_array_equal(raised["catch_numbers"], 2000.0 * data["catch"])
    both = vpa_age(data, WHITING_PAR, terminal_F=0.4, terminal_E=0.5, catch_unit="'000")
    assert both["warnings"] == ["Both terminalF and terminalE are provided; terminalE is ignored."]


def test_vpa_age_catch_matrix() -> None:
    matrix = np.array([[599.0, 239.0], [678.0, 860.0], [1097.0, 390.0]])
    data = {"age": [0, 1, 2], "catch": matrix}
    summed = vpa_age(data, WHITING_PAR, terminal_E=0.5, catch_columns=[1, 2])
    np.testing.assert_array_equal(summed["catch_numbers"], matrix.sum(axis=1))
    first = vpa_age(data, WHITING_PAR, terminal_E=0.5, catch_columns=1)
    np.testing.assert_array_equal(first["catch_numbers"], matrix[:, 0])
    # without catch_columns, the real cohort on the diagonal (two ages), with R's warning and
    # message
    cohort = vpa_age(data, WHITING_PAR, terminal_E=0.5)
    np.testing.assert_array_equal(cohort["classes_num"], [0.0, 1.0])
    assert cohort["catch_cohort"] is not None
    np.testing.assert_array_equal(cohort["catch_cohort"], [599.0, 860.0])
    assert cohort["warnings"][0].startswith("Age/length classes and the real cohort")
    assert cohort["messages"][0].startswith("A catch matrix was provided")


def test_vpa_par() -> None:
    res = vpa_age(WHITING, WHITING_PAR, terminal_E=0.5)
    # an ELEFAN fit's par: the growth parameters are taken or ignored
    elefan = {**WHITING_PAR, "Linf": 50.0, "K": 0.3, "t0": 0.0, "C": 0.0, "ts": 0.0}
    elefan |= {"t_anchor": 0.4, "phiL": 2.9}
    np.testing.assert_array_equal(
        vpa_age(WHITING, elefan, terminal_E=0.5)["FM_calc"], res["FM_calc"]
    )
    # M per age, and M of another length (the first, with R's message)
    per_age = vpa_age(WHITING, {**WHITING_PAR, "M": [0.2] * 8}, terminal_E=0.5)
    np.testing.assert_array_equal(per_age["FM_calc"], res["FM_calc"])
    first = vpa_age(WHITING, {**WHITING_PAR, "M": np.array([0.2, 0.5])}, terminal_E=0.5)
    np.testing.assert_array_equal(first["FM_calc"], res["FM_calc"])
    assert first["messages"] == [
        "The number of natural mortality values does not correspond to the number of length"
        " classes. \nOnly the first value will be used."
    ]
    with pytest.raises(ParrotfishError, match="unknown parameter 'Minf'; VPA reads M, a, b"):
        vpa_age(WHITING, {**WHITING_PAR, "Minf": 1.0}, terminal_E=0.5)
    with pytest.raises(ParrotfishError, match="par: a must be a number"):
        vpa_age(WHITING, {**WHITING_PAR, "a": "x"}, terminal_E=0.5)
    with pytest.raises(TypeError, match="par must be a dict"):
        vpa_age(WHITING, [0.2], terminal_E=0.5)  # type: ignore[arg-type]
    # None is R's NULL: VPA stops
    with pytest.raises(ParrotfishError, match="natural mortality M"):
        vpa_age(WHITING, {**WHITING_PAR, "M": None}, terminal_E=0.5)
    with pytest.raises(ParrotfishError, match="length-weight relationship's a and b"):
        vpa_age(WHITING, {"M": 0.2, "a": 0.01}, terminal_E=0.5)


def test_vpa_length_result() -> None:
    res = vpa_length(LENGTH_DATA, LENGTH_PAR, terminal_E=0.5, catch_unit="'000")
    assert sorted(res) == sorted(OUTPUTS)
    np.testing.assert_array_equal(res["classes_num"], MID_LENGTHS)
    assert res["catch_cohort"] is None
    np.testing.assert_array_equal(res["catch_numbers"], 1000.0 * CATCH)
    for key in ("meanBodyWeight", "meanBiomassTon", "yieldTon"):
        values = res[key]  # type: ignore[literal-required]
        assert values is not None
        assert values.dtype == np.float64
        assert len(values) == len(MID_LENGTHS)
    assert res["warnings"] == []
    assert res["messages"] == []
    jones = vpa_length(LENGTH_DATA, LENGTH_PAR, terminal_F=0.5, analysis_type="CA", LW_unit="g")
    assert jones["warnings"] == [NO_UNIT]
    assert jones["meanBodyWeight"] is not None
    assert res["meanBodyWeight"] is not None
    np.testing.assert_allclose(jones["meanBodyWeight"], res["meanBodyWeight"] / 1000, rtol=1e-15)


def test_vpa_length_lfq_data_and_catch_columns() -> None:
    dates = np.array(["2024-01-15", "2025-01-15"], dtype="datetime64[D]")
    matrix = np.column_stack([CATCH, 2 * CATCH])
    lfq = LfqData(MID_LENGTHS, dates, matrix)
    with pytest.raises(ParrotfishError, match="needs a catch vector, or catch_columns"):
        vpa_length(lfq, LENGTH_PAR, terminal_E=0.5)
    from_lfq = vpa_length(lfq, LENGTH_PAR, terminal_E=0.5, catch_columns=2)
    from_dict = vpa_length(
        {"mid_lengths": MID_LENGTHS, "catch": 2 * CATCH}, LENGTH_PAR, terminal_E=0.5
    )
    np.testing.assert_array_equal(from_lfq["FM_calc"], from_dict["FM_calc"])
    summed = vpa_length(lfq, LENGTH_PAR, terminal_E=0.5, catch_columns=[1, 2])
    np.testing.assert_array_equal(summed["catch_numbers"], 3 * CATCH)
    with pytest.raises(ParrotfishError, match=r"catch column 3 is not in the catch matrix"):
        vpa_length(lfq, LENGTH_PAR, terminal_E=0.5, catch_columns=3)
    with pytest.raises(ParrotfishError, match="whole numbers of at least 1"):
        vpa_length(lfq, LENGTH_PAR, terminal_E=0.5, catch_columns=0)


def test_vpa_length_above_linf_warns_and_prints() -> None:
    res = vpa_length(LENGTH_DATA, {**LENGTH_PAR, "Linf": 50.0}, terminal_E=0.5, plus_group=False)
    assert "NaNs produced" in res["warnings"]
    assert res["messages"] == [
        "Upper limit of last length class is larger than Linf, \nconsider creating lower plus"
        " group or set the argument plus_group = TRUE."
    ]


def test_vpa_stops_as_r() -> None:
    with pytest.raises(ParrotfishError, match="terminal fishing mortality"):
        vpa_age(WHITING, WHITING_PAR)
    with pytest.raises(ParrotfishError, match="terminalF has to be > 0"):
        vpa_age(WHITING, WHITING_PAR, terminal_F=0.0)
    with pytest.raises(ParrotfishError, match="terminalE has to be > 0 and < 1"):
        vpa_age(WHITING, WHITING_PAR, terminal_E=1.0)
    with pytest.raises(ParrotfishError, match="catch_columns selects columns"):
        vpa_age(WHITING, WHITING_PAR, terminal_E=0.5, catch_columns=1)
    with pytest.raises(ParrotfishError, match="not in weight"):
        vpa_age(WHITING, WHITING_PAR, terminal_E=0.5, catch_unit="kg")
    with pytest.raises(ParrotfishError, match="catch_unit lbs is not known"):
        vpa_length(LENGTH_DATA, LENGTH_PAR, terminal_E=0.5, catch_unit="lbs")
    with pytest.raises(ParrotfishError, match="needs Linf"):
        vpa_length(LENGTH_DATA, {**LENGTH_PAR, "Linf": None}, terminal_E=0.5)
    with pytest.raises(ParrotfishError, match="needs K"):
        vpa_length(LENGTH_DATA, {**LENGTH_PAR, "K": None}, terminal_E=0.5)
    with pytest.raises(ParrotfishError, match="10 length or age classes, but 3 catches"):
        vpa_length(
            {"mid_lengths": MID_LENGTHS, "catch": [1.0, 2.0, 3.0]}, LENGTH_PAR, terminal_E=0.5
        )


def test_vpa_options_take_rs_values_only() -> None:
    with pytest.raises(ParrotfishError, match='analysis_type must be "VPA" or "CA"'):
        vpa_age(WHITING, WHITING_PAR, terminal_E=0.5, analysis_type="vpa")  # type: ignore[arg-type]
    with pytest.raises(ParrotfishError, match='algorithm must be "new" or "old"'):
        vpa_age(WHITING, WHITING_PAR, terminal_E=0.5, algorithm="brent")  # type: ignore[arg-type]
    with pytest.raises(ParrotfishError, match='LW_unit must be "kg" or "g"'):
        vpa_length(LENGTH_DATA, LENGTH_PAR, terminal_E=0.5, LW_unit="t")  # type: ignore[arg-type]
    with pytest.raises(ParrotfishError, match='LW_unit must be "kg" or "g"'):
        vpa_length(LENGTH_DATA, LENGTH_PAR, terminal_E=0.5, LW_unit="")  # type: ignore[arg-type]


def test_vpa_lw_unit_takes_rs_prefix() -> None:
    # lwUnitA's match.arg(LW_unit, c("kg", "g")): "k" is "kg"
    kg = vpa_length(LENGTH_DATA, LENGTH_PAR, terminal_E=0.5, LW_unit="kg")
    k = vpa_length(LENGTH_DATA, LENGTH_PAR, terminal_E=0.5, LW_unit="k")  # type: ignore[arg-type]
    assert k["meanBodyWeight"] is not None
    assert kg["meanBodyWeight"] is not None
    np.testing.assert_array_equal(k["meanBodyWeight"], kg["meanBodyWeight"])


def test_vpa_data() -> None:
    with pytest.raises(ParrotfishError, match="data has no 'catch'"):
        vpa_age({"age": [1, 2]}, WHITING_PAR, terminal_E=0.5)
    with pytest.raises(ParrotfishError, match="unknown key 'mid_lengths'"):
        vpa_age(LENGTH_DATA, WHITING_PAR, terminal_E=0.5)
    with pytest.raises(TypeError, match="data must be an LfqData or a dict"):
        vpa_length([1.0, 2.0], LENGTH_PAR, terminal_E=0.5)  # type: ignore[arg-type]
