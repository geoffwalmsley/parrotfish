"""The arguments, defaults, results and errors of parrotfish.vpa.

R parity is in test_parity_vpa.py; these test the conversions.
"""

import numpy as np
import pytest

import parrotfish
from parrotfish import LfqData, ParrotfishError
from parrotfish.vpa import lfq_raise, vpa_age, vpa_length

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
    "raising",
    "warnings",
    "messages",
]
# test-lfqRaise.R's toy data: two samples, W = 0.01 L^3 kg, so 10 kg and 80 kg per fish and
# sample weights of 100 kg and 40 kg
TOY_MID_LENGTHS = [10.0, 20.0]
TOY_CATCH = np.array([[2.0, 4.0], [1.0, 0.0]])
TOY_DATES = ["2020-06-01", "2021-06-01"]
TOY = {"mid_lengths": TOY_MID_LENGTHS, "catch": TOY_CATCH, "dates": TOY_DATES}
TOY_LW = {"a": 0.01, "b": 3.0}


def test_names_are_in_the_module() -> None:
    assert parrotfish.vpa.vpa_age is vpa_age
    assert parrotfish.vpa.vpa_length is vpa_length
    assert parrotfish.vpa.lfq_raise is lfq_raise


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
    assert res["raising"] is None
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
        landings=None,
        sample_weight=None,
        raise_by="sample",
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
    assert res["raising"] is None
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
    # vpa_length's dict may have the dates; catch_curve's data has none
    with pytest.raises(ParrotfishError, match="the keys are 'mid_lengths', 'catch' and 'dates'"):
        vpa_length({**LENGTH_DATA, "date": ["2024-01-15"]}, LENGTH_PAR, terminal_E=0.5)
    with pytest.raises(ParrotfishError, match="unknown key 'dates'; the keys are 'age' and"):
        vpa_age({**WHITING, "dates": ["2024-01-15"]}, WHITING_PAR, terminal_E=0.5)
    with pytest.raises(TypeError, match="data must be an LfqData or a dict"):
        vpa_length([1.0, 2.0], LENGTH_PAR, terminal_E=0.5)  # type: ignore[arg-type]


# ---- lfq_raise ---------------------------------------------------------------------------------


def test_lfq_raise_result() -> None:
    raised = lfq_raise(TOY, [1000.0, 200.0], **TOY_LW)
    assert sorted(raised) == ["catch", "raising"]
    assert raised["catch"].dtype == np.float64
    np.testing.assert_array_equal(raised["catch"], [[20.0, 20.0], [10.0, 0.0]])
    raising = raised["raising"]
    assert sorted(raising) == ["by", "estimated", "factor", "group", "landings", "sampleWeight"]
    assert raising["by"] == "sample"
    assert raising["group"] == TOY_DATES
    assert raising["estimated"] is True
    for key, values in (
        ("landings", [1000.0, 200.0]),
        ("sampleWeight", [100.0, 40.0]),
        ("factor", [10.0, 5.0]),
    ):
        assert raising[key].dtype == np.float64  # type: ignore[literal-required]
        np.testing.assert_array_equal(raising[key], values)  # type: ignore[literal-required]
    # R's defaults, given
    explicit = lfq_raise(
        TOY, [1000.0, 200.0], sample_weight=None, by="sample", a=0.01, b=3.0, LW_unit="kg"
    )
    np.testing.assert_array_equal(explicit["catch"], raised["catch"])
    # the result is the caller's: the data is not changed
    np.testing.assert_array_equal(TOY_CATCH, [[2.0, 4.0], [1.0, 0.0]])


def test_lfq_raise_data() -> None:
    expected = lfq_raise(TOY, [1000.0, 200.0], **TOY_LW)
    # an LfqData, with its dates
    lfq = LfqData(TOY_MID_LENGTHS, TOY_DATES, TOY_CATCH)
    from_lfq = lfq_raise(lfq, np.array([1000.0, 200.0]), **TOY_LW)
    np.testing.assert_array_equal(from_lfq["catch"], expected["catch"])
    assert from_lfq["raising"]["group"] == TOY_DATES
    # dates left out, None, or not one per sample: the samples are named by their numbers
    no_dates = {"mid_lengths": TOY_MID_LENGTHS, "catch": TOY_CATCH}
    for data in (no_dates, {**no_dates, "dates": None}, {**no_dates, "dates": TOY_DATES[:1]}):
        assert lfq_raise(data, [1000.0, 200.0], **TOY_LW)["raising"]["group"] == ["1", "2"]
    # dates as LfqData takes them
    dates = np.array(TOY_DATES, dtype="datetime64[D]")
    by_date = lfq_raise({**no_dates, "dates": dates}, [1000.0, 200.0], **TOY_LW)
    assert by_date["raising"]["group"] == TOY_DATES
    # a catch vector (one sample) stays a vector, and a number is one value
    vector = lfq_raise({"mid_lengths": TOY_MID_LENGTHS, "catch": [2.0, 1.0]}, 1000.0, **TOY_LW)
    assert vector["catch"].shape == (2,)
    np.testing.assert_array_equal(vector["catch"], [20.0, 10.0])
    assert vector["raising"]["group"] == ["1"]
    # a data frame becomes a matrix
    pandas = pytest.importorskip("pandas")
    frame = lfq_raise({**no_dates, "catch": pandas.DataFrame(TOY_CATCH)}, [1000.0, 200.0], **TOY_LW)
    np.testing.assert_array_equal(frame["catch"], expected["catch"])
    with pytest.raises(ParrotfishError, match="the keys are 'mid_lengths', 'catch' and 'dates'"):
        lfq_raise({**TOY, "par": TOY_LW}, [1000.0, 200.0])
    with pytest.raises(ParrotfishError, match="dates"):
        lfq_raise({**no_dates, "dates": ["2020-06"]}, [1000.0, 200.0], **TOY_LW)
    with pytest.raises(TypeError, match="data must be an LfqData or a dict"):
        lfq_raise(TOY_CATCH, [1000.0, 200.0], **TOY_LW)  # type: ignore[arg-type]


def test_lfq_raise_named_landings() -> None:
    # R's c("2021" = 1000, "2020" = 400): by year, matched to the years by name
    data = {**TOY, "dates": ["2021-03-01", "2020-06-01"]}
    expected = {"landings": [400.0, 1000.0], "sampleWeight": [40.0, 100.0], "factor": [10.0, 10.0]}
    pandas = pytest.importorskip("pandas")
    for landings in (
        {"2021": 1000.0, "2020": 400.0},
        # the names as str() writes them: whole numbers name the years
        {2021: 1000.0, 2020: 400.0},
        pandas.Series([1000.0, 400.0], index=[2021, 2020]),
        pandas.Series({"2020": 400.0, "2021": 1000.0}),
        # unnamed: in the order of the sorted years
        [400.0, 1000.0],
    ):
        raising = lfq_raise(data, landings, by="year", **TOY_LW)["raising"]
        assert raising["by"] == "year"
        assert raising["group"] == ["2020", "2021"]
        for key, values in expected.items():
            np.testing.assert_array_equal(raising[key], values)  # type: ignore[literal-required]
    # by sample the names are ignored: the values in their order
    named = lfq_raise(TOY, {"b": 1000.0, "a": 200.0}, **TOY_LW)
    np.testing.assert_array_equal(named["raising"]["landings"], [1000.0, 200.0])
    # names that are not the years (a Series without an index of its own has 0, 1, ...)
    with pytest.raises(ParrotfishError, match=r"names of landings do not match .* \(2020, 2021\)"):
        lfq_raise(data, {"2019": 1.0, "2020": 2.0}, by="year", **TOY_LW)
    with pytest.raises(ParrotfishError, match="names of landings do not match the years"):
        lfq_raise(data, pandas.Series([400.0, 1000.0]), by="year", **TOY_LW)
    # a missing value is R's NA
    with pytest.raises(ParrotfishError, match="landings has to be finite and >= 0"):
        lfq_raise(data, {"2020": None, "2021": 1000.0}, by="year", **TOY_LW)
    with pytest.raises(ParrotfishError, match="landings"):
        lfq_raise(TOY, {"a": "x", "b": 1.0}, **TOY_LW)
    with pytest.raises(ParrotfishError, match="landings must be a number or have 1 dimension"):
        lfq_raise(TOY, [[1000.0, 200.0]], **TOY_LW)


def test_lfq_raise_sample_weight_and_lw_unit() -> None:
    # measured weights: a, b and LW_unit are not read, as R reads them only to estimate
    measured = lfq_raise(TOY, [1000.0, 200.0], sample_weight=[50.0, 40.0])
    assert measured["raising"]["estimated"] is False
    np.testing.assert_array_equal(measured["raising"]["factor"], [20.0, 5.0])
    unread = lfq_raise(TOY, [1000.0, 200.0], sample_weight=[50.0, 40.0], LW_unit="lb")  # type: ignore[arg-type]
    np.testing.assert_array_equal(unread["catch"], measured["catch"])
    named = lfq_raise(
        TOY, {"2020": 1000.0, "2021": 200.0}, sample_weight={"2021": 40.0, "2020": 50.0}, by="year"
    )
    np.testing.assert_array_equal(named["raising"]["sampleWeight"], [50.0, 40.0])
    # a in g is divided by 1000; "k" is R's prefix of "kg"
    grams = lfq_raise(TOY, [1000.0, 200.0], a=10.0, b=3.0, LW_unit="g")
    np.testing.assert_array_equal(grams["raising"]["factor"], [10.0, 5.0])
    k = lfq_raise(TOY, [1000.0, 200.0], LW_unit="k", **TOY_LW)  # type: ignore[arg-type]
    np.testing.assert_array_equal(k["raising"]["factor"], [10.0, 5.0])
    with pytest.raises(ParrotfishError, match='LW_unit must be "kg" or "g"'):
        lfq_raise(TOY, [1000.0, 200.0], LW_unit="lb", **TOY_LW)  # type: ignore[arg-type]


def test_lfq_raise_stops_as_r() -> None:
    with pytest.raises(ParrotfishError, match='by must be "sample" or "year", got "y"'):
        lfq_raise(TOY, [1000.0, 200.0], by="y", **TOY_LW)  # type: ignore[arg-type]
    with pytest.raises(ParrotfishError, match="the catch has 2 rows, but there are 3 length"):
        lfq_raise({**TOY, "mid_lengths": [10.0, 20.0, 30.0]}, [1000.0, 200.0], **TOY_LW)
    no_dates = {"mid_lengths": TOY_MID_LENGTHS, "catch": TOY_CATCH}
    with pytest.raises(ParrotfishError, match="raising by year needs the date of every sample"):
        lfq_raise(no_dates, [1000.0, 200.0], by="year", **TOY_LW)
    with pytest.raises(ParrotfishError, match=r"landings has to have one value per sample \(2\)"):
        lfq_raise(TOY, 1000.0, **TOY_LW)
    with pytest.raises(ParrotfishError, match="sampleWeight has to have one value per sample"):
        lfq_raise(TOY, [1000.0, 200.0], sample_weight=[50.0, 40.0, 30.0])
    with pytest.raises(ParrotfishError, match="landings has to be finite and >= 0"):
        lfq_raise(TOY, [1000.0, np.nan], **TOY_LW)
    with pytest.raises(ParrotfishError, match="needs the sample weight or the length-weight"):
        lfq_raise(TOY, [1000.0, 200.0], a=0.01)
    empty = {**TOY, "catch": [[2.0, 0.0], [1.0, 0.0]]}
    with pytest.raises(ParrotfishError, match="cannot be raised: 2021-06-01"):
        lfq_raise(empty, [1000.0, 200.0], **TOY_LW)


# ---- VPA with landings -------------------------------------------------------------------------


def test_vpa_length_landings() -> None:
    # the samples of one year, raised to the landings and summed: a catch vector, so no
    # catch_columns, and no warning for the catch_unit (the raised catch is in numbers)
    dates = ["2024-03-15", "2024-09-15"]
    lfq = LfqData(MID_LENGTHS, dates, np.column_stack([CATCH, 2 * CATCH]))
    landings = [3000.0, 9000.0]
    res = vpa_length(lfq, LENGTH_PAR, terminal_E=0.5, landings=landings)
    assert sorted(res) == sorted(OUTPUTS)
    assert res["warnings"] == []
    raising = res["raising"]
    assert raising is not None
    assert raising["by"] == "sample"
    assert raising["group"] == dates
    assert raising["estimated"] is True
    np.testing.assert_array_equal(raising["landings"], landings)
    # the VPA of the raised catch: lfq_raise's, summed over the year
    raised = lfq_raise(lfq, landings, a=LENGTH_PAR["a"], b=LENGTH_PAR["b"])
    np.testing.assert_array_equal(raising["factor"], raised["raising"]["factor"])
    np.testing.assert_allclose(res["catch_numbers"], raised["catch"].sum(axis=1), rtol=1e-15)
    # the dict's dates do the same, and the raised samples are columns without them
    data = {"mid_lengths": MID_LENGTHS, "catch": lfq.catch, "dates": dates}
    from_dict = vpa_length(data, LENGTH_PAR, terminal_E=0.5, landings=landings)
    np.testing.assert_array_equal(from_dict["FM_calc"], res["FM_calc"])
    del data["dates"]
    with pytest.raises(ParrotfishError, match="needs a catch vector, or catch_columns"):
        vpa_length(data, LENGTH_PAR, terminal_E=0.5, landings=landings)
    second = vpa_length(data, LENGTH_PAR, terminal_E=0.5, landings=landings, catch_columns=2)
    assert second["raising"] is not None
    assert second["raising"]["group"] == ["1", "2"]
    np.testing.assert_array_equal(second["catch_numbers"], raised["catch"][:, 1])


def test_vpa_length_landings_by_year_and_sample_weight() -> None:
    dates = ["2024-03-15", "2025-09-15"]
    lfq = LfqData(MID_LENGTHS, dates, np.column_stack([CATCH, 2 * CATCH]))
    # two years: a column per year, and named landings in another order
    res = vpa_length(
        lfq,
        LENGTH_PAR,
        terminal_E=0.5,
        landings={2025: 9000.0, 2024: 3000.0},
        raise_by="year",
        catch_columns=[1, 2],
    )
    assert res["raising"] is not None
    assert res["raising"]["by"] == "year"
    assert res["raising"]["group"] == ["2024", "2025"]
    np.testing.assert_array_equal(res["raising"]["landings"], [3000.0, 9000.0])
    measured = vpa_length(
        lfq,
        LENGTH_PAR,
        terminal_E=0.5,
        landings=[3000.0, 9000.0],
        sample_weight=[30.0, 45.0],
        catch_columns=1,
    )
    assert measured["raising"] is not None
    assert measured["raising"]["estimated"] is False
    np.testing.assert_array_equal(measured["raising"]["factor"], [100.0, 200.0])
    np.testing.assert_array_equal(measured["catch_numbers"], 100.0 * CATCH)
    # a in g: the weights are estimated with a in kg, as VPA's lwUnitA gives lfqRaise
    grams = {**LENGTH_PAR, "a": 1000 * LENGTH_PAR["a"]}
    kg = vpa_length(lfq, LENGTH_PAR, terminal_E=0.5, landings=[3000.0, 9000.0], catch_columns=1)
    g = vpa_length(
        lfq, grams, terminal_E=0.5, landings=[3000.0, 9000.0], catch_columns=1, LW_unit="g"
    )
    assert kg["raising"] is not None
    assert g["raising"] is not None
    np.testing.assert_allclose(g["raising"]["factor"], kg["raising"]["factor"], rtol=1e-14)


def test_vpa_landings_stop_as_r() -> None:
    dates = ["2024-03-15", "2024-09-15"]
    lfq = LfqData(MID_LENGTHS, dates, np.column_stack([CATCH, 2 * CATCH]))
    with pytest.raises(ParrotfishError, match="with landings, the catch is raised to numbers"):
        vpa_length(lfq, LENGTH_PAR, terminal_E=0.5, landings=[3000.0, 9000.0], catch_unit="kg")
    with pytest.raises(ParrotfishError, match=r"landings has to have one value per sample \(2\)"):
        vpa_length(lfq, LENGTH_PAR, terminal_E=0.5, landings=3000.0)
    with pytest.raises(ParrotfishError, match='by must be "sample" or "year", got "month"'):
        vpa_length(lfq, LENGTH_PAR, terminal_E=0.5, landings=[3000.0, 9000.0], raise_by="month")  # type: ignore[arg-type]
    # landings raise length data only: age data stop, after the terminal values are checked
    with pytest.raises(ParrotfishError, match="landings are only available for the length-based"):
        vpa_age(WHITING, WHITING_PAR, terminal_E=0.5, landings=1.0)
    with pytest.raises(ParrotfishError, match="terminal fishing mortality"):
        vpa_age(WHITING, WHITING_PAR, landings=1.0)


def test_vpa_without_landings_does_not_read_sample_weight_or_raise_by() -> None:
    # R reads sampleWeight and raiseBy only in its landings branch
    res = vpa_length(LENGTH_DATA, LENGTH_PAR, terminal_E=0.5, catch_unit="'000")
    unread = vpa_length(
        LENGTH_DATA,
        LENGTH_PAR,
        terminal_E=0.5,
        catch_unit="'000",
        sample_weight="not read",  # type: ignore[arg-type]
        raise_by="month",  # type: ignore[arg-type]
    )
    np.testing.assert_array_equal(unread["FM_calc"], res["FM_calc"])
    assert unread["raising"] is None
