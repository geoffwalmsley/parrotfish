"""parrotfish.lfq_create, lfq_modify and read_measurements_csv: arguments, defaults and errors.

R parity is in test_parity_lfq.py; this tests what the binding converts.
"""

import datetime as dt
import io

import numpy as np
import pandas as pd
import pytest

import parrotfish
from parrotfish import LfqData, ParrotfishError, lfq_create, lfq_modify, read_measurements_csv
from parrotfish.lfq import Measurements

LENGTHS = [10.2, 11.7, 10.9, 12.4]
DATES = ["2024-01-10", "2024-01-10", "2024-02-20", "2024-02-20"]

CSV = """date,length,frequency
2024-01-10,10.2,2
2024-01-10,11.7,1
2024-02-20,NA,1
,10.9,3
2024-02-20,12.4,
"""


def mock() -> LfqData:
    return LfqData(
        [10.5, 11.5, 12.5, 13.5],
        ["2024-01-15", "2024-02-15", "2025-01-15"],
        [[1, 0, 2], [3, 2, 1], [2, 5, 0], [0, 1, 4]],
    )


# ---- lfq_create -----------------------------------------------------------------------------


def test_lfq_create_defaults_are_r_s() -> None:
    lfq = lfq_create(LENGTHS, DATES)
    # bin_size 1 from Lmin 0, up to the largest length plus bin_size: breaks 0 to 13
    np.testing.assert_array_equal(lfq.mid_lengths, np.arange(14) + 0.5)
    np.testing.assert_array_equal(lfq.dates, np.array(["2024-01-10", "2024-02-20"], "M8[D]"))
    assert lfq.catch[10].tolist() == [1, 1]
    assert lfq.catch[11].tolist() == [1, 0]
    assert lfq.catch[12].tolist() == [0, 1]
    assert lfq.catch.sum() == 4


def test_lfq_create_options() -> None:
    lfq = lfq_create(
        [x * 10 for x in LENGTHS],
        DATES,
        [1, 2, 3, 4],
        bin_size=2,
        lmin=8,
        length_unit="mm",
        plus_group=11,
        aggregate_dates=True,
    )
    np.testing.assert_array_equal(lfq.mid_lengths, [9.0, 11.0])
    np.testing.assert_array_equal(lfq.dates, np.array(["2024-01-15", "2024-02-15"], "M8[D]"))
    np.testing.assert_array_equal(lfq.catch, [[0, 0], [3, 7]])


def test_lfq_create_metres() -> None:
    lfq = lfq_create([0.105], ["2024-01-10"], length_unit="m")
    assert lfq.mid_lengths[-2:].tolist() == [10.5, 11.5]


@pytest.mark.parametrize("none", [None, False])
def test_lfq_create_no_plus_group(none) -> None:
    lfq = lfq_create(LENGTHS, DATES, plus_group=none)
    assert lfq.n_lengths == 14


def test_lfq_create_missing_values_are_dropped() -> None:
    lfq = lfq_create(
        [10.2, np.nan, 0.0, 11.7, 12.4],
        [
            dt.date(2024, 1, 10),
            dt.date(2024, 1, 10),
            dt.date(2024, 1, 10),
            None,
            np.datetime64("NaT", "D"),
        ],
    )
    assert lfq.catch.sum() == 1
    assert lfq.n_samples == 1


def test_lfq_create_from_pandas_columns() -> None:
    frame = pd.DataFrame(
        {"len": LENGTHS, "day": pd.to_datetime(DATES), "n": [1.0, 2.0, np.nan, 4.0]}
    )
    frame.loc[1, "day"] = pd.NaT
    lfq = lfq_create(frame["len"], frame["day"], frame["n"])
    np.testing.assert_array_equal(lfq.catch.sum(axis=0), [1, 4])  # a missing frequency is 0


def test_lfq_create_only_missing_dates() -> None:
    with pytest.raises(ParrotfishError, match="no measurements left"):
        lfq_create([1.0, 2.0], [None, None])


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"length_unit": "inch"}, 'length_unit must be "cm", "mm" or "m", got "inch"'),
        ({"plus_group": True}, "plus_group=True, which asks for the plus group"),
        ({"plus_group": "12.5"}, "plus_group must be a mid-length, None or False"),
        ({"plus_group": 12.0}, "the plus group 12 is not one of the mid-lengths"),
        ({"bin_size": 0}, "bin_size must be finite and positive, got 0"),
        ({"lmin": 11}, r"the sample of 2024-01-10 has a length of 10.2, below Lmin \(11\)"),
        ({"lmin": np.nan}, "Lmin must be a finite number"),
        ({"frequencies": [1, 2, 3]}, "4 lengths, 4 dates and 3 frequencies"),
        ({"frequencies": [1, -2, 3, 4]}, "the frequency of measurement 2 is -2"),
        ({"dates": DATES[:3]}, "4 lengths, 3 dates"),
        ({"dates": ["2024-01-10T12:00"] * 4}, "dates must be whole days, without a time of day"),
        ({"dates": ["10/01/2024"] * 4}, "dates must be dates"),
        ({"lengths": [[1.0]] * 4}, "lengths must have 1 dimension, got 2"),
    ],
)
def test_lfq_create_errors(kwargs, message) -> None:
    args = {"lengths": LENGTHS, "dates": DATES, **kwargs}
    with pytest.raises(ParrotfishError, match=message):
        lfq_create(**args)


def test_lfq_create_options_are_keyword_only() -> None:
    with pytest.raises(TypeError):
        lfq_create(LENGTHS, DATES, None, 2.0)  # type: ignore[misc]


# ---- read_measurements_csv ------------------------------------------------------------------


def test_read_measurements_csv(tmp_path) -> None:
    path = tmp_path / "m.csv"
    path.write_text(CSV)
    for source in (path, str(path), io.StringIO(CSV), io.BytesIO(CSV.encode())):
        m: Measurements = read_measurements_csv(source)
        assert set(m) == {"lengths", "dates", "frequencies"}
        np.testing.assert_array_equal(m["lengths"], [10.2, 11.7, np.nan, 10.9, 12.4])
        assert m["dates"].dtype == np.dtype("datetime64[D]")
        assert np.isnat(m["dates"]).tolist() == [False, False, False, True, False]
        assert m["frequencies"] is not None
        np.testing.assert_array_equal(m["frequencies"], [2, 1, 1, 3, np.nan])
    from_text = parrotfish.read_measurements_csv_text(CSV)
    np.testing.assert_array_equal(from_text["lengths"], m["lengths"])
    lfq = lfq_create(**m)
    np.testing.assert_array_equal(lfq.catch.sum(axis=0), [3, 0])


def test_read_measurements_csv_without_frequencies() -> None:
    m = parrotfish.read_measurements_csv_text("length,date\n10.5,2024-01-10\n")
    assert m["frequencies"] is None
    assert lfq_create(**m).catch.sum() == 1


@pytest.mark.parametrize(
    ("text", "message"),
    [
        ("date,len\n2024-01-10,1\n", "CSV line 1: the header has no column named 'length'"),
        ("date,length\n10/01/2024,1\n", "CSV line 2"),
        ("date,length\n2024-01-10,one\n", "CSV line 2"),
        ("date,length\r\n2024-01-10,1\r\n2024-01-10,one\r\n", "CSV line 3: 'one'"),
        ("date,length\n2024-01-10,1\n\n2024-01-10\n", "CSV line 4: 1 cells"),
    ],
)
def test_read_measurements_csv_errors(text, message) -> None:
    with pytest.raises(ParrotfishError, match=message):
        parrotfish.read_measurements_csv_text(text)


def test_read_measurements_csv_missing_file(tmp_path) -> None:
    with pytest.raises(FileNotFoundError):
        read_measurements_csv(tmp_path / "none.csv")


# ---- lfq_modify -----------------------------------------------------------------------------


def test_lfq_modify_defaults_change_nothing() -> None:
    lfq = mock()
    out = lfq_modify(lfq)
    np.testing.assert_array_equal(out.mid_lengths, lfq.mid_lengths)
    np.testing.assert_array_equal(out.dates, lfq.dates)
    np.testing.assert_array_equal(out.catch, lfq.catch)


def test_lfq_modify_options() -> None:
    out = lfq_modify(mock(), bin_size=2)
    np.testing.assert_array_equal(out.mid_lengths, [11.0, 13.0])
    np.testing.assert_array_equal(out.catch, [[4, 2, 3], [2, 6, 4]])
    out = lfq_modify(mock(), aggregate="year")
    np.testing.assert_array_equal(out.dates, np.array(["2024-01-01", "2025-01-01"], "M8[D]"))
    np.testing.assert_array_equal(out.catch[:, 0], [1, 5, 7, 1])
    out = lfq_modify(mock(), plus_group=12.5)
    np.testing.assert_array_equal(out.catch[-1], [2, 6, 4])
    out = lfq_modify(mock(), min_date=dt.date(2024, 2, 1), max_date="2024-12-31")
    np.testing.assert_array_equal(out.dates, np.array(["2024-02-15"], "M8[D]"))
    out = lfq_modify(mock(), lmin=11, lmax=np.float64(12.5))
    np.testing.assert_array_equal(out.mid_lengths, [11.5, 12.5])


@pytest.mark.parametrize("years", [2025, [2025], (2025,), np.array([2025]), [np.int64(2025)]])
def test_lfq_modify_years(years) -> None:
    out = lfq_modify(mock(), years=years)
    np.testing.assert_array_equal(out.dates, np.array(["2025-01-15"], "M8[D]"))


@pytest.mark.parametrize("none", [None, []])
def test_lfq_modify_no_years_keeps_all(none) -> None:
    assert lfq_modify(mock(), years=none).n_samples == 3


def test_lfq_modify_nan_is_r_na() -> None:
    assert lfq_modify(mock(), bin_size=np.nan, lmin=np.nan).n_lengths == 4


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"aggregate": "week"}, 'aggregate has to be either NA, "year", "quarter", or "month"'),
        ({"plus_group": True}, "plus_group=True"),
        ({"plus_group": 12.0}, "the plus group 12 is not one of the mid-lengths"),
        ({"years": "2025"}, "years must be a year or a sequence of years"),
        ({"years": [2025.5]}, "years must be a year or a sequence of years"),
        ({"min_date": "2024-02"}, "min_date must be whole days"),
        ({"bin_size": 0.5}, "bin_size 0.5 is smaller than the width of the length classes"),
        ({"years": [1990]}, "the subsets leave 4 length classes and 0 samples"),
    ],
)
def test_lfq_modify_errors(kwargs, message) -> None:
    with pytest.raises(ParrotfishError, match=message):
        lfq_modify(mock(), **kwargs)


def test_lfq_modify_options_are_keyword_only() -> None:
    with pytest.raises(TypeError):
        lfq_modify(mock(), 2.0)  # type: ignore[misc]


def test_lfq_modify_leaves_its_input_alone() -> None:
    lfq = mock()
    lfq_modify(lfq, bin_size=2, aggregate="year", plus_group=13)
    assert lfq.n_lengths == 4
    assert lfq.n_samples == 3
