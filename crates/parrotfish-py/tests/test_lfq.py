"""parrotfish.LfqData: conversions from and to Python and numpy, and the errors."""

import datetime as dt
import io
import pickle
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

import parrotfish
from parrotfish import LfqData, ParrotfishError

MOCK = Path(__file__).resolve().parents[3] / "reference" / "input" / "mock.csv"
LENGTHS = [10.5, 11.5, 12.5]
DATES = ["2024-01-15", "2024-02-15"]
CATCH = [[1.0, 0.0], [3.0, 2.0], [2.0, 5.0]]
DAYS = np.array(DATES, dtype="datetime64[D]")


def lfq(mid_lengths=LENGTHS, dates=DATES, catch=CATCH) -> LfqData:
    return LfqData(mid_lengths, dates, catch)


# ---- dates ----------------------------------------------------------------------------------


@pytest.mark.parametrize(
    "dates",
    [
        pytest.param(DATES, id="iso strings"),
        pytest.param([dt.date(2024, 1, 15), dt.date(2024, 2, 15)], id="datetime.date"),
        pytest.param([dt.datetime(2024, 1, 15), dt.datetime(2024, 2, 15)], id="midnight"),
        pytest.param(DAYS, id="datetime64[D]"),
        pytest.param(DAYS.astype("datetime64[ns]"), id="datetime64[ns]"),
        pytest.param(np.array(["2024-01-15T00:00", "2024-02-15T00:00"]), id="iso at midnight"),
        pytest.param(list(DAYS), id="datetime64 scalars"),
        pytest.param(pd.DatetimeIndex(DATES), id="DatetimeIndex"),
        pytest.param([pd.Timestamp(d) for d in DATES], id="Timestamps"),
        pytest.param(tuple(DATES), id="tuple"),
    ],
)
def test_dates_in_any_form_numpy_reads(dates) -> None:
    out = lfq(dates=dates).dates
    assert out.dtype == np.dtype("datetime64[D]")
    np.testing.assert_array_equal(out, DAYS)


def test_dates_need_not_be_ordered_or_unique() -> None:
    dates = ["2024-02-15", "2024-02-15"]
    np.testing.assert_array_equal(lfq(dates=dates).dates, np.array(dates, dtype="datetime64[D]"))


def test_dates_far_from_1970() -> None:
    dates = ["1900-03-01", "2400-02-29"]
    np.testing.assert_array_equal(lfq(dates=dates).dates, np.array(dates, dtype="datetime64[D]"))


@pytest.mark.parametrize(
    ("dates", "message"),
    [
        (["2024-01-15", "2024-02-15T12:00"], "without a time of day.*2024-02-15T12:00"),
        ([dt.datetime(2024, 1, 15, 6), dt.datetime(2024, 2, 15)], "without a time of day"),
        (np.array(["2024-01-15", "NaT"], dtype="datetime64[D]"), "not NaT; got NaT"),
        (["2024-01-15", None], "not NaT"),
        (["2024-01", "2024-02"], "whole days, but 2024-01 is not"),
        (["15/01/2024", "15/02/2024"], "must be dates"),
        ([1, 2], "must be dates"),
        ([DATES], "dates must have 1 dimension, got 2"),
    ],
)
def test_dates_that_are_not_whole_days_are_rejected(dates, message) -> None:
    with pytest.raises(ParrotfishError, match=message):
        lfq(dates=dates)


# ---- arrays ---------------------------------------------------------------------------------


def test_arrays_come_back_as_float64() -> None:
    data = lfq(mid_lengths=np.array([10, 11, 12]), catch=np.array(CATCH, dtype=np.int32))
    assert data.mid_lengths.dtype == np.float64
    assert data.catch.dtype == np.float64
    np.testing.assert_array_equal(data.mid_lengths, [10.0, 11.0, 12.0])
    np.testing.assert_array_equal(data.catch, CATCH)
    assert (data.n_lengths, data.n_samples) == (3, 2)


@pytest.mark.parametrize(
    "catch",
    [
        pytest.param(np.asfortranarray(CATCH), id="Fortran order"),
        pytest.param(np.array([[1.0, 9, 0], [3, 9, 2], [2, 9, 5]])[:, ::2], id="non-contiguous"),
        pytest.param(np.array(CATCH)[::-1][::-1], id="negative strides"),
        pytest.param(np.array(CATCH)[::-1, ::-1][::-1, ::-1], id="negative strides both"),
        pytest.param(np.array(CATCH, dtype=">f8"), id="big-endian"),
        pytest.param(np.array(CATCH).T.copy().T, id="transposed"),
    ],
)
def test_catch_in_any_memory_layout(catch) -> None:
    out = lfq(catch=catch).catch
    np.testing.assert_array_equal(out, CATCH)
    assert out.flags.c_contiguous


def test_mid_lengths_non_contiguous() -> None:
    lengths = np.array([10.5, 0, 11.5, 0, 12.5])[::2]
    np.testing.assert_array_equal(lfq(mid_lengths=lengths).mid_lengths, LENGTHS)


def test_nan_and_none_are_missing() -> None:
    data = lfq(catch=[[1.0, np.nan], [3.0, None], [2.0, 5.0]])
    assert np.isnan(data.catch[0, 1])
    assert np.isnan(data.catch[1, 1])
    assert data.catch[2, 1] == 5.0


def test_masked_values_are_missing() -> None:
    catch = np.ma.masked_array(np.array(CATCH, dtype=int), mask=[[0, 1], [0, 0], [0, 0]])
    out = lfq(catch=catch).catch
    assert type(out) is np.ndarray
    assert np.isnan(out[0, 1])
    assert out[1, 1] == 2.0


def test_properties_are_copies() -> None:
    data = lfq()
    data.catch[0, 0] = 99.0
    data.mid_lengths[0] = 99.0
    data.dates[0] = np.datetime64("2000-01-01")
    np.testing.assert_array_equal(data.catch, CATCH)
    np.testing.assert_array_equal(data.mid_lengths, LENGTHS)
    np.testing.assert_array_equal(data.dates, DAYS)


@pytest.mark.parametrize(
    ("kwargs", "message"),
    [
        ({"catch": [[1.0, 0.0], [3.0, 2.0]]}, "the catch matrix is 2 x 2, but there are 3 mid"),
        ({"catch": [1.0, 3.0, 2.0]}, "catch must have 2 dimensions, got 1"),
        ({"mid_lengths": [[10.5, 11.5, 12.5]]}, "mid_lengths must have 1 dimension, got 2"),
        ({"mid_lengths": [], "catch": np.zeros((0, 2))}, "at least one length class"),
        ({"dates": [], "catch": np.zeros((3, 0))}, "at least one length class and one sample"),
        ({"mid_lengths": [10.5, 10.5, 12.5]}, "strictly increasing, but length class 2 is 10.5"),
        ({"mid_lengths": [10.5, np.nan, 12.5]}, "length class 2 is NaN"),
        ({"catch": [[1.0, 0.0], [-3.0, 2.0], [2.0, 5.0]]}, "count for length 11.5 on 2024-01-15"),
        ({"catch": [[1.0, np.inf], [3.0, 2.0], [2.0, 5.0]]}, "is inf"),
        ({"catch": [["a", "b"], ["c", "d"], ["e", "f"]]}, "catch: could not convert"),
    ],
)
def test_invalid_data_raises(kwargs, message) -> None:
    with pytest.raises(ParrotfishError, match=message):
        lfq(**kwargs)


def test_parrotfish_error_is_a_value_error() -> None:
    assert issubclass(ParrotfishError, ValueError)
    assert ParrotfishError.__module__ == "parrotfish"
    assert parrotfish.ParrotfishError is ParrotfishError


# ---- CSV ------------------------------------------------------------------------------------


def test_from_csv_reads_paths_files_and_text() -> None:
    text = MOCK.read_text()
    reads = [
        LfqData.from_csv(MOCK),
        LfqData.from_csv(str(MOCK)),
        LfqData.from_csv(io.StringIO(text)),
        LfqData.from_csv(io.BytesIO(text.encode())),
        LfqData.from_csv_text(text),
    ]
    with MOCK.open() as f:
        reads.append(LfqData.from_csv(f))
    for data in reads:
        assert (data.n_lengths, data.n_samples) == (7, 3)
        np.testing.assert_array_equal(data.catch, reads[0].catch)
        np.testing.assert_array_equal(data.dates, reads[0].dates)
    assert np.isnan(reads[0].catch[0, 1])  # NA in mock.csv


def test_from_csv_errors() -> None:
    with pytest.raises(ParrotfishError, match="CSV line 1: '15/01/2024' is not a date"):
        LfqData.from_csv_text("length,15/01/2024\n10.5,1\n")
    with pytest.raises(ParrotfishError, match="CSV line 2: 'many' is not a number"):
        LfqData.from_csv_text("length,2024-01-15\n10.5,many\n")
    with pytest.raises(ParrotfishError, match="strictly increasing"):
        LfqData.from_csv_text("length,2024-01-15\n10.5,1\n10.5,2\n")
    with pytest.raises(FileNotFoundError):
        LfqData.from_csv(MOCK.with_name("no_such_file.csv"))


def test_from_csv_errors_give_the_files_line(tmp_path) -> None:
    # CRLF line ends and blank lines (#90), from a file read as bytes and from text
    path = tmp_path / "excel.csv"
    path.write_bytes(b"length,2024-01-15\r\n10.5,1\r\n\r\n11.5,x\r\n")
    with pytest.raises(ParrotfishError, match="CSV line 4: 'x' is not a number"):
        LfqData.from_csv(path)
    with pytest.raises(ParrotfishError, match="CSV line 4: 2 cells, but the header has 3"):
        LfqData.from_csv_text("length,2024-01-15,2024-02-15\n10.5,1,2\n\n11.5,1\n")


# ---- pandas ---------------------------------------------------------------------------------


def test_from_pandas() -> None:
    frame = pd.DataFrame(CATCH, index=LENGTHS, columns=pd.to_datetime(DATES))
    data = LfqData.from_pandas(frame)
    np.testing.assert_array_equal(data.mid_lengths, LENGTHS)
    np.testing.assert_array_equal(data.dates, DAYS)
    np.testing.assert_array_equal(data.catch, CATCH)


def test_from_pandas_nullable_and_string_columns() -> None:
    frame = pd.DataFrame(
        {DATES[0]: pd.array([1, None, 2], dtype="Int64"), DATES[1]: [0.0, 2.0, np.nan]},
        index=pd.Index(LENGTHS, name="length"),
    )
    catch = LfqData.from_pandas(frame).catch
    np.testing.assert_array_equal(np.isnan(catch), [[False, False], [True, False], [False, True]])


def test_from_pandas_needs_a_data_frame() -> None:
    with pytest.raises(TypeError, match="needs a pandas DataFrame, got list"):
        LfqData.from_pandas(CATCH)


# ---- the object -----------------------------------------------------------------------------


def test_repr() -> None:
    data = lfq(dates=["2024-02-15", "2024-01-15"])
    assert repr(data) == (
        "LfqData(3 length classes from 10.5 to 12.5, 2 samples from 2024-01-15 to 2024-02-15)"
    )


def test_pickles() -> None:
    data = LfqData.from_csv(MOCK)
    copy = pickle.loads(pickle.dumps(data))
    assert type(copy) is LfqData
    np.testing.assert_array_equal(copy.mid_lengths, data.mid_lengths)
    np.testing.assert_array_equal(copy.dates, data.dates)
    np.testing.assert_array_equal(copy.catch, data.catch)


def test_is_immutable() -> None:
    data = lfq()
    with pytest.raises(AttributeError):
        data.catch = np.zeros((3, 2))  # type: ignore[misc]
