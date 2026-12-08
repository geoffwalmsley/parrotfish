"""parrotfish.elefan.restructure: arguments, results and errors (R parity is in
test_parity_restructure.py)."""

import numpy as np
import pytest

import parrotfish
from parrotfish import LfqData, ParrotfishError
from parrotfish.elefan import restructure

MOCK_CSV = "length,2024-01-15,2024-02-15\n10.5,1,0\n11.5,4,2\n12.5,2,5\n13.5,0,3\n"


def test_defaults_are_tropfishr_s() -> None:
    lfq = LfqData.from_csv_text(MOCK_CSV)
    r = restructure(lfq)
    assert (r["ma"], r["addl_sqrt"]) == (5, False)
    assert set(r) == {"rcounts", "peaks_mat", "asp", "ma", "addl_sqrt"}
    assert r["rcounts"].shape == r["peaks_mat"].shape == (4, 2)
    assert isinstance(r["asp"], float)
    assert parrotfish.elefan.restructure is restructure


def test_arguments_by_position_and_keyword() -> None:
    lfq = LfqData.from_csv_text(MOCK_CSV)
    a = restructure(lfq, 3, True)
    b = restructure(lfq=lfq, ma=3, addl_sqrt=True)
    np.testing.assert_array_equal(a["rcounts"], b["rcounts"])
    assert (a["ma"], a["addl_sqrt"]) == (3, True)


def test_results_are_writable_arrays_the_caller_owns() -> None:
    lfq = LfqData.from_csv_text(MOCK_CSV)
    r = restructure(lfq, ma=3)
    r["rcounts"][0, 0] = 99.0
    assert restructure(lfq, ma=3)["rcounts"][0, 0] != 99.0


@pytest.mark.parametrize("ma", [0, 4, -3])
def test_ma_must_be_odd_and_positive(ma: int) -> None:
    lfq = LfqData.from_csv_text(MOCK_CSV)
    with pytest.raises(ParrotfishError, match=f"MA must be an odd integer of at least 1, got {ma}"):
        restructure(lfq, ma=ma)


def test_ma_must_be_an_integer() -> None:
    lfq = LfqData.from_csv_text(MOCK_CSV)
    with pytest.raises(TypeError):
        restructure(lfq, ma=3.0)  # type: ignore[arg-type]


def test_a_sample_of_zeros_stops_as_in_r() -> None:
    lfq = LfqData([10.5, 11.5], ["2024-01-15", "2024-02-15"], [[1.0, 0.0], [2.0, np.nan]])
    with pytest.raises(ParrotfishError, match=r"sample 2 \(date 2024-02-15\) contains only zeros"):
        restructure(lfq)


def test_lfq_must_be_lfq_data() -> None:
    with pytest.raises(TypeError):
        restructure([[1.0]])  # type: ignore[arg-type]
