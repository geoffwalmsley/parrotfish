"""parrotfish.growth.vbgf and age_at_length: arguments, defaults and errors.

R parity is in test_parity_vbgf.py; this tests what the binding converts.
"""

import math
from types import MappingProxyType

import numpy as np
import pytest

from parrotfish import LfqData, ParrotfishError
from parrotfish.elefan import fit_ga
from parrotfish.growth import VbgfPar, age_at_length, vbgf

PAR: VbgfPar = {"Linf": 80.0, "K": 0.5}


def closed_form(t: float, linf: float = 80.0, k: float = 0.5, t0: float = 0.0) -> float:
    return linf * (1 - math.exp(-k * (t - t0)))


def test_vbgf_defaults_are_r_s() -> None:
    t = [0.0, 1.0, 2.5]
    lt = vbgf(PAR, t)
    assert lt.dtype == np.float64
    np.testing.assert_allclose(lt, [closed_form(x) for x in t], rtol=1e-15)


def test_vbgf_parameters() -> None:
    np.testing.assert_allclose(
        vbgf({**PAR, "t0": -0.5}, [1.0]), [closed_form(1.0, t0=-0.5)], rtol=1e-15
    )
    # t_anchor replaces t0, as in R
    assert vbgf({**PAR, "t0": -0.5, "t_anchor": 0.25}, [1.0]) == vbgf({**PAR, "t0": 0.25}, [1.0])
    seasonal = vbgf({**PAR, "C": 0.75, "ts": 0.5}, [0.3, 0.8])
    assert not np.allclose(seasonal, vbgf(PAR, [0.3, 0.8]))
    assert vbgf({**PAR, "D": 0.5}, [-1.0])[0] > 0  # 1/D = 2: positive before t0


def test_none_leaves_a_parameter_out() -> None:
    assert vbgf({**PAR, "t0": None, "C": None}, [1.0]) == vbgf(PAR, [1.0])


def test_vbgf_takes_a_number_and_any_sequence() -> None:
    one = vbgf(PAR, 2.0)
    assert one.shape == (1,)
    for t in ([2.0], (2.0,), np.array([2.0], dtype=np.float32), np.float64(2.0), 2):
        np.testing.assert_array_equal(vbgf(PAR, t), one)


def test_vbgf_takes_any_mapping_and_numpy_numbers() -> None:
    par = MappingProxyType({"Linf": np.float64(80.0), "K": np.int64(1)})
    np.testing.assert_array_equal(vbgf(par, [1.0]), vbgf({"Linf": 80.0, "K": 1.0}, [1.0]))


def test_missing_ages_give_missing_lengths() -> None:
    lt = vbgf(PAR, [1.0, np.nan, np.inf])
    assert np.isfinite(lt[0])
    assert np.isnan(lt[1:]).all()


def test_the_par_of_an_elefan_fit_can_be_passed() -> None:
    lfq = LfqData.from_csv_text(
        "length,2024-01-15,2024-04-15\n10.5,1,0\n11.5,3,2\n12.5,2,5\n13.5,0,1\n"
    )
    fit = fit_ga(lfq, pop_size=10, maxiter=2, seed=1)
    lt = vbgf(fit["par"], [0.5, 1.0])  # with phiL, ignored
    expected = vbgf({k: v for k, v in fit["par"].items() if k != "phiL"}, [0.5, 1.0])
    np.testing.assert_array_equal(lt, expected)


def test_age_at_length() -> None:
    t = age_at_length(PAR, [40.0, 80.0, 90.0])
    assert t[0] == pytest.approx(-math.log(0.5) / 0.5, rel=1e-15)
    assert t[1] == np.inf
    assert np.isnan(t[2])
    assert age_at_length(PAR, 40.0).shape == (1,)
    seasonal = age_at_length({**PAR, "C": 0.3}, [10.0, 40.0])
    np.testing.assert_allclose(vbgf({**PAR, "C": 0.3}, seasonal), [10.0, 40.0], rtol=1e-3)


@pytest.mark.parametrize("f", [vbgf, age_at_length])
@pytest.mark.parametrize(
    ("param", "values", "message"),
    [
        ({"Linf": 80.0}, [1.0], "Please provide a K parameter in 'param'."),
        ({"Linf": 80.0, "K": None}, [1.0], "Please provide a K parameter in 'param'."),
        # R checks the first age or length before K, and K before Linf
        ({"Linf": 80.0}, [], "VBGF needs (ages|lengths)"),
        ({"Linf": 80.0}, [np.nan, 1.0], "VBGF needs (ages|lengths)"),
        ({}, [1.0], "Please provide a K parameter"),
        ({"K": 0.5}, [1.0], r"Linf is missing \(NaN\)"),
        ({"Linf": np.nan, "K": 0.5}, [1.0], r"Linf is missing \(NaN\)"),
        ({**PAR, "linf": 80.0}, [1.0], "param: unknown parameter 'linf'"),
        ({**PAR, "Winf": 4000.0}, [1.0], "param: Winf is not ported"),
        ({**PAR, "L0": 2.0}, [1.0], "param: L0 is not ported"),
        ({**PAR, "C": "0.5"}, [1.0], "param: C must be a number, got '0.5'"),
        ({**PAR, 1: 0.5}, [1.0], "param: keys must be strings, got 1"),
        (PAR, [[1.0]], "must be a number or have 1 dimension, got 2"),
    ],
)
def test_errors(f, param, values, message) -> None:
    with pytest.raises(ParrotfishError, match=message):
        f(param, values)


@pytest.mark.parametrize("f", [vbgf, age_at_length])
def test_param_must_be_a_mapping(f) -> None:
    with pytest.raises(TypeError, match="param must be a dict"):
        f([80.0, 0.5], [1.0])


def test_age_at_length_errors_of_the_lookup_table() -> None:
    with pytest.raises(ParrotfishError, match=r"C is missing \(NaN\)"):
        age_at_length({**PAR, "C": np.nan}, [1.0])
    with pytest.raises(ParrotfishError, match="lookup table of lengths is not sorted"):
        age_at_length({**PAR, "D": 0.5}, [1.0])
