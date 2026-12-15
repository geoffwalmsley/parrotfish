"""The arguments, defaults, results and errors of parrotfish.selectivity.

R parity is in test_parity_selectivity.py; these test the conversions.
"""

import math

import numpy as np
import pytest

import parrotfish
from parrotfish import ParrotfishError
from parrotfish.selectivity import select_ogive

TRAWL = {"selec_type": "trawl_ogive", "L50": 30.0, "L75": 35.0}


def test_names_are_in_the_module() -> None:
    assert parrotfish.selectivity.select_ogive is select_ogive


def test_select_ogive_trawl_ogive() -> None:
    sel = select_ogive(TRAWL, [25, 30, 35])
    assert sel.dtype == np.float64
    assert sel.tolist() == pytest.approx([0.25, 0.5, 0.75])
    # a new Lc moves L50 and L75 by Lc / L50
    assert select_ogive(TRAWL, [40, 35 * 40 / 30], Lc=40).tolist() == pytest.approx([0.5, 0.75])
    # None and NaN are R's default NA
    assert select_ogive(TRAWL, [30], Lc=None).tolist() == select_ogive(TRAWL, [30]).tolist()
    assert select_ogive(TRAWL, [30], Lc=math.nan).tolist() == [0.5]
    # a number is one length, an array any number
    assert select_ogive(TRAWL, 30).tolist() == [0.5]
    assert select_ogive(TRAWL, np.array([], dtype=np.float64)).tolist() == []


def test_select_ogive_knife_edge_and_gillnets() -> None:
    knife = {"selec_type": "knife_edge", "L50": 30.0}
    assert select_ogive(knife, [29, 30, 31, math.nan]).tolist() == [0, 1, 1, 0]
    assert select_ogive({"selec_type": "knife_edge", "Lc": 20.0}, [19, 20]).tolist() == [0, 1]
    assert select_ogive(knife, [29, 30, 31], Lc=31).tolist() == [0, 0, 1]
    gill = {
        "selec_type": "lognormal",
        "mesh_sizes": [60, 80],
        "select_p1": 2.7977,
        "select_p2": 0.1175,
        "tc": 5,
    }
    sel = select_ogive(gill, [10, 20, 30])
    assert sel.shape == (3,)
    assert select_ogive(gill, [10, 20, 30], Lc=40).tolist() == sel.tolist()
    normal = {"selec_type": "normal_fixed", "mesh_sizes": 60, "select_p1": 0.2, "select_p2": 1.5}
    assert select_ogive(normal, [12]).tolist() == [1.0]


def test_select_ogive_stops_as_r_and_rejects_missing_parameters() -> None:
    with pytest.raises(ParrotfishError, match=r"^foo not recognised, possible curve types are"):
        select_ogive({"selec_type": "foo"}, [1, 2])
    with pytest.raises(ParrotfishError, match="trawl_ogive selection curve needs L75"):
        select_ogive({"selec_type": "trawl_ogive", "L50": 30, "L75": None}, [1, 2])
    with pytest.raises(ParrotfishError, match="knife_edge selection curve needs"):
        select_ogive({"selec_type": "knife_edge"}, [1, 2])
    with pytest.raises(ParrotfishError, match="s_list needs selec_type"):
        select_ogive({"L50": 30}, [1, 2])
    with pytest.raises(ParrotfishError, match="unknown key 'selecType'"):
        select_ogive({"selecType": "knife_edge", "L50": 30}, [1, 2])
    with pytest.raises(ParrotfishError, match="L50 must be a number"):
        select_ogive({"selec_type": "knife_edge", "L50": "30"}, [1, 2])
    with pytest.raises(ParrotfishError, match="selec_type must be a string"):
        select_ogive({"selec_type": 1}, [1, 2])
    with pytest.raises(TypeError, match="s_list must be a dict"):
        select_ogive(["knife_edge"], [1, 2])  # type: ignore[arg-type]
    with pytest.raises(ParrotfishError, match="Lt must be a number or have 1 dimension"):
        select_ogive(TRAWL, [[1, 2], [3, 4]])
