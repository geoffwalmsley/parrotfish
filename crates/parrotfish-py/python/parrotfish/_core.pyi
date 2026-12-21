# Types of the native module parrotfish._core (crates/parrotfish-py/src/*.rs, whose doc
# comments are the docstrings). Keep in step with the Rust.

import os
from collections.abc import Callable, Mapping, Sequence
from datetime import date
from typing import IO, Any, Literal, final, overload

import numpy as np
import numpy.typing as npt

from parrotfish.boot import BootUniSummary
from parrotfish.elefan import (
    BootProgress,
    BootSummary,
    CurveFit,
    GaBoot,
    GaFit,
    GaProgress,
    Restructured,
    RsaFit,
    RsaProgress,
    SaBoot,
    SaBootProgress,
    SaFit,
    SaProgress,
)
from parrotfish.lfq import Measurements
from parrotfish.mortality import (
    CatchCurve,
    CatchCurveBoot,
    MEstimates,
    MStochThen,
    PowellWetherall,
    SizeDependentM,
    ZBevertonHolt,
    ZBevertonHoltAge,
    ZCpueMatrix,
    ZCpueZ,
)
from parrotfish.prediction import (
    PredictModBoot,
    PredictModThompBell,
    PredictModYpr,
    StockParam,
    YprParam,
)
from parrotfish.production import ProdMod
from parrotfish.selectivity import Select, SelectGillnet, SelectivityList, SelectTrawlNet
from parrotfish.vpa import Raised, Vpa, VpaBoot, VpaPar

__all__ = [
    "LfqData",
    "ParrotfishError",
    "__version__",
    "age_at_length",
    "boot_summary",
    "boot_uni_summary",
    "catch_curve",
    "catch_curve_age",
    "catch_curve_boot",
    "fit_curves",
    "fit_ga",
    "fit_ga_boot",
    "fit_rsa",
    "fit_sa",
    "fit_sa_boot",
    "grid",
    "lfq_create",
    "lfq_modify",
    "lfq_raise",
    "lfq_resample",
    "m_empirical",
    "m_stoch_then",
    "powell_wetherall",
    "predict_mod_boot",
    "predict_mod_thomp_bell",
    "predict_mod_ypr",
    "prod_mod",
    "read_measurements_csv",
    "read_measurements_csv_text",
    "restructure",
    "select",
    "select_ogive",
    "vbgf",
    "vpa_age",
    "vpa_boot",
    "vpa_length",
    "z_beverton_holt",
    "z_beverton_holt_age",
    "z_cpue",
]

__version__: str

class ParrotfishError(ValueError): ...

@final
class LfqData:
    def __new__(
        cls, mid_lengths: npt.ArrayLike, dates: npt.ArrayLike, catch: npt.ArrayLike
    ) -> LfqData: ...
    @classmethod
    def from_csv(cls, source: str | os.PathLike[str] | IO[str] | IO[bytes]) -> LfqData: ...
    @classmethod
    def from_csv_text(cls, text: str) -> LfqData: ...
    @classmethod
    def from_pandas(cls, frame: Any) -> LfqData: ...
    @property
    def mid_lengths(self) -> npt.NDArray[np.float64]: ...
    @property
    def dates(self) -> npt.NDArray[np.datetime64]: ...
    @property
    def catch(self) -> npt.NDArray[np.float64]: ...
    @property
    def n_lengths(self) -> int: ...
    @property
    def n_samples(self) -> int: ...

def lfq_create(
    lengths: npt.ArrayLike,
    dates: npt.ArrayLike,
    frequencies: npt.ArrayLike | None = None,
    *,
    bin_size: float = 1.0,
    lmin: float = 0.0,
    length_unit: Literal["cm", "mm", "m"] = "cm",
    plus_group: float | Literal[False] | None = None,
    aggregate_dates: bool = False,
) -> LfqData: ...
def lfq_modify(
    lfq: LfqData,
    *,
    bin_size: float | None = None,
    aggregate: Literal["year", "quarter", "month"] | None = None,
    plus_group: float | Literal[False] | None = None,
    min_date: date | str | np.datetime64 | None = None,
    max_date: date | str | np.datetime64 | None = None,
    years: int | Sequence[int] | None = None,
    lmin: float | None = None,
    lmax: float | None = None,
) -> LfqData: ...
def read_measurements_csv(source: str | os.PathLike[str] | IO[str] | IO[bytes]) -> Measurements: ...
def read_measurements_csv_text(text: str) -> Measurements: ...
def vbgf(param: Mapping[str, float | None], t: npt.ArrayLike) -> npt.NDArray[np.float64]: ...
def age_at_length(
    param: Mapping[str, float | None], L: npt.ArrayLike
) -> npt.NDArray[np.float64]: ...
def m_empirical(
    method: str | Sequence[str],
    *,
    Linf: float | None = None,
    Winf: float | None = None,
    K_l: float | None = None,
    K_w: float | None = None,
    temp: float | None = None,
    tmax: float | None = None,
    tm50: float | None = None,
    GSI: float | None = None,
    Wdry: float | None = None,
    Wwet: float | None = None,
    Bl: npt.ArrayLike | None = None,
    schooling: bool = False,
) -> MEstimates | SizeDependentM: ...
def catch_curve(
    data: LfqData | Mapping[str, Any],
    par: Mapping[str, float | None],
    *,
    M: float | None = None,
    catch_columns: int | Sequence[int] | None = None,
    cumulative: bool = False,
    calc_ogive: bool = False,
    reg_int: tuple[int, int] | Sequence[tuple[int, int]] | npt.ArrayLike | None = None,
    auto: bool = False,
    bin_size: float | None = None,
) -> CatchCurve: ...
def catch_curve_age(
    data: Mapping[str, Any],
    *,
    M: float | None = None,
    catch_columns: int | Sequence[int] | None = None,
    cumulative: bool = False,
    calc_ogive: bool = False,
    reg_int: tuple[int, int] | Sequence[tuple[int, int]] | npt.ArrayLike | None = None,
    auto: bool = False,
    bin_size: float | None = None,
) -> CatchCurve: ...
def restructure(lfq: LfqData, ma: int = 5, addl_sqrt: bool = False) -> Restructured: ...
def fit_curves(
    lfq: LfqData,
    par: Mapping[str, float | None] | None = None,
    *,
    agemax: float | None = None,
    flagging_out: bool = True,
    ma: int = 5,
    addl_sqrt: bool = False,
) -> CurveFit: ...
def fit_ga(
    lfq: LfqData,
    *,
    seasonalised: bool = False,
    low_par: Mapping[str, float | None] | None = None,
    up_par: Mapping[str, float | None] | None = None,
    pop_size: int = 100,
    maxiter: int = 200,
    run: int = 50,
    pmutation: float = 0.1,
    pcrossover: float = 0.8,
    elitism: int | None = None,
    ma: int = 5,
    addl_sqrt: bool = False,
    agemax: float | None = None,
    flagging_out: bool = True,
    seed: int | None = None,
    progress: Callable[[GaProgress], object] | None = None,
) -> GaFit: ...
def grid(
    from_: float, to: float, length_out: int, *, log: bool = False
) -> npt.NDArray[np.float64]: ...
def fit_rsa(
    lfq: LfqData,
    *,
    linf_fix: float | None = None,
    linf_range: npt.ArrayLike | None = None,
    k_range: npt.ArrayLike | None = None,
    C: float = 0.0,
    ts: float = 0.0,
    ma: int = 5,
    addl_sqrt: bool = False,
    agemax: float | None = None,
    flagging_out: bool = True,
    method: Literal["optimise", "cross"] = "optimise",
    cross_date: date | str | np.datetime64 | None = None,
    cross_mid_length: float | None = None,
    cross_max: bool = False,
    progress: Callable[[RsaProgress], object] | None = None,
) -> RsaFit: ...
def fit_sa(
    lfq: LfqData,
    *,
    seasonalised: bool = False,
    init_par: Mapping[str, float | None] | None = ...,
    low_par: Mapping[str, float | None] | None = None,
    up_par: Mapping[str, float | None] | None = None,
    sa_time: float | None = 60.0,
    maxit: int | None = None,
    nb_stop_improvement: int | None = None,
    sa_temp: float = 1e5,
    ma: int = 5,
    addl_sqrt: bool = False,
    agemax: float | None = None,
    flagging_out: bool = True,
    seed: int = 100377,
    progress: Callable[[SaProgress], object] | None = None,
) -> SaFit: ...
def fit_ga_boot(
    lfq: LfqData,
    *,
    seasonalised: bool = False,
    low_par: Mapping[str, float | None] | None = None,
    up_par: Mapping[str, float | None] | None = None,
    pop_size: int = 60,
    maxiter: int = 50,
    run: int = 10,
    pmutation: float = 0.2,
    pcrossover: float = 0.8,
    elitism: int | None = None,
    ma: int = 5,
    addl_sqrt: bool = False,
    agemax: float | None = None,
    flagging_out: bool = True,
    nresamp: int = 200,
    bin_size: float | None = None,
    seed: int | None = None,
    progress: Callable[[BootProgress], object] | None = None,
) -> GaBoot: ...
def fit_sa_boot(
    lfq: LfqData,
    *,
    seasonalised: bool = False,
    init_par: Mapping[str, float | None] | None = ...,
    low_par: Mapping[str, float | None] | None = None,
    up_par: Mapping[str, float | None] | None = None,
    nresamp: int = 200,
    sa_time: float | None = 60.0,
    sa_temp: float = 1e5,
    maxit: int | None = None,
    ma: int = 5,
    addl_sqrt: bool = False,
    agemax: float | None = None,
    flagging_out: bool = True,
    seed: int | None = None,
    progress: Callable[[SaBootProgress], object] | None = None,
) -> SaBoot: ...
def boot_summary(
    boot: Mapping[str, Any], *, ci: float = 95.0, agemax: float | None = None
) -> BootSummary: ...
def boot_uni_summary(x: npt.ArrayLike, ci: float = 95.0) -> BootUniSummary: ...
@overload
def lfq_resample(
    lfq: LfqData, *, samp_size: float | None = None, seed: int, boot: None = None
) -> LfqData: ...
@overload
def lfq_resample(
    lfq: LfqData, *, samp_size: float | None = None, seed: None = None, boot: Mapping[str, Any]
) -> list[LfqData]: ...
def catch_curve_boot(
    lfq: LfqData,
    boot: Mapping[str, Any],
    *,
    cumulative: bool = False,
    calc_ogive: bool = False,
    reg_int: tuple[int, int] | Sequence[int] | None = None,
    agerange: tuple[float, float] | Sequence[float] | None = None,
    nat_mort: str | npt.ArrayLike | None = None,
    robust_reg: bool = False,
    year_sel: int | Sequence[int] | None = None,
    year_combine: bool = False,
    bin_size: float | None = None,
    ci: float = 95.0,
) -> CatchCurveBoot: ...
def z_beverton_holt(
    data: LfqData | Mapping[str, Any],
    par: Mapping[str, float | None],
    *,
    Lprime_tprime: float,
    catch_columns: int | Sequence[int] | None = None,
) -> ZBevertonHolt: ...
def z_beverton_holt_age(
    data: Mapping[str, Any],
    *,
    Lprime_tprime: float,
    catch_columns: int | Sequence[int] | None = None,
) -> ZBevertonHoltAge: ...
def powell_wetherall(
    data: LfqData | Mapping[str, Any],
    *,
    reg_int: tuple[int, int] | Sequence[int] | npt.ArrayLike,
    catch_columns: int | Sequence[int] | None = None,
) -> PowellWetherall: ...
@overload
def z_cpue(
    cohort: Sequence[str],
    age: npt.ArrayLike | Sequence[str],
    cpue: npt.ArrayLike,
    *,
    method: Literal["standard"] = "standard",
    omit_age1: bool = False,
) -> ZCpueMatrix: ...
@overload
def z_cpue(
    cohort: Sequence[str],
    age: npt.ArrayLike | Sequence[str],
    cpue: npt.ArrayLike,
    *,
    method: Literal["Heincke", "RobsonChapman"],
    omit_age1: bool = False,
) -> ZCpueZ: ...
def m_stoch_then(
    boot: Mapping[str, Any],
    *,
    resid: bool = False,
    seed: int | None = None,
    ci: float = 95.0,
) -> MStochThen: ...
def select_ogive(
    s_list: SelectivityList | Mapping[str, Any], Lt: npt.ArrayLike, Lc: float | None = None
) -> npt.NDArray[np.float64]: ...
@overload
def select(
    mid_lengths: npt.ArrayLike | Sequence[str] | None,
    type: Literal["gillnet"],
    catch_per_net: npt.ArrayLike,
    mesh_sizes: npt.ArrayLike | None,
) -> SelectGillnet: ...
@overload
def select(
    mid_lengths: npt.ArrayLike | Sequence[str] | None,
    type: Literal["trawl_net"],
    catch_per_net: npt.ArrayLike,
    mesh_sizes: npt.ArrayLike | None,
) -> SelectTrawlNet: ...
@overload
def select(
    mid_lengths: npt.ArrayLike | Sequence[str] | None,
    type: str | None,
    catch_per_net: npt.ArrayLike,
    mesh_sizes: npt.ArrayLike | None,
) -> Select: ...
def prod_mod(
    year: npt.ArrayLike,
    Y: npt.ArrayLike,
    f: npt.ArrayLike | None = None,
    CPUE: npt.ArrayLike | None = None,
) -> ProdMod: ...
def predict_mod_ypr(
    param: YprParam | Mapping[str, Any],
    *,
    FM_change: float | npt.ArrayLike | None = None,
    E_change: float | npt.ArrayLike | None = None,
    FM_relative: bool = False,
    Lc_change: float | npt.ArrayLike | None = None,
    tc_change: float | npt.ArrayLike | None = None,
    s_list: SelectivityList | Mapping[str, Any] | None = None,
    curr_E: float | None = None,
    curr_Lc: float | None = None,
    Lmin: float | None = None,
    Lincr: float | None = None,
    LW_unit: Literal["kg", "g"] = "kg",
) -> PredictModYpr: ...
def predict_mod_thomp_bell(
    param: StockParam | Mapping[str, Any],
    *,
    FM_change: float | npt.ArrayLike | None = None,
    E_change: float | npt.ArrayLike | None = None,
    FM_relative: bool = False,
    Lc_change: float | npt.ArrayLike | None = None,
    tc_change: float | npt.ArrayLike | None = None,
    s_list: SelectivityList | Mapping[str, Any] | None = None,
    stock_size_1: float | None = None,
    age_unit: Literal["year", "month"] = "year",
    curr_E: float | None = None,
    curr_Lc: float | None = None,
    plus_group: int | None = None,
    LW_unit: Literal["kg", "g"] = "kg",
) -> PredictModThompBell: ...
def predict_mod_boot(
    lfq: LfqData,
    boot: Mapping[str, Any],
    *,
    type: Literal["ypr", "ThompBell"],
    FM_change: float | npt.ArrayLike | None = None,
    nat_mort: str | npt.ArrayLike | None = None,
    boot_sel: Literal["catchCurve", "VPA"] = "catchCurve",
    a: float | None = None,
    b: float | None = None,
    Lmat: float | None = None,
    wmat: float | None = None,
    Lr: float | None = None,
    tr: float | None = None,
    stock_size_1: float | None = None,
    age_unit: Literal["year", "month"] = "year",
    plus_group: int | None = None,
    LW_unit: Literal["kg", "g"] = "kg",
    bin_size: float | None = None,
    ci: float = 95.0,
) -> PredictModBoot: ...
def vpa_age(
    data: Mapping[str, Any],
    par: VpaPar | Mapping[str, Any],
    *,
    catch_columns: int | Sequence[int] | None = None,
    catch_unit: str | None = None,
    catch_cor_fac: float | None = None,
    terminal_F: float | None = None,
    terminal_E: float | None = None,
    analysis_type: Literal["VPA", "CA"] = "VPA",
    algorithm: Literal["new", "old"] = "new",
    plus_group: bool = True,
    LW_unit: Literal["kg", "g"] = "kg",
    landings: float | npt.ArrayLike | Mapping[Any, float] | None = None,
    sample_weight: float | npt.ArrayLike | Mapping[Any, float] | None = None,
    raise_by: Literal["sample", "year"] = "sample",
) -> Vpa: ...
def vpa_length(
    data: LfqData | Mapping[str, Any],
    par: VpaPar | Mapping[str, Any],
    *,
    catch_columns: int | Sequence[int] | None = None,
    catch_unit: str | None = None,
    catch_cor_fac: float | None = None,
    terminal_F: float | None = None,
    terminal_E: float | None = None,
    analysis_type: Literal["VPA", "CA"] = "VPA",
    algorithm: Literal["new", "old"] = "new",
    plus_group: bool = True,
    LW_unit: Literal["kg", "g"] = "kg",
    landings: float | npt.ArrayLike | Mapping[Any, float] | None = None,
    sample_weight: float | npt.ArrayLike | Mapping[Any, float] | None = None,
    raise_by: Literal["sample", "year"] = "sample",
) -> Vpa: ...
def vpa_boot(
    lfq: LfqData,
    boot: Mapping[str, Any],
    *,
    nat_mort: str | npt.ArrayLike | None = None,
    fm: npt.ArrayLike | None = None,
    a: float | None = None,
    b: float | None = None,
    catch_unit: str | None = None,
    catch_cor_fac: float | npt.ArrayLike | None = None,
    LW_unit: Literal["kg", "g"] = "kg",
    landings: float | npt.ArrayLike | Mapping[Any, float] | None = None,
    sample_weight: float | npt.ArrayLike | Mapping[Any, float] | None = None,
    raise_by: Literal["sample", "year"] = "sample",
    analysis_type: Literal["VPA", "CA"] = "VPA",
    algorithm: Literal["new", "old"] = "new",
    year_sel: int | Sequence[int] | None = None,
    year_combine: bool = False,
    bin_size: float | None = None,
    ci: float = 95.0,
) -> VpaBoot: ...
def lfq_raise(
    data: LfqData | Mapping[str, Any],
    landings: float | npt.ArrayLike | Mapping[Any, float],
    *,
    sample_weight: float | npt.ArrayLike | Mapping[Any, float] | None = None,
    by: Literal["sample", "year"] = "sample",
    a: float | None = None,
    b: float | None = None,
    LW_unit: Literal["kg", "g"] = "kg",
) -> Raised: ...
