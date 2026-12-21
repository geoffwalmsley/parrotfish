# Changelog

The versions of the `parrotfish` Python package and of the web app, which are released together.

## 0.1.0

The first release. It ports these functions of TropFishR (GitHub commit `f64e2c1`, 1.7.8), each
tested against R's own output:

- **Data:** `lfqCreate`, `lfqModify`, `lfqResample`.
- **Growth:** `VBGF`, `lfqRestructure`, `lfqFitCurves`, `ELEFAN`, `ELEFAN_GA`, `ELEFAN_SA`.
- **Mortality:** `M_empirical`, `MstochThen`, `catchCurve`, `Z_BevertonHolt`, `Z_CPUE`,
  `powell_wetherall`.
- **Selectivity:** `select_ogive`, `select`.
- **Stock and yield:** `VPA`, `lfqRaise`, `predict_mod`, `prod_mod`.
- **Bootstrap:** `ELEFAN_GA_boot`, `ELEFAN_SA_boot`, and `catchCurve`, `VPA` and `predict_mod`
  with `boot`.
