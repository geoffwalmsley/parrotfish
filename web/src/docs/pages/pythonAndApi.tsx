// Python, WebAssembly, and Rust APIs (/docs/python-and-api/).

import { Callout, Code, CodeBlock, DocTable, P, RName, SectionHeading } from "../components";
import type { DocPage } from "../types";

const SECTIONS = [
  { id: "install-python", title: "Install the Python package" },
  { id: "module-map", title: "TropFishR to parrotfish module map" },
  { id: "data-and-growth", title: "1. Data preparation and ELEFAN growth" },
  { id: "natural-mortality", title: "2. Natural mortality (M_empirical)" },
  { id: "total-mortality", title: "3. Total mortality and Powell-Wetherall" },
  { id: "selectivity", title: "4. Gear selectivity" },
  { id: "vpa-and-raising", title: "5. Raising landings and VPA" },
  { id: "prediction-and-production", title: "6. Yield per recruit, Thompson & Bell, production" },
  { id: "bootstrap", title: "7. Bootstrapped uncertainty" },
  { id: "wasm-and-rust", title: "JavaScript (WebAssembly) and Rust" },
] as const;

const INSTALL_CMD = `pip install parrotfish`;

const GROWTH_CODE = `import numpy as np
import parrotfish
from parrotfish.elefan import fit_curves, fit_ga, fit_rsa, fit_sa, grid, restructure
from parrotfish.growth import age_at_length, vbgf

# From individual fish measurements (long CSV: date,length[,frequency])
m = parrotfish.read_measurements_csv(
    "reference/output/lfqcreate/lfqcreate_example/measurements.csv"
)
lfq = parrotfish.lfq_create(
    **m, bin_size=0.5, length_unit="mm", aggregate_dates=True, plus_group=15.75
)
quarterly = parrotfish.lfq_modify(lfq, bin_size=2, aggregate="quarter")

# Or load a wide CSV / pandas DataFrame / numpy arrays
syn4 = parrotfish.LfqData.from_csv("reference/output/elefan_ga/elefan_ga_example/input.csv")
print(restructure(syn4, ma=11)["asp"])
print(vbgf({"Linf": 80, "K": 0.6, "t0": -0.1}, [1, 2, 3]))
print(age_at_length({"Linf": 80, "K": 0.6, "t0": -0.1}, [40, 60]))

# Fit with ELEFAN_GA (releases the GIL; Ctrl-C raises KeyboardInterrupt)
fit = fit_ga(
    syn4,
    seasonalised=True,
    low_par={"Linf": 70, "K": 0.25, "t_anchor": 0, "C": 0, "ts": 0},
    up_par={"Linf": 90, "K": 0.7, "t_anchor": 1, "C": 1, "ts": 1},
    pop_size=40, maxiter=50, run=20, ma=11, seed=1111,
    progress=lambda p: print(p["iter"], p["best_fitness"]),  # return False to stop
)
print(fit["Linf"], fit["K"], fit["Rn_max"])  # 75.54128182725051 0.589119498845828 0.4166137740137012
print(fit_curves(syn4, fit["par"], ma=11)["fESP"])

# ELEFAN grid (uses R's seq(), not numpy.linspace) and ELEFAN_SA
alba = parrotfish.LfqData.from_csv("reference/output/elefan/elefan_example_optimise/input.csv")
rsa = fit_rsa(alba, linf_range=grid(10, 20, 10), k_range=grid(0.1, 2, 20, log=True))
sa = fit_sa(
    syn4, seasonalised=True,
    init_par={"Linf": 75, "K": 0.5, "t_anchor": 0.5, "C": 0.5, "ts": 0.5},
    low_par={"Linf": 70, "K": 0.3, "t_anchor": 0, "C": 0, "ts": 0},
    up_par={"Linf": 90, "K": 0.7, "t_anchor": 1, "C": 1, "ts": 1},
    sa_time=None, maxit=200, ma=11,
)`;

const M_CODE = `from parrotfish.mortality import m_empirical

res = m_empirical(["Then_tmax", "Pauly_Linf"], Linf=80, K_l=0.5, temp=25, tmax=30)
print(res["names"])  # ['Pauly (1980) - Length Equation', 'Then (2015) - tmax']
print(res["M"])      # array([0.819, 0.217])

# With schooling=True, Pauly's M is multiplied by 0.8
pauly = m_empirical("Pauly_Linf", Linf=80, K_l=0.5, temp=25, schooling=True)

# Size-dependent natural mortality returns {"Bl": ..., "Ml": ...}
gislason = m_empirical("Gislason", Linf=80, K_l=0.5, Bl=[10, 20, 40, 60])`;

const Z_CODE = `import numpy as np
from parrotfish.mortality import (
    catch_curve, catch_curve_age, powell_wetherall, z_beverton_holt, z_cpue,
)

# synLFQ3: regression point indices count from 1, matching R
syn = "reference/output/catchcurve/catchcurve_synLFQ3_example/"
data = {
    "mid_lengths": np.loadtxt(syn + "midlengths.csv", skiprows=1),
    "catch": np.loadtxt(syn + "catch.csv", skiprows=1),
}
cc = catch_curve(data, {"Linf": 50, "K": 0.3, "t0": 0}, reg_int=(9, 21), calc_ogive=True)
print(cc["lines"][0]["Z"], cc["ogive"]["L50"])  # 0.9847515290181467 14.609524921188221

# Powell-Wetherall estimates Linf and Z/K
pw = powell_wetherall(data, reg_int=(10, 28))
print(pw["Linf_est"], pw["ZK"])  # 49.34457589781735 3.1825744780784366

# Beverton-Holt mean length Z (synLFQ2, second sample column)
syn2 = "reference/output/zbevertonholt/zbh_example_length/"
data2 = {
    "mid_lengths": np.loadtxt(syn2 + "midlengths.csv", skiprows=1),
    "catch": np.loadtxt(syn2 + "catch.csv", skiprows=1, delimiter=","),
}
print(z_beverton_holt(data2, {"Linf": 100, "K": 0.3}, Lprime_tprime=47.5, catch_columns=2))

# Age-based catch curve and CPUE by age
# catch_curve_age({"age": ages, "catch": catch}, reg_int=(3, 8))
cohort = ["1983S", "1982A", "1982S", "1981A", "1981S", "1980A"]
age, cpue = [0.64, 1.14, 1.64, 2.14, 2.64, 3.14], [182, 111, 67, 40, 24, 15]
print(z_cpue(cohort, age, cpue, method="Heincke"))  # {'Z': 0.5354233281799516}`;

const SELECT_CODE = `import numpy as np
from parrotfish.selectivity import select, select_ogive

# Evaluate theoretical gear retention at given lengths
print(select_ogive({"selec_type": "trawl_ogive", "L50": 30, "L75": 35}, [25, 30, 35]))
# [0.25 0.5  0.75]

# Fit covered codend experiment (bream, cover + codend mesh size 4)
bream = "reference/output/select/select_example_trawl/"
s = select(
    np.loadtxt(bream + "midlengths.csv", skiprows=1),
    "trawl_net",
    np.loadtxt(bream + "catch.csv", skiprows=1, delimiter=","),
    [0, 4],
)
print(s["L50"], s["SF"])  # 13.168332066241126 3.2920830165602815`;

const VPA_CODE = `import numpy as np
import parrotfish
from parrotfish.vpa import lfq_raise, vpa_age, vpa_length

# Length-based VPA (hake example; use analysis_type="CA" for Jones' cohort analysis)
hake = "reference/output/vpa/vpa_hake_vpa/"
data3 = {
    "mid_lengths": np.loadtxt(hake + "midlengths.csv", skiprows=1),
    "catch": np.loadtxt(hake + "catch.csv", skiprows=1),
}
v = vpa_length(
    data3, {"M": 0.28, "a": 1e-5, "b": 3, "Linf": 130, "K": 0.1},
    catch_unit="'000", terminal_E=0.5,
)
print(v["FM_calc"][:3], v["yieldTon"][0])

# Age-based VPA (whiting example; R's warnings come back in w["warnings"])
wh = "reference/output/vpa/vpa_whiting_vpa/"
ages = ["0", "1", "2", "3", "4", "5", "6", "7+"]
w = vpa_age(
    {"age": ages, "catch": np.loadtxt(wh + "catch.csv", skiprows=1, delimiter=",")},
    {"M": 0.2, "a": 0.00984, "b": 2.926}, catch_columns=1, terminal_E=0.5,
)

# Raise sampled catch to total landings in kg (by="sample" or by="year")
syn = "reference/output/vpa/vpa_landings_example/"
lfq7 = parrotfish.LfqData(
    np.loadtxt(syn + "midlengths.csv", skiprows=1),
    np.loadtxt(syn + "dates.csv", skiprows=1, dtype="datetime64[D]"),
    np.loadtxt(syn + "catch.csv", skiprows=1, delimiter=","),
)
raised = lfq_raise(lfq7, {2016: 240000}, by="year", a=0.015, b=3, LW_unit="g")
print(raised["raising"]["factor"])  # [1.96710084]`;

const PREDICT_CODE = `import numpy as np
from parrotfish.prediction import predict_mod_thomp_bell, predict_mod_ypr
from parrotfish.production import prod_mod

# Beverton & Holt yield per recruit (threadfin example)
threadfin = {"Winf": 286, "K": 0.37, "t0": -0.2, "M": 1.1, "tr": 0.4}
ypr = predict_mod_ypr(
    threadfin, FM_change=np.arange(0, 61) * 0.1, tc_change=[0.2, 0.4, 0.6, 0.8, 1.0]
)
print(ypr["df_Es"]["Fmax"], ypr["df_Es"]["F01"])  # [0.7 0.9 1.2 1.6 2.3] [0.6 0.7 0.9 1.2 1.6]

# Thompson & Bell returns branch="grid" (with Lc_change/tc_change) or "FM_change"
# tb = predict_mod_thomp_bell(stock_param, FM_change=np.arange(0, 1.55, 0.05))

# Surplus production models: Schaefer and Fox (trawl_fishery_Java example)
year, Y, f = np.loadtxt(
    "reference/output/prodmod/prodmod_example/vectors.csv",
    skiprows=1, delimiter=",", usecols=(0, 1, 2), unpack=True,
)
pm = prod_mod(year, Y, f=f)
print(pm["Schaefer_MSY"], pm["Fox_MSY"])  # 66.02075086850996 60.93882426962987`;

const BOOT_CODE = `import numpy as np
import parrotfish
from parrotfish.elefan import boot_summary, fit_ga_boot
from parrotfish.mortality import catch_curve_boot, m_stoch_then
from parrotfish.prediction import predict_mod_boot
from parrotfish.vpa import vpa_boot

alba = parrotfish.LfqData.from_csv("reference/output/elefan/elefan_example_optimise/input.csv")
boot = fit_ga_boot(
    alba,
    low_par={"Linf": 8, "K": 0.1, "t_anchor": 0},
    up_par={"Linf": 15, "K": 5, "t_anchor": 1},
    pop_size=30, maxiter=20, run=10, ma=7, nresamp=20, seed=1,
)
print(boot_summary(boot)["max_den"])     # mode of kernel density per parameter
print(m_stoch_then(boot)["median"])      # stochastic Then (2015) M per resample

cc = catch_curve_boot(alba, boot, year_combine=True, calc_ogive=True)
boot["boot_raw"]["M"] = np.full(20, 1.5)
cc_m = catch_curve_boot(alba, boot, year_combine=True, calc_ogive=True, nat_mort="M")
boot["boot_raw"].update(FM=cc_m["FM"], L50=cc_m["L50"], L75=cc_m["L75"])

v = vpa_boot(alba, boot, nat_mort="M", a=0.0001, b=3, year_combine=True)
p = predict_mod_boot(
    alba, boot, type="ThompBell", FM_change=np.arange(41) * 0.1,
    nat_mort="M", a=0.0001, b=3, Lmat=7, wmat=2,
)
print(p["median"]["Fmax"], p["median"]["SPR"])  # 1.9158316633266532 0.5795853164739151`;

const WASM_CODE = `import init, { LfqData, elefanGa, lfqFitCurves } from "parrotfish-wasm";
import { ElefanWorker } from "parrotfish-wasm/elefan-client.js";

await init();
const lfq = LfqData.fromCsv(csvText);
const options = {
  seasonalised: true,
  lowPar: { Linf: 70, K: 0.25, tAnchor: 0, C: 0, ts: 0 },
  upPar: { Linf: 90, K: 0.7, tAnchor: 1, C: 1, ts: 1 },
  popSize: 40, maxiter: 50, run: 20, ma: 11, seed: 1111,
};

// Direct call (camelCase mirrors Python API)
const fit = elefanGa(lfq, options);
console.log(fit.Linf, fit.K, fit.RnMax, lfqFitCurves(lfq, fit.par, { ma: 11 }).fESP);

// Or run off the main thread in a Web Worker with progress and Stop
const worker = new ElefanWorker(
  () => new Worker(new URL("parrotfish-wasm/elefan-worker.js", import.meta.url), { type: "module" }),
);
const stop = new AbortController();
const res = await worker.elefanGa(lfq, options, {
  onProgress: (p) => console.log(p.iter, p.bestFitness),
  stopSignal: stop.signal,
});`;

export const pythonAndApiPage: DocPage = {
  slug: "python-and-api",
  group: "Reference & code",
  navTitle: "Python, WASM & Rust APIs",
  title: "Python, WebAssembly, and Rust APIs",
  metaTitle: "Python, WebAssembly & Rust API — parrotfish documentation",
  description:
    "Examples for the parrotfish Python package, WebAssembly bindings, and Rust core: lfqCreate, lfqModify, ELEFAN, M_empirical, catchCurve, Z_BevertonHolt, Z_CPUE, powell_wetherall, select, VPA, lfqRaise, predict_mod, prod_mod, and bootstrap.",
  lead: "When you need to go past ELEFAN growth fitting (estimating mortality, gear selectivity, stock biomass, or yield reference points), use the parrotfish Python package, WebAssembly bindings, or Rust core crate. No R installation is required.",
  sections: SECTIONS,
  render: () => (
    <>
      <SectionHeading id="install-python">Install the Python package</SectionHeading>
      <P>
        Prebuilt wheels are published on PyPI for Python 3.10 and later on Linux, macOS, and
        Windows:
      </P>
      <CodeBlock lang="sh" label="Install parrotfish from PyPI" code={INSTALL_CMD} />
      <P>
        Invalid inputs and conditions where TropFishR calls <Code>stop()</Code> raise{" "}
        <Code>parrotfish.ParrotfishError</Code> (a subclass of <Code>ValueError</Code>). Column
        indices and regression point intervals (<Code>reg_int</Code>, <Code>catch_columns</Code>)
        count from <Code>1</Code>, matching R.
      </P>

      <SectionHeading id="module-map">TropFishR to parrotfish module map</SectionHeading>
      <DocTable
        caption="Python submodules and their corresponding TropFishR functions"
        headers={["Python module", "TropFishR functions", "Purpose"]}
        rows={[
          [
            <Code key="p1">parrotfish</Code>,
            <>
              <RName>lfqCreate</RName>, <RName>lfqModify</RName>, <RName>lfqResample</RName>
            </>,
            "Build LfqData from CSV, NumPy, pandas, or individual fish measurements; re-bin, subset, aggregate, and resample.",
          ],
          [
            <Code key="p2">parrotfish.growth</Code>,
            <RName key="r2">VBGF</RName>,
            "Evaluate length at age (vbgf) and age at length (age_at_length).",
          ],
          [
            <Code key="p3">parrotfish.elefan</Code>,
            <>
              <RName>lfqRestructure</RName>, <RName>lfqFitCurves</RName>, <RName>ELEFAN</RName>,{" "}
              <RName>ELEFAN_GA</RName>, <RName>ELEFAN_SA</RName>, <RName>ELEFAN_GA_boot</RName>,{" "}
              <RName>ELEFAN_SA_boot</RName>, <RName>bootSummary</RName>
            </>,
            "Restructure data, score curves, fit growth parameters, and bootstrap growth uncertainty.",
          ],
          [
            <Code key="p4">parrotfish.mortality</Code>,
            <>
              <RName>M_empirical</RName>, <RName>MstochThen</RName>, <RName>catchCurve</RName>,{" "}
              <RName>Z_BevertonHolt</RName>, <RName>Z_CPUE</RName>, <RName>powell_wetherall</RName>
            </>,
            "Natural mortality M, total mortality Z, fishing mortality F, and Powell-Wetherall Linf.",
          ],
          [
            <Code key="p5">parrotfish.selectivity</Code>,
            <>
              <RName>select_ogive</RName>, <RName>select</RName>
            </>,
            "Retention curves (knife-edge, trawl ogive, gillnet) and selectivity experiments.",
          ],
          [
            <Code key="p6">parrotfish.vpa</Code>,
            <>
              <RName>VPA</RName>, <RName>lfqRaise</RName>
            </>,
            "Raise sampled catch to landings; age- and length-based VPA and cohort analysis (plus bootstrap).",
          ],
          [
            <Code key="p7">parrotfish.prediction</Code>,
            <RName key="r7">predict_mod</RName>,
            "Beverton & Holt yield per recruit (ypr) and Thompson & Bell (ThompBell, plus bootstrap).",
          ],
          [
            <Code key="p8">parrotfish.production</Code>,
            <RName key="r8">prod_mod</RName>,
            "Schaefer and Fox equilibrium surplus production models (MSY, fMSY, virgin CPUE).",
          ],
          [
            <Code key="p9">parrotfish.boot</Code>,
            <RName key="r9">bootUniSummary</RName>,
            "Univariate kernel density mode, median, and confidence interval summary for resamples.",
          ],
        ]}
      />

      <SectionHeading id="data-and-growth">1. Data preparation and ELEFAN growth</SectionHeading>
      <P>
        All fitting functions release the Python GIL so Ctrl-C interrupts cleanly and other Python
        threads stay responsive. Pass an optional <Code>progress</Code> callback returning{" "}
        <Code>False</Code> to stop early. Note the examples below use paths inside the parrotfish
        repository&apos;s <Code>reference/output/</Code> folder.
      </P>
      <CodeBlock
        lang="python"
        label="Data preparation and ELEFAN growth in Python"
        code={GROWTH_CODE}
      />

      <SectionHeading id="natural-mortality">2. Natural mortality (M_empirical)</SectionHeading>
      <P>
        Instantaneous natural mortality (<Code>M</Code>, per year) covers deaths from predation,
        disease, and old age: everything except fishing. Because <Code>M</Code> is rarely measured
        directly, fisheries assessments typically estimate it from life-history traits using{" "}
        <Code>m_empirical</Code>, which ports all 12 formulas from TropFishR:
      </P>
      <DocTable
        caption="All 12 empirical natural mortality formulas in m_empirical"
        headers={["Method name", "Required inputs", "Notes"]}
        rows={[
          [
            <Code key="m1">Then_growth</Code>,
            <Code key="i1">Linf, K_l</Code>,
            "Recommended growth-based formula from Then et al. (2015) meta-analysis.",
          ],
          [
            <Code key="m2">Then_tmax</Code>,
            <Code key="i2">tmax</Code>,
            "Longevity-based formula from Then et al. (2015); often preferred when reliable max age exists.",
          ],
          [
            <Code key="m3">Pauly_Linf</Code>,
            <Code key="i3">Linf, K_l, temp</Code>,
            "Length equation (Pauly 1980). temp is mean annual surface water °C. Supports schooling=True (×0.8).",
          ],
          [
            <Code key="m4">Pauly_Winf</Code>,
            <Code key="i4">Winf, K_w, temp</Code>,
            "Weight equation (Pauly 1980). Winf in wet-weight grams. Supports schooling=True (×0.8).",
          ],
          [
            <Code key="m5">Hoenig</Code>,
            <Code key="i5">tmax</Code>,
            "Returns two rows: Hoenig (1983) Joint Equation and Fish Equation.",
          ],
          [
            <Code key="m6">Gislason</Code>,
            <Code key="i6">Linf, K_l, Bl</Code>,
            "Size-dependent M at body lengths Bl (cm). Returns dict with Bl and Ml arrays.",
          ],
          [
            <Code key="m7">AlversonCarney</Code>,
            <Code key="i7">K_l, tmax</Code>,
            "Alverson & Carney (1975) growth and longevity estimator.",
          ],
          [
            <Code key="m8">Lorenzen</Code>,
            <Code key="i8">Wwet</Code>,
            "Weight-based estimator (Lorenzen 1996); Wwet in grams.",
          ],
          [
            <Code key="m9">PetersonWroblewski</Code>,
            <Code key="i9">Wdry</Code>,
            "Dry-weight estimator (Peterson & Wroblewski 1984); Wdry in grams.",
          ],
          [
            <Code key="m10">RikhterEfanov</Code>,
            <Code key="i10">tm50</Code>,
            "Uses age at 50% maturity tm50 (years).",
          ],
          [
            <Code key="m11">Roff</Code>,
            <Code key="i11">K_l, tm50</Code>,
            "Life-history trade-off formula (Roff 1984).",
          ],
          [
            <Code key="m12">GundersonDygert</Code>,
            <Code key="i12">GSI</Code>,
            "Preserves a TropFishR bug where M is assigned to a local variable instead of the matrix, returning NaN.",
          ],
        ]}
      />
      <CodeBlock lang="python" label="Empirical natural mortality example" code={M_CODE} />

      <SectionHeading id="total-mortality">3. Total mortality and Powell-Wetherall</SectionHeading>
      <P>
        Total mortality (<Code>Z = M + F</Code>) is estimated from the declining right-hand limb of
        a catch curve (<Code>catch_curve</Code> for lengths, <Code>catch_curve_age</Code> for ages),
        from the mean length above full recruitment (<Code>z_beverton_holt</Code>), or from CPUE at
        age (<Code>z_cpue</Code>, supporting standard matrix, <Code>&quot;Heincke&quot;</Code>, and
        Robson-Chapman methods). Passing <Code>M</Code> to <Code>catch_curve</Code> also computes
        fishing mortality <Code>FM = Z − M</Code>; passing <Code>calc_ogive=True</Code> estimates
        gear capture lengths <Code>L50</Code>, <Code>L75</Code>, and <Code>L95</Code>.
      </P>
      <CodeBlock
        lang="python"
        label="Catch curve, Powell-Wetherall, and Z estimators"
        code={Z_CODE}
      />

      <SectionHeading id="selectivity">4. Gear selectivity</SectionHeading>
      <P>
        Use <Code>select_ogive</Code> to evaluate theoretical retention fractions (<Code>0</Code> to{" "}
        <Code>1</Code>) for <Code>&quot;knife_edge&quot;</Code>,{" "}
        <Code>&quot;trawl_ogive&quot;</Code>, <Code>&quot;lognormal&quot;</Code>, or{" "}
        <Code>&quot;normal_fixed&quot;</Code> curves. Use <Code>select</Code> to estimate
        selectivity directly from covered-codend trawl experiments or Holt&apos;s two-mesh gillnet
        experiments.
      </P>
      <CodeBlock lang="python" label="Selectivity example in Python" code={SELECT_CODE} />

      <SectionHeading id="vpa-and-raising">5. Raising landings and VPA</SectionHeading>
      <P>
        Growth fitting and catch curves only need the <em>relative</em> shape of length samples.
        Virtual population analysis (<Code>vpa_length</Code>, <Code>vpa_age</Code>) estimates
        absolute fish numbers and biomass, so sampled numbers must first be raised to total fishery
        landings using <Code>lfq_raise</Code> (or by passing <Code>landings</Code> directly to{" "}
        <Code>vpa_length</Code>). Set <Code>analysis_type=&quot;CA&quot;</Code> for Jones&apos;
        length-based cohort analysis or Pope&apos;s age-based cohort analysis. R&apos;s warnings and
        printed messages are returned in <Code>warnings</Code> and <Code>messages</Code> lists.
      </P>
      <CodeBlock lang="python" label="VPA and lfqRaise example in Python" code={VPA_CODE} />

      <SectionHeading id="prediction-and-production">
        6. Yield per recruit, Thompson &amp; Bell, production
      </SectionHeading>
      <P>
        Prediction models turn growth, mortality, and selectivity into management reference points (
        <Code>Fmax</Code>, <Code>F01</Code>, <Code>F05</Code>, <Code>F04</Code>, <Code>SPR</Code>):{" "}
        <Code>predict_mod_ypr</Code> implements Beverton and Holt&apos;s analytical yield per
        recruit, and <Code>predict_mod_thomp_bell</Code> simulates length or age classes across
        changing fishing mortality (<Code>FM_change</Code>) and optional mesh/size shifts (
        <Code>Lc_change</Code> or <Code>tc_change</Code>). When you have annual catch and effort
        instead of length data, <Code>prod_mod</Code> fits Schaefer and Fox equilibrium surplus
        production models.
      </P>
      <CodeBlock
        lang="python"
        label="Yield per recruit and surplus production example"
        code={PREDICT_CODE}
      />

      <SectionHeading id="bootstrap">7. Bootstrapped uncertainty</SectionHeading>
      <P>
        To propagate sampling noise from measured fish all the way through growth, mortality, VPA,
        and yield reference points, run <Code>fit_ga_boot</Code> or <Code>fit_sa_boot</Code> (which
        resample via <Code>lfq_resample</Code>), summarise with <Code>boot_summary</Code>, and pass
        the <Code>boot</Code> dictionary into <Code>m_stoch_then</Code>,{" "}
        <Code>catch_curve_boot</Code>, <Code>vpa_boot</Code>, and <Code>predict_mod_boot</Code>.
      </P>
      <CodeBlock
        lang="python"
        label="Bootstrapped stock assessment chain in Python"
        code={BOOT_CODE}
      />
      <Callout tone="note" title="Bootstrap caveats">
        <Code>M_empirical(boot = )</Code> is not bound yet in Python; use{" "}
        <Code>m_stoch_then(boot)</Code> for Then et al.&apos;s stochastic growth-based{" "}
        <Code>M</Code>, or supply a <Code>boot[&quot;boot_raw&quot;][&quot;M&quot;]</Code> array
        directly as shown above.
      </Callout>

      <SectionHeading id="wasm-and-rust">JavaScript (WebAssembly) and Rust</SectionHeading>
      <P>
        The <Code>parrotfish-wasm</Code> package exposes the same API in camelCase for browser apps
        and Node.js, plus <Code>ElefanWorker</Code> for non-blocking fitting with progress updates,
        Stop (<Code>stopSignal</Code>), and Cancel (<Code>signal</Code>):
      </P>
      <CodeBlock lang="js" label="WebAssembly API and Web Worker example" code={WASM_CODE} />
      <P>
        In Rust, <Code>parrotfish-core</Code> is pure Rust with <Code>#![forbid(unsafe_code)]</Code>{" "}
        and compiles cleanly to <Code>wasm32-unknown-unknown</Code>. Browse the workspace crates and
        examples on{" "}
        <a
          className="underline hover:text-accent-hover"
          href="https://github.com/geoffwalmsley/parrotfish"
        >
          GitHub
        </a>
        .
      </P>
    </>
  ),
};
