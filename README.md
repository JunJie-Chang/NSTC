# Does Renewable Energy Development Reduce Fossil Fuel Import Dependence?

### Evidence from Taiwan's Energy Generation

**Jun-Jie Chang** — Department of Agricultural Economics, National Taiwan University
College Student Research Scholarship, National Science and Technology Council (NSTC)

---

## The headline

> Over Taiwan's transition period (2016–2026), one additional MWh of renewable electricity is associated with
> about **0.49 MWh** less fossil generation, inferred from power-type fuel imports.
> 95% CI (delta method): **[−1.01, 0.02]** — the data exclude neither no displacement nor full displacement.

The underlying elasticity is −0.039 (bootstrap 95% CI [−0.080, 0.004]). It looks negligible only against the
wrong benchmark. Renewable output is small relative to fossil generation, so full one-for-one displacement is
an elasticity of about **−0.08**, not −1. On the same per-MWh scale, lower consumption (0.55) and more nuclear
output (0.47) have effects of similar size. With a linear trend the renewable estimate rises to 0.96.

Using **fuel actually burned by power companies** instead of fuel imported gives **0.44 MWh [−0.85, −0.04]**, which
excludes zero.

Renewable generation tripled between 2016 and 2025 while power-type fossil imports rose 6.3%. That is not
evidence against displacement: between those two years annual consumption grew by 27.6 TWh and annual nuclear
output fell by 28.4 TWh, against a 25.9 TWh rise in annual renewable output.

![Power-type fossil fuel imports and renewable generation, 2000-2026](output/figures/F2_ffi_re.png)

<sub>**Figure F2.** Drawn as separate panels on a shared time axis rather than with two y-axes, whose scales can be
aligned arbitrarily and suggest correlation that is not in the data.</sub>

Taiwan is a useful setting for this question. It is an **isolated island grid**, so no cross-border
electricity trade can absorb intermittency. (Jacobson, 2021, finds that isolated grids can still be kept stable at
low cost, though interconnection makes it cheaper.) Taiwan also
simultaneously ran two large policy shocks: a renewable build-out from 2016 and a nuclear phase-out completed
in May 2025.

---

## Why this is not already known

Taiwan imported **95.7%** of its total energy supply in 2024. Reducing that dependence is the stated
objective of the energy transition, and capacity targets are the policy instrument. But the link from
*capacity* to *reduced imports* has, to our knowledge, not been tested for Taiwan.

![Taiwan energy import dependence, 2000-2026](output/figures/F1_dependence.png)

<sub>**Figure F1.** Import dependence falls from 97.81% (2000) to 95.72% (2024) to 94.84% (2026:01) — about two
percentage points across a quarter century. The 2024 annual mean reproduces the Energy Administration's
published 95.8%, which cross-validates the series.</sub>

The international literature does not settle it either. York (2012) finds that alternative energy largely
adds to rather than displaces fossil fuel. Marques et al. (2018), covering ten European countries, find a
substitution effect for hydropower and solar PV but not for wind, and stress that flexible, controllable
capacity is what backs renewables up. Karlilar Pata & Balcilar (2024) find much stronger displacement in OECD
countries: 1% more renewable capacity goes with 0.87% less fossil capacity, with weaker effects for solar and wind. None of these covers an island grid, which is
precisely where intermittency should bite hardest.

There is also a trap worth naming, because the obvious approach falls into it. Taiwan's official
*"Imported Energy / Energy Supply (%)"* series looks exactly like the dependent variable this paper wants —
and it correlates with `ln(RE)` at **−0.930**. That number is not a finding. Renewables *are* domestic
supply, so they sit in the denominator: the correlation is largely built in. Regressing that ratio on
renewable generation would partly restate its definition. This study therefore
measures imports in **physical energy-equivalent terms** and uses the official series only for descriptive
figures and source cross-validation.

---

## Data

Balanced monthly panel, **2000-01 to 2026-01 — 313 observations × 36 variables**, no missing months, no NaNs.

| Variable | Content | Source |
|---|---|---|
| `FFI_power` | Power-type fossil imports, **TJ** — steam coal + sub-bituminous + LNG | MOEA E-STAT, countries-of-origin series |
| `FFI_all` | All fossil imports, TJ — adds crude oil and coking coal (robustness only) | as above |
| `RE` | Renewable generation, MWh — split into `RE_disp` (hydro + biomass + waste + geothermal) and `RE_var` (solar + wind) | MOEA E-STAT |
| `EC` | Electricity consumption, MWh, total and industrial | MOEA E-STAT |
| `nuc_share` | Nuclear generation ÷ electricity consumption | MOEA E-STAT |
| `ER` | NTD/USD, monthly average | Central Bank of the Republic of China (Taiwan) |
| `PF` | Divisia-weighted fuel price index (coal + LNG) | World Bank Pink Sheet |

Three measurement choices carry most of the weight:

**Imports are converted with the Energy Administration's official calorific-value table**, not international
rules of thumb. The three source files arrive in incompatible units (tonnes, thousand barrels, tonnes) and
cannot simply be added. One item remains open: the official table gives LNG on a *post-gasification volume*
basis while the import data are *liquid mass*, and the tonne→m³ factor is not published, so LNG retains
the international convention of ~52 GJ/t.

![Renewable generation mix, 2000-2026](output/figures/F3_re_mix.png)

<sub>**Figure F3.** The composition of `RE` changes completely within the sample: hydro falls from **72%** of
renewable generation in 2000 to **14%** in 2025, while solar PV and wind rise from nothing to **75%** combined.
Pre-2010 `ln(RE)` is essentially a rainfall series. Running
one elasticity across 2000–2026 would have `ln(RE)` standing for two different economic mechanisms, which is
the substantive reason the main sample begins in 2016. Smoothed to a 12-month mean, stated on the axis, because
the figure carries a slow structural change rather than monthly variation.</sub>

**Crude oil and coking coal are excluded from the main specification.** Crude oil alone is 38–55% of imported
energy, but Taiwan barely burns it for electricity — it goes to refining, transport and petrochemicals, and
coking coal goes to steel. Including them injects variance unrelated to generation, biasing the elasticity
toward zero, where it would be misread as evidence *for* the additionality paradox. The de-trended,
de-seasonalized residual correlation with `ln(RE)` makes the point: **−0.010** for 2000–2015 versus
**−0.289** for 2016 onward.

**Prices are international benchmarks, not Taiwan's own unit values.** Taiwan's realized import prices are
endogenous — they embed its own contract structure, procurement timing and freight, all correlated with its
own load and dispatch decisions. Benchmark series are exogenous to a price-taker. The specific series
(`Coal, Australian`; `LNG, Japan`; `Crude oil, Dubai`) were chosen against Taiwan's actual sourcing mix:
Australia supplies **50.7%** of coal, Australia + Qatar **56.4%** of LNG, the Middle East **70.7%** of crude.
Henry Hub is explicitly rejected — gas markets are regionally segmented, and in 2022-09 Henry Hub read 7.76
against Japan LNG at 23.73.

![International fuel benchmark prices, 2000-2026](output/figures/F4_prices.png)

<sub>**Figure F4.** The three benchmark series entering the Divisia index. The 2021–23 spike is the shock that
makes a price control indispensable: without it, the exchange-rate coefficient would absorb variation that
belongs to prices.</sub>

---

## Method

An **ARDL bounds-testing** framework (Pesaran, Shin & Smith, 2001), estimated as an unrestricted error
correction model. ARDL is the right tool here because the regressors are a genuine mix of I(0) and I(1):
the renewable series are trend-stationary over the transition period, and `ln(FFI_power)` itself gives mixed
results (I(1) by the standard ADF test, trend-stationary once monthly means are removed).

$$
\begin{aligned}
\Delta \ln FFI_t = \alpha_0 &+ \lambda_y \ln FFI_{t-1} + \sum_j \theta_j x_{j,t-1} \\
&+ \sum_i \phi_i \Delta \ln FFI_{t-i} + \sum_j \sum_i \delta_{ji} \Delta x_{j,t-i} + \psi D_t + \varepsilon_t
\end{aligned}
$$

with $x = \{\ln RE,\ \ln EC,\ nuc\_share,\ \ln ER,\ \ln PF\}$, centred monthly dummies $D_t$, and the
long-run elasticity recovered as $\eta_{RE} = -\theta_{RE}/\lambda_y$.

Choices that matter for credibility:

- **Cointegration is confirmed by the three-test protocol** of McNown et al. (2018) — overall $F$, the
  dependent-variable $t$, and the independent-variable $F$ — with **bootstrap p-values**, because these
  statistics are not t- or F-distributed. On unrelated random walks the protocol reports cointegration 3.6% of
  the time (29% with ordinary p-values; `scripts/check_protocol_size.py`). The quarterly model M6 does not pass.
- **Bootstrap intervals** use 2,000 replications with residuals rescaled for degrees of freedom; without that
  they would be about 11% too narrow. Delta-method intervals are reported alongside.
- **Lag orders are AIC-selected within the candidate set that passes Ljung–Box(12)**, so no specification is
  bought at the price of autocorrelated residuals. Maximum lag 2; M1 selects p=2, all q=1 — 25 parameters on
  119 observations.
- **A break dummy at 2022-11.** The date comes from a search over the transition sample (sup-F = 6.80, bootstrap
  p = 0.013). Without the dummy the elasticity is −0.058.
- **Monthly import data are lumpy** — shipments, not economics: ACF(1) of Δln is −0.35, and it shrinks under
  quarterly aggregation (−0.11). Monthly frequency is retained for the observation count, with the quarterly
  specification (M6) as the check.

```mermaid
flowchart LR
    A["data/<br/>E-STAT · Central Bank<br/>World Bank Pink Sheet"] --> B["build_panel.py<br/><i>heat values, Divisia index</i>"]
    B --> C["panel_monthly_2000_2026.csv<br/><b>313 × 36</b>"]
    C --> D["run_specs.py<br/><i>ardl.py engine</i>"]
    D --> E["output/results/<br/>M1–M10, CUSUM, multipliers"]
    E --> F["make_outputs.py"]
    F --> G["output/tables/ T1–T11, numbers.tex<br/>output/figures/ F1–F8"]
    G --> H["paper/main.tex<br/><i>estimates pulled from numbers.tex</i>"]
```

---

## Findings

**1 — Partial displacement, imprecisely measured.** About half a MWh of fossil generation per MWh of renewables
in the primary specification, with an interval from roughly zero to one. The estimate is at the low end of the
sensitivity range (0.46–0.96 across 16 variants), and deterministic terms move it most.

| Spec | 1 MWh more of | Coef. | One-for-one coef. | MWh | 95% CI |
|---|---|---:|---:|---:|---|
| M1 | Renewables | −0.039 | −0.079 | −0.49 | [−1.01, 0.02] |
| M1 | Consumption | 0.555 | 1.013 | 0.55 | [0.18, 0.91] |
| M1 | Nuclear | −0.480 | −1.013 | −0.47 | [−0.79, −0.15] |
| M8 (trend) | Renewables | −0.075 | −0.079 | −0.96 | [−1.69, −0.22] |
| M8 (trend) | Consumption | 0.366 | 1.013 | 0.36 | [−0.05, 0.78] |
| M8 (trend) | Nuclear | −0.508 | −1.013 | −0.50 | [−0.81, −0.19] |
| M4 (split) | Dispatchable renewables | −0.038 | −0.032 | −1.19 | [−2.40, 0.03] |
| M4 (split) | Variable renewables | −0.002 | −0.047 | −0.05 | [−0.56, 0.46] |
| M4 (split) | Consumption | 0.348 | 1.013 | 0.34 | [−0.09, 0.78] |
| M4 (split) | Nuclear | −0.513 | −1.013 | −0.51 | [−0.84, −0.17] |

<sub>Change in fossil generation per additional MWh, assuming 8.5 TJ of fuel per GWh (7.5 and 9.5 are in table T8).</sub>

**1b — Fuel burned instead of fuel imported.** Imports exceed the fuel burned by power companies by about half, so
the main models were re-run on monthly fuel consumption (E-STAT, `scripts/fetch_fuel.py`).

| Dependent variable | 1 MWh more of | Coef. | p | MWh | 95% CI |
|---|---|---:|---:|---:|---|
| Fuel imported (M1) | Renewables | −0.039 | 0.061 | −0.49 | [−1.01, 0.02] |
| Fuel imported (M1) | Consumption | 0.555 | 0.003 | 0.55 | [0.18, 0.91] |
| Fuel imported (M1) | Nuclear | −0.480 | 0.004 | −0.47 | [−0.79, −0.15] |
| Fuel burned (F1) | Renewables | −0.053 | 0.032 | −0.44 | [−0.85, −0.04] |
| Fuel burned (F1) | Consumption | 0.270 | 0.286 | 0.18 | [−0.15, 0.50] |
| Fuel burned (F1) | Nuclear | −0.764 | <0.001 | −0.50 | [−0.75, −0.24] |
| Fuel burned, with trend (F8) | Renewables | −0.070 | 0.046 | −0.58 | [−1.15, −0.01] |
| Fuel burned, with trend (F8) | Consumption | 0.152 | 0.622 | 0.10 | [−0.29, 0.49] |
| Fuel burned, with trend (F8) | Nuclear | −0.770 | <0.001 | −0.50 | [−0.75, −0.25] |
| Fuel burned, split (F4) | Dispatchable renewables | −0.049 | 0.020 | −1.02 | [−1.87, −0.16] |
| Fuel burned, split (F4) | Variable renewables | 0.001 | 0.910 | 0.02 | [−0.34, 0.38] |
| Fuel burned, split (F4) | Consumption | −0.207 | 0.409 | −0.13 | [−0.45, 0.18] |
| Fuel burned, split (F4) | Nuclear | −0.798 | <0.001 | −0.52 | [−0.76, −0.27] |

Partial displacement holds. Three cautions: adding oil products raises the estimate to 0.87, while oil plants were
being retired; the consumption response (0.18) is implausibly small; and with a trend the split model implies that
solar and wind *raise* fossil generation, which is not credible.

**2 — Dispatchable versus variable: suggestive, not established.** Solar and wind have the smaller point estimate,
but the difference is not significant at 5%, dispatchable output did not grow over the sample, and a linear trend
widens the intervals until they exclude little.

| | MWh per MWh | 95% CI | p |
|---|---:|---|---:|
| Dispatchable | −1.19 | [−2.40, 0.03] | |
| Variable | −0.05 | [−0.56, 0.46] | |
| Difference | −1.14 | [−2.38, 0.11] | 0.073 |
| Dispatchable, with trend | −1.07 | [−2.44, 0.30] | |
| Variable, with trend | 0.26 | [−1.45, 1.97] | |
| Difference, with trend | −1.33 | [−2.93, 0.28] | 0.105 |

**3 — The rolling estimate is negative since 2018, rarely significant.** Of 218 windows, none is significantly
positive and 16 are significantly negative; the last is not.

![Rolling 96-month estimate of the long-run renewable elasticity](output/figures/F6_rolling_eta.png)

### Specification matrix

| Spec | Variation | $\eta_{RE}$ | p | Bootstrap 95% CI |
|---|---|---:|---:|---|
| M1 | Main: power-type fuels, 2016+ | −0.0391 | 0.061 | [−0.080, 0.004] |
| M2 | All fossil fuels | −0.0375 | 0.221 | [−0.096, 0.023] |
| M3 | Full sample from 2000 | −0.0422 | 0.075 | [−0.088, 0.005] |
| M4 | Split: variable renewables | −0.0024 | 0.844 | [−0.028, 0.022] |
| | Split: dispatchable renewables | −0.0380 | 0.055 | [−0.077, 0.001] |
| M5 | Drop nuclear share | −0.0241 | 0.284 | [−0.068, 0.022] |
| M6 | Quarterly (not cointegrated) | −0.0598 | 0.099 | [−0.133, 0.024] |
| M7 | Fourier seasonality | −0.0403 | 0.044 | [−0.079, 0.001] |
| M8 | Linear trend added | −0.0754 | 0.010 | [−0.134, −0.018] |
| M9 | Fuel-specific prices | −0.0377 | 0.084 | [−0.081, 0.007] |

Only the M8 interval excludes zero.

### Long-run coefficients, M1

| Regressor | β | SE | p |
|---|---:|---:|---:|
| $\ln RE$ | −0.0391 | 0.0209 | 0.061 |
| $\ln EC$ | 0.5551 | 0.1888 | 0.003 |
| $NUC^{share}$ | −0.4795 | 0.1655 | 0.004 |
| $\ln ER$ | −0.1452 | 0.1232 | 0.239 |
| $\ln PF$ | 0.0466 | 0.0116 | <0.001 |

n = 119 · 25 parameters · adjusted R² = 0.776 · $\lambda_y$ = −1.653

![Cumulative dynamic multiplier of a renewable generation shock](output/figures/F5_multipliers.png)

### Diagnostics

M1 passes Ljung–Box(12) (0.139), ARCH(12) (0.271), Jarque–Bera (0.898), RESET (0.652), CUSUM and CUSUMSQ. M3 fails
ARCH and CUSUMSQ, and M5 fails CUSUM. The maximum VIF among M1's lagged levels is 3.36.

![CUSUM and CUSUM-of-squares tests for specification M1](output/figures/F7_cusum.png)

---

## Stated limitations

- **Imports are not fuel burned.** The primary dependent variable includes stock changes and non-power use. The
  fuel-burned check supports the result but varies with the fuels included (0.44–1.12).
- **The MWh conversion is an assumption** (8.5 TJ/GWh), evaluated at sample means. Observed fuel use averaged 7.75
  TJ/GWh in 2016–2025; at that value the primary estimate is 0.54 rather than 0.49.
- **The trend matters.** M1 and M8 give 0.49 and 0.96; renewables trend strongly, so the data cannot settle which
  is right.
- **The adjustment speed exceeds unity** ($\lambda_y$ = −1.653): overshooting, but stable (largest autoregressive
  root 0.45).
- **The fuel-price coefficient is positive** (+0.047), plausibly simultaneity or long-term contract pricing.
- **`ln EC` is unstable** across specifications: 0.555 in M1, 0.366 in M8, 1.362 in the full sample.
- **No temperature control**, and regressors may respond to the same shocks as imports: these are conditional
  associations, not causal effects.

---

## Repository

```
data/                   Raw sources, unmodified
  EC/  ER/  FFI/  HEATVALUE/  IND/  NUC/  PRICE/  RE/
scripts/
  build_panel.py        Merge + derive -> panel (heat values and sample window are top-level constants)
  ardl.py               UECM engine; hand-built design matrix, self-validated against statsmodels
  fetch_fuel.py         Download monthly fuel consumption for power generation
  run_specs.py          Specification matrix M1-M10, sensitivity, break search
  check_protocol_size.py  Monte Carlo check of the cointegration protocol
  make_outputs.py       LaTeX tables + figures
output/
  panel_monthly_2000_2026.csv     313 x 36
  results/                        Unit roots, long/short-run coefficients, CUSUM, multipliers, summary.json
  figures/ F1-F8.png              300 dpi, print-ready
  tables/  T1-T11.tex, numbers.tex  tables and the estimates quoted in the text
paper/
  main.tex                        Full report; tables \input from ../output/tables/
  reference.bib                   29 entries, every one cited
C802/                   Original NSTC research proposal (folder named after the
                        NSTC C802 application form it contains)
EDA/                    Exploratory figures produced from the panel
```

### Reproduce

```bash
python3 scripts/build_panel.py    # rebuild the panel (313 x 36)
python3 scripts/run_specs.py      # estimate M1-M10 -> output/results/
python3 scripts/make_outputs.py   # tables + figures -> output/{tables,figures}/
cd paper && latexmk -pdf main.tex
```

Python 3 · pandas 2.3.3 · openpyxl 3.1.5 · statsmodels 0.14.6 · matplotlib 3.10.8 · seaborn 0.13.2.
LaTeX requires `biblatex` + `biber` (APA style).

---

## References

Works cited above. The full bibliography — 29 entries, every one cited in the report — is
[`paper/reference.bib`](paper/reference.bib).

**Substitution and displacement**

- Jacobson, M. Z. (2021). The cost of grid stability with 100% clean, renewable energy for all purposes when
  countries are isolated versus interconnected. *Renewable Energy, 179*, 1065–1075.
  [doi:10.1016/j.renene.2021.07.115](https://doi.org/10.1016/j.renene.2021.07.115)
- Karlilar Pata, S., & Balcilar, M. (2024). Decarbonizing energy: Evaluating fossil fuel displacement by
  renewables in OECD countries. *Environmental Science and Pollution Research, 31*(21), 31304–31313.
  [doi:10.1007/s11356-024-33324-8](https://doi.org/10.1007/s11356-024-33324-8)
- Marques, A. C., Fuinhas, J. A., & Pereira, D. A. (2018). Have fossil fuels been substituted by renewables?
  An empirical assessment for 10 European countries. *Energy Policy, 116*, 257–265.
  [doi:10.1016/j.enpol.2018.02.021](https://doi.org/10.1016/j.enpol.2018.02.021)
- York, R. (2012). Do alternative energy sources displace fossil fuels? *Nature Climate Change, 2*(6),
  441–443. [doi:10.1038/nclimate1451](https://doi.org/10.1038/nclimate1451)

**Taiwan context**

- Chuang, M. C., & Ma, H. W. (2013). An assessment of Taiwan's energy policy using multi-dimensional energy
  security indicators. *Renewable and Sustainable Energy Reviews, 17*, 301–311.
  [doi:10.1016/j.rser.2012.09.034](https://doi.org/10.1016/j.rser.2012.09.034)

**Methodology**

- Brown, R. L., Durbin, J., & Evans, J. M. (1975). Techniques for testing the constancy of regression
  relationships over time. *Journal of the Royal Statistical Society: Series B, 37*(2), 149–163.
  [doi:10.1111/j.2517-6161.1975.tb01532.x](https://doi.org/10.1111/j.2517-6161.1975.tb01532.x)
- Diewert, W. E. (1976). Exact and superlative index numbers. *Journal of Econometrics, 4*(2), 115–145.
  [doi:10.1016/0304-4076(76)90009-9](https://doi.org/10.1016/0304-4076(76)90009-9)
- Edgerton, D., & Wells, C. (1994). Critical values for the CUSUMSQ statistic in medium and large sized samples.
  *Oxford Bulletin of Economics and Statistics, 56*(3), 355–365.
  [doi:10.1111/j.1468-0084.1994.mp56003007.x](https://doi.org/10.1111/j.1468-0084.1994.mp56003007.x)
- Efron, B. (1979). Bootstrap methods: Another look at the jackknife. *The Annals of Statistics, 7*(1), 1–26.
  [doi:10.1214/aos/1176344552](https://doi.org/10.1214/aos/1176344552)
- Kwiatkowski, D., Phillips, P. C. B., Schmidt, P., & Shin, Y. (1992). Testing the null hypothesis of
  stationarity against the alternative of a unit root. *Journal of Econometrics, 54*(1–3), 159–178.
  [doi:10.1016/0304-4076(92)90104-Y](https://doi.org/10.1016/0304-4076\(92\)90104-Y)
- McNown, R., Sam, C. Y., & Goh, S. K. (2018). Bootstrapping the autoregressive distributed lag test for
  cointegration. *Applied Economics, 50*(13), 1509–1521.
  [doi:10.1080/00036846.2017.1366643](https://doi.org/10.1080/00036846.2017.1366643)
- Narayan, P. K. (2005). The saving and investment nexus for China: Evidence from cointegration tests.
  *Applied Economics, 37*(17), 1979–1990.
  [doi:10.1080/00036840500278103](https://doi.org/10.1080/00036840500278103)
- Pesaran, M. H., Shin, Y., & Smith, R. J. (2001). Bounds testing approaches to the analysis of level
  relationships. *Journal of Applied Econometrics, 16*(3), 289–326.
  [doi:10.1002/jae.616](https://doi.org/10.1002/jae.616)
- Zivot, E., & Andrews, D. W. K. (1992). Further evidence on the great crash, the oil-price shock, and the
  unit-root hypothesis. *Journal of Business & Economic Statistics, 10*(3), 251–270.
  [doi:10.1080/07350015.1992.10509904](https://doi.org/10.1080/07350015.1992.10509904)

**Data sources**

- Central Bank of the Republic of China (Taiwan). *Monthly average exchange rate of the New Taiwan dollar
  against the US dollar* (series BP01M01).
- Energy Administration, Ministry of Economic Affairs. *Energy Statistics Query System (E-STAT)* — monthly
  series on imports by country of origin, electricity generation, electricity consumption, energy indicators.
- Energy Administration, Ministry of Economic Affairs. *Unit calorific values of energy products* (effective
  from 2024).
- World Bank. *Commodity Markets Outlook: Pink Sheet monthly historical prices* — Coal (Australia), Liquefied
  natural gas (Japan), Crude oil (Dubai).

**Software**

- Seabold, S., & Perktold, J. (2010). statsmodels: Econometric and statistical modeling with Python.
  *Proceedings of the 9th Python in Science Conference*, 92–96.
- Waskom, M. L. (2021). seaborn: Statistical data visualization. *Journal of Open Source Software, 6*(60),
  3021. [doi:10.21105/joss.03021](https://doi.org/10.21105/joss.03021)

---

<sub>Significance: * p<0.10, ** p<0.05, *** p<0.01. Data current through 2026-01.</sub>
