# Does Renewable Energy Development Reduce Fossil Fuel Import Dependence?

### Evidence from Taiwan's Energy Generation

**Jun-Jie Chang** — Department of Agricultural Economics, National Taiwan University
College Student Research Scholarship, National Science and Technology Council (NSTC)

---

## The headline

> Over Taiwan's transition period (2016–2026), one additional MWh of renewable electricity is associated with
> about **0.57 MWh** less fossil generation, inferred from power-type fuel imports.
> Bootstrap 95% CI: **[−1.13, 0.02]** — consistent with anything from no displacement to full displacement.

The underlying elasticity is −0.042. Its bootstrap 95% CI, [−0.084, 0.001], just includes zero, while the
delta-method interval just excludes it, so the evidence against zero is borderline. The elasticity looks negligible only against the
wrong benchmark. Renewable output is small relative to fossil generation, so full one-for-one displacement is
an elasticity of about **−0.07**, not −1. On the same per-MWh scale, lower consumption (0.59) and more nuclear
output (0.47) have effects of similar size. With a linear trend the renewable estimate rises to 1.03.

Using **fuel actually burned by power companies** instead of fuel imported gives **0.49 MWh [−0.98, −0.04]**.
However, that model implies that one more MWh of consumption raises fossil generation by only 0.24 MWh, which is
implausible on an island grid, so the renewable estimate may be too low as well. The primary model cannot tell partial
from full displacement. The fuel-burned model rejects full displacement (p = 0.024), but because of its implausible
consumption response we do not rely on that rejection.

Renewable generation tripled between 2016 and 2025 while power-type fossil imports rose 5.0%. That is not
evidence against displacement: between those two years annual consumption grew by 27.6 TWh and annual nuclear
output fell by 28.4 TWh, against a 25.9 TWh rise in annual renewable output.

![Power-type fossil fuel imports and renewable generation, 2000-2026](output/figures/F2_ffi_re.png)

<sub>**Figure F2.** Drawn as separate panels on a shared time axis rather than with two y-axes, whose scales can be
aligned arbitrarily and suggest correlation that is not in the data.</sub>

Taiwan is a useful setting for this question. It is an **isolated island grid**, so no cross-border
electricity trade can absorb intermittency. (Jacobson, 2021, finds that isolated grids can still be kept stable at
low cost, though interconnection makes it cheaper in most cases.) Taiwan also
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

The international literature does not settle it either. York (2012) finds that one kWh of non-fossil
electricity displaced less than 0.1 kWh of fossil electricity across most countries in 1960–2009. Marques et al. (2018), covering ten European countries, find a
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

Three choices carry most of the weight:

**Imports are converted with the Energy Administration's official calorific-value table**, not international
rules of thumb. The three source files arrive in incompatible units (tonnes, thousand barrels, tonnes) and
cannot simply be added. The official table gives LNG per cubic metre of regasified gas while the import data are
liquid mass; the Energy Administration's fuel consumption data report the same gas in both units and imply 1,320 m³
per tonne, hence **48.1 GJ/t** on the same net basis as coal. Earlier versions used the gross-basis 52 GJ/t.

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
de-seasonalized residual correlation with `ln(RE)` makes the point: **−0.008** for 2000–2015 versus
**−0.288** for 2016 onward.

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
total and variable renewable output reject a unit root over the transition period, dispatchable output does so only
before monthly means are removed (p = 0.259 after), and `ln(FFI_power)` itself gives mixed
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
- **A break dummy at 2022-11.** The date comes from a search over the transition sample (sup-F = 6.97, bootstrap
  p = 0.011). Without the dummy the elasticity is −0.062.
- **Monthly import data are lumpy** — shipments, not economics: ACF(1) of Δln is −0.36, and it shrinks under
  quarterly aggregation (−0.12). Monthly frequency is retained for the observation count, with the quarterly
  specification (M6) as the check.

```mermaid
flowchart LR
    A["data/<br/>E-STAT · Central Bank<br/>World Bank Pink Sheet"] --> B["build_panel.py<br/><i>heat values, Divisia index</i>"]
    B --> C["panel_monthly_2000_2026.csv<br/><b>313 × 36</b>"]
    C --> D["run_specs.py<br/><i>ardl.py engine</i>"]
    D --> E["output/results/<br/>M1–M10, CUSUM, multipliers"]
    E --> F["make_outputs.py"]
    F --> G["output/tables/ T1–T14, numbers.tex<br/>output/figures/ F1–F8"]
    G --> H["paper/main.tex<br/><i>estimates pulled from numbers.tex</i>"]
```

---

## Findings

**1 — Displacement, but the primary model cannot tell partial from full.** A little over half a MWh of fossil generation per MWh of renewables
in the primary specification, with an interval from roughly zero to just above one. The estimate is at the low end of the
sensitivity range (0.52–1.03 across 16 variants), and deterministic terms move it most.

| Spec | 1 MWh more of | Coef. | One-for-one coef. | MWh | 95% CI |
|---|---|---:|---:|---:|---|
| M1 | Renewables | −0.042 | −0.074 | −0.57 | [−1.13, 0.02] |
| M1 | Consumption | 0.523 | 0.954 | 0.59 | [0.17, 0.98] |
| M1 | Nuclear | −0.451 | −0.954 | −0.47 | [−0.84, −0.13] |
| M8 (trend) | Renewables | −0.077 | −0.074 | −1.03 | [−1.83, −0.24] |
| M8 (trend) | Consumption | 0.345 | 0.954 | 0.40 | [−0.06, 0.86] |
| M8 (trend) | Nuclear | −0.478 | −0.954 | −0.50 | [−0.88, −0.17] |
| M4 (split) | Dispatchable renewables | −0.039 | −0.030 | −1.29 | [−2.63, 0.05] |
| M4 (split) | Variable renewables | −0.004 | −0.044 | −0.09 | [−0.68, 0.48] |
| M4 (split) | Consumption | 0.320 | 0.954 | 0.38 | [−0.10, 0.87] |
| M4 (split) | Nuclear | −0.482 | −0.954 | −0.50 | [−0.91, −0.13] |

<sub>Change in fossil generation per additional MWh, at the observed average heat rate of 7.75 TJ of fuel per GWh. If renewables displaced only
gas (6.83) or only coal (8.83), M1 would be 0.65 or 0.50; see table T8.</sub>

Responses in absolute size, with p-values for three hypotheses (RE = renewables, EC = consumption):

| Specification | RE | EC | Nuclear | p: RE = 1 | p: all equal | p: all = 1 |
|---|---:|---:|---:|---:|---:|---:|
| Fuel imported (M1) | 0.57 | 0.59 | 0.47 | 0.135 | 0.904 | 0.008 |
| Fuel imported, trend (M8) | 1.03 | 0.40 | 0.50 | 0.937 | 0.391 | 0.002 |
| Fuel burned (B1) | 0.49 | 0.24 | 0.54 | 0.024 | 0.244 | <0.001 |
| Fuel burned, trend (B8) | 0.64 | 0.15 | 0.55 | 0.260 | 0.273 | <0.001 |

Only B1 rejects full displacement, and its consumption response is itself implausible. In M1 all three responses are
similar and well below one, so 0.57 may reflect a general attenuation rather than incomplete displacement. That is a
possibility, not a finding: the equality test has little power.

**1b — Fuel burned instead of fuel imported.** Imports exceed the fuel burned by power companies by about half, so
the main models were re-run on monthly fuel consumption (E-STAT, `scripts/fetch_fuel.py`).

| Dependent variable | 1 MWh more of | Coef. | p | MWh | 95% CI |
|---|---|---:|---:|---:|---|
| Fuel imported (M1) | Renewables | −0.042 | 0.048 | −0.57 | [−1.13, 0.02] |
| Fuel imported (M1) | Consumption | 0.523 | 0.007 | 0.59 | [0.17, 0.98] |
| Fuel imported (M1) | Nuclear | −0.451 | 0.008 | −0.47 | [−0.84, −0.13] |
| Fuel burned (B1) | Renewables | −0.053 | 0.033 | −0.49 | [−0.98, −0.04] |
| Fuel burned (B1) | Consumption | 0.269 | 0.288 | 0.24 | [−0.11, 0.60] |
| Fuel burned (B1) | Nuclear | −0.761 | <0.001 | −0.54 | [−0.84, −0.25] |
| Fuel burned, with trend (B8) | Renewables | −0.070 | 0.045 | −0.64 | [−1.29, 0.01] |
| Fuel burned, with trend (B8) | Consumption | 0.147 | 0.632 | 0.15 | [−0.28, 0.61] |
| Fuel burned, with trend (B8) | Nuclear | −0.767 | <0.001 | −0.55 | [−0.83, −0.25] |
| Fuel burned, split (B4) | Dispatchable renewables | −0.049 | 0.020 | −1.11 | [−2.16, −0.19] |
| Fuel burned, split (B4) | Variable renewables | 0.002 | 0.901 | 0.03 | [−0.38, 0.41] |
| Fuel burned, split (B4) | Consumption | −0.209 | 0.404 | −0.10 | [−0.46, 0.25] |
| Fuel burned, split (B4) | Nuclear | −0.795 | <0.001 | −0.56 | [−0.84, −0.29] |

The renewable estimate is similar, but with a trend (B8) its bootstrap interval just includes zero. Adding oil products
raises it to 0.95, while oil plants were being retired.

**1c — The consumption response is a warning about size.** It should be close to one on an island grid but is 0.59 in
M1 and 0.24 in B1. Possible reasons are late recording of use and little independent variation: the other regressors
explain 95% of consumption. Imposing a one-for-one response gives the estimates below. The data reject that
restriction in every specification, though only narrowly in M1 (p = 0.048).

| Dependent variable | Treatment of consumption | Consumption MWh | Renewables MWh | 95% CI |
|---|---|---:|---:|---|
| M1 | Unrestricted | 0.59 | −0.57 | [−1.13, 0.02] |
| M1 | Consumption one-for-one | 1.00 | −0.88 | [−1.37, −0.38] |
| M8 | Unrestricted | 0.40 | −1.03 | [−1.83, −0.24] |
| M8 | Consumption one-for-one | 1.00 | −0.94 | [−1.79, −0.06] |
| B1 | Unrestricted | 0.24 | −0.49 | [−0.98, −0.04] |
| B1 | Consumption one-for-one | 1.00 | −1.06 | [−1.61, −0.53] |
| B8 | Unrestricted | 0.15 | −0.64 | [−1.29, 0.01] |
| B8 | Consumption one-for-one | 1.00 | −0.51 | [−1.39, 0.40] |

Taipower reads most small customers' meters every two months, so use is recorded up to three months late. Averaging
consumption forward raises the response steadily for imports, but for fuel burned it jumps between 0.21 and 0.53 with no
clear pattern. Recording lags may contribute, but the evidence is not robust and the cause remains open. Both checks were
added after the main results and are sensitivity checks, not preferred estimates. (EC = consumption, RE = renewables, MWh
per MWh; same sample to 2025-10.)

| Window | M1 EC | M1 RE | M8 EC | M8 RE | B1 EC | B1 RE | B8 EC | B8 RE |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Current month | 0.61 | −0.52 | 0.43 | −0.97 | 0.25 | −0.42 | 0.18 | −0.55 |
| Current and next month | 0.74 | −0.62 | 0.57 | −0.96 | 0.21 | −0.40 | 0.08 | −0.59 |
| Current and next two | 0.88 | −0.75 | 0.71 | −1.03 | 0.53 | −0.67 | 0.52 | −0.69 |
| Current and next three | 1.02 | −0.88 | 0.87 | −1.08 | 0.37 | −0.53 | 0.27 | −0.64 |
| Next three, weights 1:2:2:1 | 0.95 | −0.81 | 0.79 | −1.05 | 0.24 | −0.42 | 0.06 | −0.59 |

**2 — Dispatchable versus variable: suggestive, not established.** Solar and wind have the smaller point estimate,
but significance depends on the lag order, the scale and the trend. Dispatchable output did not grow over the sample, and
with a trend the models imply that solar and wind *raise* fossil generation, which is not credible.

| | MWh per MWh | 95% CI | p |
|---|---:|---|---:|
| Dispatchable | −1.29 | [−2.63, 0.05] | |
| Variable | −0.09 | [−0.68, 0.48] | |
| Difference | −1.20 | [−2.57, 0.16] | 0.085 |
| Dispatchable, with trend | −1.14 | [−2.59, 0.38] | |
| Variable, with trend | 1.01 | [−0.92, 3.15] | |
| Difference, with trend | −2.15 | [−4.08, −0.21] | 0.030 |

Across all lag orders within 2 AIC points of the best:

| Dependent variable | Orders | p per MWh | p < 0.05 |
|---|---:|---|---:|
| Imports | 8 | 0.027–0.089 | 2 |
| Imports, trend | 8 | 0.027–0.092 | 6 |
| Fuel burned | 7 | 0.011–0.047 | 7 |
| Fuel burned, trend | 5 | <0.001 | 5 |

These orders share one dataset and are not independent confirmations. Measured as elasticities, none of the eight
import models with a trend is significant.

**3 — The rolling estimate is negative since 2018, rarely significant.** Of 218 windows, none is significantly
positive and 16 are significantly negative; the last is not.

![Rolling 96-month estimate of the long-run renewable elasticity](output/figures/F6_rolling_eta.png)

### Specification matrix

| Spec | Variation | $\eta_{RE}$ | p | Bootstrap 95% CI |
|---|---|---:|---:|---|
| M1 | Main: power-type fuels, 2016+ | −0.0424 | 0.048 | [−0.084, 0.001] |
| M2 | All fossil fuels | −0.0391 | 0.210 | [−0.099, 0.022] |
| M3 | Full sample from 2000 | −0.0478 | 0.045 | [−0.094, −0.001] |
| M4 | Split: variable renewables | −0.0039 | 0.756 | [−0.030, 0.021] |
| | Split: dispatchable renewables | −0.0389 | 0.058 | [−0.079, 0.001] |
| M5 | Drop nuclear share | −0.0285 | 0.210 | [−0.073, 0.018] |
| M6 | Quarterly (not cointegrated) | −0.0665 | 0.077 | [−0.142, 0.019] |
| M7 | Fourier seasonality | −0.0438 | 0.033 | [−0.083, −0.001] |
| M8 | Linear trend added | −0.0767 | 0.012 | [−0.136, −0.018] |
| M9 | Fuel-specific prices | −0.0407 | 0.069 | [−0.084, 0.005] |

The M3, M7 and M8 bootstrap intervals exclude zero; M1's just includes it.

### Long-run coefficients, M1

| Regressor | β | SE | p |
|---|---:|---:|---:|
| $\ln RE$ | −0.0424 | 0.0214 | 0.048 |
| $\ln EC$ | 0.5231 | 0.1938 | 0.007 |
| $NUC^{share}$ | −0.4511 | 0.1697 | 0.008 |
| $\ln ER$ | −0.1409 | 0.1265 | 0.265 |
| $\ln PF$ | 0.0469 | 0.0118 | <0.001 |

n = 119 · 25 parameters · adjusted R² = 0.773 · $\lambda_y$ = −1.644

![Cumulative dynamic multiplier of a renewable generation shock](output/figures/F5_multipliers.png)

### Diagnostics

M1 passes Ljung–Box(12) (0.164), ARCH(12) (0.225), Jarque–Bera (0.970), RESET (0.635), CUSUM and CUSUMSQ. M3 fails
ARCH and CUSUMSQ, and M5 fails CUSUM. The maximum VIF among M1's lagged levels is 3.38.

![CUSUM and CUSUM-of-squares tests for specification M1](output/figures/F7_cusum.png)

---

## Stated limitations

- **Imports are not fuel burned.** The primary dependent variable includes stock changes and non-power use. The
  fuel-burned check gives a similar result but varies with the fuels included (0.49–1.22).
- **The MWh conversion uses an average heat rate** (7.75 TJ/GWh, 2016–2025), but the plants displaced at the margin may
  differ. The source does not say whether its generation figures are gross or net of plant own use.
- **The consumption response is too small**, so the size of the renewable estimate is less certain than its interval
  suggests. Imposing one-for-one gives 0.51–1.06.
- **The trend matters.** M1 and M8 give 0.57 and 1.03; renewables trend strongly, so the data cannot settle which
  is right.
- **The adjustment speed exceeds unity** ($\lambda_y$ = −1.644): overshooting, but stable (largest autoregressive
  root 0.45).
- **The fuel-price coefficient is positive** (+0.047), plausibly simultaneity or long-term contract pricing.
- **`ln EC` is unstable** across specifications: 0.523 in M1, 0.345 in M8, 1.349 in the full sample.
- **No temperature, working-day or industrial-production control**, and regressors may respond to the same shocks as imports: these are conditional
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
  run_specs.py          Specifications M1-M10 and B1/B4/B8, sensitivity, break search
  check_protocol_size.py  Monte Carlo check of the cointegration protocol
  make_outputs.py       LaTeX tables + figures
output/
  panel_monthly_2000_2026.csv     313 x 36
  results/                        Unit roots, long/short-run coefficients, CUSUM, multipliers, summary.json
  figures/ F1-F8.png              300 dpi, print-ready
  tables/  T1-T14.tex, numbers.tex  tables and the estimates quoted in the text
paper/
  main.tex                        Full report; tables \input from ../output/tables/
  reference.bib                   30 entries, every one cited
C802/                   Original NSTC research proposal (folder named after the
                        NSTC C802 application form it contains)
EDA/                    Exploratory figures produced from the panel
```

### Reproduce

```bash
python3 scripts/build_panel.py    # rebuild the panel (313 x 36)
python3 scripts/run_specs.py      # estimate M1-M10, B1/B4/B8 -> output/results/
python3 scripts/make_outputs.py   # tables + figures -> output/{tables,figures}/
cd paper && latexmk -pdf main.tex
```

Python 3 · pandas 2.3.3 · openpyxl 3.1.5 · statsmodels 0.14.6 · matplotlib 3.10.8 · seaborn 0.13.2.
LaTeX requires `biblatex` + `biber` (APA style).

---

## References

Works cited above. The full bibliography — 30 entries, every one cited in the report — is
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
