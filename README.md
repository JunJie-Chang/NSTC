# Does Renewable Energy Development Reduce Fossil Fuel Import Dependence?

### Evidence from Taiwan's Energy Generation

**Jun-Jie Chang** — Department of Agricultural Economics, National Taiwan University
College Student Research Scholarship, National Science and Technology Council (NSTC), project **C802**

---

## The headline

> Over Taiwan's transition period (2016–2026), a **1% increase in renewable generation** is associated with a
> **0.039% reduction** in power-sector fossil fuel imports.
> Bootstrap 95% CI: **[−0.075, −0.001]**.

That is *fractional displacement*, not substitution — less than one twenty-fifth of one percent. And the
mechanism is identifiable: **dispatchable** renewables displace imports about **4.7× more strongly** than
**variable** solar and wind, whose effect is statistically indistinguishable from zero.

Taiwan is an unusually clean setting for this question. It is an **isolated island grid** — no
interconnectors, so no cross-border electricity trade can absorb intermittency — and it simultaneously ran
two large policy shocks: a renewable build-out from 2016 and a nuclear phase-out completed in May 2025.

---

## Why this is not already known

Taiwan imported **95.7%** of its total energy supply in 2024. Reducing that dependence is the stated
objective of the energy transition, and capacity targets are the policy instrument. But the link from
*capacity* to *reduced imports* has never been tested for Taiwan.

The international literature does not settle it either. York (2012) finds fractional displacement across
countries; Marques et al. (2018) argue dispatchability is what matters; Karlilar Pata & Balcilar (2024)
report roughly 1.15 units of renewable capacity per unit of fossil capacity displaced. None of these covers
an island grid, which is precisely where intermittency should bite hardest.

There is also a trap worth naming, because the obvious approach falls into it. Taiwan's official
*"Imported Energy / Energy Supply (%)"* series looks exactly like the dependent variable this paper wants —
and it correlates with `ln(RE)` at **−0.930**. That number is not a finding. Renewables *are* domestic
supply, so they sit in the denominator: the correlation is an accounting identity. Regressing that ratio on
renewable generation produces a large, significant, entirely tautological coefficient. This study therefore
measures imports in **physical energy-equivalent terms** and uses the official series only for descriptive
figures and source cross-validation. See [`report.md`](report.md) §2.7.

---

## Data

Balanced monthly panel, **2000-01 to 2026-01 — 313 observations × 30 variables**, no missing months, no NaNs.

| Variable | Content | Source |
|---|---|---|
| `FFI_power` | Power-sector fossil imports, **TJ** — steam coal + sub-bituminous + LNG | MOEA E-STAT, countries-of-origin series |
| `FFI_all` | All fossil imports, TJ — adds crude oil and coking coal (robustness only) | as above |
| `RE` | Renewable generation, MWh — split into `RE_disp` (hydro + biomass) and `RE_var` (solar + wind) | MOEA E-STAT |
| `EC` | Electricity consumption, MWh, total and industrial | MOEA E-STAT |
| `nuc_share` | Nuclear generation ÷ electricity consumption | MOEA E-STAT |
| `ER` | NTD/USD, monthly average | Central Bank of the Republic of China (Taiwan) |
| `PF` | Divisia-weighted fuel price index (coal + LNG) | World Bank Pink Sheet |

Three measurement choices carry most of the weight:

**Imports are converted with the Energy Administration's official calorific-value table**, not international
rules of thumb. The three source files arrive in incompatible units (tonnes, thousand barrels, tonnes) and
cannot simply be added. Switching from approximate to official heat values moved the headline elasticity by
about 6% and changed no conclusion ([`report.md`](report.md) §7.8) — but the provenance is now auditable.
One item remains open: the official table gives LNG on a *post-gasification volume* basis while the import
data are *liquid mass*, and the tonne→m³ factor is not published, so LNG retains the international
convention of ~52 GJ/t.

**Crude oil and coking coal are excluded from the main specification.** Crude oil alone is 41–55% of imported
energy, but Taiwan barely burns it for electricity — it goes to refining, transport and petrochemicals, and
coking coal goes to steel. Including them injects variance unrelated to generation, biasing the elasticity
toward zero, where it would be misread as evidence *for* the additionality paradox. The de-trended,
de-seasonalized residual correlation with `ln(RE)` makes the point: **−0.010** for 2000–2015 versus
**−0.289** for 2016 onward.

**Prices are international benchmarks, not Taiwan's own unit values.** Taiwan's realized import prices are
endogenous — they embed its own contract structure, procurement timing and freight, all correlated with its
own load and dispatch decisions. Benchmark series are exogenous to a price-taker. The specific series
(`Coal, Australian`; `LNG, Japan`; `Crude oil, Dubai`) were chosen against Taiwan's actual sourcing mix:
Australia supplies **50.7%** of coal, Australia + Qatar **56.4%** of LNG, the Middle East **70.7%** of crude
([`report.md`](report.md) §3.8). Henry Hub is explicitly rejected — gas markets are regionally segmented,
and in 2022-09 Henry Hub read 7.76 against Japan LNG at 23.73.

---

## Method

An **ARDL bounds-testing** framework (Pesaran, Shin & Smith, 2001), estimated as an unrestricted error
correction model. ARDL is the right tool here because the regressors are a genuine mix of I(0) and I(1):
`ln(FFI_power)` is I(1) in every sample (the bounds test's one hard prerequisite), while the renewable series
are trend-stationary over the transition period.

$$
\Delta \ln FFI_t = \alpha_0 + \lambda_y \ln FFI_{t-1} + \sum_j \theta_j x_{j,t-1}
+ \sum_{i} \phi_i \Delta \ln FFI_{t-i} + \sum_j \sum_{i} \delta_{ji} \Delta x_{j,t-i}
+ \psi D_t + \varepsilon_t
$$

with $x = \{\ln RE,\ \ln EC,\ nuc\_share,\ \ln ER,\ \ln PF\}$, centred monthly dummies $D_t$, and the
long-run elasticity recovered as $\eta_{RE} = -\theta_{RE}/\lambda_y$.

Choices that matter for credibility:

- **Cointegration is confirmed by the three-test protocol** of McNown et al. (2018) — overall $F$, the
  dependent-variable $t$, and the independent-variable $F$ — which rules out the degenerate cases a single
  $F$-test cannot detect. Critical values are **simulated at the actual sample length, 100,000 replications**,
  rather than borrowed from asymptotic tables.
- **$\eta_{RE}$ is a ratio of estimates and its distribution is skewed**, so inference leads with a
  **2,000-replication bootstrap CI** and reports the delta-method interval alongside.
- **Lag orders are AIC-selected within the candidate set that passes Ljung–Box(12)**, so no specification is
  bought at the price of autocorrelated residuals. Maximum lag 2; M1 selects p=2, all q=1 — 25 parameters on
  119 observations.
- **A structural break at 2022-11** (Chow F = 24.57, p = 2.0×10⁻¹⁰, matching the post-invasion energy shock)
  is absorbed by a dummy. Zivot–Andrews puts the exchange-rate break at 2022-02 independently.
- **Monthly import data are lumpy** — shipments, not economics: ACF(1) of Δln is −0.35, and it vanishes under
  quarterly aggregation (−0.01). Monthly frequency is retained for the observation count, with the quarterly
  specification (M6) as the check.

```mermaid
flowchart LR
    A["data/<br/>E-STAT · Central Bank<br/>World Bank Pink Sheet"] --> B["build_panel.py<br/><i>heat values, Divisia index</i>"]
    B --> C["panel_monthly_2000_2026.csv<br/><b>313 × 30</b>"]
    C --> D["run_specs.py<br/><i>ardl.py engine</i>"]
    D --> E["output/results/<br/>M1–M10, CUSUM, multipliers"]
    E --> F["make_outputs.py"]
    F --> G["output/tables/ T1–T7<br/>output/figures/ F1–F7"]
    G --> H["paper/main.tex<br/><i>no number typed by hand</i>"]
```

---

## Findings

**1 — Fractional displacement is confirmed.** $\eta_{RE} \approx -0.039$: statistically supported, economically
inelastic. Consistent in sign with York (2012) and Karlilar Pata & Balcilar (2024), and squarely in the range
their frameworks predict.

**2 — Intermittency is the mechanism.** This is the paper's strongest contribution. Splitting renewables
(M4): dispatchable hydro + biomass carry $\beta = -0.0221$; variable solar + wind carry $\beta = -0.0047$
(p = 0.75). Dispatchable displacement is **4.7×** larger, and variable renewables display essentially none.
This replicates Marques et al. (2018) and extends it to the island-grid case the literature had not covered —
the setting where the result should be sharpest, and is.

**3 — The displacement effect is recent.** The 96-month rolling window (M10, 218 windows) shows $\eta_{RE}$
falling from **+0.1896** in windows ending 2010–11 — when renewables were essentially rainfall, and expansion
ran *alongside* import growth in pure energy addition — to **−0.0506** at the end of the sample, turning
significantly negative only after roughly 2022. This is empirical justification for focusing on the transition
period, not a data-availability excuse.

### Specification matrix

All ten specifications pass the full cointegration and diagnostic battery. **All nine point estimates of
$\eta_{RE}$ are negative.**

| | Variation | $\eta_{RE}$ | p | Bootstrap 95% CI |
|---|---|---|---|---|
| **M1** | **Main: `FFI_power`, `ln RE`, 2016+, Case III** | **−0.0391*** | 0.061 | **[−0.075, −0.001]** |
| M2 | `FFI_all` (adds crude oil + coking coal) | −0.0375 | 0.221 | [−0.090, +0.016] |
| M3 | Full sample from 2000-01 | −0.0422* | 0.075 | [−0.086, +0.003] |
| M4 | RE split: dispatchable vs. variable | −0.0047 | 0.749 | [−0.030, +0.021] |
| M5 | Drop `nuc_share` (collinearity check) | −0.0228 | 0.374 | [−0.070, +0.023] |
| M6 | Quarterly frequency (shipment lumpiness) | −0.0739** | 0.016 | [−0.123, −0.027] |
| M7 | Fourier seasonality (order 3) vs. 11 dummies | −0.0403** | 0.044 | [−0.075, −0.003] |
| M8 | Case V (unrestricted intercept and trend) | −0.0754** | 0.010 | [−0.127, −0.025] |
| M9 | Fuel-specific prices vs. the Divisia index | −0.0377* | 0.084 | [−0.076, +0.001] |
| M10 | 96-month rolling window, 218 windows | +0.190 → −0.051 | — | see finding 3 |

Bootstrap intervals exclude zero for M1, M6, M7, M8, M9. They include zero for M2 and M3, for M4 (variable
renewables — which *is* the finding), and for M5.

### Long-run coefficients, M1

$$
\ln FFI_{power} = -0.039 \ln RE + 0.555 \ln EC - 0.480\, nuc\_share - 0.145 \ln ER + 0.047 \ln PF
$$

| | β | SE | p | Reading |
|---|---|---|---|---|
| `ln RE` | −0.0391* | 0.0209 | 0.061 | **the elasticity of interest** |
| `ln EC` | +0.5551*** | 0.1888 | 0.003 | inelastic but firmly significant |
| `nuc_share` | −0.4795*** | 0.1655 | 0.004 | semi-elasticity; sign as expected |
| `ln ER` | −0.1452 | 0.1232 | 0.239 | depreciation dampens imports, not significant |
| `ln PF` | +0.0466*** | 0.0116 | <0.001 | tiny magnitude, wrong sign — see below |

n = 119 · 25 parameters · adjusted R² = 0.776 · $\lambda_y$ = −1.653

The cumulative dynamic multiplier is −0.0378 on impact and converges to −0.0391 by month 3, reproducing the
long-run coefficient through an independent computation.

### Diagnostics

Every specification clears serial correlation, ARCH, normality, functional form and parameter stability.
Selected p-values for M1: Ljung–Box(12) 0.139 · ARCH(12) 0.271 · Jarque–Bera 0.898 · Ramsey RESET 0.652 ·
CUSUM and CUSUMSQ both stable.

The anticipated collinearity problem did not materialize: **maximum VIF is 3.38**, despite `ln RE` and
`nuc_share` correlating at −0.767 (renewable expansion and nuclear retirement ran concurrently in opposite
directions). Dropping `nuc_share` (M5) attenuates $\eta_{RE}$ from −0.039 toward zero — exactly the direction
omitted-variable bias predicts — which is the argument for keeping it.

---

## Stated limitations

Three results are reported rather than smoothed over, and the paper argues each one:

**The adjustment speed exceeds unity** — $\lambda_y$ = −1.653 for M1, between −1.05 and −1.69 across
specifications. This is overshooting, not instability: |1 + λ| = 0.653 < 1, so the system still converges,
oscillating as it does. It is what the shipment-lumpiness evidence predicts, and the quarterly specification
gives λ = −1.363, so it is not an artefact of monthly frequency.

**The fuel-price coefficient is positive** (+0.047, p < 0.001). Literally, "fuel gets dearer, imports rise."
Plausibly simultaneity — price and quantity both responding to demand — or long-term contract pricing
decoupling the spot price from realized procurement cost. The magnitude is small enough not to threaten
identification of $\eta_{RE}$, but it is stated openly.

**`ln EC` is unstable across specifications** — +0.555*** in M1, around +1.35 in the full sample, insignificant
in M2. The M2 failure is informative rather than troubling: `FFI_all` contains crude oil and coking coal,
which have little to do with electricity demand. That is the exclusion argument, arriving as evidence.

Two further constraints, deliberately accepted: **no temperature control** (seasonal dummies capture the
average summer, not the unusually hot one), and **generation rather than capacity** as the renewable measure,
which limits direct comparison with the capacity-based literature.

---

## Repository

```
data/                   Raw sources, unmodified
  EC/  ER/  FFI/  HEATVALUE/  IND/  NUC/  PRICE/  RE/
scripts/
  build_panel.py        Merge + derive -> panel (heat values and sample window are top-level constants)
  ardl.py               UECM engine; hand-built design matrix, self-validated against statsmodels
  run_specs.py          Specification matrix M1-M10
  make_outputs.py       LaTeX tables + figures
output/
  panel_monthly_2000_2026.csv     313 x 30
  results/                        Unit roots, long/short-run coefficients, CUSUM, multipliers, summary.json
  tables/  T1-T7.tex              booktabs + threeparttable
paper/
  main.tex                        Full report; tables \input from ../output/tables/
  reference.bib                   28 entries, every one cited
C802/                   Original NSTC proposal (main_v2.tex, summary PDF, proposal figures)
report.md               Every data decision, including the rejected ones and why
```

`report.md` is the audit trail: replaced sources, cross-validations, the identity trap, the heat-value
switch and its effect on every specification. The paper cites it for reproducibility.

### Reproduce

```bash
python3 scripts/build_panel.py    # rebuild the panel (313 x 30)
python3 scripts/run_specs.py      # estimate M1-M10 -> output/results/
python3 scripts/make_outputs.py   # tables + figures -> output/{tables,figures}/
cd paper && latexmk -pdf main.tex
```

Python 3 · pandas 2.3.3 · openpyxl 3.1.5 · statsmodels 0.14.6 · matplotlib 3.10.8 · seaborn 0.13.2.
LaTeX requires `biblatex` + `biber` (APA style).

Build products — `paper/main.pdf`, LaTeX auxiliaries, `output/figures/*.png` — are not tracked, since every one
is regenerated by the commands above and re-committing binaries would inflate the repository. Run the pipeline
to produce them.

---

## References

Karlilar Pata, S., & Balcilar, M. (2024). *Energy Policy.*
Marques, A. C., Fuinhas, J. A., & Pereira, D. S. (2018). *Energy Policy, 116*, 257–265.
McNown, R., Sam, C. Y., & Goh, S. K. (2018). *Applied Economics, 50*(13), 1509–1521.
Pesaran, M. H., Shin, Y., & Smith, R. J. (2001). *Journal of Applied Econometrics, 16*(3), 289–326.
York, R. (2012). *Nature Climate Change, 2*(6), 441–443.

Full bibliography: [`paper/reference.bib`](paper/reference.bib).

---

<sub>Significance: * p<0.10, ** p<0.05, *** p<0.01. Data current through 2026-01.</sub>
