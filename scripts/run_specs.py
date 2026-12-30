"""
Run the ARDL specification matrix M1-M10 and write results to output/results/.

M1 is the main specification; M2-M9 are robustness variants; M10 is a rolling
window of the long-run RE elasticity. Also written: the energy-equivalent
displacement ratios, the M1 sensitivity table and the break-date search. See the plan and report.md for the
rationale behind each variant.

    python3 scripts/run_specs.py
"""
import json
import os
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor

# One BLAS thread per process: the specifications already run in parallel.
for _v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ.setdefault(_v, '1')

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.api as sm

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ardl  # noqa: E402

warnings.filterwarnings('ignore')

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, 'output')
RES = os.path.join(OUT, 'results')
os.makedirs(RES, exist_ok=True)

TRANS_START = '2016-01'
FULL_START = '2000-01'
BREAK = '2022-11'
NSIM = 100000
NBOOT = 2000
NBOOT_COINT = 2000
SEED = 20260730
WORKERS = min(6, os.cpu_count() or 1)

# Fuel burned per GWh of coal- and gas-fired output, TJ: observed averages for
# power companies, 2016-2025 (data/FUEL; make_outputs.py asserts they still match).
# The central value is the average over both fuels; the range is gas alone to coal
# alone. The plant that responds at the margin need not be the average one.
HEAT_GAS, HEAT_RATE, HEAT_COAL = 6.83, 7.75, 8.83
HEAT_RATES = [HEAT_GAS, HEAT_RATE, HEAT_COAL]
GJ_LNG = 48.1364                       # as in build_panel.py

FLOWS = ['ffi_all_TJ', 'ffi_pwr_TJ', 're_mwh', 'hydro', 'solar', 'wind', 'biomass',
         're_disp', 're_var', 'ec_mwh', 'ec_ind', 'nuc_mwh', 'steam_t', 'subbit_t',
         'lng_t', 'coal_total_t', 'oil_kbbl']
MEANS = ['usd_twd', 'p_coal', 'p_lng', 'p_oil', 'pf_index', 'pf_index_all',
         'dep_pct', 'valshare_pct']


def load_panel():
    p = pd.read_csv(os.path.join(OUT, 'panel_monthly_2000_2026.csv'), index_col=0)
    p.index = pd.PeriodIndex(p.index, freq='M')
    return p


def to_quarterly(p):
    """Quarterly aggregates over complete quarters only.

    The panel ends in January 2026; summing that single month as "2026Q1" would
    enter flows at about a third of their true quarterly level.
    """
    qi = pd.PeriodIndex(p.index, freq='Q')
    months = pd.Series(1, index=p.index).groupby(qi).sum()
    out = p[FLOWS].groupby(qi).sum()
    out[MEANS] = p[MEANS].groupby(qi).mean()
    out['nuc_share'] = out.nuc_mwh / out.ec_mwh
    return out.loc[months == 3]


# --------------------------------------------------------------------- spec definitions
SPECS = {
    'M1': dict(label='Main: FFI_power, lnRE, 2016+, Case III',
               dv='ffi_pwr_TJ', regs=['lnRE', 'lnEC', 'nucsh', 'lnER', 'lnPF'],
               start=TRANS_START, freq='M', seasonal='dummy', case=3, price='pf_index'),
    'M2': dict(label='FFI_all (incl. crude oil and coking coal)',
               dv='ffi_all_TJ', regs=['lnRE', 'lnEC', 'nucsh', 'lnER', 'lnPF'],
               start=TRANS_START, freq='M', seasonal='dummy', case=3, price='pf_index_all'),
    'M3': dict(label='Full sample 2000-01 onward',
               dv='ffi_pwr_TJ', regs=['lnRE', 'lnEC', 'nucsh', 'lnER', 'lnPF'],
               start=FULL_START, freq='M', seasonal='dummy', case=3, price='pf_index'),
    'M4': dict(label='RE split: dispatchable vs variable',
               dv='ffi_pwr_TJ', regs=['lnRE_disp', 'lnRE_var', 'lnEC', 'nucsh', 'lnER', 'lnPF'],
               start=TRANS_START, freq='M', seasonal='dummy', case=3, price='pf_index'),
    'M5': dict(label='Drop nuc_share (collinearity check)',
               dv='ffi_pwr_TJ', regs=['lnRE', 'lnEC', 'lnER', 'lnPF'],
               start=TRANS_START, freq='M', seasonal='dummy', case=3, price='pf_index'),
    'M6': dict(label='Quarterly frequency (break from 2023Q1)',
               dv='ffi_pwr_TJ', regs=['lnRE', 'lnEC', 'nucsh', 'lnER', 'lnPF'],
               start=TRANS_START, freq='Q', seasonal='dummy', case=3, price='pf_index'),
    'M7': dict(label='Fourier seasonality (order 3) instead of 11 dummies',
               dv='ffi_pwr_TJ', regs=['lnRE', 'lnEC', 'nucsh', 'lnER', 'lnPF'],
               start=TRANS_START, freq='M', seasonal='fourier', case=3, price='pf_index'),
    'M8': dict(label='Case V (unrestricted intercept and trend)',
               dv='ffi_pwr_TJ', regs=['lnRE', 'lnEC', 'nucsh', 'lnER', 'lnPF'],
               start=TRANS_START, freq='M', seasonal='dummy', case=5, price='pf_index'),
    'M9': dict(label='Fuel-specific prices instead of the Divisia index',
               dv='ffi_pwr_TJ', regs=['lnRE', 'lnEC', 'nucsh', 'lnER', 'lnP_coal', 'lnP_lng'],
               start=TRANS_START, freq='M', seasonal='dummy', case=3, price=None),
}


# Mechanism check: M1, M8 and M4 with fuel burned by power companies in place of
# fuel imported. Everything else is unchanged. The set was fixed before
# estimation; the variants are in run_fuel_variants.
FUEL_SPECS = {f'B{k[1]}': dict(SPECS[k], dv='fuel_pwr_TJ', label=f'{k} with fuel burned for power')
              for k in ('M1', 'M8', 'M4')}


def make_vars(panel, spec, brk=BREAK):
    """Build (y, X, fixed) for one specification. brk=None omits the break dummy."""
    freq = spec['freq']
    p = to_quarterly(panel) if freq == 'Q' else panel
    p = p.loc[spec['start']:]

    y = np.log(p[spec['dv']]).rename('lnFFI')
    src = {
        'lnRE': np.log(p.re_mwh), 'lnRE_disp': np.log(p.re_disp),
        'lnRE_var': np.log(p.re_var), 'lnEC': np.log(p.ec_mwh),
        'nucsh': p.nuc_share, 'lnER': np.log(p.usd_twd),
        'lnP_coal': np.log(p.p_coal), 'lnP_lng': np.log(p.p_lng),
    }
    if spec['price']:
        src['lnPF'] = np.log(p[spec['price']])
    X = pd.DataFrame({k: src[k] for k in spec['regs']})

    ts = y.index.to_timestamp()
    y.index = X.index = ts
    period = 4 if freq == 'Q' else 12
    unit = 'quarter' if freq == 'Q' else 'month'
    season = y.index.quarter if freq == 'Q' else y.index.month

    fixed = pd.DataFrame(index=ts)
    if spec['seasonal'] == 'dummy':
        for s in range(2, period + 1):
            fixed[f'{unit[0]}{s}'] = (season == s).astype(float) - 1.0 / period
    else:
        t = np.arange(len(ts))
        for k in range(1, 4):
            fixed[f'sin{k}'] = np.sin(2 * np.pi * k * t / period)
            fixed[f'cos{k}'] = np.cos(2 * np.pi * k * t / period)
    if brk:
        fixed['D_break'] = (y.index >= pd.Timestamp(f'{brk}-01')).astype(float)
    if spec['case'] == 5:
        fixed['trend'] = np.arange(len(ts), dtype=float)

    y = y.asfreq('QS' if freq == 'Q' else 'MS')
    X = X.asfreq('QS' if freq == 'Q' else 'MS')
    fixed = fixed.asfreq('QS' if freq == 'Q' else 'MS')
    return y, X, fixed


def nuclear_share(panel, start):
    t = panel.loc[start:]
    return t.nuc_mwh.mean() / t.ec_mwh.mean()


def held_nuclear(beta, share):
    """Consumption coefficient with nuclear output, not its share, held fixed.

    The regressor is NUC/EC, so b_EC alone lets nuclear output grow with
    consumption. d ln F / d ln EC at given NUC is b_EC - b_NUC * NUC/EC.
    ``beta`` is a Series of coefficients or a frame of bootstrap draws.
    """
    return beta['lnEC'] - share * beta['nucsh'] if 'nucsh' in beta else beta['lnEC']


def displacement(fit, panel, start, freq, dv='ffi_pwr_TJ', boot=True):
    """Convert long-run coefficients to fossil MWh displaced per MWh.

    An elasticity depends on the size of the regressor. One-for-one displacement
    of fossil generation by a source with mean output S is an elasticity of
    -h*S/F (h = heat rate, F = mean fossil imports), not -1, so elasticities of
    sources of different size cannot be compared directly. The ratio is
    evaluated at sample means; for the nuclear share the derivative is
    d ln F / d(NUC/EC), so S is mean consumption. The response to consumption
    holds nuclear output fixed, see ``held_nuclear``. Intervals are bootstrap
    percentiles, as for the elasticities, or NaN with ``boot=False``.
    """
    draws = ardl.bootstrap_long_run_draws(fit, nboot=NBOOT, seed=SEED) if boot else None
    p = to_quarterly(panel) if freq == 'Q' else panel
    p = p.loc[start:]
    F = p[dv].mean()
    share = p.nuc_mwh.mean() / p.ec_mwh.mean()
    pick = lambda b, c: held_nuclear(b, share) if c == 'lnEC' else b[c]
    scale = {'lnRE': p.re_mwh, 'lnRE_disp': p.re_disp, 'lnRE_var': p.re_var,
             'lnEC': p.ec_mwh, 'nucsh': p.ec_mwh}
    out = {}
    for c, gen in scale.items():
        if c not in fit.lr.index:
            continue
        beta = pick(fit.lr.beta, c)
        lo, hi = np.percentile(pick(draws, c), [2.5, 97.5]) if boot else (np.nan, np.nan)
        for h in HEAT_RATES:
            unit = h * gen.mean() / 1e3 / F      # elasticity equal to one-for-one
            out[f'{c}@{h}'] = {'one_for_one': float(unit),
                               'ratio': float(beta / unit),
                               'lo': float(lo / unit),
                               'hi': float(hi / unit)}
    return out


def wald_tests(fit, disp, share):
    """Delta-method Wald tests on the per-MWh responses, all in absolute size.

    On an isolated grid each response should be one. The tests ask whether
    renewables displace fully, whether the three responses are equal (as under
    a common attenuation), and whether all three are one.
    """
    names = ['lnRE', 'lnEC', 'nucsh']
    unit = np.array([(1 if c == 'lnEC' else -1) * disp[f'{c}@{HEAT_RATE}']['one_for_one']
                     for c in names])
    cols = [f'{fit.y_name}.L1'] + [f'{c}.L1' for c in names]
    th = fit.ols.params[cols].values
    A0 = np.diag(1 / unit)                      # long-run coefficients -> responses
    A0[1, 2] = -share / unit[1]                 # consumption at given nuclear output
    r = A0 @ (-th[1:] / th[0])
    J = A0 @ np.column_stack([th[1:] / th[0] ** 2, -np.eye(3) / th[0]])
    C = J @ fit.ols.cov_params().loc[cols, cols].values @ J.T

    def p(A, c):
        A = np.atleast_2d(A)
        d = A @ r - c
        return float(stats.chi2.sf(d @ np.linalg.solve(A @ C @ A.T, d), len(d)))
    return {'size': dict(zip(names, map(float, r))),
            'p_re_full': p([1, 0, 0], 1.0),
            'p_equal': p([[1, -1, 0], [0, 1, -1]], 0.0),
            'p_all_one': p(np.eye(3), 1.0)}


def split_lag_range(cands, panel, start, dv, width=2.0):
    """Dispatchable-variable difference over all clean orders near the AIC optimum.

    Orders whose AIC is within ``width`` of the best are hardly distinguishable,
    so a p-value that moves across 5% among them is not a robust finding.
    """
    best = cands[0]['aic']
    rows = []
    for c in (c for c in cands if c['aic'] - best < width):
        d = displacement(c['fit'], panel, start, 'M', dv, boot=False)
        a, b = d[f'lnRE_disp@{HEAT_RATE}'], d[f'lnRE_var@{HEAT_RATE}']
        m = ardl.coef_difference(c['fit'], 'lnRE_disp', 'lnRE_var',
                                 1 / a['one_for_one'], 1 / b['one_for_one'])
        e = ardl.coef_difference(c['fit'], 'lnRE_disp', 'lnRE_var')
        rows.append((m['p'], e['p'], b['ratio']))
    pm, pe, var = (np.array(x) for x in zip(*rows))
    return {'n': len(rows), 'p_mwh': [float(pm.min()), float(pm.max())],
            'n_sig_mwh': int((pm < 0.05).sum()),
            'p_elast': [float(pe.min()), float(pe.max())],
            'n_sig_elast': int((pe < 0.05).sum()),
            'var_ratio': [float(var.min()), float(var.max())]}


def split_with_trend(panel, dv='ffi_pwr_TJ'):
    """M4 plus a linear trend: does the contrast survive detrending?"""
    spec = dict(SPECS['M4'], case=5, dv=dv)
    y, X, fixed = make_vars(panel, spec)
    fit, info = ardl.grid_select(y, X, fixed, maxlag=2, maxorder=2)
    d = displacement(fit, panel, spec['start'], 'M', dv)
    a, b = d[f'lnRE_disp@{HEAT_RATE}'], d[f'lnRE_var@{HEAT_RATE}']
    return {'disp': a, 'var': b, 'order': {'p': info['p'], 'q': info['q']},
            'diff_per_mwh': ardl.coef_difference(
                fit, 'lnRE_disp', 'lnRE_var', 1 / a['one_for_one'], 1 / b['one_for_one']),
            'lag_range': split_lag_range(info['clean_candidates'], panel, spec['start'], dv)}


def run_one(name, spec, panel):
    y, X, fixed = make_vars(panel, spec)
    maxorder = 2 if spec['freq'] == 'M' else 1
    fit, info = ardl.grid_select(y, X, fixed, maxlag=2, maxorder=maxorder)
    bt = ardl.bounds(fit, y, X, fixed, case=spec['case'], nsim=NSIM, seed=SEED)
    mc = ardl.mcnown_protocol(fit, nboot=NBOOT_COINT, seed=SEED)
    dg = ardl.diagnostics(fit)
    cs_frame, cs_flags = ardl.cusum(fit)

    re_var = 'lnRE_var' if 'lnRE_var' in spec['regs'] else 'lnRE'
    boot = ardl.bootstrap_long_run(fit, re_var, nboot=NBOOT, seed=SEED)
    mult = ardl.dynamic_multipliers(fit, re_var, horizon=24)

    lr = fit.lr.copy()
    lr.to_csv(os.path.join(RES, f'{name}_longrun.csv'))
    fit.ols.params.rename('coef').to_frame().join(
        fit.ols.bse.rename('se')).join(fit.ols.pvalues.rename('p')).to_csv(
        os.path.join(RES, f'{name}_shortrun.csv'))
    cs_frame.to_csv(os.path.join(RES, f'{name}_cusum.csv'))
    mult.to_csv(os.path.join(RES, f'{name}_multipliers.csv'))

    summary = {
        'spec': name, 'label': spec['label'], 'dv': spec['dv'],
        'regressors': spec['regs'], 'sample': f"{spec['start']}~2026-01",
        'freq': spec['freq'], 'seasonal': spec['seasonal'], 'case': spec['case'],
        'nobs': fit.nobs, 'n_params': len(fit.params),
        'order': {'p': info['p'], 'q': info['q']},
        'aic': info['aic'], 'order_clean': info['clean'],
        'lam_y': fit.lam_y,
        'eta_re_var': re_var,
        'eta_re': float(lr.loc[re_var, 'beta']),
        'eta_re_se': float(lr.loc[re_var, 'se']),
        'eta_re_p': float(lr.loc[re_var, 'p']),
        'eta_re_ci_delta': [float(lr.loc[re_var, 'ci_lo']), float(lr.loc[re_var, 'ci_hi'])],
        'eta_re_ci_boot': [boot['lo'], boot['hi']],
        'long_run': {k: {'beta': float(v.beta), 'se': float(v.se), 'p': float(v.p)}
                     for k, v in lr.iterrows()},
        'bounds': {'F': bt['F'], 'F_statsmodels': bt['F_statsmodels'],
                   'cv_sim_95': [float(bt['cv_simulated'].loc[95.0, 'lower']),
                                 float(bt['cv_simulated'].loc[95.0, 'upper'])],
                   'cv_sim_99': [float(bt['cv_simulated'].loc[99.0, 'lower']),
                                 float(bt['cv_simulated'].loc[99.0, 'upper'])],
                   'cv_asy_95': [float(bt['cv_asymptotic'].loc[95.0, 'lower']),
                                 float(bt['cv_asymptotic'].loc[95.0, 'upper'])]},
        'mcnown': mc,
        'diagnostics': {k: v for k, v in dg.items() if k != 'VIF'},
        'vif_max': max(dg['VIF'].values()),
        'stability': cs_flags,
        'mult_lr': float(mult.iloc[-1]),
        'ar_root_modulus': ardl.ar_root_modulus(fit),
    }
    if spec['dv'] in ('ffi_pwr_TJ', 'fuel_pwr_TJ'):
        summary['displacement'] = displacement(fit, panel, spec['start'], spec['freq'],
                                               spec['dv'])
        if {'lnRE', 'lnEC', 'nucsh'} <= set(spec['regs']):
            summary['wald'] = wald_tests(
                fit, summary['displacement'], nuclear_share(panel, spec['start']))
    if re_var == 'lnRE_var':
        t = panel.loc[spec['start']:]
        bd = ardl.bootstrap_long_run(fit, 'lnRE_disp', nboot=NBOOT, seed=SEED)
        one = summary['displacement']
        summary['split'] = {
            'disp_ci_boot': [bd['lo'], bd['hi']],
            'diff_elasticity': ardl.coef_difference(fit, 'lnRE_disp', 'lnRE_var'),
            'diff_per_mwh': ardl.coef_difference(
                fit, 'lnRE_disp', 'lnRE_var',
                1 / one[f'lnRE_disp@{HEAT_RATE}']['one_for_one'],
                1 / one[f'lnRE_var@{HEAT_RATE}']['one_for_one']),
            'lag_range': split_lag_range(info['clean_candidates'], panel, spec['start'],
                                         spec['dv']),
            'with_trend': split_with_trend(panel, spec['dv']),
            'disp_growth_2016_2025': float(
                t.re_disp.loc['2025'].sum() / t.re_disp.loc['2016'].sum() - 1)}
    return summary


def run_rolling(panel, window=96, seed=SEED):
    """M10: rolling long-run RE elasticity, fixed order, Fourier seasonality."""
    spec = dict(SPECS['M1'], start=FULL_START, seasonal='fourier')
    y, X, fixed = make_vars(panel, spec)
    q = {c: 1 for c in X.columns}
    rows = []
    for end in range(window, len(y) + 1):
        sl = slice(end - window, end)
        try:
            fit = ardl.fit_uecm(y.iloc[sl], X.iloc[sl], fixed.iloc[sl], 2, q)
            rows.append({'end': y.index[end - 1].strftime('%Y-%m'),
                         'beta': float(fit.lr.loc['lnRE', 'beta']),
                         'se': float(fit.lr.loc['lnRE', 'se']),
                         'lam_y': fit.lam_y})
        except Exception:
            continue
    out = pd.DataFrame(rows).set_index('end')
    out['ci_lo'] = out.beta - 1.96 * out.se
    out['ci_hi'] = out.beta + 1.96 * out.se
    out.to_csv(os.path.join(RES, 'M10_rolling.csv'))
    return {'spec': 'M10', 'label': f'Rolling eta_RE, {window}-month window',
            'n_windows': len(out), 'window': window,
            'beta_first': float(out.beta.iloc[0]), 'beta_last': float(out.beta.iloc[-1]),
            'beta_min': float(out.beta.min()), 'beta_max': float(out.beta.max()),
            'n_sig_pos': int((out.ci_lo > 0).sum()),
            'n_sig_neg': int((out.ci_hi < 0).sum()),
            'last_ci': [float(out.ci_lo.iloc[-1]), float(out.ci_hi.iloc[-1])],
            'negative_since': str(out.index[int(np.flatnonzero(out.beta.values >= 0)[-1]) + 1])}


def run_sensitivity(panel):
    """M1 re-estimated under changes to one choice at a time (order p=2, q=1).

    The list was fixed before the results were seen and every row is reported.
    """
    base = dict(SPECS['M1'])
    lng = {}
    for gj in (50.0, 52.0, 54.4):
        p2 = panel.copy()
        p2['ffi_pwr_TJ'] = panel.ffi_pwr_TJ + panel.lng_t * (gj - GJ_LNG) / 1000.0
        lng[gj] = p2
    cases = [('Baseline (M1)', '', panel, base, BREAK),
             ('Linear trend added', 'Deterministics', panel, dict(base, case=5), BREAK),
             ('No break dummy', 'Deterministics', panel, base, None),
             ('Trend, no break dummy', 'Deterministics', panel, dict(base, case=5), None)]
    cases += [(f'Break at {b}', 'Break date', panel, base, b)
              for b in ('2020-02', '2021-06', '2022-02', '2023-06')]
    cases += [(f'LNG at {g} GJ/t', 'LNG heat value', d, base, BREAK) for g, d in lng.items()]
    cases += [(f'Start {st}', 'Sample', panel, dict(base, start=st), BREAK)
              for st in ('2015-01', '2017-01', '2018-01')]
    cases += [(f'End {en}', 'Sample', panel.loc[:en], base, BREAK)
              for en in ('2023-12', '2024-12', '2025-05')]
    rows = []
    for label, group, pan, spec, brk in cases:
        y, X, fixed = make_vars(pan, spec, brk=brk)
        fit = ardl.fit_uecm(y, X, fixed, 2, {c: 1 for c in X.columns})
        r = fit.lr.loc['lnRE']
        d = displacement(fit, pan, spec['start'], 'M')[f'lnRE@{HEAT_RATE}']
        rows.append({'group': group, 'case': label, 'nobs': fit.nobs, 'beta': r.beta,
                     'se': r.se, 'p': r.p, 'ratio': d['ratio'], 'ratio_lo': d['lo'],
                     'ratio_hi': d['hi']})
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(RES, 'sensitivity.csv'), index=False)
    return out


def run_fuel_variants(panel):
    """B1 under a wider sector, a wider fuel set and other deterministics."""
    p = panel.copy()
    p['fuel_pwr_toe'] *= 41.868 / 1000.0              # toe -> TJ
    p['fuel_nat_toe'] *= 41.868 / 1000.0
    base = SPECS['M1']
    cases = [('Fuel imported (M1)', 'ffi_pwr_TJ', 3, BREAK),
             ('Fuel burned, power companies (B1)', 'fuel_pwr_TJ', 3, BREAK),
             ('B1 with linear trend (B8)', 'fuel_pwr_TJ', 5, BREAK),
             ('B1 without break dummy', 'fuel_pwr_TJ', 3, None),
             ('B1 with trend, no break dummy', 'fuel_pwr_TJ', 5, None),
             ('All fuels, official toe', 'fuel_pwr_toe', 3, BREAK),
             ('Nationwide incl. autoproducers', 'fuel_nat_TJ', 3, BREAK),
             ('Nationwide, all fuels, official toe', 'fuel_nat_toe', 3, BREAK)]
    rows = []
    for label, dv, case, brk in cases:
        y, X, fixed = make_vars(p, dict(base, dv=dv, case=case), brk=brk)
        fit = ardl.fit_uecm(y, X, fixed, 2, {c: 1 for c in X.columns})
        r, dg = fit.lr.loc['lnRE'], ardl.diagnostics(fit)
        d = displacement(fit, p, base['start'], 'M', dv)[f'lnRE@{HEAT_RATE}']
        rows.append({'case': label, 'nobs': fit.nobs, 'beta': r.beta, 'se': r.se, 'p': r.p,
                     'ratio': d['ratio'], 'ratio_lo': d['lo'], 'ratio_hi': d['hi'],
                     'lam_y': fit.lam_y, 'resid_sd': dg['resid_sd'], 'LB_p': dg['LB_p']})
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(RES, 'fuel_variants.csv'), index=False)
    return out


WINDOWS = [('Current month', (1,)), ('Current and next month', (1, 1)),
           ('Current and next two', (1, 1, 1)), ('Current and next three', (1, 1, 1, 1)),
           ('Next three, weights 1:2:2:1', (1, 2, 2, 1))]


def run_consumption_checks(panel):
    """How far the renewable estimate depends on the consumption coefficient.

    On an isolated grid fuel use should rise about one for one with demand, but
    the estimated response is lower. Two checks: impose the one-for-one long-run
    response, and average consumption forward over several windows, because meters
    read late record use in month t in later months. Taipower's cycle implies a lag
    of up to three months but not the exact weights, so every window is reported.
    """
    wins = []
    rows = []
    for name in ('M1', 'M8', 'B1', 'B8'):
        spec = {**SPECS, **FUEL_SPECS}[name]
        y, X, fixed = make_vars(panel, spec)
        fit, info = ardl.grid_select(y, X, fixed, maxlag=2, maxorder=2)
        t = panel.loc[spec['start']:]
        F = t[spec['dv']].mean()
        one = {c: HEAT_RATE * g.mean() / 1e3 / F for c, g in
               (('lnRE', t.re_mwh), ('lnEC', t.ec_mwh))}

        share = nuclear_share(panel, spec['start'])

        def add(case, f, ec, p_r=np.nan):
            r = f.lr.loc['lnRE']
            lo, hi = np.percentile(
                ardl.bootstrap_long_run_draws(f, nboot=NBOOT, seed=SEED)['lnRE'], [2.5, 97.5])
            rows.append({'spec': name, 'case': case, 'beta': r.beta, 'p': r.p,
                         'ratio': r.beta / one['lnRE'], 'ratio_lo': lo / one['lnRE'],
                         'ratio_hi': hi / one['lnRE'], 'ec_ratio': ec, 'p_restriction': p_r})
        add('unrestricted', fit, held_nuclear(fit.lr.beta, share) / one['lnEC'])

        # b_EC = e + share * b_NUC: y - e lnEC and nucsh + share * lnEC replace the levels
        dy, Z = ardl.build_design(y, X, fixed, info['p'], info['q'])
        Z = Z.copy()
        Z['lnFFI.L1'] = Z['lnFFI.L1'] - one['lnEC'] * Z['lnEC.L1']
        Z['nucsh.L1'] = Z['nucsh.L1'] + share * Z['lnEC.L1']
        Z = Z.drop(columns='lnEC.L1')
        ols = sm.OLS(dy, Z).fit()
        rf = ardl.UECMFit(y.name, [c for c in X.columns if c != 'lnEC'], info['p'],
                          {k: v for k, v in info['q'].items() if k != 'lnEC'}, ols, dy, Z)
        rf.lr = ardl.long_run(rf)
        add('consumption one-for-one', rf, 1.0, float(fit.ols.compare_f_test(ols)[1]))

        # every window on the sample of the longest one, which loses three months
        leads = pd.concat([panel.ec_mwh.shift(-k) for k in range(4)], axis=1)
        keep = leads.loc[spec['start']:].notna().all(axis=1).values
        for label, w in WINDOWS:
            Xw = X.copy()
            Xw['lnEC'] = np.log(leads.iloc[:, :len(w)] @ np.array(w) / sum(w)
                                ).loc[spec['start']:].values
            fw = ardl.fit_uecm(y[keep], Xw[keep], fixed[keep], info['p'], info['q'])
            r = fw.lr.loc['lnRE']
            wins.append({'spec': name, 'window': label, 'nobs': fw.nobs,
                         'ec_ratio': held_nuclear(fw.lr.beta, share) / one['lnEC'],
                         'ratio': r.beta / one['lnRE'], 'p': r.p})
    pd.DataFrame(wins).to_csv(os.path.join(RES, 'consumption_windows.csv'), index=False)
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(RES, 'consumption_checks.csv'), index=False)
    y, X, fixed = make_vars(panel, SPECS['M1'])
    aux = sm.OLS(X.lnEC, sm.add_constant(X.drop(columns='lnEC').join(fixed))).fit()
    return out, {'ec_aux_r2': float(aux.rsquared), 'ec_resid_sd': float(aux.resid.std())}


def break_search(panel, start=TRANS_START, trim=0.15, nboot=999, seed=SEED):
    """Sup-F search for one level-and-slope break in ln FFI_power.

    Deterministics are a trend and monthly dummies. The date is chosen by
    searching, so the maximal F does not follow an F distribution; its p-value
    comes from an AR(1)-residual bootstrap under no break.
    """
    s = np.log(panel.ffi_pwr_TJ).loc[start:]
    n = len(s)
    t = np.arange(n, dtype=float)
    Z = np.column_stack([np.ones(n), t] + [(s.index.month == m).astype(float)
                                           for m in range(2, 13)])
    ks = range(int(trim * n), int((1 - trim) * n))
    H0 = np.linalg.qr(Z)[0]
    Qs = []
    for k in ks:
        D = (t >= k).astype(float)
        Qs.append(np.linalg.qr(np.column_stack([Z, D, D * t]))[0])
    dof = n - Z.shape[1] - 2

    def sup_f(Y):                                    # Y : (B, n)
        tot = (Y ** 2).sum(1)
        r0 = tot - ((Y @ H0) ** 2).sum(1)
        F = np.array([((r0 - (tot - ((Y @ Q) ** 2).sum(1))) / 2)
                      / ((tot - ((Y @ Q) ** 2).sum(1)) / dof) for Q in Qs])
        return F.max(0), F.argmax(0)

    yv = s.values - s.values.mean()
    f, arg = sup_f(yv[None, :])
    e = yv - H0 @ (H0.T @ yv)
    rho = float(e[1:] @ e[:-1] / (e[:-1] @ e[:-1]))
    u = e[1:] - rho * e[:-1]
    u = (u - u.mean()) * np.sqrt(n / (n - Z.shape[1] - 1))
    rng = np.random.default_rng(seed)
    U = u[rng.integers(0, len(u), (nboot, n + 50))]
    E = np.zeros((nboot, n + 50))
    for i in range(1, n + 50):
        E[:, i] = rho * E[:, i - 1] + U[:, i]
    fb, _ = sup_f(E[:, 50:])
    return {'start': start, 'n': n, 'sup_F': float(f[0]),
            'date': str(s.index[list(ks)[int(arg[0])]]), 'rho': rho,
            'p_boot': float((1 + (fb >= f[0]).sum()) / (nboot + 1))}


def unit_root_table(panel):
    """ADF / KPSS / Zivot-Andrews for every model variable, both samples.

    ``adf_sa_p`` repeats the levels ADF after regressing out monthly dummies.
    With seasonal data the AIC spends its lags on the seasonal pattern, which
    costs power and can hide stationarity around a trend.
    """
    from statsmodels.tsa.stattools import adfuller, kpss, zivot_andrews
    rows = []
    series = {
        'lnFFI_power': np.log(panel.ffi_pwr_TJ), 'lnFFI_all': np.log(panel.ffi_all_TJ),
        'lnRE': np.log(panel.re_mwh), 'lnRE_disp': np.log(panel.re_disp),
        'lnRE_var': np.log(panel.re_var.replace(0, np.nan)),
        'lnEC': np.log(panel.ec_mwh), 'nuc_share': panel.nuc_share,
        'lnER': np.log(panel.usd_twd), 'lnPF': np.log(panel.pf_index),
        'lnP_coal': np.log(panel.p_coal), 'lnP_lng': np.log(panel.p_lng),
    }
    for sample, start in [('full', FULL_START), ('transition', TRANS_START)]:
        for name, s in series.items():
            s = s.loc[start:].dropna()
            try:
                adf_l = adfuller(s, regression='ct', autolag='AIC')[1]
                kpss_l = kpss(s, regression='ct', nlags='auto')[1]
                adf_d = adfuller(s.diff().dropna(), regression='c', autolag='AIC')[1]
                kpss_d = kpss(s.diff().dropna(), regression='c', nlags='auto')[1]
                md = pd.get_dummies(s.index.month, drop_first=True).astype(float)
                md.insert(0, 'c', 1.0)
                sa = s.values - md.values @ np.linalg.lstsq(md.values, s.values, rcond=None)[0]
                adf_sa = adfuller(sa, regression='ct', autolag='AIC')[1]
            except Exception:
                adf_l = kpss_l = adf_d = kpss_d = adf_sa = np.nan
            try:
                # returns (zastat, pvalue, cvdict, baselag, bpidx) -- the break
                # index is element 4, not 3 (element 3 is the lag order).
                za = zivot_andrews(s, regression='ct', autolag='AIC')
                za_p, za_brk = float(za[1]), s.index[int(za[4])].strftime('%Y-%m')
            except Exception:
                za_p, za_brk = np.nan, ''
            rows.append({'sample': sample, 'var': name, 'n': len(s),
                         'adf_level_p': adf_l, 'adf_sa_p': adf_sa, 'kpss_level_p': kpss_l,
                         'adf_diff_p': adf_d, 'kpss_diff_p': kpss_d,
                         'za_p': za_p, 'za_break': za_brk})
    out = pd.DataFrame(rows)
    out.to_csv(os.path.join(RES, 'unit_root.csv'), index=False)
    return out


def main():
    panel = load_panel()

    # guard: the import-dependence ratio is an accounting identity w.r.t. RE
    # (report.md 2.7). It must never appear as a regressor or dependent variable.
    for spec in SPECS.values():
        assert 'dep_pct' not in spec['regs'] and spec['dv'] != 'dep_pct', \
            f"dep_pct used in {spec['label']} -- see report.md 2.7"

    print('=== self-test of the UECM engine against statsmodels ===')
    y, X, fixed = make_vars(panel, SPECS['M1'])
    for k, v in ardl.selftest(y, X, fixed).items():
        print(f'  {k:24s} {v}')

    print('\n=== unit root tests ===')
    ur = unit_root_table(panel)
    print(ur[ur['sample'] == 'transition'].drop(columns='sample').to_string(index=False))

    summaries = {}
    print('\n=== specification matrix ===')
    hdr = f"{'spec':5s} {'nobs':>4s} {'k':>3s} {'eta_RE':>8s} {'se':>7s} {'p':>7s} " \
          f"{'F_bounds':>9s} {'coint':>6s} {'LB_p':>6s} {'clean':>6s}"
    print(hdr)
    with ProcessPoolExecutor(WORKERS) as ex:
        jobs = {name: ex.submit(run_one, name, spec, panel)
                for name, spec in {**SPECS, **FUEL_SPECS}.items()}
        results = {name: j.result() for name, j in jobs.items()}
    for name, s in results.items():
        summaries[name] = s
        print(f"{name:5s} {s['nobs']:>4d} {s['n_params']:>3d} {s['eta_re']:>+8.4f} "
              f"{s['eta_re_se']:>7.4f} {s['eta_re_p']:>7.4f} {s['bounds']['F']:>9.3f} "
              f"{str(s['mcnown']['cointegrated']):>6s} "
              f"{s['diagnostics']['LB_p']:>6.3f} {str(s['order_clean']):>6s}")

    print('\n=== M10 rolling window ===')
    summaries['M10'] = run_rolling(panel)
    print(f"  {summaries['M10']['n_windows']} windows, "
          f"beta from {summaries['M10']['beta_first']:+.4f} to {summaries['M10']['beta_last']:+.4f} "
          f"(range {summaries['M10']['beta_min']:+.4f} .. {summaries['M10']['beta_max']:+.4f})")

    print('\n=== sensitivity of M1 ===')
    print(run_sensitivity(panel).drop(columns='group').round(4).to_string(index=False))

    print('\n=== fuel burned instead of fuel imported ===')
    print(run_fuel_variants(panel).round(4).to_string(index=False))

    cc, summaries['consumption_aux'] = run_consumption_checks(panel)
    print('\n=== consumption checks ===')
    print(cc.round(3).to_string(index=False))
    print(' ', summaries['consumption_aux'])

    summaries['break_search'] = [break_search(panel, st) for st in (TRANS_START, FULL_START)]
    print('\n=== break search ===')
    for b in summaries['break_search']:
        print(' ', b)

    with open(os.path.join(RES, 'summary.json'), 'w') as f:
        json.dump(summaries, f, indent=2, default=str)
    print(f"\nwritten -> {os.path.join(RES, 'summary.json')} and per-spec CSVs")


if __name__ == '__main__':
    main()
