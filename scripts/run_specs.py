"""
Run the ARDL specification matrix M1-M10 and write results to output/results/.

M1 is the main specification; M2-M9 are robustness variants; M10 is a rolling
window of the long-run RE elasticity. See the plan and report.md for the
rationale behind each variant.

    python3 scripts/run_specs.py
"""
import json
import os
import sys
import warnings

import numpy as np
import pandas as pd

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
SEED = 20260730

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
    qi = pd.PeriodIndex(p.index, freq='Q')
    out = p[FLOWS].groupby(qi).sum()
    out[MEANS] = p[MEANS].groupby(qi).mean()
    out['nuc_share'] = out.nuc_mwh / out.ec_mwh
    return out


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
    'M6': dict(label='Quarterly frequency (shipment-lumpiness check)',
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


def make_vars(panel, spec):
    """Build (y, X, fixed) for one specification."""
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
    fixed['D_break'] = (y.index >= pd.Timestamp(f'{BREAK}-01')).astype(float)
    if spec['case'] == 5:
        fixed['trend'] = np.arange(len(ts), dtype=float)

    y = y.asfreq('QS' if freq == 'Q' else 'MS')
    X = X.asfreq('QS' if freq == 'Q' else 'MS')
    fixed = fixed.asfreq('QS' if freq == 'Q' else 'MS')
    return y, X, fixed


def run_one(name, spec, panel):
    y, X, fixed = make_vars(panel, spec)
    maxorder = 2 if spec['freq'] == 'M' else 1
    fit, info = ardl.grid_select(y, X, fixed, maxlag=2, maxorder=maxorder)
    bt = ardl.bounds(fit, y, X, fixed, case=spec['case'], nsim=NSIM, seed=SEED)
    mc = ardl.mcnown_protocol(fit)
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
    }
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
            'beta_min': float(out.beta.min()), 'beta_max': float(out.beta.max())}


def unit_root_table(panel):
    """ADF / KPSS / Zivot-Andrews for every model variable, both samples."""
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
            except Exception:
                adf_l = kpss_l = adf_d = kpss_d = np.nan
            try:
                # returns (zastat, pvalue, cvdict, baselag, bpidx) -- the break
                # index is element 4, not 3 (element 3 is the lag order).
                za = zivot_andrews(s, regression='ct', autolag='AIC')
                za_p, za_brk = float(za[1]), s.index[int(za[4])].strftime('%Y-%m')
            except Exception:
                za_p, za_brk = np.nan, ''
            rows.append({'sample': sample, 'var': name, 'n': len(s),
                         'adf_level_p': adf_l, 'kpss_level_p': kpss_l,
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
    for name, spec in SPECS.items():
        s = run_one(name, spec, panel)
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

    with open(os.path.join(RES, 'summary.json'), 'w') as f:
        json.dump(summaries, f, indent=2, default=str)
    print(f"\nwritten -> {os.path.join(RES, 'summary.json')} and per-spec CSVs")


if __name__ == '__main__':
    main()
